"""
Standalone protein sequence retriever for reactions (shareable copy).

Per-reaction exhaustive search (all sources are queried; results merged):
  1. BKMS enrichment (EC/KEGG -> MetaCyc/SABIO ids) — optional
  2. BiGG GPR -> sequences (iML1515 preferred; no AA concatenation)
  3. Rhea -> UniProt (paginated; all hits)
  4. EC -> UniProt (each EC token; paginated; all hits)
  5. PMID -> PubTator -> NCBI
  6. manual_curation/*.xlsx always merged when present (filename starts with reaction id)

Early stop only within BiGG models (first model with sequence), never across databases.
Final step: drop duplicate proteins within a reaction (by sequence, else gene id).

This file is a self-contained copy of the project retriever with project-absolute
paths removed so it can be shared outside the ModCell case directory.
"""

from __future__ import annotations

import ast
import os
import re
import tarfile
import threading
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path
from typing import Any, Dict, Iterable, List, Optional, Sequence, Tuple

import pandas as pd
import requests
from Bio import Entrez, SeqIO

Entrez.email = os.environ.get("NCBI_EMAIL", "protein.retriever@example.com")

SESSION = requests.Session()
SESSION.headers.update(
    {
        "User-Agent": "StandaloneProteinRetriever/1.0 (research)",
        "Accept": "application/json,text/plain,*/*",
    }
)

# Serialize UniProt calls across worker threads; parallel BiGG/NCBI still OK.
_UNIPROT_LOCK = threading.Lock()
_UNIPROT_MIN_INTERVAL_S = 1.0
_UNIPROT_LAST_CALL = 0.0
_UNIPROT_CONSEC_FAIL = 0
_UNIPROT_CACHE: Dict[str, List[Dict]] = {}
_UNIPROT_CACHE_LOCK = threading.Lock()
_RHEA_ID_RE = re.compile(r"^(?:RHEA[:_])?(\d+)$", re.IGNORECASE)
_UNIPROT_SEARCH_URL = "https://rest.uniprot.org/uniprotkb/search"
_UNIPROT_STREAM_URL = "https://rest.uniprot.org/uniprotkb/stream"

STANDALONE_DIR = Path(__file__).resolve().parent
# Optional BKMS: place Reactions_BKMS.tsv (or .tar.gz) under data/ or pass paths via CLI.
DEFAULT_BKMS_TAR = STANDALONE_DIR / "data" / "Reactions_BKMS.tar.gz"
DEFAULT_BKMS_CACHE = STANDALONE_DIR / "data" / "Reactions_BKMS.tsv"
DEFAULT_MANUAL_CURATION_DIR = STANDALONE_DIR / "manual_curation"

# Complete EC, incomplete (1.1.1.-), MetaCyc-style (4.1.1.M5), or n-serial
_EC_TOKEN_RE = re.compile(r"^\d+\.\d+\.\d+\.(\d+|n\d+|-|M\d+)$", re.IGNORECASE)
_GPR_TOKEN_RE = re.compile(r"\(|\)|\bAND\b|\bOR\b|[A-Za-z0-9_\.\-]+", re.IGNORECASE)

RESULT_COLUMNS = [
    "reaction_id",
    "reaction_name",
    "reaction_string",
    "rhea_id",
    "ec_number",
    "kegg_id",
    "metacyc_id",
    "pmid",
    "bkms_match",
    "model_id",
    "organism",
    "gpr_relation",
    "gpr_original",
    "isozyme_index",
    "complex_genes",
    "gene_ids_used",
    "sequence_length",
    "protein_sequence",
    "source",
]


def _http_get(url: str, **kwargs):
    """GET with shared session/UA. How: forwards timeout (default 15s) to requests."""
    timeout = kwargs.pop("timeout", 15)
    return SESSION.get(url, timeout=timeout, **kwargs)


# ---------------------------------------------------------------------------
# GPR: tokenize / parse / DNF expand
# ---------------------------------------------------------------------------

def tokenize_gpr(gpr_string: str) -> List[str]:
    """Split a BiGG gene_reaction_rule into tokens (parens, AND/OR, gene ids)."""
    if not gpr_string or not str(gpr_string).strip():
        return []
    return _GPR_TOKEN_RE.findall(str(gpr_string).strip())


def _parse_gpr_expr(tokens: List[str], pos: int = 0) -> Tuple[Any, int]:
    """Parse OR-level GPR expression. How: recursive descent; returns (AST, next_pos)."""
    node, pos = _parse_gpr_term(tokens, pos)
    while pos < len(tokens) and tokens[pos].lower() == "or":
        pos += 1
        right, pos = _parse_gpr_term(tokens, pos)
        if isinstance(node, tuple) and node[0] == "or":
            node = ("or", node[1] + [right])
        else:
            node = ("or", [node, right])
    return node, pos


def _parse_gpr_term(tokens: List[str], pos: int) -> Tuple[Any, int]:
    """Parse AND-level GPR term. How: chains factors with AND into an AST node."""
    node, pos = _parse_gpr_factor(tokens, pos)
    while pos < len(tokens) and tokens[pos].lower() == "and":
        pos += 1
        right, pos = _parse_gpr_factor(tokens, pos)
        if isinstance(node, tuple) and node[0] == "and":
            node = ("and", node[1] + [right])
        else:
            node = ("and", [node, right])
    return node, pos


def _parse_gpr_factor(tokens: List[str], pos: int) -> Tuple[Any, int]:
    """Parse a GPR factor: parenthesized expr or a single gene id token."""
    if pos >= len(tokens):
        raise ValueError("Unexpected end of GPR")
    tok = tokens[pos]
    if tok == "(":
        node, pos = _parse_gpr_expr(tokens, pos + 1)
        if pos >= len(tokens) or tokens[pos] != ")":
            raise ValueError("Unbalanced parentheses in GPR")
        return node, pos + 1
    if tok in (")",) or tok.lower() in ("and", "or"):
        raise ValueError(f"Unexpected token in GPR: {tok}")
    return tok, pos + 1


def _dnf_distribute(left: List[List[str]], right: List[List[str]]) -> List[List[str]]:
    """Distribute AND over OR for DNF. How: cartesian concat of clause lists."""
    return [a + b for a in left for b in right]


def ast_to_dnf(node: Any) -> List[List[str]]:
    """Convert GPR AST to DNF. How: OR flattens clauses; AND distributes them."""
    if isinstance(node, str):
        return [[node]]
    op, children = node
    if op == "or":
        clauses: List[List[str]] = []
        for child in children:
            clauses.extend(ast_to_dnf(child))
        return clauses
    if op == "and":
        clauses = [[]]
        for child in children:
            clauses = _dnf_distribute(clauses, ast_to_dnf(child))
        return clauses
    raise ValueError(f"Unknown AST op: {op}")


def expand_gpr_to_dnf(gpr_string: str) -> List[List[str]]:
    """Expand GPR to DNF clauses (each clause = subunit gene list). Empty if no genes."""
    tokens = tokenize_gpr(gpr_string)
    if not tokens:
        return []
    try:
        tree, pos = _parse_gpr_expr(tokens, 0)
        if pos != len(tokens):
            genes = [t for t in tokens if t not in ("(", ")") and t.lower() not in ("and", "or")]
            return [[g] for g in genes] if genes else []
        return ast_to_dnf(tree)
    except ValueError:
        genes = [t for t in tokens if t not in ("(", ")") and t.lower() not in ("and", "or")]
        return [[g] for g in genes] if genes else []


def classify_gpr_relation(gpr_string: str, clauses: List[List[str]]) -> str:
    """Label GPR topology: none | single | and | or | nested."""
    if not clauses:
        return "none"
    if len(clauses) == 1 and len(clauses[0]) == 1:
        return "single"
    if len(clauses) == 1:
        return "and"
    if all(len(c) == 1 for c in clauses):
        return "or"
    return "nested"


# ---------------------------------------------------------------------------
# NCBI / UniProt
# ---------------------------------------------------------------------------

def get_protein_sequence_from_ncbi_gene(
    gene_id: str, organism: Optional[str] = None, max_retries: int = 2
) -> str:
    """Fetch AA sequence by gene name via NCBI. How: esearch gene -> elink protein -> fasta."""
    for attempt in range(max_retries):
        try:
            search_term = f"{gene_id}[Gene Name]"
            if organism:
                search_term += f" AND {organism}[Organism]"
            search_handle = Entrez.esearch(db="gene", term=search_term, retmax=1)
            search_results = Entrez.read(search_handle)
            search_handle.close()
            if not search_results["IdList"]:
                return ""
            gene_uid = search_results["IdList"][0]
            link_handle = Entrez.elink(dbfrom="gene", db="protein", id=gene_uid)
            link_results = Entrez.read(link_handle)
            link_handle.close()
            if not link_results[0]["LinkSetDb"]:
                return ""
            protein_ids = link_results[0]["LinkSetDb"][0]["Link"]
            if not protein_ids:
                return ""
            fetch_handle = Entrez.efetch(
                db="protein", id=protein_ids[0]["Id"], rettype="fasta", retmode="text"
            )
            record = SeqIO.read(fetch_handle, "fasta")
            fetch_handle.close()
            time.sleep(0.34)
            return str(record.seq)
        except Exception:
            if attempt < max_retries - 1:
                time.sleep(1)
                continue
            return ""
    return ""


def get_sequence_from_ncbi_gene_id(gene_id: str) -> Tuple[str, str, str]:
    """Fetch AA sequence by NCBI Gene UID. How: esummary + elink protein -> fasta.

    Returns: (sequence, gene_name, organism). Empty sequence on failure.
    """
    try:
        gene_handle = Entrez.esummary(db="gene", id=gene_id)
        gene_summary = Entrez.read(gene_handle)
        gene_handle.close()
        doc = gene_summary["DocumentSummarySet"]["DocumentSummary"][0]
        gene_name = doc.get("Name", "Unknown")
        organism = doc.get("Organism", {}).get("ScientificName", "Unknown")
        link_handle = Entrez.elink(dbfrom="gene", db="protein", id=gene_id)
        link_results = Entrez.read(link_handle)
        link_handle.close()
        if link_results[0]["LinkSetDb"]:
            protein_ids = link_results[0]["LinkSetDb"][0]["Link"]
            if protein_ids:
                fetch_handle = Entrez.efetch(
                    db="protein", id=protein_ids[0]["Id"], rettype="fasta", retmode="text"
                )
                record = SeqIO.read(fetch_handle, "fasta")
                fetch_handle.close()
                time.sleep(0.34)
                return str(record.seq), gene_name, organism
    except Exception as e:
        print(f"      Error fetching gene {gene_id}: {e}")
    return "", "", ""


def _uniprot_next_url(link_header: str) -> Optional[str]:
    """Parse UniProt Link response header for rel=next page URL."""
    if not link_header:
        return None
    for part in link_header.split(","):
        if 'rel="next"' not in part:
            continue
        start = part.find("<")
        end = part.find(">")
        if start >= 0 and end > start:
            return part[start + 1 : end].strip()
    return None


def _norm_rhea_id(rhea_id: Any) -> str:
    """Keep only numeric Rhea IDs. How: strip RHEA: prefix; reject non-numeric tokens."""
    s = _norm_id(rhea_id)
    if not s:
        return ""
    m = _RHEA_ID_RE.match(s)
    return m.group(1) if m else ""


def _parse_uniprot_json_results(payload: dict) -> List[Dict]:
    """Parse UniProt JSON search payload into protein dicts."""
    proteins: List[Dict] = []
    for entry in payload.get("results", []):
        accession = entry.get("primaryAccession", "")
        gene_name = ""
        if entry.get("genes"):
            gene_name = entry["genes"][0].get("geneName", {}).get("value", "")
        organism = entry.get("organism", {}).get("scientificName", "Unknown")
        sequence = entry.get("sequence", {}).get("value", "")
        if sequence:
            proteins.append(
                {
                    "uniprot_id": accession,
                    "gene_name": gene_name if gene_name else accession,
                    "organism": organism,
                    "sequence": sequence,
                }
            )
    return proteins


def _parse_uniprot_tsv(text: str) -> List[Dict]:
    """Parse UniProt stream TSV (accession, gene, organism, sequence) into protein dicts."""
    lines = [ln for ln in text.splitlines() if ln.strip()]
    if len(lines) < 2:
        return []
    header = [h.strip().lower() for h in lines[0].split("\t")]
    col = {name: i for i, name in enumerate(header)}

    def _idx(*names: str) -> Optional[int]:
        for n in names:
            if n in col:
                return col[n]
        return None

    i_acc = _idx("entry", "accession")
    i_gene = _idx("gene names", "gene names (primary)", "gene name")
    i_org = _idx("organism", "organism_name")
    i_seq = _idx("sequence")
    if i_acc is None or i_seq is None:
        raise RuntimeError(f"Unexpected UniProt TSV header: {lines[0][:200]}")
    proteins: List[Dict] = []
    for ln in lines[1:]:
        parts = ln.split("\t")
        if len(parts) <= max(i_acc, i_seq):
            continue
        accession = parts[i_acc].strip()
        sequence = parts[i_seq].strip()
        if not accession or not sequence:
            continue
        gene_name = ""
        if i_gene is not None and i_gene < len(parts):
            gene_name = parts[i_gene].strip().split()[0] if parts[i_gene].strip() else ""
        organism = "Unknown"
        if i_org is not None and i_org < len(parts) and parts[i_org].strip():
            organism = parts[i_org].strip()
        proteins.append(
            {
                "uniprot_id": accession,
                "gene_name": gene_name if gene_name else accession,
                "organism": organism,
                "sequence": sequence,
            }
        )
    return proteins


def _uniprot_throttled_get(
    url: str,
    params: Optional[Dict[str, Any]],
    timeout: float,
    max_attempts: int = 20,
):
    """GET UniProt with global lock, spacing, circuit-breaker cool-down, long 5xx retries.

    Never returns a non-200 response; raises only after max_attempts exhausted.
    """
    global _UNIPROT_LAST_CALL, _UNIPROT_CONSEC_FAIL
    last_err: Optional[Exception] = None
    for attempt in range(max_attempts):
        with _UNIPROT_LOCK:
            if _UNIPROT_CONSEC_FAIL >= 3:
                cool = min(120.0, 15.0 * _UNIPROT_CONSEC_FAIL)
                print(f"    UniProt cool-down {cool:.0f}s after {_UNIPROT_CONSEC_FAIL} consecutive failures")
                time.sleep(cool)
                _UNIPROT_CONSEC_FAIL = 0
            wait = _UNIPROT_MIN_INTERVAL_S - (time.monotonic() - _UNIPROT_LAST_CALL)
            if wait > 0:
                time.sleep(wait)
            try:
                response = _http_get(url, params=params, timeout=timeout)
                _UNIPROT_LAST_CALL = time.monotonic()
            except Exception as e:
                _UNIPROT_LAST_CALL = time.monotonic()
                _UNIPROT_CONSEC_FAIL += 1
                last_err = e
                response = None
        if response is not None:
            if response.status_code == 200:
                _UNIPROT_CONSEC_FAIL = 0
                return response
            if response.status_code not in (429, 500, 502, 503, 504):
                raise RuntimeError(f"HTTP {response.status_code}")
            _UNIPROT_CONSEC_FAIL += 1
            last_err = RuntimeError(f"HTTP {response.status_code}")
            print(
                f"    UniProt transient {response.status_code}; "
                f"retry {attempt + 1}/{max_attempts}"
            )
        else:
            print(f"    UniProt request error; retry {attempt + 1}/{max_attempts}: {last_err}")
        # Exponential backoff outside lock (cap 90s)
        time.sleep(min(90.0, (2 ** min(attempt, 6)) * 1.0))
    raise RuntimeError(str(last_err) if last_err else "UniProt request failed")


def _uniprot_fetch_via_search(query: str, page_size: int = 500) -> List[Dict]:
    """Paginated JSON search. How: /uniprotkb/search + Link rel=next."""
    page_size = max(1, min(int(page_size), 500))
    proteins: List[Dict] = []
    seen: set = set()
    url: Optional[str] = _UNIPROT_SEARCH_URL
    params: Optional[Dict[str, Any]] = {
        "query": query,
        "format": "json",
        "size": page_size,
    }
    page = 0
    while url:
        page += 1
        response = _uniprot_throttled_get(url, params, timeout=90, max_attempts=20)
        batch = _parse_uniprot_json_results(response.json())
        for protein in batch:
            uid = protein.get("uniprot_id", "")
            if not uid or uid in seen:
                continue
            seen.add(uid)
            proteins.append(protein)
        url = _uniprot_next_url(response.headers.get("Link", ""))
        params = None
    if page > 1:
        print(f"    UniProt paginated ({query}): {len(proteins)} proteins in {page} pages")
    return proteins


def _uniprot_fetch_via_stream(query: str) -> List[Dict]:
    """Single-shot stream TSV fallback. How: /uniprotkb/stream?format=tsv."""
    params = {
        "query": query,
        "format": "tsv",
        "fields": "accession,gene_names,organism_name,sequence",
    }
    response = _uniprot_throttled_get(
        _UNIPROT_STREAM_URL, params, timeout=180, max_attempts=20
    )
    return _parse_uniprot_tsv(response.text)


def _uniprot_fetch_query(query: str) -> List[Dict]:
    """Fetch one UniProt query until success: search JSON, then stream TSV fallback.

    Raises only if both endpoints exhaust retries. Empty list means true zero hits.
    """
    with _UNIPROT_CACHE_LOCK:
        if query in _UNIPROT_CACHE:
            return list(_UNIPROT_CACHE[query])

    last_err: Optional[Exception] = None
    for round_i in range(3):
        try:
            proteins = _uniprot_fetch_via_search(query)
            with _UNIPROT_CACHE_LOCK:
                _UNIPROT_CACHE[query] = list(proteins)
            return proteins
        except Exception as e:
            last_err = e
            print(f"    UniProt search failed ({query}) round {round_i + 1}/3: {e}")
        try:
            proteins = _uniprot_fetch_via_stream(query)
            with _UNIPROT_CACHE_LOCK:
                _UNIPROT_CACHE[query] = list(proteins)
            print(f"    UniProt stream OK ({query}): {len(proteins)} proteins")
            return proteins
        except Exception as e:
            last_err = e
            print(f"    UniProt stream failed ({query}) round {round_i + 1}/3: {e}")
        time.sleep(min(120.0, 20.0 * (round_i + 1)))

    raise RuntimeError(f"UniProt exhausted retries for query: {query} ({last_err})")


def _uniprot_search(query: str, page_size: int = 500) -> List[Dict]:
    """Query UniProt until success (search + stream fallback).

    Reviewed policy (unless caller already set reviewed:):
      1) (query) AND reviewed:true
      2) if that succeeds with 0 hits -> (query) AND reviewed:false
    HTTP 5xx is retried; never treated as empty. page_size kept for API compat.
    """
    _ = page_size  # used inside search path default
    q_low = query.lower()
    if "reviewed:" in q_low:
        return _uniprot_fetch_query(query)

    reviewed_q = f"({query}) AND reviewed:true"
    reviewed = _uniprot_fetch_query(reviewed_q)
    if reviewed:
        return reviewed

    unreviewed_q = f"({query}) AND reviewed:false"
    print(f"    UniProt reviewed empty; trying unreviewed: {unreviewed_q}")
    return _uniprot_fetch_query(unreviewed_q)


def get_proteins_from_rhea(rhea_id: str, organism_filter: Optional[str] = None) -> List[Dict]:
    """UniProt proteins for Rhea ID. How: reviewed-first UniProt query rhea:<id>."""
    rid = _norm_rhea_id(rhea_id)
    if not rid:
        return []
    query = f"rhea:{rid}"
    if organism_filter:
        query += f" AND organism_name:{organism_filter}"
    return _uniprot_search(query)


def get_proteins_from_ec(ec_number: str, organism_filter: Optional[str] = None) -> List[Dict]:
    """UniProt proteins for one EC. How: reviewed-first query ec:<ec>."""
    ec = str(ec_number or "").strip()
    if not ec or ec == "-":
        return []
    query = f"ec:{ec}"
    if organism_filter:
        query += f" AND organism_name:{organism_filter}"
    return _uniprot_search(query)


def get_proteins_from_ec_list(
    ec_numbers: Sequence[str],
    organism_filter: Optional[str] = None,
) -> List[Dict]:
    """Query each EC separately on UniProt. How: loop get_proteins_from_ec; dedupe by uniprot_id."""
    seen: set = set()
    out: List[Dict] = []
    for ec in ec_numbers:
        for protein in get_proteins_from_ec(ec, organism_filter):
            uid = protein.get("uniprot_id", "")
            if not uid or uid in seen:
                continue
            seen.add(uid)
            out.append(protein)
    return out


# ---------------------------------------------------------------------------
# Manual curation Excel (UniProt export style)
# ---------------------------------------------------------------------------

def _col_lookup(columns: Iterable[str], *candidates: str) -> Optional[str]:
    """Case-insensitive column name match. How: map lower(name)->original; return first hit."""
    lower = {str(c).strip().lower(): c for c in columns}
    for name in candidates:
        if name.lower() in lower:
            return lower[name.lower()]
    return None


def manual_curation_files_for_reaction(reaction_id: str, manual_dir: Path) -> List[Path]:
    """Excel paths for a reaction. How: stem == rid or stem startswith rid_ ."""
    rid = str(reaction_id or "").strip()
    if not rid or not manual_dir.is_dir():
        return []
    files: List[Path] = []
    for path in sorted(manual_dir.glob("*.xlsx")) + sorted(manual_dir.glob("*.xls")):
        stem = path.stem
        if stem == rid or stem.startswith(rid + "_"):
            files.append(path)
    return files


def load_manual_curation_proteins(
    reaction_ids: Sequence[str],
    manual_dir: Optional[Path] = None,
) -> List[Dict]:
    """Load curated UniProt-export rows for reaction id filename prefixes.

    How: find matching xlsx/xls, read Entry/Sequence/Gene/Organism; dedupe by Entry then Sequence.
    """
    manual_dir = Path(manual_dir) if manual_dir is not None else DEFAULT_MANUAL_CURATION_DIR
    if not manual_dir.is_dir():
        return []

    match_ids: List[str] = []
    seen_ids: set = set()
    for rid in reaction_ids:
        r = str(rid or "").strip()
        if r and r not in seen_ids:
            seen_ids.add(r)
            match_ids.append(r)

    files: List[Path] = []
    seen_files: set = set()
    for rid in match_ids:
        for path in manual_curation_files_for_reaction(rid, manual_dir):
            key = str(path.resolve())
            if key not in seen_files:
                seen_files.add(key)
                files.append(path)

    proteins: List[Dict] = []
    seen_entries: set = set()
    for path in files:
        try:
            df = pd.read_excel(path)
        except Exception as e:
            print(f"    Manual curation read error {path.name}: {e}")
            continue
        if df is None or len(df) == 0:
            continue
        entry_col = _col_lookup(df.columns, "Entry", "uniprot_id", "accession")
        seq_col = _col_lookup(df.columns, "Sequence", "sequence", "protein_sequence")
        gene_col = _col_lookup(df.columns, "Gene Names", "gene_name", "Gene Names (ORF)", "Gene")
        org_col = _col_lookup(df.columns, "Organism", "organism")
        if seq_col is None:
            print(f"    Manual curation skip {path.name}: no Sequence column")
            continue
        for _, row in df.iterrows():
            seq = row.get(seq_col)
            if seq is None or (isinstance(seq, float) and pd.isna(seq)):
                continue
            sequence = str(seq).strip()
            if not sequence or sequence.lower() == "nan":
                continue
            entry = ""
            if entry_col is not None and not pd.isna(row.get(entry_col)):
                entry = str(row.get(entry_col)).strip()
                if entry.lower() == "nan":
                    entry = ""
            dedupe_key = entry or sequence
            if dedupe_key in seen_entries:
                continue
            seen_entries.add(dedupe_key)
            gene_name = ""
            if gene_col is not None and not pd.isna(row.get(gene_col)):
                gene_name = str(row.get(gene_col)).strip().split()[0]
                if gene_name.lower() == "nan":
                    gene_name = ""
            if not gene_name:
                gene_name = entry or path.stem
            organism = "Unknown"
            if org_col is not None and not pd.isna(row.get(org_col)):
                organism = str(row.get(org_col)).strip() or "Unknown"
            proteins.append(
                {
                    "uniprot_id": entry,
                    "gene_name": gene_name,
                    "organism": organism,
                    "sequence": sequence,
                }
            )
    return proteins


def _protein_rows_from_dict_list(
    reaction_id: str,
    proteins: List[Dict],
    meta: Dict[str, str],
    source_label: str,
    model_id: str,
    reaction_name: str,
    gpr_relation: str = "or",
) -> List[Dict]:
    """Convert UniProt-style protein dicts into retrieval result rows."""
    rows: List[Dict] = []
    for protein in proteins:
        gene = protein.get("gene_name") or protein.get("uniprot_id") or "unknown"
        seq = protein.get("sequence") or ""
        rows.append(
            {
                "reaction_id": reaction_id,
                "reaction_name": reaction_name,
                "reaction_string": "",
                "rhea_id": meta.get("rhea_id", ""),
                "ec_number": meta.get("ec_number", ""),
                "kegg_id": meta.get("kegg_id", ""),
                "metacyc_id": meta.get("metacyc_id", ""),
                "pmid": meta.get("pmid", ""),
                "bkms_match": meta.get("bkms_match", ""),
                "model_id": model_id,
                "organism": protein.get("organism", "Unknown"),
                "gpr_relation": gpr_relation,
                "gpr_original": "",
                "isozyme_index": 0,
                "complex_genes": gene,
                "gene_ids_used": gene,
                "sequence_length": len(seq),
                "protein_sequence": seq,
                "source": source_label,
            }
        )
    return rows


def dedupe_protein_rows(rows: List[Dict]) -> List[Dict]:
    """Drop duplicate proteins for one reaction.

    How: key = uppercase AA sequence if non-empty, else gene_ids_used.
    First occurrence wins. If any sequenced row exists, drop zero-length shells.
    """
    if not rows:
        return rows
    out: List[Dict] = []
    seen: set = set()
    for row in rows:
        seq = str(row.get("protein_sequence") or "").strip().upper()
        gene = str(row.get("gene_ids_used") or row.get("complex_genes") or "").strip()
        if seq:
            key = f"seq:{seq}"
        elif gene:
            key = f"gene:{gene}"
        else:
            key = f"empty:{row.get('source', '')}"
        if key in seen:
            continue
        seen.add(key)
        out.append(row)
    if any(int(r.get("sequence_length") or 0) > 0 for r in out):
        out = [r for r in out if int(r.get("sequence_length") or 0) > 0]
    return out


def merge_with_manual(auto_rows: List[Dict], manual_rows: List[Dict]) -> List[Dict]:
    """Append manual curation rows then dedupe. How: auto first, then manual; dedupe_protein_rows."""
    return dedupe_protein_rows(list(auto_rows) + list(manual_rows))


# ---------------------------------------------------------------------------
# PMID / PubTator
# ---------------------------------------------------------------------------

def get_proteins_from_pmid_pubtator(pmid: str) -> List[Dict]:
    """Extract Gene/Protein annotations from PubTator for a PMID."""
    url = (
        "https://www.ncbi.nlm.nih.gov/research/pubtator3-api/publications/"
        f"export/biocjson?pmids={pmid}"
    )
    try:
        response = _http_get(url, timeout=15)
        if response.status_code != 200:
            return []
        data = response.json()
        proteins = []
        for passage in data.get("passages", []):
            for annotation in passage.get("annotations", []):
                ann_type = annotation.get("infons", {}).get("type", "")
                if ann_type in ("Gene", "Protein"):
                    identifier = annotation.get("infons", {}).get("identifier", "")
                    text = annotation.get("text", "")
                    if identifier:
                        proteins.append(
                            {"text": text, "identifier": identifier, "type": ann_type}
                        )
        unique = []
        seen = set()
        for p in proteins:
            key = (p["text"], p["identifier"])
            if key not in seen:
                seen.add(key)
                unique.append(p)
        return unique
    except Exception as e:
        print(f"      PubTator error for PMID {pmid}: {e}")
        return []


def get_proteins_from_pmid(pmid: str, reaction_id: str = None) -> List[Dict]:
    """Resolve up to 5 PubTator gene hits to AA sequences via NCBI Gene UID."""
    if not pmid or str(pmid).strip() in ("", "nan"):
        return []
    pmid = str(pmid).strip()
    results = []
    for protein in get_proteins_from_pmid_pubtator(pmid)[:5]:
        if protein["identifier"]:
            sequence, gene_name, organism = get_sequence_from_ncbi_gene_id(
                protein["identifier"]
            )
            if sequence:
                results.append(
                    {
                        "gene_name": gene_name if gene_name != "Unknown" else protein["text"],
                        "organism": organism,
                        "sequence": sequence,
                        "uniprot_id": "",
                    }
                )
            time.sleep(0.5)
    return results


# ---------------------------------------------------------------------------
# BiGG gene sequence
# ---------------------------------------------------------------------------

def get_protein_sequence_for_gene(
    model_id: str, gene_id: str, organism: Optional[str] = None
) -> Dict:
    """Get AA for a BiGG gene. How: BiGG API first; NCBI gene-name fallback if missing."""
    gene_url = f"http://bigg.ucsd.edu/api/v2/models/{model_id}/genes/{gene_id}"
    try:
        response = _http_get(gene_url, timeout=10)
        if response.status_code == 200:
            gene_data = response.json()
            sequence = gene_data.get("protein_sequence", "")
            if sequence:
                return {
                    "gene_id": gene_id,
                    "name": gene_data.get("name", "N/A"),
                    "sequence": sequence,
                    "source": "BiGG",
                }
            ncbi_seq = get_protein_sequence_from_ncbi_gene(gene_id, organism)
            if ncbi_seq:
                return {
                    "gene_id": gene_id,
                    "name": gene_data.get("name", "N/A"),
                    "sequence": ncbi_seq,
                    "source": "NCBI",
                }
    except Exception:
        pass
    return {"gene_id": gene_id, "name": "N/A", "sequence": "", "source": "Not found"}


def expand_gpr_to_sequence_rows(
    model_id: str, gpr_original: str, organism: Optional[str] = None
) -> List[Dict]:
    """One result dict per gene in DNF expansion (never concatenate subunit AAs)."""
    clauses = expand_gpr_to_dnf(gpr_original)
    relation = classify_gpr_relation(gpr_original, clauses)
    rows: List[Dict] = []
    for isozyme_index, clause in enumerate(clauses):
        complex_genes = " AND ".join(clause)
        for gene in clause:
            info = get_protein_sequence_for_gene(model_id, gene, organism)
            rows.append(
                {
                    "gpr_relation": relation,
                    "gpr_original": gpr_original,
                    "isozyme_index": isozyme_index,
                    "complex_genes": complex_genes,
                    "gene_ids_used": gene,
                    "protein_sequence": info["sequence"],
                    "sequence_length": len(info["sequence"]) if info["sequence"] else 0,
                    "source": info["source"],
                }
            )
    return rows


# ---------------------------------------------------------------------------
# BKMS enrichment + EC parsing
# ---------------------------------------------------------------------------

def load_bkms_table(
    tar_path: Optional[Path] = None,
    cache_path: Optional[Path] = None,
) -> pd.DataFrame:
    """Load BKMS reaction table. How: use TSV cache if present, else extract from tar.gz."""
    tar_path = Path(tar_path) if tar_path is not None else DEFAULT_BKMS_TAR
    cache_path = Path(cache_path) if cache_path is not None else DEFAULT_BKMS_CACHE
    if cache_path.exists():
        return pd.read_csv(cache_path, sep="\t", dtype=str, low_memory=False)
    if not tar_path.exists():
        raise FileNotFoundError(
            f"BKMS not found (optional). Expected TSV {cache_path} or tar {tar_path}"
        )
    cache_path.parent.mkdir(parents=True, exist_ok=True)
    with tarfile.open(tar_path, "r:gz") as tar:
        member = next(m for m in tar.getmembers() if m.name.endswith(".csv") or m.name.endswith(".tsv"))
        extracted = tar.extractfile(member)
        if extracted is None:
            raise RuntimeError(f"Could not extract {member.name} from {tar_path}")
        df = pd.read_csv(extracted, sep="\t", dtype=str, low_memory=False)
    df.to_csv(cache_path, sep="\t", index=False)
    return df


def _norm_id(val: Any) -> str:
    """Normalize an ID cell to a single string. How: drop nan/none; take first list element."""
    if val is None or (isinstance(val, float) and pd.isna(val)):
        return ""
    if isinstance(val, (list, tuple)):
        val = val[0] if val else ""
    s = str(val).strip()
    if s.lower() in ("", "nan", "none"):
        return ""
    if s.startswith("[") and s.endswith("]"):
        inner = s[1:-1].strip()
        if not inner:
            return ""
        return inner.split(",")[0].strip().strip("'\"")
    return s


def split_ec_numbers(raw_ec: Any) -> List[str]:
    """Split EC field into queryable tokens (complete + incomplete placeholders).

    How: accept list/tuple, Python-list strings, and separators , ; / | ;
    keep tokens matching EC pattern; drop blanks and bare '-'.
    """
    if raw_ec is None or (isinstance(raw_ec, float) and pd.isna(raw_ec)):
        return []
    tokens: List[str] = []
    if isinstance(raw_ec, (list, tuple, set)):
        tokens = [str(x).strip() for x in raw_ec]
    else:
        text = str(raw_ec).strip()
        if not text or text.lower() in ("nan", "none"):
            return []
        if text.startswith("[") and text.endswith("]"):
            try:
                parsed = ast.literal_eval(text)
                if isinstance(parsed, (list, tuple, set)):
                    tokens = [str(x).strip() for x in parsed]
                else:
                    tokens = [str(parsed).strip()]
            except (SyntaxError, ValueError):
                tokens = re.split(r"[,;/|]\s*", text.strip("[]"))
        else:
            tokens = re.split(r"[,;/|]\s*", text)

    out: List[str] = []
    seen = set()
    for tok in tokens:
        ec = tok.strip().strip("'\"")
        if not ec or ec == "-" or ec.lower() in ("nan", "none"):
            continue
        if not _EC_TOKEN_RE.match(ec):
            continue
        if ec not in seen:
            seen.add(ec)
            out.append(ec)
    return out


def format_ec_field(raw_ec: Any) -> str:
    """Join split EC tokens with ';'. How: split_ec_numbers then ';'.join."""
    return ";".join(split_ec_numbers(raw_ec))


def enrich_ids_from_bkms(ec_number: str, kegg_id: str, bkms_df: pd.DataFrame) -> Dict[str, str]:
    """Fill MetaCyc/KEGG/EC/SABIO from BKMS. How: try each EC then KEGG regex match."""
    ec_list = split_ec_numbers(ec_number)
    out = {
        "ec_number": format_ec_field(ec_number) or _norm_id(ec_number),
        "kegg_id": _norm_id(kegg_id),
        "metacyc_id": "",
        "sabio_id": "",
        "brenda_id": "",
        "bkms_match": "",
    }
    kegg = out["kegg_id"]
    hit = None
    if ec_list and "EC_Number" in bkms_df.columns:
        for ec in ec_list:
            m = bkms_df[bkms_df["EC_Number"].astype(str).str.strip() == ec]
            if len(m):
                hit = m.iloc[0]
                out["bkms_match"] = f"EC:{ec}"
                break
    if hit is None and kegg and "Reaction_ID_KEGG" in bkms_df.columns:
        mask = bkms_df["Reaction_ID_KEGG"].astype(str).str.contains(
            rf"(?:^|;){re.escape(kegg)}(?:;|$)", regex=True, na=False
        )
        m = bkms_df[mask]
        if len(m):
            hit = m.iloc[0]
            out["bkms_match"] = "KEGG"
    if hit is not None:
        if not out["ec_number"]:
            out["ec_number"] = format_ec_field(hit.get("EC_Number", ""))
        if not out["kegg_id"]:
            kegg_cell = _norm_id(hit.get("Reaction_ID_KEGG", ""))
            out["kegg_id"] = kegg_cell.split(";")[0].strip() if kegg_cell else ""
        out["metacyc_id"] = _norm_id(hit.get("Reaction_ID_MetaCyc", ""))
        out["sabio_id"] = _norm_id(hit.get("Reaction_ID_SABIO_RK", ""))
        out["brenda_id"] = _norm_id(hit.get("Reaction_ID_BRENDA", ""))
    return out


def _empty_row(reaction_id: str, meta: Dict[str, str]) -> Dict:
    """Placeholder retrieval row when no protein sequence was found."""
    return {
        "reaction_id": reaction_id,
        "reaction_name": "",
        "reaction_string": "",
        "rhea_id": meta.get("rhea_id", ""),
        "ec_number": meta.get("ec_number", ""),
        "kegg_id": meta.get("kegg_id", ""),
        "metacyc_id": meta.get("metacyc_id", ""),
        "pmid": meta.get("pmid", ""),
        "bkms_match": meta.get("bkms_match", ""),
        "model_id": "",
        "organism": "",
        "gpr_relation": "",
        "gpr_original": "",
        "isozyme_index": "",
        "complex_genes": "",
        "gene_ids_used": "",
        "sequence_length": 0,
        "protein_sequence": "",
        "source": "Not found",
    }


def process_single_reaction(
    reaction_id: str,
    rhea_id: str = "",
    ec_number: str = "",
    kegg_id: str = "",
    pmid: str = "",
    organism_filter: Optional[str] = None,
    bkms_df: Optional[pd.DataFrame] = None,
    stop_after_first_model_with_seq: bool = True,
    manual_curation_dir: Optional[Path] = None,
    manual_match_ids: Optional[Sequence[str]] = None,
) -> List[Dict]:
    """Retrieve proteins for one reaction (all DBs + manual + dedupe).

    How: query BiGG (prefer iML1515), Rhea, each EC on UniProt, and PMID;
    merge all auto hits; always merge manual_curation Excel; dedupe at end.
    BiGG may stop after the first model with sequence; other DBs always run.
    """
    reaction_id = _norm_id(reaction_id)
    ec_tokens = split_ec_numbers(ec_number)
    meta = {
        "rhea_id": _norm_id(rhea_id),
        "ec_number": format_ec_field(ec_number),
        "kegg_id": _norm_id(kegg_id),
        "pmid": _norm_id(pmid),
        "metacyc_id": "",
        "bkms_match": "",
    }
    if bkms_df is not None:
        enriched = enrich_ids_from_bkms(meta["ec_number"] or ec_number, meta["kegg_id"], bkms_df)
        filled_ecs = split_ec_numbers(enriched.get("ec_number", "")) or ec_tokens
        enriched["ec_number"] = ";".join(filled_ecs) if filled_ecs else format_ec_field(
            enriched.get("ec_number", "")
        )
        meta.update(enriched)
        ec_tokens = split_ec_numbers(meta["ec_number"]) or ec_tokens

    match_ids = list(manual_match_ids) if manual_match_ids else [reaction_id]
    if reaction_id not in match_ids:
        match_ids = [reaction_id] + list(match_ids)

    def _finalize(auto_rows: List[Dict]) -> List[Dict]:
        # Manual curation is always merged; never dropped by DB hits.
        manual_proteins = load_manual_curation_proteins(match_ids, manual_dir=manual_curation_dir)
        if manual_proteins:
            manual_rows = _protein_rows_from_dict_list(
                reaction_id,
                manual_proteins,
                meta,
                source_label="manual_curation",
                model_id="manual_curation",
                reaction_name="From manual_curation",
                gpr_relation="manual",
            )
            merged = merge_with_manual(auto_rows, manual_rows)
        else:
            merged = dedupe_protein_rows(auto_rows)
        return merged if merged else [_empty_row(reaction_id, meta)]

    auto_rows: List[Dict] = []

    # --- BiGG (contribute sequences; do not block other DBs) ---
    universal_url = f"http://bigg.ucsd.edu/api/v2/universal/reactions/{reaction_id}"
    try:
        response = _http_get(universal_url, timeout=15)
        if response.status_code == 200:
            reaction_data = response.json()
            reaction_name = reaction_data.get("name", "N/A")
            reaction_string = reaction_data.get("reaction_string", "N/A")
            models = reaction_data.get("models_containing_reaction", [])
            if models:

                def _model_key(m: Dict) -> Tuple[int, str]:
                    mid = m.get("bigg_id", "")
                    org = m.get("organism", "")
                    prefer = 0 if mid == "iML1515" else 1
                    if organism_filter and organism_filter.lower() not in org.lower():
                        return (9, mid)
                    return (prefer, mid)

                models = sorted(models, key=_model_key)
                for model_info in models:
                    model_id = model_info["bigg_id"]
                    organism = model_info.get("organism", "Unknown")
                    if organism_filter and organism_filter.lower() not in organism.lower():
                        continue
                    model_reaction_url = (
                        f"http://bigg.ucsd.edu/api/v2/models/{model_id}/reactions/{reaction_id}"
                    )
                    try:
                        model_response = _http_get(model_reaction_url, timeout=15)
                        if model_response.status_code != 200:
                            continue
                        model_reaction_data = model_response.json()
                        gpr_original = model_reaction_data["results"][0].get(
                            "gene_reaction_rule", ""
                        )
                        gene_rows = expand_gpr_to_sequence_rows(
                            model_id, gpr_original, organism
                        )
                        model_rows: List[Dict] = []
                        if not gene_rows:
                            model_rows.append(
                                {
                                    **_empty_row(reaction_id, meta),
                                    "reaction_name": reaction_name,
                                    "reaction_string": reaction_string,
                                    "model_id": model_id,
                                    "organism": organism,
                                    "gpr_original": gpr_original,
                                    "source": "BiGG_no_GPR",
                                }
                            )
                        else:
                            for gr in gene_rows:
                                model_rows.append(
                                    {
                                        "reaction_id": reaction_id,
                                        "reaction_name": reaction_name,
                                        "reaction_string": reaction_string,
                                        "rhea_id": meta["rhea_id"],
                                        "ec_number": meta["ec_number"],
                                        "kegg_id": meta["kegg_id"],
                                        "metacyc_id": meta["metacyc_id"],
                                        "pmid": meta["pmid"],
                                        "bkms_match": meta["bkms_match"],
                                        "model_id": model_id,
                                        "organism": organism,
                                        **gr,
                                    }
                                )
                        auto_rows.extend(model_rows)
                        if stop_after_first_model_with_seq and any(
                            r.get("sequence_length", 0) > 0 for r in model_rows
                        ):
                            break
                        time.sleep(0.2)
                    except Exception as e:
                        print(f"    Error with model {model_id}: {e}")
                        continue
    except Exception as e:
        print(f"  BiGG error for {reaction_id}: {e}")

    # --- Rhea -> UniProt (always if rhea_id present) ---
    if meta["rhea_id"]:
        rhea_proteins = get_proteins_from_rhea(meta["rhea_id"], organism_filter)
        if rhea_proteins:
            auto_rows.extend(
                _protein_rows_from_dict_list(
                    reaction_id,
                    rhea_proteins,
                    meta,
                    source_label="Rhea",
                    model_id="UniProt",
                    reaction_name="From Rhea",
                    gpr_relation="or",
                )
            )

    # --- EC -> UniProt (always if EC tokens present; independent of Rhea/BiGG) ---
    if ec_tokens:
        ec_proteins = get_proteins_from_ec_list(ec_tokens, organism_filter)
        if ec_proteins:
            auto_rows.extend(
                _protein_rows_from_dict_list(
                    reaction_id,
                    ec_proteins,
                    meta,
                    source_label="EC",
                    model_id="UniProt",
                    reaction_name="From EC",
                    gpr_relation="or",
                )
            )

    # --- PMID -> literature (always if pmid present) ---
    if meta["pmid"]:
        pmid_proteins = get_proteins_from_pmid(meta["pmid"], reaction_id)
        if pmid_proteins:
            auto_rows.extend(
                _protein_rows_from_dict_list(
                    reaction_id,
                    pmid_proteins,
                    meta,
                    source_label="PMID",
                    model_id="PubMed",
                    reaction_name="From literature",
                    gpr_relation="literature",
                )
            )

    return _finalize(auto_rows)


# ---------------------------------------------------------------------------
# Batch driver
# ---------------------------------------------------------------------------

def get_all_reactions_with_proteins_parallel(
    reaction_ids: List[str],
    rhea_ids: Optional[List[str]] = None,
    ec_numbers: Optional[List[str]] = None,
    kegg_ids: Optional[List[str]] = None,
    pmids: Optional[List[str]] = None,
    output_file: str = "comprehensive_output_parallel.csv",
    organism_filter: Optional[str] = None,
    max_workers: int = 8,
    bkms_df: Optional[pd.DataFrame] = None,
    manual_curation_dir: Optional[Path] = None,
    manual_match_ids: Optional[List[Sequence[str]]] = None,
) -> pd.DataFrame:
    """Retrieve proteins for many reactions in parallel. How: ThreadPool + process_single_reaction."""
    n = len(reaction_ids)
    rhea_ids = rhea_ids or [""] * n
    ec_numbers = ec_numbers or [""] * n
    kegg_ids = kegg_ids or [""] * n
    pmids = pmids or [""] * n
    if manual_curation_dir is None:
        manual_curation_dir = DEFAULT_MANUAL_CURATION_DIR
    if bkms_df is None:
        try:
            bkms_df = load_bkms_table()
        except FileNotFoundError as e:
            print(f"WARNING: {e}; continuing without BKMS")
            bkms_df = None

    results: List[Dict] = []

    def _job(idx: int) -> List[Dict]:
        match_ids = None
        if manual_match_ids is not None and idx < len(manual_match_ids):
            match_ids = list(manual_match_ids[idx])
        last_err: Optional[Exception] = None
        for attempt in range(3):
            try:
                return process_single_reaction(
                    reaction_ids[idx],
                    rhea_ids[idx] if idx < len(rhea_ids) else "",
                    ec_numbers[idx] if idx < len(ec_numbers) else "",
                    kegg_ids[idx] if idx < len(kegg_ids) else "",
                    pmids[idx] if idx < len(pmids) else "",
                    organism_filter=organism_filter,
                    bkms_df=bkms_df,
                    manual_curation_dir=manual_curation_dir,
                    manual_match_ids=match_ids,
                )
            except Exception as e:
                last_err = e
                print(
                    f"    Reaction {reaction_ids[idx]} attempt {attempt + 1}/3 failed: {e}"
                )
                time.sleep(30.0 * (attempt + 1))
        raise RuntimeError(
            f"Reaction {reaction_ids[idx]} failed after 3 attempts: {last_err}"
        )

    with ThreadPoolExecutor(max_workers=max_workers) as ex:
        futures = {ex.submit(_job, i): i for i in range(n)}
        done = 0
        for fut in as_completed(futures):
            idx = futures[fut]
            done += 1
            try:
                rows = fut.result()
                results.extend(rows)
                print(f"[{done}/{n}] {reaction_ids[idx]} -> {len(rows)} row(s)")
            except Exception as e:
                # Should be rare after UniProt + reaction retries; keep empty marker.
                print(f"[{done}/{n}] {reaction_ids[idx]} FAILED: {e}")
                results.append(
                    _empty_row(
                        reaction_ids[idx],
                        {
                            "ec_number": "",
                            "kegg_id": "",
                            "rhea_id": "",
                            "pmid": "",
                            "metacyc_id": "",
                            "bkms_match": "",
                        },
                    )
                )

    df = pd.DataFrame(results)
    for c in RESULT_COLUMNS:
        if c not in df.columns:
            df[c] = ""
    df = df[RESULT_COLUMNS]
    out = Path(output_file)
    out.parent.mkdir(parents=True, exist_ok=True)
    df.to_csv(out, index=False)
    print(f"\nSaved {len(df)} rows -> {out}")
    print(df["source"].value_counts(dropna=False))
    _write_retrieval_missing_protein_log(df, out.parent / "retrieval_missing_protein.csv")
    return df


def _write_retrieval_missing_protein_log(retrieval_df: pd.DataFrame, out_path: Path) -> pd.DataFrame:
    """Write one row per reaction with no usable protein sequence after retrieval."""
    cols = ["reaction_id", "source", "ec_number", "rhea_id", "kegg_id", "pmid", "reason", "n_rows"]
    if retrieval_df is None or len(retrieval_df) == 0:
        miss = pd.DataFrame(columns=cols)
        out_path.parent.mkdir(parents=True, exist_ok=True)
        miss.to_csv(out_path, index=False)
        return miss

    rows = []
    for rid, grp in retrieval_df.groupby("reaction_id", sort=False):
        if (grp["sequence_length"].fillna(0).astype(int) > 0).any():
            continue
        source = str(grp["source"].iloc[0] or "").strip()
        if source == "Not found":
            reason = "Not found"
        elif source == "BiGG_no_GPR":
            reason = "BiGG_no_GPR"
        else:
            reason = "no_sequence"
        rows.append(
            {
                "reaction_id": rid,
                "source": source,
                "ec_number": grp["ec_number"].iloc[0] if "ec_number" in grp.columns else "",
                "rhea_id": grp["rhea_id"].iloc[0] if "rhea_id" in grp.columns else "",
                "kegg_id": grp["kegg_id"].iloc[0] if "kegg_id" in grp.columns else "",
                "pmid": grp["pmid"].iloc[0] if "pmid" in grp.columns else "",
                "reason": reason,
                "n_rows": len(grp),
            }
        )
    miss = pd.DataFrame(rows)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    miss.to_csv(out_path, index=False)
    print(f"retrieval_missing_protein: {len(miss)} reactions -> {out_path}")
    return miss


def _self_test() -> None:
    """Minimal offline sanity checks for GPR DNF, EC split, manual load, dedupe."""
    assert expand_gpr_to_dnf("b0002 or b0003") == [["b0002"], ["b0003"]]
    assert expand_gpr_to_dnf("b0002 and b0003") == [["b0002", "b0003"]]
    assert split_ec_numbers("1.2.1.10/1.1.1.1") == ["1.2.1.10", "1.1.1.1"]
    assert split_ec_numbers("['1.1.1.157', '1.1.1.35']") == ["1.1.1.157", "1.1.1.35"]
    assert split_ec_numbers("1.1.1.-") == ["1.1.1.-"]
    assert split_ec_numbers("-") == []
    assert _uniprot_next_url(
        '<https://rest.uniprot.org/uniprotkb/search?cursor=abc&size=500>; rel="next"'
    ) == "https://rest.uniprot.org/uniprotkb/search?cursor=abc&size=500"
    assert _uniprot_next_url("") is None
    dup = dedupe_protein_rows(
        [
            {"protein_sequence": "AAA", "sequence_length": 3, "gene_ids_used": "a", "source": "EC"},
            {"protein_sequence": "aaa", "sequence_length": 3, "gene_ids_used": "b", "source": "manual_curation"},
            {"protein_sequence": "BBB", "sequence_length": 3, "gene_ids_used": "c", "source": "EC"},
        ]
    )
    assert len(dup) == 2
    # Manual unique sequences must survive merge even when auto already has hits
    merged = merge_with_manual(
        [{"protein_sequence": "AAA", "sequence_length": 3, "gene_ids_used": "a", "source": "BiGG"}],
        [{"protein_sequence": "CCC", "sequence_length": 3, "gene_ids_used": "m", "source": "manual_curation"}],
    )
    assert len(merged) == 2
    assert {r["source"] for r in merged} == {"BiGG", "manual_curation"}
    print("self-test OK")


if __name__ == "__main__":
    _self_test()
