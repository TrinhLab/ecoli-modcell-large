# Merging modular-cell designs within a minimal cover set

## Notation

Let $\mathcal{P}$ be the set of target products and $\mathcal{R}$ the set of candidate reactions in the genome-scale model. A modular-cell design $s$ is defined by a deletion set $D_s \subseteq \mathcal{R}$ and, for each product $p \in \mathcal{P}$, an insertion (module) set $M_{s,p} \subseteq \mathcal{R}$ with associated objective value $f_{s,p} \in \mathbb{R}$. A design $s$ is *compatible* with product $p$ if $f_{s,p} \geq \tau$ for a fixed threshold $\tau$.

A minimal cover $\mathcal{C} = \{s_1, \dots, s_k\}$ is a set of designs whose union of compatible products equals $\mathcal{P}$.

## Merging rule

For a cover $\mathcal{C}$, the merged universal design $\bar{s}(\mathcal{C})$ is constructed as follows.

**Universal deletion background.**
$$D_{\bar{s}} \;=\; \bigcup_{s \in \mathcal{C}} D_s.$$

**Rescue insertions.** For each $s \in \mathcal{C}$,
$$R_s \;=\; D_{\bar{s}} \setminus D_s,$$
i.e. reactions deleted in the universal background that were retained by $s$ and must be reintroduced to preserve $s$'s pathways.

**Product assignment.** Each product $p \in \mathcal{P}$ is assigned a unique source design
$$\sigma(p) \;\in\; \{\, s \in \mathcal{C} : f_{s,p} \geq \tau \,\},$$
chosen as the first compatible design in cover-set order (ties broken deterministically).

**Per-product module payload.**
$$\widetilde{M}_p \;=\; M_{\sigma(p),\,p} \;\cup\; R_{\sigma(p)}, \qquad \tilde{f}_p \;=\; f_{\sigma(p),\,p}.$$

The merged design is $\bar{s}(\mathcal{C}) = \big(D_{\bar{s}},\; \{\widetilde{M}_p\}_{p \in \mathcal{P}},\; \{\tilde{f}_p\}_{p \in \mathcal{P}}\big)$.

## Algorithm

```
Algorithm 1: MergeCover
Input : cover C = {s_1,...,s_k}; per-design (D_s, {M_{s,p}}, {f_{s,p}}); threshold τ
Output: merged universal design s̄

1  D ← ⋃_{s ∈ C} D_s
2  for s ∈ C do
3      R_s ← D \ D_s
4  P_assigned ← ∅
5  for s ∈ C in cover order do
6      for p ∈ P with f_{s,p} ≥ τ and p ∉ P_assigned do
7          σ(p) ← s
8          M̃_p  ← M_{s,p} ∪ R_s
9          f̃_p  ← f_{s,p}
10         P_assigned ← P_assigned ∪ {p}
11 return s̄ = (D, {M̃_p}, {f̃_p})
```

Applied independently to every minimal cover, this yields one universal design per cover, each encoded as a single row carrying $D_{\bar{s}}$, the product-indexed module payloads $\widetilde{M}_p$, and objectives $\tilde{f}_p$.

## Assumptions

1. Compatibility is a hard threshold on the source-design objective; merging does not re-evaluate $f_{\bar{s},p}$.
2. The universal background is the union of all deletions in the cover; rescue insertions guarantee that every assigned product retains its source pathway.
3. Each product is supplied by exactly one source design in the merged construct.
