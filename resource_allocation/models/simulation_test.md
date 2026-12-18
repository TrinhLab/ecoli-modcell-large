# ecIML1515 proteome prediction benchmark — simulation protocol

Benchmark of how well **eciML1515** predicts the measured *E. coli* proteome
under three kcat parameterizations, following the simulation conventions of
Heckmann et al. 2020 (PNAS 2001562117). Implemented in
`resource_allocation/code/proteome_prediction_benchmark.py` (jupytext percent;
paired `.ipynb`). Run with the `gpy` env:

```
/lustre/isaac24/proj/UTK0336/Modcell/virtual_env_modcell/gpy/bin/python \
    resource_allocation/code/proteome_prediction_benchmark.py
```

## kcat variants

| Variant | kcats used |
|---|---|
| `baseline` | eciML1515 as published — no Heckmann changes |
| `KO_ALE_davidi` | kcats **replaced** by Heckmann `kappmax_KO_ALE_davidi_per_pp_per_s_ensemble_model` where available |
| `KO_ALE` | kcats **replaced** by Heckmann `kappmax_KO_ALE_per_pp_per_s_ensemble_model` where available |

- Replacement is a true overwrite (not a floor): wherever a Heckmann kapp exists
  for a protein–reaction pair, the model kcat is set to it; otherwise the
  baseline kcat is kept.
- Heckmann source: `models/Heckmann_data/pnas.2001562117.sd01.xlsx`, sheet
  `Dataset_S1C_turnover_n`, reaction id column `react_id` (1/s; `_b` = reverse,
  no suffix = forward). Both ensemble columns are fully populated (1870 rows).
- Mapping ec→Heckmann reuses the id logic from `ec_model_calibration.py`: strip
  geckopy isozyme suffix `NoN`, treat `_REV` arms as Heckmann `_b`.
- Observed replacement coverage: ~2.85k of ~3.39k protein–reaction kcats
  replaced per Heckmann variant.

## Simulation conditions (Heckmann-style)

Derived from the Heckmann repo (`keff_mapping-master`: `media.py`,
`run_simulations.py`):

- **Objective:** maximize biomass (`BIOMASS_Ec_iML1515_core_75p37M`). Heckmann
  maximized growth rate in the ME-model; on the ecModel the protein pool
  (`constrain_pool`) is the limiting resource, analogous to the ME expression
  limit.
- **Carbon source uptake:** effectively unconstrained. Heckmann set the carbon
  exchange lower bound to −1000 (no −20/−15 cap). On the ecModel the reversible
  uptake `EX_<c>_e_REV` upper bound is set to 1000.
- **Aerobic:** O2 uptake open (`EX_o2_e_REV` ub 1000).
- **Inorganics/ions:** opened (NH4, Pi, SO4, K, Na, Fe2/Fe3, Mg, Ca, Cl, trace
  metals, Se, etc.) — see `OPEN_UPTAKE_REV` in the script.
- **Proteome pool constraint:** `constrain_pool(p_total=0.32,
  sigma_saturation_factor=1, fn_mass_fraction_unmeasured_matched=1)`. This
  shared protein-pool cap IS the proteome constraint (the ecModel analogue of a
  MOMENT/ME protein budget), not a free proteome. The value 0.32 g protein/gDW
  is Heckmann's MOMENT total metabolic protein budget (RHS): Adadi's ~0.56 g/gDW
  cell protein x ~0.57 metabolic fraction (Proteomaps) ~= 0.32. With sigma=1 and
  fn_unmeasured=1 the effective pool upper bound equals 0.32.
- **pFBA** at the growth optimum to obtain a unique minimal-flux proteome.
- Predicted enzyme usage = geckopy protein-solution fluxes (mmol/gDW).
  INDIVIDUAL proteins are not pinned to measured values (the proteome shape is a
  prediction), but the TOTAL pool is constrained to 0.32 as above.

### Other flux bounds — what Heckmann did, and what we do

Heckmann applied **no extra per-reaction flux caps** beyond the medium: growth
is limited by the proteome/keff budget, not by substrate uptake bounds. We
follow this — only the medium exchanges are set; all internal reactions keep
their model bounds. Before each condition, all positive-ub `_REV` uptake
exchanges are closed, then the allowed set (carbon + inorganics + O2) is
reopened.

**Deviation (flagged):** Heckmann assigned a default keff of 65/s to unmeasured
ME-model reactions. The ecModel already carries a kcat for every enzymatic
reaction, so reactions without a Heckmann ensemble kapp keep the published
ecModel kcat; we do **not** force 65/s.

## Conditions compared

11 defined single-carbon-source **batch** media (matches Heckmann's
`media_dict`): Glucose, Acetate, Fumarate, Glucosamine, Glycerol, Pyruvate,
Xylose, Mannose, Galactose, Succinate, Fructose.

Excluded: LB and Glycerol+AA (complex/undefined media), stationary/osmotic/
temperature/pH stress conditions, and the glucose-limited chemostats (under a
max-growth objective with uncapped uptake these collapse to the glucose batch
case). Measured growth rates from Schmidt Table S23 are logged for reference but
**not enforced** (the objective is max growth, not fixed µ).

## Proteome comparison basis (mass fraction)

Mirrors Heckmann's `compare_with_proteomics.transform_df_to_mass_or_mol_fraction`:

- predicted mass fraction = (predicted mmol × MW) normalized to sum over the
  compared proteins;
- measured mass fraction = (Schmidt copies/cell × MW) normalized to sum over the
  compared proteins (Table S6 `Protein copies/cell`, header row 3).

Mass-fraction normalization cancels the single-cell volume/density/water
constants, so the copies→mmol/gDW geometric conversion is **not** needed for the
comparison. Only proteins present in both the model and the measured data are
compared.

Comparison set (matches Heckmann's MOMENT validation):
- **One value per enzyme (UniProt).** The ecModel resolves isozymes/complexes
  structurally (one protein = one pool draw), the analogue of MOMENT's one
  concentration variable per gene; predicted usage is not summed across
  reactions.
- **Pure transporters excluded.** A protein is dropped only if ALL its catalyzed
  reactions are transport reactions (Heckmann's `iML1515_list_of_transporters.csv`,
  copied into `Heckmann_data/`). ~166 proteins excluded. Exclusion is applied
  BEFORE normalization so mass fractions are over the metabolic set.
- Comparison stays in UniProt space (both model and Schmidt S6 are UniProt-keyed).
  A UniProt<->bnumber map (`ecoli_K12_gene_name_bnumber_map_uniprot_270219.csv`)
  is copied into `Heckmann_data/` for cross-referencing Heckmann's per-gene
  numbers but is not used in the comparison.

Metrics per (condition, variant): RMSE in linear mass-fraction space, RMSE in
log10 space, Pearson and Spearman correlation in log10 space. Proteins with a
predicted (or measured) value at/below 1e-12 are excluded from log-space metrics
and counted (`n_pred_zero`) -- Heckmann's MOMENT validation likewise drops
predicted/observed zeros before computing log10 RMSE and R^2.

## Outputs

- `data/proteome_prediction_massfrac.csv` — tidy metrics (condition × variant).
- `figures/proteome_massfrac_<variant>_<condition>.png` — per-case log-log
  scatter with y=x line and log10 R².
- `figures/proteome_massfrac_summary.png` — RMSE(log10) and R²(log10) bars across
  the three variants.

## Result (mean across the 11 conditions)

(Transporters excluded; mean over the 11 conditions.)

| Variant | mean RMSE (log10) | mean r (log10) |
|---|---|---|
| `baseline` | ~1.81 | ~0.35 |
| `KO_ALE` | ~0.96 | ~0.55 |
| `KO_ALE_davidi` | **~0.86** | **~0.62** |

Replacing kcats with Heckmann kapp substantially improves proteome prediction
over the published eciML1515 kcats; `KO_ALE_davidi` is best by both RMSE and
correlation. These values are in the range Heckmann reports for the MOMEN T
model (their Fig. 5), consistent with a faithful reproduction of the protocol.

## Known limitations / assumptions

- With `p_total=0.32`, the baseline variant's simulated µ is close to
  experimental (e.g. glucose µ_sim ≈ 0.63 vs µ_exp ≈ 0.58; succinate 0.45 vs
  0.44). The Heckmann-kapp variants still overshoot µ (e.g. davidi glucose ≈ 2.0)
  because their higher kcats let the same 0.32 pool carry much more flux; this is
  expected under max-growth with an uncapped substrate and is not a fit to the
  measured growth rate.
- The pool budget value scales achievable µ but, because the comparison is a
  within-proteome mass fraction (scale-free), it does not change the relative
  RMSE/correlation ranking of the three variants.
- Mass fraction is computed over the model∩measured protein set per condition,
  not the whole proteome, so fractions are relative to the compared enzymes.
- Reactions without a Heckmann kapp retain baseline kcats (deviation from
  Heckmann's 65/s default, noted above).
