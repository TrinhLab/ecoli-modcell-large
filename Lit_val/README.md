# Lit_val: literature validation data (ELISER)

Literature hit counts for universal deletion targets are computed from the ELISER strain design database.

## Source

Márquez-Zavala, E., Di Bartolomeo, F., & Machado, D. (2026). A database of over 15,000 strain design publications reveals a conserved set of metabolic engineering targets across microbial hosts and products. *Metabolic Engineering*, 96, 225-233.

- Article: https://www.sciencedirect.com/science/article/pii/S1096717626000510
- DOI: https://doi.org/10.1016/j.ymben.2026.03.017
- Code and data: https://github.com/emarquezz/ELISER-StrainDesignDB

```bibtex
@article{MarquezZavala2026ELISER,
  title   = {A database of over 15,000 strain design publications reveals a conserved set of metabolic engineering targets across microbial hosts and products},
  author  = {M{\'a}rquez-Zavala, Elisa and Di Bartolomeo, Francesca and Machado, Daniel},
  journal = {Metabolic Engineering},
  volume  = {96},
  pages   = {225--233},
  year    = {2026},
  doi     = {10.1016/j.ymben.2026.03.017},
  url     = {https://www.sciencedirect.com/science/article/pii/S1096717626000510}
}
```

## Data file

`ELISER-StrainDesignDB/src/03_Extract_information/04_Gene_Modification/gene_clasification_ec_number_title_grouped_v2.csv`

- Taken from the repository above; the other files of that repository are not included.
- Columns used: `Reaction_Group` (BiGG reaction ID + `_n` suffix), `Paper_ID`, `Organism`, `Classification`.
- Used by `Codes/universal_designer.py` (section "Literature hit counts (ELISER)"), which writes `Analysis/universal/metrics/lit_hit_counts_*.csv`.
- See the upstream repository for license terms.
