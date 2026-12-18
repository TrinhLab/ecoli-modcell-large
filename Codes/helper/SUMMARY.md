# Batch Analysis Scripts - Summary

## Created Files

### Python Scripts
1. **calc_max_comp.py** - Calculate maximum compatibility for all CSV files
2. **calc_min_cover.py** - Calculate minimum cover for all CSV files

### Documentation
3. **README.md** - Comprehensive documentation for both scripts
4. **QUICK_REFERENCE.md** - Quick reference guide and common workflows

### Notebook Examples
5. Added batch processing examples to `result_analysis_148.ipynb` (3 cells)
6. Added batch processing examples to `min_cover.ipynb` (3 cells)

---

## What Each Script Does

### calc_max_comp.py
**Input**: Folder with CSV files named `a{alpha}_b{beta}.csv`  
**Output**: DataFrame with columns: `alpha`, `beta`, `max_compatibility`  
**Logic**: For each CSV file:
1. Preprocess data (remove duplicates, filter columns)
2. Calculate compatibility at multiple thresholds (0.1 to 0.9)
3. Return maximum number of compatible products (at threshold 0.5 by default)

**Based on**: `result_analysis_148.ipynb` - specifically the `plot_max_compatible_products_by_threshold()` function

### calc_min_cover.py
**Input**: Folder with CSV files named `a{alpha}_b{beta}.csv`  
**Output**: DataFrame with columns: `alpha`, `beta`, `min_cover`  
**Logic**: For each CSV file:
1. Run mc_setcover.py tool with specified parameters
2. Parse output to find minimum cover solution
3. Extract cover size and solution indices

**Based on**: `min_cover.ipynb` - specifically the subprocess workflow with mc_setcover.py

---

## Quick Start

### Command Line Usage

```bash
# Navigate to helper directory
cd /lustre/isaac24/proj/UTK0336/Modcell/Modcell_study_new/Cases/ecoli_gem_148/Codes/helper

# Run max compatibility
python calc_max_comp.py ../../Analysis/ecoli_gem_148/results --output max_compat.csv

# Run min cover
python calc_min_cover.py ../../Analysis/ecoli_gem_148/results --output min_cover.csv
```

### Notebook Usage

```python
# Add helper to path
import sys
import os
base_path = "/lustre/isaac24/proj/UTK0336/Modcell/Modcell_study_new/Cases/ecoli_gem_148"
sys.path.insert(0, os.path.join(base_path, 'Codes', 'helper'))

# Import functions
from calc_max_comp import process_folder as process_max_comp
from calc_min_cover import process_folder as process_min_cover

# Process folder
results_folder = os.path.join(base_path, 'Analysis/ecoli_gem_148/results')

max_comp_df = process_max_comp(results_folder, verbose=True)
min_cover_df = process_min_cover(results_folder, solver='gurobi', verbose=True)

# Merge results
import pandas as pd
combined_df = pd.merge(
    max_comp_df[['alpha', 'beta', 'max_compatibility']], 
    min_cover_df[['alpha', 'beta', 'min_cover']], 
    on=['alpha', 'beta']
)
```

---

## Output Example

### calc_max_comp.py output:
```
   alpha  beta  max_compatibility  max_compat_t0.1  max_compat_t0.2  ...
0      5     1                 12               45               38
1      5     2                 14               48               41
2      5     4                 13               46               39
```

### calc_min_cover.py output:
```
   alpha  beta  min_cover  solution_indices        objective_value  success
0      5     1          4  [12, 35, 46, 60]                    4.0     True
1      5     2          5  [8, 23, 35, 41, 56]                 5.0     True
2      5     4          6  [10, 15, 28, 42, 51, 67]           6.0     True
```

### Combined output:
```
   alpha  beta  max_compatibility  min_cover
0      5     1                 12          4
1      5     2                 14          5
2      5     4                 13          6
```

---

## Key Features

### Both Scripts
- ✅ Batch processing of multiple CSV files
- ✅ Automatic alpha/beta extraction from filenames
- ✅ Customizable thresholds
- ✅ Verbose progress reporting
- ✅ Error handling and logging
- ✅ Command line and programmatic interfaces
- ✅ CSV output with sorting

### calc_max_comp.py Specific
- Fast processing (<1 second per file)
- Calculates compatibility at 9 different thresholds
- No external dependencies beyond pandas/numpy

### calc_min_cover.py Specific
- Robust error handling with timeouts
- Optional detailed logging per file
- Supports multiple solvers (Gurobi, CPLEX)
- Captures full solution details

---

## File Locations

All files in: `/lustre/isaac24/proj/UTK0336/Modcell/Modcell_study_new/Cases/ecoli_gem_148/Codes/helper/`

```
helper/
├── calc_max_comp.py          # Max compatibility script
├── calc_min_cover.py         # Min cover script
├── README.md                 # Detailed documentation
├── QUICK_REFERENCE.md        # Quick reference guide
└── SUMMARY.md               # This file
```

---

## Next Steps

1. **Test the scripts** on a small subset of files first
2. **Review the notebook examples** to see integration in analysis workflow
3. **Customize parameters** based on your specific needs
4. **Create visualizations** using the combined results
5. **Automate** with shell scripts for regular batch processing

---

## Support

For questions or issues:
1. Check README.md for detailed documentation
2. Check QUICK_REFERENCE.md for common solutions
3. Review the source notebooks:
   - `result_analysis_148.ipynb` for max compatibility logic
   - `min_cover.ipynb` for min cover logic

---

## Version Info

- Created: November 17, 2025
- Based on: result_analysis_148.ipynb and min_cover.ipynb
- Python: 3.x
- Key Dependencies: pandas, numpy, subprocess
- External Tools: mc_setcover.py (for min cover only)
