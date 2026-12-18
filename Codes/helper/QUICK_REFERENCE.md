# Quick Reference Guide for Batch Analysis Scripts

## Overview

Two Python scripts for batch processing of Modcell results:
1. **calc_max_comp.py** - Calculate maximum compatibility
2. **calc_min_cover.py** - Calculate minimum cover

Both scripts process CSV files with pattern `a{alpha}_b{beta}.csv` and return DataFrames with alpha, beta, and the calculated metric.

---

## calc_max_comp.py

### Purpose
Calculate the maximum number of products that any single design can achieve above a performance threshold.

### Quick Usage
```bash
# Command line
python calc_max_comp.py /path/to/results/folder --output max_compat.csv

# In notebook
from calc_max_comp import process_folder
df = process_folder('/path/to/results/folder', threshold=0.5, verbose=True)
```

### Output Columns
- `alpha`, `beta`, `max_compatibility` (at threshold 0.5)
- Plus: `max_compat_t{X}` for each threshold

### Key Parameters
- `--threshold` (default: 0.5) - Performance threshold
- `--pattern` (default: 'a*_b*.csv') - File pattern
- `--quiet` - Suppress progress messages

### Speed
Fast - typically <1 second per file

---

## calc_min_cover.py

### Purpose
Calculate the minimum number of designs needed to cover all products at a threshold.

### Quick Usage
```bash
# Command line
python calc_min_cover.py /path/to/results/folder --output min_cover.csv

# In notebook
from calc_min_cover import process_folder
df = process_folder('/path/to/results/folder', threshold=0.5, solver='gurobi', verbose=True)
```

### Output Columns
- `alpha`, `beta`, `min_cover`
- Plus: `solution_indices`, `objective_value`, `success`, `error`

### Key Parameters
- `--threshold` (default: 0.5) - Performance threshold
- `--solver` (default: 'gurobi') - Optimization solver
- `--mc_setcover_path` - Path to mc_setcover.py
- `--save_logs` - Save detailed logs
- `--quiet` - Suppress progress messages

### Speed
Slower - typically 1-30 seconds per file (depends on problem size)

### Requirements
- mc_setcover.py tool must be available
- Gurobi or CPLEX solver must be installed

---

## Side-by-Side Comparison

| Feature | calc_max_comp.py | calc_min_cover.py |
|---------|------------------|-------------------|
| **Metric** | Max compatibility | Min cover size |
| **Speed** | Fast (<1s/file) | Moderate (1-30s/file) |
| **Dependencies** | pandas, numpy | + mc_setcover.py, solver |
| **Main Output** | max_compatibility | min_cover |
| **Threshold** | 0.5 (default) | 0.5 (default) |
| **Error Handling** | Basic | Advanced with timeout |

---

## Common Workflow

### 1. Process Both Metrics
```bash
# Calculate max compatibility
python calc_max_comp.py /path/to/results --output max_compat.csv

# Calculate min cover
python calc_min_cover.py /path/to/results --output min_cover.csv --save_logs
```

### 2. Combine Results in Notebook
```python
import pandas as pd

# Load both results
max_comp_df = pd.read_csv('max_compat_simple.csv')
min_cover_df = pd.read_csv('min_cover_simple.csv')

# Merge on alpha and beta
combined_df = pd.merge(max_comp_df, min_cover_df, on=['alpha', 'beta'])

# Now you have: alpha, beta, max_compatibility, min_cover
print(combined_df)
```

### 3. Visualize Combined Results
```python
import seaborn as sns
import matplotlib.pyplot as plt

# Scatter plot: max_compatibility vs min_cover
plt.figure(figsize=(10, 6))
sns.scatterplot(data=combined_df, x='max_compatibility', y='min_cover', 
                hue='alpha', size='beta', sizes=(50, 400), alpha=0.7)
plt.xlabel('Maximum Compatibility')
plt.ylabel('Minimum Cover')
plt.title('Trade-off: Max Compatibility vs Min Cover')
plt.show()

# Dual heatmaps
fig, (ax1, ax2) = plt.subplots(1, 2, figsize=(14, 6))

# Max compatibility heatmap
pivot1 = combined_df.pivot(index='beta', columns='alpha', values='max_compatibility')
sns.heatmap(pivot1, annot=True, fmt='.0f', cmap='YlGnBu', ax=ax1)
ax1.set_title('Max Compatibility')

# Min cover heatmap
pivot2 = combined_df.pivot(index='beta', columns='alpha', values='min_cover')
sns.heatmap(pivot2, annot=True, fmt='.0f', cmap='YlOrRd', ax=ax2)
ax2.set_title('Min Cover')

plt.tight_layout()
plt.show()
```

---

## Troubleshooting

### calc_max_comp.py Issues

**Problem**: Empty results
- Check file pattern matches your files
- Verify CSV files have objective columns with '(objective)' suffix

**Problem**: Wrong max_compatibility values
- Adjust threshold parameter
- Check data preprocessing (duplicates, column filtering)

### calc_min_cover.py Issues

**Problem**: "Command failed with return code 1"
- Verify mc_setcover_path is correct
- Check solver (Gurobi/CPLEX) is installed and licensed
- Use `--save_logs` to see detailed error messages

**Problem**: Timeout errors
- Increase timeout in `run_setcover()` function (default: 5 min)
- Reduce `--max_sol` parameter
- Use faster solver

**Problem**: "No valid cover solutions found"
- Lower the threshold (try 0.3 or 0.4)
- Check input CSV has valid data
- Review logs with `--save_logs`

---

## Best Practices

1. **Test on a few files first** before running the entire batch
2. **Use `--save_logs`** when running calc_min_cover.py for debugging
3. **Run in parallel** if you have many files (modify scripts to use multiprocessing)
4. **Check for failed files** in the output and re-run with different parameters
5. **Save both full and simple outputs** for different analysis needs
6. **Version control** your results with clear naming (include date, threshold, etc.)

---

## Example Full Workflow

```bash
#!/bin/bash
# batch_analysis.sh

RESULTS_DIR="/path/to/results"
OUTPUT_DIR="/path/to/output"
DATE=$(date +%Y%m%d)

# Create output directory
mkdir -p $OUTPUT_DIR

# Run max compatibility analysis
echo "Running max compatibility analysis..."
python calc_max_comp.py $RESULTS_DIR \
    --output $OUTPUT_DIR/max_compat_${DATE}.csv \
    --threshold 0.5

# Run min cover analysis
echo "Running min cover analysis..."
python calc_min_cover.py $RESULTS_DIR \
    --output $OUTPUT_DIR/min_cover_${DATE}.csv \
    --threshold 0.5 \
    --solver gurobi \
    --save_logs \
    --log_dir $OUTPUT_DIR/logs

echo "Analysis complete!"
echo "Results saved to $OUTPUT_DIR"
```

---

## Location

Both scripts are located in:
```
/lustre/isaac24/proj/UTK0336/Modcell/Modcell_study_new/Cases/ecoli_gem_148/Codes/helper/
```

See `README.md` in the same directory for detailed documentation.
