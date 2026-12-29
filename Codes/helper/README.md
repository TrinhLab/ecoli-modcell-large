# Helper Scripts for Result Analysis

## calculate_max_compatibility.py

A reusable Python script to process multiple CSV files and calculate maximum compatibility metrics across different performance thresholds.

### Overview

This script processes CSV files following the naming pattern `a{alpha}_b{beta}.csv` and calculates the maximum number of products that any single design can achieve above specified performance thresholds.

The script implements the compatibility analysis logic from `result_analysis_148.ipynb`, specifically the `plot_max_compatible_products_by_threshold()` function.

### Features

- **Batch Processing**: Process all CSV files in a folder automatically
- **Flexible Thresholds**: Calculate compatibility at multiple performance thresholds (default: 0.1 to 0.9)
- **Parameter Extraction**: Automatically extracts alpha and beta values from filenames
- **Data Preprocessing**: Follows the same preprocessing steps as the notebook (duplicate removal, column filtering, etc.)
- **Output Formats**: Returns pandas DataFrame with columns `['alpha', 'beta', 'max_compatibility']` plus optional threshold-specific columns

### Usage

#### Command Line

```bash
# Basic usage - process all CSV files in a folder
python calculate_max_compatibility.py /path/to/csv/folder

# Save output to CSV
python calculate_max_compatibility.py /path/to/csv/folder --output results.csv

# Use custom threshold for main compatibility metric
python calculate_max_compatibility.py /path/to/csv/folder --threshold 0.6

# Use custom file pattern
python calculate_max_compatibility.py /path/to/csv/folder --pattern "*.csv"

# Quiet mode (suppress progress messages)
python calculate_max_compatibility.py /path/to/csv/folder --quiet
```

#### Programmatic Usage (in Jupyter Notebook or Python script)

```python
import sys
import os
sys.path.insert(0, '/path/to/Codes/helper')
from calculate_max_compatibility import process_folder

# Process folder
results_df = process_folder(
    folder_path='/path/to/csv/folder',
    thresholds=[0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9],
    pattern='a*_b*.csv',
    verbose=True
)

# Results DataFrame contains:
# - alpha: alpha parameter from filename
# - beta: beta parameter from filename  
# - max_compatibility: max compatible products at threshold 0.5
# - max_compat_t{X}: max compatible products at threshold X

print(results_df.head())
```

### Input File Format

The script expects CSV files with:
- Filename pattern: `a{alpha}_b{beta}.csv` (e.g., `a5_b1.csv`)
- Columns including:
  - `Deletion_id` (optional, will be removed)
  - Module columns matching regex `(module)` (optional, will be removed)
  - Product objective columns with `(objective)` suffix
  - Performance values for each product/design combination

### Output DataFrame

The output DataFrame contains:

| Column | Description |
|--------|-------------|
| `alpha` | Alpha parameter from filename |
| `beta` | Beta parameter from filename |
| `max_compatibility` | Maximum compatible products at threshold 0.5 (default) |
| `max_compat_t0.1` | Maximum compatible products at threshold 0.1 |
| `max_compat_t0.2` | Maximum compatible products at threshold 0.2 |
| ... | ... |
| `max_compat_t0.9` | Maximum compatible products at threshold 0.9 |

### Example Output

```
   alpha  beta  max_compatibility  max_compat_t0.1  max_compat_t0.2  ...
0      5     1                 12               45               38
1      5     2                 14               48               41
2      5     4                 13               46               39
3      6     1                 15               50               43
4      7     1                 16               52               45
```

### Functions

#### `parse_filename(filename: str) -> Tuple[Optional[int], Optional[int]]`
Extract alpha and beta values from filename.

#### `preprocess_dataframe(df: pd.DataFrame) -> pd.DataFrame`
Preprocess raw CSV data following notebook logic.

#### `calculate_max_compatibility(data: pd.DataFrame, thresholds: List[float]) -> dict`
Calculate maximum compatibility at each threshold.

#### `process_folder(folder_path: str, thresholds: List[float], pattern: str, verbose: bool) -> pd.DataFrame`
Main function to process all CSV files in a folder.

### Dependencies

```python
pandas
numpy
```

### Example Workflow in Notebook

See the bottom of `result_analysis_148.ipynb` for example usage including:
1. Importing and running the script
2. Generating a summary DataFrame
3. Creating heatmap visualizations of compatibility across alpha/beta parameters
4. Computing summary statistics grouped by alpha or beta

### Notes

- Files that don't match the expected pattern are skipped
- Processing errors for individual files are logged but don't stop the batch process
- The default threshold for the `max_compatibility` column is 0.5, but all thresholds are calculated
- Results are sorted by alpha, then beta for easier analysis

### Author

Generated from `result_analysis_148.ipynb` analysis notebook.

### License

Internal use for the Modcell project.

---

## calc_min_cover.py

A reusable Python script to process multiple CSV files and calculate the minimum cover using the `mc_setcover.py` tool.

### Overview

This script processes CSV files following the naming pattern `a{alpha}_b{beta}.csv` and calculates the minimum number of designs needed to cover all products at a specified performance threshold. It automates the process of running `mc_setcover.py` on each file and extracting the minimum cover size.

The script implements the minimum cover analysis logic from `min_cover.ipynb`.

### Features

- **Batch Processing**: Process all CSV files in a folder automatically
- **Automated Setcover**: Runs mc_setcover.py tool for each file
- **Parameter Extraction**: Automatically extracts alpha and beta values from filenames
- **Error Handling**: Robust error handling with timeout protection
- **Flexible Configuration**: Customize threshold, solver, tolerance, and other parameters
- **Logging Support**: Optional detailed logging for each file processed
- **Output Formats**: Returns pandas DataFrame with columns `['alpha', 'beta', 'min_cover']`

### Usage

#### Command Line

```bash
# Basic usage - process all CSV files in a folder
python calc_min_cover.py /path/to/csv/folder

# Save output to CSV
python calc_min_cover.py /path/to/csv/folder --output results.csv

# Use custom threshold
python calc_min_cover.py /path/to/csv/folder --threshold 0.6

# Use different solver
python calc_min_cover.py /path/to/csv/folder --solver cplex

# Save detailed logs
python calc_min_cover.py /path/to/csv/folder --save_logs --log_dir ./logs

# Specify custom mc_setcover.py path
python calc_min_cover.py /path/to/csv/folder --mc_setcover_path /path/to/mc_setcover.py

# Quiet mode
python calc_min_cover.py /path/to/csv/folder --quiet
```

#### Programmatic Usage (in Jupyter Notebook or Python script)

```python
import sys
import os
sys.path.insert(0, '/path/to/Codes/helper')
from calc_min_cover import process_folder

# Process folder
results_df = process_folder(
    folder_path='/path/to/csv/folder',
    threshold=0.5,
    pattern='a*_b*.csv',
    # mc_setcover_path defaults to the bundled ModCell_tool/modcell-hpc/tools/mc_setcover.py
    solver='gurobi',
    verbose=True
)

# Results DataFrame contains:
# - alpha: alpha parameter from filename
# - beta: beta parameter from filename
# - min_cover: minimum number of designs to cover all products
# - solution_indices: list of design indices in the minimum cover
# - objective_value: objective value from optimization
# - success: whether the calculation succeeded
# - error: error message if unsuccessful

print(results_df[['alpha', 'beta', 'min_cover']].head())
```

### Input File Format

The script expects CSV files with:
- Filename pattern: `a{alpha}_b{beta}.csv` (e.g., `a5_b1.csv`)
- Standard modcell output format compatible with `mc_setcover.py`
- Columns including:
  - `Deletion_id`
  - Module columns matching regex `(module)`
  - Product objective columns with `(objective)` suffix

### Output DataFrame

The output DataFrame contains:

| Column | Description |
|--------|-------------|
| `alpha` | Alpha parameter from filename |
| `beta` | Beta parameter from filename |
| `min_cover` | Minimum number of designs to cover all products |
| `solution_indices` | Comma-separated list of design indices in min cover |
| `objective_value` | Objective value from the optimization |
| `success` | Boolean indicating if calculation succeeded |
| `error` | Error message if unsuccessful, None otherwise |

### Example Output

```
   alpha  beta  min_cover
0      5     1          4
1      5     2          5
2      5     4          6
3      6     1          4
4      7     1          3
```

### Functions

#### `parse_filename(filename: str) -> Tuple[Optional[int], Optional[int]]`
Extract alpha and beta values from filename.

#### `run_setcover(csv_file: str, threshold: float, ...) -> Dict`
Run mc_setcover.py on a single CSV file and parse results.

#### `process_folder(folder_path: str, threshold: float, ...) -> pd.DataFrame`
Main function to process all CSV files in a folder.

### Parameters

- **threshold** (float): Performance threshold for product compatibility (default: 0.5)
- **max_sol** (int): Maximum number of solutions to find (default: 100)
- **tol** (float): Optimization tolerance (default: 1e-8)
- **solver** (str): Optimization solver - 'gurobi' or 'cplex' (default: 'gurobi')
- **mc_setcover_path** (str): Path to mc_setcover.py tool

### Dependencies

```python
pandas
numpy
subprocess (standard library)
```

Plus the external dependency:
- `mc_setcover.py` tool from modcell-hpc
- Optimization solver (Gurobi or CPLEX)

### Performance Notes

- Each file takes 1-30 seconds depending on problem size
- Default timeout is 5 minutes per file
- Failed files are logged but don't stop the batch process
- Consider using `--save_logs` for debugging failed runs

### Example Workflow in Notebook

```python
# Import the module
import sys
sys.path.insert(0, os.path.join(base_path, 'Codes', 'helper'))
from calc_min_cover import process_folder

# Process all CSV files
results_folder = os.path.join(base_path, 'Analysis/micro-glc/results')
min_cover_df = process_folder(
    results_folder, 
    threshold=0.5,
    solver='gurobi',
    verbose=True
)

# Display results
print(f"\nProcessed {len(min_cover_df)} files")
display(min_cover_df[['alpha', 'beta', 'min_cover']].head(10))

# Save results
output_path = os.path.join(base_path, 'Analysis', 'min_cover_summary.csv')
min_cover_df.to_csv(output_path, index=False)
print(f"\nResults saved to: {output_path}")

# Visualize with heatmap
pivot_data = min_cover_df.pivot(index='beta', columns='alpha', values='min_cover')
sns.heatmap(pivot_data, annot=True, fmt='.0f', cmap='YlOrRd')
plt.title('Minimum Cover Heatmap')
plt.show()
```

### Troubleshooting

**Problem**: "Command failed with return code 1"
- Check that mc_setcover.py path is correct
- Verify that the solver (Gurobi/CPLEX) is properly installed and licensed

**Problem**: "Timeout: Process took longer than 5 minutes"
- Large problems may need more time - modify timeout in `run_setcover()` function
- Consider reducing `max_sol` parameter

**Problem**: "No valid cover solutions found in output"
- Check that input CSV has valid objective columns
- Verify threshold is appropriate for the data (try lower threshold)

### Author

Generated from `min_cover.ipynb` analysis notebook.

### License

Internal use for the Modcell project.
