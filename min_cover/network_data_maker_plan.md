# Data Generation Plan for Cytoscape Network Visualization

## Overview

Generate two CSV files (nodes.csv and edges.csv) for a bipartite network
showing 16 ModCell designs connected to `n_precursors` precursor nodes
(10 expected for this case), with edges representing compatibility
(number and percentage of products from each precursor that are
growth-coupled with each design).

## Required Input Data

### Input 1: Design metadata table

A table with the following columns for 16 designs:

- Solution_index: integer identifier for each design (75, 103, 1116, 737, 809, 422, 472, 625, 66, 1048, 1460, 18, 44, 605, 54, 227)
- min_cover_freq: fraction of 24 minimal covers containing this design (1.0, 0.5, 0.333, 0.167, 0.083)
- raw_comp: number of compatible products (wGCP >= 0.5) for this design
- Deletion_set: list of deleted reactions for this design

Group assignments for each design:

- Essential (frequency = 1.0): 75, 103, 1116, 737
- Group_A (Acetate/MDH): 809, 422
- Group_B (FUM/THD2pp): 472, 625, 66, 1048
- Group_C (PPC/ATPS4rpp/POR5): 1460, 18, 44, 605, 54, 227

### Input 2: Design compatibility data

For each of the 16 designs, the list of products that have wGCP >= 0.5.
In this notebook, this is taken directly from `cover_summary['compatible_products']`
already computed with `extract_cover_info(..., threshold=0.5)`.

### Input 3: Product-precursor mapping

A table mapping each product to one or more precursor categories.
In this notebook, this is loaded from `pathway_table_gem148_updated.csv`.
Columns used: `product_id`, `precursor_ids` (supports list-like and comma-separated formats).
Some products have multiple precursor categories and will appear under multiple precursor nodes.
There are `n_precursors` unique precursor categories (10 expected for this case).

### Input 4: List of 116 compatible products

The set of products that have wGCP >= 0.5 in at least one of the ModCell solutions.
In this notebook, this is the union of `cover_summary['compatible_products']` across the 16 designs
(expected size 116 for this case, but computed dynamically).

## Step-by-step computation

### Step 1: Load and validate product-precursor mapping

Load the product-precursor mapping table.
Extract the list of `n_precursors` unique precursor names (10 expected for this case).
For each precursor, create a set of product_ids that map to it.
Store as a dictionary: precursor_name -> set of product_ids.
Validate that every product in the full product library appears at least once.
Print the precursor names and the number of products in each.

### Step 2: Load design compatibility data

For each of the 16 designs (by solution index), load the set of compatible products (wGCP >= 0.5).
Store as a dictionary: design_id -> set of compatible product_ids.
Validate that the size of each set matches the raw_comp value from the design metadata.

### Step 3: Compute the design-precursor compatibility matrix

Create an empty dataframe with `n_designs` rows (designs) and `n_precursors` columns (precursors).
Also create a matching percentage dataframe.

For each design_id in the 16 designs:
    Get the set of compatible products for this design (from Step 2).
    For each precursor in the `n_precursors` precursors:
        Get the set of all products mapping to this precursor (from Step 1).
        Compute the intersection: products that are both from this precursor AND compatible with this design.
        n_compatible = size of the intersection.
        n_total = total number of products mapping to this precursor (out of the full product library).
        pct_compatible = n_compatible / n_total * 100.
        Store n_compatible in the count matrix.
        Store pct_compatible in the percentage matrix.

Save both matrices as CSV files for reference.
Print the matrices to verify.

### Step 4: Compute precursor summary statistics

For each of the `n_precursors` precursors:
    Get the set of all products mapping to this precursor.
    n_total_148 = total number of products from this precursor (out of the full product library).
    n_compatible_116 = number of products from this precursor that are in the compatible union set.
    n_incompatible_32 = n_total_148 - n_compatible_116.
    pct_compatible = n_compatible_116 / n_total_148 * 100.

Store as a dataframe with columns: precursor, n_total_148, n_compatible_116, n_incompatible_32, pct_compatible.
Save as precursor_summary.csv.

### Step 5: Classify edges as positive or negative

For each of the `n_designs * n_precursors` design-precursor pairs (expected 160 here):
    If n_compatible > 0:
        edge_type = "positive"
        responsible_deletion = "" (empty)
    If n_compatible == 0:
        edge_type = "negative"
        To find the responsible deletion:
            Identify designs that have pct_compatible > 50% for this precursor.
            Collect their deletion sets.
            Find deletions that are in the current design but NOT in any of the high-compatibility designs.
            These are the candidate responsible deletions.
            Store as a semicolon-separated string.
            If no clear candidate is found, store "unknown".

### Step 6: Determine edge visibility

For each of the `n_designs * n_precursors` edges:
    If pct_compatible >= 15:
        show_edge = TRUE
    Else if pct_compatible == 0 AND at least one other design has pct_compatible >= 40 for this precursor:
        show_edge = TRUE (this is a meaningful tradeoff to display)
    Else:
        show_edge = FALSE (weak connection, will clutter the graph)

### Step 7: Generate nodes.csv

Create a dataframe with `n_designs + n_precursors` rows (expected 26 here).

Columns:

- id: string. For designs use "D" prefix: "D75", "D103", "D1116", "D737", "D809", "D422", "D472", "D625", "D66", "D1048", "D1460", "D18", "D44", "D605", "D54", "D227". For precursors use the exact precursor name.
- node_type: string. "design" for designs, "precursor" for precursors.
- group: string. For designs: "Essential", "Group_A", "Group_B", "Group_C". For precursors: empty string.
- group_label: string. For designs: "Essential" or "Acetate/MDH (n=2)" or "FUM/THD2pp (n=4)" or "PPC/ATPS4rpp/POR5 (n=6)". For precursors: empty string.
- frequency: float. For designs: the min_cover_freq value (1.0, 0.5, 0.333, 0.167, 0.083). For precursors: empty.
- frequency_count: integer. For designs: frequency * 24 (so 24, 12, 8, 4, 2). For precursors: empty.
- compatibility: integer. For designs: raw_comp value. For precursors: empty.
- n_products: integer. For precursors: n_compatible_116 from Step 4. For designs: empty.
- n_products_total: integer. For precursors: n_total_148 from Step 4. For designs: empty.
- deletions_list: string. For designs: semicolon-separated list of deletions (e.g., "ALCD2x;PFL;ACKr;ATPS4rpp;TPI;LDH_D"). Use semicolons not commas since the file is CSV. For precursors: empty string.

Save as nodes.csv with UTF-8 encoding.

### Step 8: Generate edges.csv

Create a dataframe with up to `n_designs * n_precursors` rows (expected 160 here).

Columns:

- source: string. The design id with "D" prefix (must match id in nodes.csv exactly).
- target: string. The precursor name (must match id in nodes.csv exactly).
- edge_type: string. "positive" or "negative" from Step 5.
- n_compatible: integer. Number of compatible products from this precursor for this design.
- n_total: integer. Total products from this precursor (out of the full product library in the pathway table).
- pct_compatible: float. Percentage rounded to one decimal place.
- responsible_deletion: string. For negative edges: semicolon-separated deletion names from Step 5. For positive edges: empty string.
- show_edge: string. "TRUE" or "FALSE" from Step 6.

Save as edges.csv with UTF-8 encoding.

## Verification checks to run after generation

1. Every value in the source column of edges.csv must exist as an id in nodes.csv.
2. Every value in the target column of edges.csv must exist as an id in nodes.csv.
3. nodes.csv should have exactly `n_designs + n_precursors` rows (expected 26) plus the header.
4. edges.csv should have exactly `n_designs * n_precursors` rows (expected 160) plus the header.
5. For each design, the sum of n_compatible across all `n_precursors` precursors should be greater than or equal to the design's compatibility value (it may exceed it because some products map to multiple precursors).
6. For each precursor, the maximum n_compatible across all `n_designs` designs should not exceed n_total for that precursor.
7. No duplicate source-target pairs in edges.csv.
8. All id values should have no leading or trailing whitespace.
9. Precursor names must be spelled and capitalized identically in nodes.csv and edges.csv.

## Output files

Save all the files in /cytoscape_input folder

1. nodes.csv - Node attribute table for Cytoscape import
2. edges.csv - Edge table for Cytoscape import
3. precursor_summary.csv - Summary statistics for precursors (for reference)
4. design_precursor_count_matrix.csv - Raw count matrix `n_designs x n_precursors` (expected 16x10, for reference)
5. design_precursor_pct_matrix.csv - Percentage matrix `n_designs x n_precursors` (expected 16x10, for reference)

