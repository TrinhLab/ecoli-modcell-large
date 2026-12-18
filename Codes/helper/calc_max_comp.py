"""
Calculate maximum compatibility for CSV files in a folder.

This script processes all CSV files matching the pattern 'a{alpha}_b{beta}.csv' 
and calculates the maximum compatibility at different thresholds.

Author: Generated from result_analysis_148.ipynb
Date: November 17, 2025
"""

import os
import pandas as pd
import numpy as np
import glob
import re
from typing import List, Tuple, Optional


def parse_filename(filename: str) -> Tuple[Optional[int], Optional[int]]:
    """
    Extract alpha and beta values from filename pattern 'a{alpha}_b{beta}.csv'.
    
    Parameters:
    -----------
    filename : str
        Filename to parse (e.g., 'a5_b1.csv')
    
    Returns:
    --------
    tuple : (alpha, beta) or (None, None) if pattern doesn't match
    """
    pattern = r'a(\d+)_b(\d+)\.csv'
    match = re.search(pattern, filename)
    if match:
        alpha = int(match.group(1))
        beta = int(match.group(2))
        return alpha, beta
    return None, None


def preprocess_dataframe(df: pd.DataFrame) -> pd.DataFrame:
    """
    Preprocess the dataframe following the notebook's logic:
    - Reset index
    - Drop duplicates
    - Remove module and deletion columns
    - Rename objective columns
    
    Parameters:
    -----------
    df : pd.DataFrame
        Raw dataframe from CSV file
    
    Returns:
    --------
    pd.DataFrame : Processed dataframe ready for compatibility analysis
    """
    # Reset index
    df = df.copy()
    df.reset_index(inplace=True, drop=True)
    
    # Drop duplicates based on Deletion_id and module columns
    duplicate_cols = ['Deletion_id'] + list(df.filter(regex='(module)'))
    if 'Deletion_id' in df.columns and duplicate_cols:
        df.drop_duplicates(subset=duplicate_cols, inplace=True)
    
    # Drop module and deletion columns
    cols_to_drop = list(df.filter(regex='(module)|(Deletion)'))
    if cols_to_drop:
        df = df[df.columns.drop(cols_to_drop)]
    
    # Rename columns - remove '(objective)' suffix
    df = df.rename(lambda x: x.replace('(objective)', ''), axis='columns')
    
    # Add solution index
    df['Solution index'] = [i for i in range(len(df))]
    df.set_index('Solution index', inplace=True)
    
    return df


def calculate_max_compatibility(
    data: pd.DataFrame, 
    thresholds: List[float] = [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9]
) -> dict:
    """
    Calculate the maximum number of products that any single design can achieve 
    above each threshold level.
    
    This follows the logic from plot_max_compatible_products_by_threshold() 
    in the notebook.
    
    Parameters:
    -----------
    data : pd.DataFrame
        DataFrame where rows are designs and columns are products with performance values
    thresholds : list of float
        Performance thresholds to evaluate
    
    Returns:
    --------
    dict : Dictionary mapping threshold values to maximum compatible counts
    """
    threshold_results = {}
    
    for threshold in thresholds:
        # For each threshold, check which products are above threshold for each design
        compatible_matrix = data >= threshold
        # Count products above threshold for each design, then take the maximum
        max_compatible_count = compatible_matrix.sum(axis=1).max()
        threshold_results[threshold] = max_compatible_count
    
    return threshold_results


def process_folder(
    folder_path: str, 
    thresholds: List[float] = [0.1, 0.2, 0.3, 0.4, 0.5, 0.6, 0.7, 0.8, 0.9],
    pattern: str = 'a*_b*.csv',
    verbose: bool = True
) -> pd.DataFrame:
    """
    Process all CSV files in a folder and calculate maximum compatibility.
    
    Parameters:
    -----------
    folder_path : str
        Path to folder containing CSV files
    thresholds : list of float
        Performance thresholds to evaluate
    pattern : str
        Glob pattern to match CSV files (default: 'a*_b*.csv')
    verbose : bool
        Print progress messages
    
    Returns:
    --------
    pd.DataFrame : DataFrame with columns ['alpha', 'beta', 'max_compatibility']
                   where max_compatibility is at threshold 0.5 (default)
    """
    # Find all matching CSV files
    search_pattern = os.path.join(folder_path, pattern)
    csv_files = glob.glob(search_pattern)
    
    if not csv_files:
        raise ValueError(f"No CSV files found matching pattern: {search_pattern}")
    
    if verbose:
        print(f"Found {len(csv_files)} CSV files to process")
    
    results = []
    
    for csv_file in csv_files:
        filename = os.path.basename(csv_file)
        alpha, beta = parse_filename(filename)
        
        if alpha is None or beta is None:
            if verbose:
                print(f"Skipping {filename} - doesn't match expected pattern")
            continue
        
        try:
            # Read and preprocess the data
            df = pd.read_csv(csv_file)
            df_processed = preprocess_dataframe(df)
            
            # Calculate max compatibility for all thresholds
            max_compat_dict = calculate_max_compatibility(df_processed, thresholds)
            
            # Store results with alpha, beta, and compatibility at 0.5 threshold
            result = {
                'alpha': alpha,
                'beta': beta,
                'max_compatibility': max_compat_dict.get(0.5, 0)
            }
            
            # Optionally add all threshold results
            for threshold, count in max_compat_dict.items():
                result[f'max_compat_t{threshold:.1f}'] = count
            
            results.append(result)
            
            if verbose:
                print(f"Processed {filename}: alpha={alpha}, beta={beta}, max_compat@0.5={result['max_compatibility']}")
        
        except Exception as e:
            if verbose:
                print(f"Error processing {filename}: {str(e)}")
            continue
    
    # Create results dataframe
    results_df = pd.DataFrame(results)
    
    # Sort by alpha, then beta
    if not results_df.empty:
        results_df = results_df.sort_values(['alpha', 'beta']).reset_index(drop=True)
    
    return results_df


def main():
    """
    Example usage of the script.
    """
    import argparse
    
    parser = argparse.ArgumentParser(
        description='Calculate maximum compatibility for CSV files in a folder'
    )
    parser.add_argument(
        'folder_path',
        type=str,
        help='Path to folder containing CSV files'
    )
    parser.add_argument(
        '--output',
        type=str,
        default=None,
        help='Output CSV file path (optional, prints to console if not provided)'
    )
    parser.add_argument(
        '--threshold',
        type=float,
        default=0.5,
        help='Primary threshold for max_compatibility column (default: 0.5)'
    )
    parser.add_argument(
        '--pattern',
        type=str,
        default='a*_b*.csv',
        help='Glob pattern to match CSV files (default: a*_b*.csv)'
    )
    parser.add_argument(
        '--quiet',
        action='store_true',
        help='Suppress progress messages'
    )
    
    args = parser.parse_args()
    
    # Define thresholds (always calculate multiple for comprehensive analysis)
    thresholds = args.threshold if isinstance(args.threshold, list) else [args.threshold]
    
    # Process the folder
    results_df = process_folder(
        args.folder_path,
        thresholds=thresholds,
        pattern=args.pattern,
        verbose=not args.quiet
    )
    
    if results_df.empty:
        print("No results generated. Check your folder path and file pattern.")
        return
    
    # Display results
    if args.output:
        results_df.to_csv(args.output, index=False)
        print(f"\nResults saved to: {args.output}")
    else:
        print("\nResults:")
        print(results_df.to_string(index=False))
    
    # Print summary statistics
    print(f"\nSummary:")
    print(f"Total files processed: {len(results_df)}")
    print(f"Max compatibility (threshold={args.threshold}):")
    print(f"  Mean: {results_df['max_compatibility'].mean():.2f}")
    print(f"  Median: {results_df['max_compatibility'].median():.2f}")
    print(f"  Min: {results_df['max_compatibility'].min():.0f}")
    print(f"  Max: {results_df['max_compatibility'].max():.0f}")


if __name__ == "__main__":
    main()
