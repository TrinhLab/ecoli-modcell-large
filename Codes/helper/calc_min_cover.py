"""
Calculate minimum cover for CSV files in a folder.

This script processes all CSV files matching the pattern 'a{alpha}_b{beta}.csv' 
and calculates the minimum cover using the mc_setcover.py tool.

Author: Generated from min_cover.ipynb
Date: November 17, 2025
"""

import os
import pandas as pd
import numpy as np
import glob
import re
import subprocess
from typing import List, Tuple, Optional, Dict

_CASE_ROOT = os.path.abspath(os.path.join(os.path.dirname(__file__), '..', '..'))
DEFAULT_SETCOVER_PATH = os.path.join(_CASE_ROOT, 'ModCell_tool', 'modcell-hpc', 'tools', 'mc_setcover.py')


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


def run_setcover(
    csv_file: str,
    threshold: float = 0.5,
    max_sol: int = 100,
    tol: float = 1e-8,
    solver: str = 'gurobi',
    mc_setcover_path: str = DEFAULT_SETCOVER_PATH,
    verbose: bool = True
) -> Dict:
    """
    Run mc_setcover.py on a CSV file and parse the results.
    
    Parameters:
    -----------
    csv_file : str
        Path to CSV file to process
    threshold : float
        Threshold for compatibility (default: 0.5)
    max_sol : int
        Maximum number of solutions (default: 100)
    tol : float
        Tolerance for optimization (default: 1e-8)
    solver : str
        Solver to use (default: 'gurobi')
    mc_setcover_path : str
        Path to mc_setcover.py script
    verbose : bool
        Print progress messages
    
    Returns:
    --------
    dict : Dictionary with keys:
        - 'min_cover': minimum cover size (int)
        - 'solution_indices': list of solution indices in minimum cover
        - 'objective_value': objective value of minimum cover
        - 'success': whether the run was successful (bool)
        - 'error': error message if unsuccessful (str or None)
        - 'stdout': full stdout from command
        - 'stderr': full stderr from command
    """
    try:
        # Run the mc_setcover command
        result = subprocess.run([
            'python', mc_setcover_path,
            csv_file,
            f'-t={threshold}',
            f'--max_sol={max_sol}',
            f'--tol={tol}',
            f'--solver={solver}'
        ], capture_output=True, text=True, timeout=300)  # 5 minute timeout
        
        if result.returncode != 0:
            return {
                'min_cover': None,
                'solution_indices': None,
                'objective_value': None,
                'success': False,
                'error': f"Command failed with return code {result.returncode}: {result.stderr}",
                'stdout': result.stdout,
                'stderr': result.stderr
            }
        
        # Parse the output to find the minimum cover
        output_lines = result.stdout.strip().split('\n')
        min_cover_size = None
        solution_indices = None
        objective_value = None
        
        for line in output_lines:
            # Look for lines that start with '[' and contain solution indices
            if line.strip().startswith('[') and ']' in line:
                # Parse lines like: [35, 46, 60, 66] 	 4.0
                parts = line.split('\t')
                parts = [p.strip() for p in parts if p.strip()]
                
                if len(parts) >= 2:
                    # Extract the solution indices
                    solution_match = re.findall(r'\[([^\]]+)\]', parts[0])
                    if solution_match:
                        try:
                            indices = [int(x.strip()) for x in solution_match[0].split(',')]
                            obj_val = float(parts[-1])
                            
                            # The first valid solution is typically the minimum cover
                            if min_cover_size is None or len(indices) < min_cover_size:
                                min_cover_size = len(indices)
                                solution_indices = indices
                                objective_value = obj_val
                        except (ValueError, IndexError) as e:
                            if verbose:
                                print(f"Warning: Could not parse line: {line} - Error: {e}")
                            continue
        
        if min_cover_size is None:
            return {
                'min_cover': None,
                'solution_indices': None,
                'objective_value': None,
                'success': False,
                'error': 'No valid cover solutions found in output',
                'stdout': result.stdout,
                'stderr': result.stderr
            }
        
        return {
            'min_cover': min_cover_size,
            'solution_indices': solution_indices,
            'objective_value': objective_value,
            'success': True,
            'error': None,
            'stdout': result.stdout,
            'stderr': result.stderr
        }
    
    except subprocess.TimeoutExpired:
        return {
            'min_cover': None,
            'solution_indices': None,
            'objective_value': None,
            'success': False,
            'error': 'Timeout: Process took longer than 5 minutes',
            'stdout': '',
            'stderr': ''
        }
    except Exception as e:
        return {
            'min_cover': None,
            'solution_indices': None,
            'objective_value': None,
            'success': False,
            'error': f'Unexpected error: {str(e)}',
            'stdout': '',
            'stderr': ''
        }


def process_folder(
    folder_path: str,
    threshold: float = 0.5,
    pattern: str = 'a*_b*.csv',
    mc_setcover_path: str = DEFAULT_SETCOVER_PATH,
    max_sol: int = 1,
    tol: float = 1e-8,
    solver: str = 'gurobi',
    verbose: bool = True,
    save_logs: bool = False,
    log_dir: Optional[str] = None
) -> pd.DataFrame:
    """
    Process all CSV files in a folder and calculate minimum cover.
    
    Parameters:
    -----------
    folder_path : str
        Path to folder containing CSV files
    threshold : float
        Threshold for compatibility (default: 0.5)
    pattern : str
        Glob pattern to match CSV files (default: 'a*_b*.csv')
    mc_setcover_path : str
        Path to mc_setcover.py script
    max_sol : int
        Maximum number of solutions (default: 100)
    tol : float
        Tolerance for optimization (default: 1e-8)
    solver : str
        Solver to use (default: 'gurobi')
    verbose : bool
        Print progress messages
    save_logs : bool
        Save detailed logs for each file
    log_dir : str, optional
        Directory to save logs (if save_logs=True)
    
    Returns:
    --------
    pd.DataFrame : DataFrame with columns ['alpha', 'beta', 'min_cover']
    """
    # Find all matching CSV files
    search_pattern = os.path.join(folder_path, pattern)
    csv_files = glob.glob(search_pattern)
    
    if not csv_files:
        raise ValueError(f"No CSV files found matching pattern: {search_pattern}")
    
    if verbose:
        print(f"Found {len(csv_files)} CSV files to process")
    
    # Create log directory if needed
    if save_logs and log_dir:
        os.makedirs(log_dir, exist_ok=True)
    
    results = []
    
    for i, csv_file in enumerate(csv_files, 1):
        filename = os.path.basename(csv_file)
        alpha, beta = parse_filename(filename)
        
        if alpha is None or beta is None:
            if verbose:
                print(f"[{i}/{len(csv_files)}] Skipping {filename} - doesn't match expected pattern")
            continue
        
        if verbose:
            print(f"[{i}/{len(csv_files)}] Processing {filename} (alpha={alpha}, beta={beta})...")
        
        # Run setcover
        cover_result = run_setcover(
            csv_file=csv_file,
            threshold=threshold,
            max_sol=max_sol,
            tol=tol,
            solver=solver,
            mc_setcover_path=mc_setcover_path,
            verbose=verbose
        )
        
        # Store result
        result = {
            'alpha': alpha,
            'beta': beta,
            'min_cover': cover_result['min_cover'],
            'solution_indices': str(cover_result['solution_indices']) if cover_result['solution_indices'] else None,
            'objective_value': cover_result['objective_value'],
            'success': cover_result['success'],
            'error': cover_result['error']
        }
        
        results.append(result)
        
        if verbose:
            if cover_result['success']:
                print(f"  ✓ Success: min_cover = {cover_result['min_cover']}")
            else:
                print(f"  ✗ Failed: {cover_result['error']}")
        
        # Save logs if requested
        if save_logs and log_dir:
            log_file = os.path.join(log_dir, f"setcover_{filename.replace('.csv', '')}.log")
            with open(log_file, 'w') as f:
                f.write(f"="*70 + "\n")
                f.write(f"MINIMUM COVER CALCULATION LOG\n")
                f.write(f"="*70 + "\n\n")
                f.write(f"File: {filename}\n")
                f.write(f"Alpha: {alpha}, Beta: {beta}\n")
                f.write(f"Threshold: {threshold}\n")
                f.write(f"Solver: {solver}\n")
                f.write(f"Max Solutions: {max_sol}\n")
                f.write(f"Tolerance: {tol}\n\n")
                f.write(f"="*70 + "\n")
                f.write(f"RESULTS\n")
                f.write(f"="*70 + "\n")
                f.write(f"Success: {cover_result['success']}\n")
                f.write(f"Min Cover: {cover_result['min_cover']}\n")
                f.write(f"Solution Indices: {cover_result['solution_indices']}\n")
                f.write(f"Objective Value: {cover_result['objective_value']}\n")
                if not cover_result['success']:
                    f.write(f"Error: {cover_result['error']}\n")
                f.write(f"\n" + "="*70 + "\n")
                f.write(f"FULL GUROBI OUTPUT (STDOUT)\n")
                f.write(f"="*70 + "\n")
                f.write(cover_result.get('stdout', ''))
                f.write(f"\n\n" + "="*70 + "\n")
                f.write(f"STDERR (if any)\n")
                f.write(f"="*70 + "\n")
                f.write(cover_result.get('stderr', ''))
            
            if verbose:
                print(f"  Log saved to: {log_file}")
    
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
        description='Calculate minimum cover for CSV files in a folder'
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
        help='Threshold for compatibility (default: 0.5)'
    )
    parser.add_argument(
        '--pattern',
        type=str,
        default='a*_b*.csv',
        help='Glob pattern to match CSV files (default: a*_b*.csv)'
    )
    parser.add_argument(
        '--mc_setcover_path',
        type=str,
        default=DEFAULT_SETCOVER_PATH,
        help='Path to mc_setcover.py script'
    )
    parser.add_argument(
        '--solver',
        type=str,
        default='gurobi',
        help='Solver to use (default: gurobi)'
    )
    parser.add_argument(
        '--max_sol',
        type=int,
        default=1,
        help='Maximum number of solutions (default: 1)'
    )
    parser.add_argument(
        '--tol',
        type=float,
        default=1e-8,
        help='Tolerance for optimization (default: 1e-8)'
    )
    parser.add_argument(
        '--save_logs',
        action='store_true',
        help='Save detailed logs for each file'
    )
    parser.add_argument(
        '--log_dir',
        type=str,
        default=None,
        help='Directory to save logs (if --save_logs is set)'
    )
    parser.add_argument(
        '--quiet',
        action='store_true',
        help='Suppress progress messages'
    )
    
    args = parser.parse_args()
    
    # Process the folder
    results_df = process_folder(
        folder_path=args.folder_path,
        threshold=args.threshold,
        pattern=args.pattern,
        mc_setcover_path=args.mc_setcover_path,
        max_sol=args.max_sol,
        tol=args.tol,
        solver=args.solver,
        verbose=not args.quiet,
        save_logs=args.save_logs,
        log_dir=args.log_dir
    )
    
    if results_df.empty:
        print("No results generated. Check your folder path and file pattern.")
        return
    
    # Filter to only show basic columns in output
    output_df = results_df[['alpha', 'beta', 'min_cover']].copy()
    
    # Display results
    if args.output:
        # Save full results with all columns
        results_df.to_csv(args.output, index=False)
        print(f"\nFull results saved to: {args.output}")
        
        # Also save simplified version
        simple_output = args.output.replace('.csv', '_simple.csv')
        output_df.to_csv(simple_output, index=False)
        print(f"Simplified results saved to: {simple_output}")
    else:
        print("\nResults (alpha, beta, min_cover):")
        print(output_df.to_string(index=False))
    
    # Print summary statistics
    successful = results_df[results_df['success'] == True]
    failed = results_df[results_df['success'] == False]
    
    print(f"\nSummary:")
    print(f"Total files processed: {len(results_df)}")
    print(f"Successful: {len(successful)}")
    print(f"Failed: {len(failed)}")
    
    if len(successful) > 0:
        print(f"\nMin Cover Statistics:")
        print(f"  Mean: {successful['min_cover'].mean():.2f}")
        print(f"  Median: {successful['min_cover'].median():.2f}")
        print(f"  Min: {successful['min_cover'].min():.0f}")
        print(f"  Max: {successful['min_cover'].max():.0f}")
    
    if len(failed) > 0:
        print(f"\nFailed files:")
        for idx, row in failed.iterrows():
            print(f"  a{row['alpha']}_b{row['beta']}.csv: {row['error']}")


if __name__ == "__main__":
    main()
