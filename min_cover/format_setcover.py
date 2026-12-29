"""Convert an mc_setcover.py log into setcover_results_formatted_<case_id>.csv.

Usage (from min_cover/): python format_setcover.py a6_b2 [output.csv]
Reads mc_setcover_run_<case_id>.log, whose cover lines look like "[35, 46, 60] \t 3.0".
"""
import re
import sys

import pandas as pd


def parse_setcover_log(log_path: str) -> pd.DataFrame:
    """Return one row per cover found in an mc_setcover.py log."""
    covers = []
    with open(log_path) as log_file:
        for line in log_file:
            line = line.strip()
            if not (line.startswith('[') and ']' in line):
                continue
            parts = [p.strip() for p in line.split('\t') if p.strip()]
            if len(parts) < 2:
                raise ValueError(f"Malformed cover line in {log_path}: {line}")
            indices = [int(x) for x in re.findall(r'\[([^\]]+)\]', parts[0])[0].split(',')]
            cover = {'Solution_Indices': str(indices), 'Objective_Value': float(parts[-1]),
                     'Cover_Size': len(indices)}
            for k in range(4):
                cover[f'Index_{k + 1}'] = indices[k] if len(indices) > k else None
            covers.append(cover)
    if not covers:
        raise ValueError(f"No set covers found in {log_path}")
    return pd.DataFrame(covers)


if __name__ == '__main__':
    case_id = sys.argv[1]
    output_path = sys.argv[2] if len(sys.argv) > 2 else f'setcover_results_formatted_{case_id}.csv'
    setcovers = parse_setcover_log(f'mc_setcover_run_{case_id}.log')
    setcovers.to_csv(output_path, index=False)
    print(f"pandas {pd.__version__}: saved {len(setcovers)} covers to {output_path}")
