#!/bin/bash

# Script to run deletion minimizer on all .pop and .pop-eligible .csv files in the Results directory.
# CSV inputs are converted via csv2pop.py to an interim .pop first.
# Saves output with _delmin appended to filename (same stem as the input, not the interim file).

CASE_ROOT="${CASE_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)}"
RESULTS_DIR="${RESULTS_DIR:-$CASE_ROOT/Analysis/universal/results/}"
PROBLEM_DIR="${PROBLEM_DIR:-$CASE_ROOT/Problems/micro-glc/}"
MODCELL_BIN="${MODCELL_BIN:?set MODCELL_BIN (built modcell3)}"
MODCELLHPC_PATH="${MODCELLHPC_PATH:?set MODCELLHPC_PATH (built modcell-hpc tree, for csv2pop/pop2csv)}"

# MODCELL_ROOT="$(dirname "$(dirname "$MODCELL_BIN")")"
CSV2POP="$MODCELLHPC_PATH/io/csv2pop.py"
POP2CSV="$MODCELLHPC_PATH/io/pop2csv.py"

PROBLEM_DIR="$(realpath "$PROBLEM_DIR")/"
MODCELL_BIN="$(realpath "$MODCELL_BIN")"
CSV2POP="$(realpath "$CSV2POP")"
POP2CSV="$(realpath "$POP2CSV")"
export PYTHONPATH="$(dirname "$POP2CSV")/libdom${PYTHONPATH:+:$PYTHONPATH}"

# Change to the results directory
cd "$RESULTS_DIR" || exit

shopt -s nullglob

run_delmin() {
    local pop_file="$1"
    local filename="$2"
    local obj_type_raw="${filename%%-*}"
    local obj_type="${obj_type_raw,,}"
    local output_file="${filename}_delmin.pop"

    echo "Processing: $pop_file -> $output_file (Objective Type: $obj_type)"

    "$MODCELL_BIN" --deletion_minimizer --objective_type="$obj_type" "$PROBLEM_DIR" "$output_file" -i "$pop_file" --alpha=20 --beta=10 --population_size=6

    local csv_file="${filename}_delmin.csv"
    python "$POP2CSV" "$PROBLEM_DIR" "$output_file" -o "$csv_file" --write_all

    if [ $? -eq 0 ]; then
        echo "Successfully processed $pop_file"
    else
        echo "Error processing $pop_file"
    fi
}

any_input=0

for pop_file in *.pop; do
    any_input=1
    filename="${pop_file%.pop}"
    run_delmin "$pop_file" "$filename"
done

for csv_file in *.csv; do
    [[ "$csv_file" == *_delmin.csv ]] && continue
    any_input=1
    filename="${csv_file%.csv}"
    interm_pop="${filename}_interm.pop"

    echo "Converting CSV to interim population: $csv_file -> $interm_pop"
    python "$CSV2POP" "$PROBLEM_DIR" "$csv_file" -o "$interm_pop"
    if [ $? -ne 0 ]; then
        echo "Error: csv2pop failed for $csv_file"
        continue
    fi
    run_delmin "$interm_pop" "$filename"
done

shopt -u nullglob

if [ "$any_input" -eq 0 ]; then
    echo "No .pop files or non-delmin .csv files found in $RESULTS_DIR"
    exit 1
fi

echo "All files processed!"
