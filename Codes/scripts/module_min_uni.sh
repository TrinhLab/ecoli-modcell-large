#!/bin/bash

# Notes:
# 	- Since module minimization is relatively slow, the population is processed first to drop duplicates and non-pareto optimal solutions and then module minimization is done. Then duplicates are dropped again (Module minimzation also has looser objective value tolerance so more new unique solutions might also become dominated)
#
# Usage:
#   module_min_uni.sh <case_path>
#       Process all *.pop files in <case_path>/Analysis/universal/results (original behaviour).
#   module_min_uni.sh <case_path> [--alpha A] [--beta B] <input.csv> [<input.csv> ...]
#       Convert each CSV to .pop via csv2pop.py, then same minimization / coalesce / shift as above.
#       Alpha and beta are taken from --alpha/--beta if set, else from filename aA_bB.csv or *-A-B_*.

set -e

usage() {
	echo "usage: $0 <case_path>" >&2
	echo "   or: $0 <case_path> [--alpha A] [--beta B] <input.csv> [<input.csv> ...]" >&2
	echo "       (--alpha/--beta, if set, apply to every listed CSV)" >&2
}

if [ "$#" -lt 1 ]; then
	usage && exit 1
fi

case_path="$1"
shift

csv_list=()
alpha_override=""
beta_override=""

while [ $# -gt 0 ]; do
	case "$1" in
		--alpha)
			shift || true
			alpha_override="${1:?error: --alpha needs a value}"
			shift
			;;
		--beta)
			shift || true
			beta_override="${1:?error: --beta needs a value}"
			shift
			;;
		*.csv)
			csv_list+=("$1")
			shift
			;;
		*)
			echo "error: unexpected argument: $1" >&2
			usage && exit 1
			;;
	esac
done

if [ ${#csv_list[@]} -eq 0 ]; then
	input_mode="pop"
else
	input_mode="csv"
fi

# Consolidate pops
# eval "${MODCELLHPC_S_PATH}/benchmark/consolidate_pops $case_path"

# problem_path=$(cut -f1 "$case_path/case_info.tsv")
problem_path="${case_path}/Problems/micro-glc/"
output_path="${case_path}/Analysis/universal/results"
mkdir -p "$output_path"

interm_pop="t_interm_universal.pop"
minimized_pop="t_min_universal.pop"
pop_folder="$case_path/Analysis/universal/results"

resolve_alpha_beta() {
	local base="$1"
	local a b
	if [ -n "$alpha_override" ]; then
		a="$alpha_override"
	else
		a=$(echo "$base" | sed -nE 's/^a([0-9]+)_b[0-9]+.*$/\1/p')
		if [ -z "$a" ]; then
			a=$(echo "$base" | sed -nE 's/.*-([0-9]+)-[0-9]+_.*/\1/p')
		fi
	fi
	if [ -n "$beta_override" ]; then
		b="$beta_override"
	else
		b=$(echo "$base" | sed -nE 's/^a[0-9]+_b([0-9]+).*$/\1/p')
		if [ -z "$b" ]; then
			b=$(echo "$base" | sed -nE 's/.*-[0-9]+-([0-9]+)_.*/\1/p')
		fi
	fi
	if [ -z "$a" ] || [ -z "$b" ]; then
		echo "error: could not determine alpha/beta for \"$base\".
       Use --alpha and --beta, or name files like a6_b2.csv or *-6-2_*." >&2
		exit 1
	fi
	alpha="$a"
	beta="$b"
}

# Create single log file for all processing
mkdir -p "${output_path}/backup"
log_file="${output_path}/backup/process.log"
echo "=== Starting processing (input_mode=$input_mode) - $(date) ===" | tee "$log_file"
echo "" | tee -a "$log_file"

run_one() {
	local fullfile="$1"
	local from_csv="${2:-0}"

	filename=$(basename "$fullfile" .pop)
	if [ "$from_csv" = "1" ]; then
		filename=$(basename "$fullfile" .csv)
	fi

	resolve_alpha_beta "$filename"
	case_n="$filename"
	echo "$fullfile"
	echo "$pop_folder"
	echo "$alpha, $beta, $case_n"

	echo "" | tee -a "$log_file"
	echo "=== Processing $case_n - $(date) ===" | tee -a "$log_file"

	output_file="${output_path}/${case_n}_not_minimized.csv"

	if [ "$from_csv" = "1" ]; then
		cp -f "$fullfile" "$output_file"
	else
		eval "/lustre/isaac24/proj/UTK0336/Modcell/virtual_env_modcell/gpy/bin/python ${MODCELLHPC_PATH}/io/pop2csv.py $problem_path $fullfile --alpha=$alpha --output_path=$output_file " 2>&1 | tee -a "$log_file"
	fi

	eval "/lustre/isaac24/proj/UTK0336/Modcell/virtual_env_modcell/gpy/bin/python ${MODCELLHPC_PATH}/io/csv2pop.py $problem_path $output_file -o $interm_pop" 2>&1 | tee -a "$log_file"

	if [ "$beta" -ge 1 ]; then
		objective_type="wgcp"
		population_size=$(grep -c "#INDIVIDUAL" < "$interm_pop")
		echo $population_size | tee -a "$log_file"
		eval "${MODCELLHPC_PATH}/src/modcell $problem_path $minimized_pop --initial_population=$interm_pop --objective_type=$objective_type --alpha=$alpha --beta=$beta --population_size=$population_size --minimize_modules" 2>&1 | tee -a "$log_file"
		output_file2="${output_path}/${case_n}.csv"
		eval "/lustre/isaac24/proj/UTK0336/Modcell/virtual_env_modcell/gpy/bin/python ${MODCELLHPC_PATH}/io/pop2csv.py $problem_path $minimized_pop --write_all -o $output_file2 " 2>&1 | tee -a "$log_file"

	else
		echo "No module minimzation performed due to beta=0"
		output_file2="${output_path}/${case_n}.csv"
		cp "$output_file" "$output_file2"
	fi

	output_file3="${output_path}/${case_n}_coal.csv"
	eval "/lustre/isaac24/proj/UTK0336/Modcell/virtual_env_modcell/gpy/bin/python ${MODCELLHPC_PATH}/tools/mc_coalesce_modules.py $output_file2 -o $output_file3 " 2>&1 | tee -a "$log_file"

	output_file4="${output_path}/${case_n}_shift.csv"
	eval "/lustre/isaac24/proj/UTK0336/Modcell/virtual_env_modcell/gpy/bin/python ${MODCELLHPC_PATH}/tools/mc_shiftindex.py $output_file3 -o $output_file4 " 2>&1 | tee -a "$log_file"

	mv "$output_file4" "${output_path}/a${alpha}_b${beta}.csv"
	mkdir -p "${output_path}/backup"
	mv "$output_file" "$output_file2" "$output_file3" "${output_path}/backup"

	echo "Completed processing $case_n - $(date)" | tee -a "$log_file"
}

if [ "$input_mode" = "csv" ]; then
	for cfile in "${csv_list[@]}"; do
		if [ ! -f "$cfile" ]; then
			echo "error: CSV not found: $cfile" >&2
			exit 1
		fi
		run_one "$cfile" 1
	done
else
	shopt -s nullglob
	for fullfile in "$pop_folder"/*.pop ; do
		[ -f "$fullfile" ] || continue
		run_one "$fullfile" 0
	done
	shopt -u nullglob
fi

echo "" | tee -a "$log_file"
echo "=== All processing completed - $(date) ===" | tee -a "$log_file"

rm -f "$interm_pop"
