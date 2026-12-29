#!/bin/bash

# Repository root; relative folders in the run file are resolved against it
CASE_ROOT="${CASE_ROOT:-$(cd "$(dirname "${BASH_SOURCE[0]}")/../.." && pwd)}"
: "${MODCELLHPC_PATH:?set MODCELLHPC_PATH (built modcell-hpc tree)}"
export PYTHONPATH="$MODCELLHPC_PATH/io/libdom${PYTHONPATH:+:$PYTHONPATH}"

# Accept command-line arguments
INPUT_CSV="$1"
LOG_FILE="$2"

# Check if arguments are provided
if [ -z "$INPUT_CSV" ] || [ -z "$LOG_FILE" ]; then
    echo "Usage: $0 <input_csv_file> <log_file>"
    exit 1
fi

# Check if input CSV exists
if [ ! -f "$INPUT_CSV" ]; then
    echo "Error: Input CSV file '$INPUT_CSV' not found"
    exit 1
fi

# Create log directory if it doesn't exist
mkdir -p "$(dirname "$LOG_FILE")"

echo "n_generations,population_size,alpha,beta,new_product_id,start_time,end_time,duration" > "$LOG_FILE"

# Skip header and process the rest
header=true

# Process CSV starting from second line
awk 'NR > 1' "$INPUT_CSV" | while IFS=',' read -r product_id problem_folder output_folder alpha beta population_size n_generations new_product_id
do
    # Clean up whitespace in variables
    product_id=$(echo "$product_id" | tr -d '"' | xargs)
    problem_folder=$(echo "$problem_folder" | tr -d '"' | xargs)
    output_folder=$(echo "$output_folder" | tr -d '"' | xargs)
    [[ $problem_folder == /* ]] || problem_folder="$CASE_ROOT/$problem_folder"
    [[ $output_folder == /* ]] || output_folder="$CASE_ROOT/$output_folder"
    alpha=$(echo "$alpha" | tr -d '"' | xargs)
    beta=$(echo "$beta" | tr -d '"' | xargs)
    population_size=$(echo "$population_size" | tr -d '"' | xargs | grep -o '[0-9]\+')
    n_generations=$(echo "$n_generations" | tr -d '"' | xargs)
    new_product_id=$(echo "$new_product_id" | tr -d '"' | xargs)

    new_population_size=$((population_size-0))
    #echo "$new_population_size"

    # create input path
    input_path="${problem_folder}/${new_product_id}/"


    # Create output path with .pop extension

    output_path="${output_folder}/${new_product_id}/wGCP-${alpha}-${beta}_${population_size}_${n_generations}--.pop"
    output_path="${output_path%--.pop}.pop"
    echo "Output path: $output_path"

    # create output path with .csv extension
    output_csv_path="${output_folder}/${new_product_id}/wGCP-${alpha}-${beta}_${population_size}_${n_generations}-nd--.csv"
    output_csv_path="${output_csv_path%--.csv}.csv"

    # Create output directory if it doesn't exist
    mkdir -p "$(dirname "$output_path")"

    # Execute modcell command
    echo "Processing $product_id with α=$alpha β=$beta"

    # log starttime
    start_time=$(date '+%Y-%m-%d %H:%M:%S')
    start_sec=$(date +%s)
    
    # run modcell
    # srun -n 4 ${MODCELLHPC_PATH}/src/modcell "$input_path" "$output_path" --alpha="$alpha" --beta="$beta" --population_size="$new_population_size" --n_generations="$n_generations" --max_run_time=50000 < /dev/null

    # if [ "$beta" -gt 0 ]; then
    # 	echo "run greater than 0, getting initial population from zero beta"
	#     echo "from $init_pop_run"
    # 	echo "init population path: $init_pop_path"
	#     echo "Processing $product_id with \alpha=$alpha \beta=$beta"
    # 	srun -n 4 ${MODCELLHPC_PATH}/src/modcell "$input_path" "$output_path" --alpha="$alpha" --beta="$beta" --population_size="$new_population_size" --n_generations="$n_generations" --max_run_time=1000000 --initial_population="$init_pop_path" < /dev/null
    # else
	#     echo "Processing $product_id with \alpha=$alpha \beta=$beta"
    # 	srun -n 4 ${MODCELLHPC_PATH}/src/modcell "$input_path" "$output_path" --alpha="$alpha" --beta="$beta" --population_size="$new_population_size" --n_generations="$n_generations" --max_run_time=1000000 < /dev/null
    # fi

    echo "Processing $product_id with \alpha=$alpha \beta=$beta"
    srun -n "${NTASKS:-32}" ${MODCELLHPC_PATH}/src/modcell "$input_path" "$output_path" --alpha="$alpha" --beta="$beta" --population_size="$new_population_size" --n_generations="$n_generations" --max_run_time=36000 --crossover_probability=0.8 --mutation_probability=0.05 --migration_fraction=0.3 --migration_interval=25 --migration_topology=0 --migration_policy=0 < /dev/null

    # log endtime
    end_time=$(date '+%Y-%m-%d %H:%M:%S')
    end_sec=$(date +%s)
    duration=$((end_sec - start_sec))

    # merge pop files into one
    sh "${MODCELLHPC_PATH}/io/popmerge.sh" "$output_folder" "${new_product_id}/wGCP-${alpha}-${beta}_${population_size}_${n_generations}"

    # # convert to csv
    python "${MODCELLHPC_PATH}/io/pop2csv.py" $input_path $output_path -o $output_csv_path --alpha="$alpha"

    # save timelogs
    echo "$n_generations,$population_size,$alpha,$beta,$new_product_id,$start_time,$end_time,$duration" >> "$LOG_FILE"

    find "$output_folder" -name "*.pop_[0-9]*" -type f -delete < /dev/null

    # Add error handling if needed
    if [ $? -ne 0 ]; then
        echo "Error processing $product_id and $new_product_id" >&2
    fi
done #< "$INPUT_CSV"
