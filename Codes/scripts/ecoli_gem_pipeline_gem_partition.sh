#!/bin/bash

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
    alpha=$(echo "$alpha" | tr -d '"' | xargs)
    beta=$(echo "$beta" | tr -d '"' | xargs)
    population_size=$(echo "$population_size" | tr -d '"' | xargs | grep -o '[0-9]\+')
    n_generations=$(echo "$n_generations" | tr -d '"' | xargs)
    new_product_id=$(echo "$new_product_id" | tr -d '"' | xargs)

    new_population_size=$((population_size-0))
    #echo "$new_population_size"

    # create input path
    input_path="${problem_folder}/${new_product_id}/"

    previous_output="/lustre/isaac24/proj/UTK0336/Modcell/Modcell_study_new/Cases/ecoli_gem_148/Analysis/ecoli_gem_150/results/a${alpha}_b${beta}.csv"
    init_pop_path="/lustre/isaac24/proj/UTK0336/Modcell/Modcell_study_new/Cases/ecoli_gem_148/Results/init_pop/a${alpha}_b${beta}_init.pop"

    # eval "/lustre/isaac24/proj/UTK0336/Modcell/virtual_env_modcell/gpy/bin/python ${MODCELLHPC_PATH}/io/csv2pop.py $input_path $previous_output -o $init_pop_path"

    # Create output path with .pop extension
    # init_pop_path="/lustre/isaac24/proj/UTK0336/Modcell/Modcell_study_new/Cases/ecoli_gem_150/Results/${new_product_id}/wGCP-${alpha}-0_${population_size}_${n_generations}--.pop"
    # init_pop_path="${init_pop_path/??./.}"

    output_path="${output_folder}/${new_product_id}/wGCP-${alpha}-${beta}_${population_size}_${n_generations}--.pop"
    output_path="${output_path/??./.}"
    echo "Output path: $output_path"

    # create output path with .csv extension
    output_csv_path="${output_folder}/${new_product_id}/wGCP-${alpha}-${beta}_${population_size}_${n_generations}-nd--.csv"
    output_csv_path="${output_csv_path/??./.}"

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
    # 	init_pop_path="/lustre/isaac24/proj/UTK0336/Modcell/Modcell_study_new/Cases/ecoli_gem_150/Results/${new_product_id}/wGCP-${alpha}-0_${population_size}_${n_generations}--.pop"
    #     init_pop_path="${init_pop_path/??./.}"
    # 	echo "init population path: $init_pop_path"
	#     echo "Processing $product_id with \alpha=$alpha \beta=$beta"
    # 	srun -n 4 ${MODCELLHPC_PATH}/src/modcell "$input_path" "$output_path" --alpha="$alpha" --beta="$beta" --population_size="$new_population_size" --n_generations="$n_generations" --max_run_time=1000000 --initial_population="$init_pop_path" < /dev/null
    # else
	#     echo "Processing $product_id with \alpha=$alpha \beta=$beta"
    # 	srun -n 4 ${MODCELLHPC_PATH}/src/modcell "$input_path" "$output_path" --alpha="$alpha" --beta="$beta" --population_size="$new_population_size" --n_generations="$n_generations" --max_run_time=1000000 < /dev/null
    # fi

    echo "Processing $product_id with \alpha=$alpha \beta=$beta"
    srun -n 32 ${MODCELLHPC_PATH}/src/modcell "$input_path" "$output_path" --alpha="$alpha" --beta="$beta" --population_size="$new_population_size" --n_generations="$n_generations" --max_run_time=36000 --crossover_probability=0.8 --mutation_probability=0.05 --migration_fraction=0.3 --migration_interval=25 --migration_topology=0 --migration_policy=0 < /dev/null

    # log endtime
    end_time=$(date '+%Y-%m-%d %H:%M:%S')
    end_sec=$(date +%s)
    duration=$((end_sec - start_sec))

    # merge pop files into one
    sh /nfs/home/gkhan2/ModCell/modcell-hpc/io/popmerge.sh "$output_folder" "${new_product_id}/wGCP-${alpha}-${beta}_${population_size}_${n_generations}"

    # # convert to csv
    python "/nfs/home/gkhan2/ModCell/modcell-hpc/io/pop2csv.py" $input_path $output_path -o $output_csv_path --alpha="$alpha"

    # save timelogs
    echo "$n_generations,$population_size,$alpha,$beta,$new_product_id,$start_time,$end_time,$duration" >> "$LOG_FILE"

    find "$output_folder" -name "*.pop_[0-9]*" -type f -delete < /dev/null

    # Add error handling if needed
    if [ $? -ne 0 ]; then
        echo "Error processing $product_id and $new_product_id" >&2
    fi
done #< "$INPUT_CSV"
