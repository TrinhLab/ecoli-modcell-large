% Build one production network set per product partition.
% Reconstructed from the stored partitions/micro-glc/*/prodnet-known-l.mat files,
% which use the micro-glc parent bounds. Partition inputs have no
% secrection_constraints.csv, matching the stored partition problems.
clear; clc;

case_root = fileparts(mfilename('fullpath'));
parent_model_path = fullfile(case_root, 'parent-model-generation', 'parent-known-l-micro-glc.mat');
partition_names = {'partition_1_a', 'partition_1_b', 'partition_2_a', 'partition_2_b', 'partition_3_a', 'partition_3_b'};

for i = 1:numel(partition_names)
    input_info = struct();
    input_info.problem_path = fullfile(case_root, 'partitions', 'micro-glc', partition_names{i});
    input_info.parent_model_path = parent_model_path;
    prodnet = Prodnet(input_info);
    prodnet.save('prodnet-known-l');   % existing files are kept; a numbered copy is written instead
end
