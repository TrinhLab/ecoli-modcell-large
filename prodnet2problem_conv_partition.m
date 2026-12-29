clc; clear;

modcell_master_folder = fileparts(mfilename('fullpath'));
addpath(fullfile(modcell_master_folder, 'ModCell_tool', 'modcell-hpc', 'io', 'create_input'));
parentFolder = fullfile(modcell_master_folder,'partitions','micro-glc');
listing = dir(parentFolder);
isSubfolder = [listing.isdir] & ~ismember({listing.name}, {'.', '..'});
subfolderNames = {listing(isSubfolder).name};
failed_module_l = {};
done_module_l = {};
failed_module_b = {};
done_module_b = {};
%% known l

for i = 1:length(subfolderNames)
    sample = char(subfolderNames(i));
    disp(['Processing: ' sample])
    problem_folder = fullfile(modcell_master_folder,'partition_problems','micro-glc', sample);
    prodnet_path = fullfile(modcell_master_folder,'partitions','micro-glc', sample, 'prodnet-known-l.mat');
    if ~isfolder(problem_folder)
        mkdir(char(problem_folder));
    end
    cd(problem_folder);
    %delete('prodnet-known-l.mat');
    prodnet2txt(prodnet_path);
    cd(parentFolder);
end

