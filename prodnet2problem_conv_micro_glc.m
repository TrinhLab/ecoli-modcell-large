clc; clear;

modcell_master_folder = fileparts(mfilename('fullpath'));
% Converter matching Problems/micro-glc (see ModCell_tool/README.md)
addpath(fullfile(modcell_master_folder, 'ModCell_tool', 'modcell-hpc', 'io', 'create_input'));
prodnet_path = fullfile(modcell_master_folder, 'prodnet-known-l-micro-glc.mat');
cd(fullfile(modcell_master_folder, 'Problems', 'micro-glc'));
prodnet2txt(prodnet_path);
