clc; clear;

modcell_master_folder = fileparts(mfilename('fullpath'));
% May 2026 converter matching Problems/micro-glc-ext (see ModCell_tool/README.md)
addpath(fullfile(modcell_master_folder, 'ModCell_tool', 'modcell-hpc3_076fac3_may2026', 'io', 'create_input'));
prodnet_path = fullfile(modcell_master_folder, 'prodnet-known-l-micro-glc.mat');
cd(fullfile(modcell_master_folder, 'Problems', 'micro-glc-ext'));
prodnet2txt_new(prodnet_path);
