clc; clear;

modcell_master_folder = '/lustre/isaac24/proj/UTK0336/Modcell/Modcell_study_new/Cases/ecoli_gem_148';
prodnet_path = fullfile(modcell_master_folder, 'prodnet-known-l-micro-glc.mat');
cd '/lustre/isaac24/proj/UTK0336/Modcell/Modcell_study_new/Cases/ecoli_gem_148/Problems/micro-glc-ext/'
prodnet2txt_new(prodnet_path);
