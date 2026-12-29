clear; clc;
modcell_path = fileparts(which('initModCell2.m'));
diary create_prodnets.log
%% known l
input_info.problem_path = fileparts(mfilename('fullpath')); 
input_info.parent_model_path = fullfile(input_info.problem_path, 'parent-model-generation', 'parent-known-l-micro-glc.mat');
prodnet = Prodnet(input_info); 

cd(input_info.problem_path);
prodnet.save('prodnet-known-l-micro-glc');

%% all b
% input_info.problem_path = fullfile(modcell_path,'problems','ecoli_gem_het40'); 
% input_info.parent_model_path = fullfile(input_info.problem_path, 'parent-model-generation', 'parent-all-b.mat');
% prodnet = Prodnet(input_info); 
% prodnet.save('prodnet-all-b');
% 
% diary off

