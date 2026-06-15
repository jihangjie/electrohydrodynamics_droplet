% Main script for generating the droplet spreading example in Figure 2

close all;
clear all;

param.folderName = 'data/Fig2';

if ~isfolder(param.folderName)
    mkdir(param.folderName);
end

% set up output files
param.fid_out = fopen(fullfile(param.folderName,'out.dat'), 'w');
param.fid_out1 = fopen(fullfile(param.folderName,'out1.dat'), 'w');

init_ele_out = fullfile(param.folderName,'init_ele.mat');
final_ele_out = fullfile(param.folderName,'final_ele.mat');


% 1 for homogeneous substrate potential, 0 for inhomogeneous substrate potential
param.homogeneous_ele_flag = 1;

% 1 for with surfactant, 0 for without surfactant
param.with_surfactant_flag = 1;

% coefficient for relation between surface charge density and surfactant
% concentration
param.AA = 0.1; % 0.1; -5; 5; 0

% solve the coupled system
disp('Starting main script...');
run('graph_system.m');

%%
% creat plots
disp('Creating plots...')

C_ylim = [0.45,0.55];
C_yticks = [0.45 0.5 0.55];
run('plot_HC.m');
run('plot_elefield.m');


