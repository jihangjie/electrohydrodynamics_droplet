% Droplet dewetting starting from Equilibrium initial profile with A = 1
% and homogeneous electric potential
% with surfactant at the interface
% initial surfactant concentration = 0.5

close all;
clearvars -except driver_Tend;
param = struct('homogeneous_ele_flag',1,'with_surfactant_flag',1,'AA',1);
param.ubottom = 2; % default substrate potential
param.folderName = 'data/Fig2';

if exist('driver_Tend','var') && ~isempty(driver_Tend)
    param.Tend=driver_Tend;
    if driver_Tend~=1
        param.folderName=[param.folderName sprintf('_T%g',driver_Tend)];
    end
end
result = graph_system_equilibriumIC(param,param.folderName);
param = result.param;
C_ylim = [0,param.CS]; C_yticks = [0 .5 1]*param.CS;
param.plot_times = [0, 0.25, 0.5, 1];
if param.Tend<1
    param.plot_times=unique([0,param.Tend]);
end
run('plot_HC.m');
run('plot_elefield.m');
