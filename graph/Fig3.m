% Droplet transport starting from Equilibrium initial profile with A = 1
% and smooth substrate potential 0.5*ubottom*(1+tanh(x/voltage_delta))
% with surfactant at the interface;
% initial surfactant concentration = 0.5

close all;
clearvars -except driver_Tend;
param = struct('homogeneous_ele_flag',0,'with_surfactant_flag',1,'AA',1);
param.ubottom = 3; % substrate voltage amplitude
param.voltage_delta = 0.02; %0.02 % prescribed transition width
param.Tend = 0.5;
param.folderName = 'data/Fig3';
if exist('driver_Tend','var') && ~isempty(driver_Tend)
    param.Tend=driver_Tend;
    if driver_Tend~=1
        param.folderName=[param.folderName sprintf('_T%g',driver_Tend)];
    end
end
result = graph_system_equilibriumIC(param,param.folderName);
param = result.param;
C_ylim = [0,param.CS]; C_yticks = [0 .5 1]*param.CS;
% target_times = [0,0.1,0.2 1];
param.plot_times = [0, 0.02, 0.1, 0.5];
% if param.Tend<1
%     param.plot_times=unique([0,param.Tend]);
% end
run('plot_HC.m');
run('plot_elefield.m');
