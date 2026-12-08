close all;
clearvars -except driver_Tend;

suffix='';
if exist('driver_Tend','var') && ~isempty(driver_Tend) && driver_Tend~=1
    suffix=sprintf('_T%g',driver_Tend);
end
param.folderName = ['data/Fig4b' suffix];

if ~isfolder(param.folderName)
    mkdir(param.folderName);
end

clean = load(fullfile('data',['Fig4a' suffix],'evolution.mat'),'param');
charged = load(fullfile('data',['Fig3' suffix],'evolution.mat'),'param');
assert(clean.param.voltage_delta == charged.param.voltage_delta, ...
    'Fig3 and Fig4a must use the same voltage_delta.');
assert(clean.param.ubottom == charged.param.ubottom, ...
    'Fig3 and Fig4a must use the same ubottom.');
data = load(fullfile('data',['Fig4a' suffix],'out1.dat'));
data2 = load(fullfile('data',['Fig3' suffix],'out1.dat'));

%% --- Plot ---
figure(1); clf;

linestyles = {'-','--',':'};

% % ---- H ----
subplot(1,1,1); hold on;
xlabel('$t$','FontSize',16,'Interpreter','latex');
set(gca,'FontSize',14,'TickLabelInterpreter','latex');
plot(data(:,1), data(:,4)-data(1,4), 'r--','LineWidth',2); hold on;
plot(data(:,1), data(:,5)-data(1,5), 'b--','LineWidth',2); hold on;

plot(data2(:,1), data2(:,4)-data2(1,4), 'r-','LineWidth',2); 
plot(data2(:,1), data2(:,5)-data2(1,5), 'b-','LineWidth',2); hold on;


legend(["$\Delta a$, $c = 0$", "$\Delta b$, $c = 0$", ...
    "$\Delta a$, with $c$", "$\Delta b$, with $c$"],...
    'Interpreter','latex','Location','best')
labels = {'$t=0$','$t=0.5$','$t=1$'};

xlim([0,clean.param.Tend]);
ylim([-0.4,0.2]);
% title(sprintf('Transition width $\\delta=%g$',clean.param.voltage_delta),'Interpreter','latex');
box on;



%% --- Save ---
set(gcf,'Color','w');
set(gcf,'Units','inches','Position',[1 1 5 3]);

exportgraphics(gcf,fullfile(param.folderName,'xa_xb_t_c_comparison.pdf'),'ContentType','vector');

