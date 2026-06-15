close all;
clear all;

param.folderName = 'data/Fig4b';

if ~isfolder(param.folderName)
    mkdir(param.folderName);
end

data = load("data/Fig4/out1.dat");
data2 = load("data/Fig3/out1.dat");

%% --- Plot ---
figure(1); clf;

linestyles = {'-','--',':'};

% % ---- H ----
subplot(1,1,1); hold on;
xlabel('$t$','FontSize',16,'Interpreter','latex');
set(gca,'FontSize',14,'TickLabelInterpreter','latex');
plot(data(:,1), data(:,4)+0.5, 'r--','LineWidth',2); hold on;
plot(data(:,1), data(:,5)-0.5, 'b--','LineWidth',2); hold on;

plot(data2(:,1), data2(:,4)+0.5, 'r-','LineWidth',2); 
plot(data2(:,1), data2(:,5)-0.5, 'b-','LineWidth',2); hold on;


legend(["$\Delta a$, $c = 0$", "$\Delta b$, $c = 0$", ...
    "$\Delta a$, with $c$", "$\Delta b$, with $c$"],...
    'Interpreter','latex','Location','best')
labels = {'$t=0$','$t=0.5$','$t=1$'};

xlim([0,1]);
ylim([-0.4,0.2]);
box on;



%% --- Save ---
set(gcf,'Color','w');
set(gcf,'Units','inches','Position',[1 1 5 3]);

exportgraphics(gcf,fullfile(param.folderName,'xa_xb_t_c_comparison.pdf'),'ContentType','vector');

