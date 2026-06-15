% Visualization for the electrostatic potential phi

close all; 

init_ele_out = fullfile(param.folderName,'init_ele.mat');
final_ele_out = fullfile(param.folderName,'final_ele.mat');

filename_figure = fullfile(param.folderName, 'phi_init_final.pdf');


figure(101); clf;
set(gcf,'Color','w');
set(gcf,'Units','inches','Position',[1 1 6 6]);

%% Initial electric field

load(init_ele_out,"param","U","hvec");

x = (0:param.NN-1)*param.dx + param.X_left;
z = linspace(0,param.Htop,param.Ny);
[XX,ZZ] = meshgrid(x,z);

ax1 = subplot(2,1,1); hold on;

contourf(XX,ZZ,U,15,'LineWidth',1.2);
clim([0 1]);

plot(x,hvec,'k','LineWidth',2);

xlabel('$x$','FontSize',16,'Interpreter','latex');
ylabel('$z$','FontSize',16,'Rotation',0,'Interpreter','latex');
title('$t=0$: electric potential $\phi$','FontSize',18,'Interpreter','latex');

set(gca,'FontSize',14,'LineWidth',1.2,'TickLabelInterpreter','latex');

axis equal;
xlim([-1 1]);
box on;

%% Final electric field
load(final_ele_out,"param","U","hvec");

x = (0:param.NN-1)*param.dx + param.X_left;
z = linspace(0,param.Htop,param.Ny);
[XX,ZZ] = meshgrid(x,z);

ax2 = subplot(2,1,2); hold on;

contourf(XX,ZZ,U,15,'LineWidth',1.2);
clim([0 1]);

plot(x,hvec,'k','LineWidth',2);

xlabel('$x$','FontSize',16,'Interpreter','latex');
ylabel('$z$','FontSize',16,'Rotation',0,'Interpreter','latex');
title('$t=1$: electric potential $\phi$','FontSize',18,'Interpreter','latex');

set(gca,'FontSize',14,'LineWidth',1.2,'TickLabelInterpreter','latex');

axis equal;
xlim([-1 1]);
box on;

%% --- Adjust axes to make room for shared colorbar ---
pos1 = get(ax1,'Position');
pos2 = get(ax2,'Position');

pos1(3) = pos1(3)*0.85;
pos2(3) = pos2(3)*0.85;

set(ax1,'Position',pos1);
set(ax2,'Position',pos2);

%% --- Shared colorbar ---
cb = colorbar('Position',[0.88 0.11 0.03 0.78]);  % [left bottom width height]
cb.FontSize = 14;
cb.Label.FontSize = 16;

%% Save
exportgraphics(gcf,filename_figure,'ContentType','vector');