% Original contour layout, using the saved body-fitted FEM electric solution.
files = {'initial_fem.mat','final_fem.mat'};
figure(101); clf;
set(gcf,'Color','w','Units','inches','Position',[1 1 6 6]);
layout_phi = tiledlayout(2,1,'TileSpacing','compact','Padding','compact');
axes_phi = gobjects(2,1);
for k = 1:2
    saved = load(fullfile(param.folderName,files{k}),'fem');
    f = saved.fem;
    % Sampling is for contours only; evolution and TM use the native FEM data.
    [XX,ZZ,Uplot] = fem_contour_grid(f,401,201);
    axes_phi(k) = nexttile(layout_phi,k); hold on;
    contourf(XX,ZZ,Uplot,15,'LineWidth',1.2);
    % clim([0 2]); % default comparison scale
    clim([0 param.ubottom]); % 
    plot(f.surface_x,f.surface_height,'k','LineWidth',2);
    xlabel('$x$','FontSize',16,'Interpreter','latex');
    ylabel('$z$','FontSize',16,'Rotation',0,'Interpreter','latex');
    title(sprintf('$t=%g$: electric potential $\\phi$',f.time), ...
        'FontSize',18,'Interpreter','latex');
    set(gca,'FontSize',14,'LineWidth',1.2,'TickLabelInterpreter','latex');
    axis equal;
    xlim([min(f.points(:,1)),max(f.points(:,1))]);
    ylim([0 f.p.Htop]);
    box on;
end
% Single shared colorbar managed by the tiled layout.
cb = colorbar(axes_phi(2));
cb.Layout.Tile = 'east';
cb.FontSize = 14;
cb.Label.FontSize = 16;
exportgraphics(gcf,fullfile(param.folderName,'phi_init_final.pdf'), ...
    'ContentType','vector');
