% visualization for the surfactant concentration C and height function H


filename = fullfile(param.folderName, 'out.dat');
filename_figure = fullfile(param.folderName, 'HC_selected_times.pdf');
set(gcf,'Color','w','Units','inches','Position',[1 1 6 6]);

%% --- Load snapshots ---
fid = fopen(filename,'r');
if fid < 0
    error('Cannot open %s', filename);
end

snapshots = {};
block = [];

while ~feof(fid)
    line = strtrim(fgetl(fid));

    if isempty(line)
        if ~isempty(block)
            snapshots{end+1} = block; 
            block = [];
        end
    else
        vals = sscanf(line,'%f');
        if numel(vals) == 7
            block = [block; vals']; 
        end
    end
end

if ~isempty(block)
    snapshots{end+1} = block;
end

fclose(fid);

nsnap = numel(snapshots);

%% --- Extract times ---
times = zeros(nsnap,1);
for k = 1:nsnap
    times(k) = snapshots{k}(1,7);
end

% target_times = [0, 0.25, 0.5, 1];
target_times = [0, 0.1,0.2, 1];
if isfield(param,'plot_times'), target_times=param.plot_times; end
idx = zeros(size(target_times));

for j = 1:length(target_times)
    [~, idx(j)] = min(abs(times - target_times(j)));
end

%% --- Plot ---
figure(1); clf;
set(gcf,'Color','w','Units','inches','Position',[1 1 6 6]);
layout_HC= tiledlayout(2,1,'TileSpacing','compact','Padding','compact');
axes_HC = gobjects(2,1);


linestyles = {'k:', 'm--', 'b-.', 'r-'};
colors = lines(numel(idx));

% ---- H ----
% axes(axes_HC(1)); 
axes_HC(1) = nexttile(layout_HC,1);
hold on;
xlabel('$x$','FontSize',16,'Interpreter','latex');
ylabel('$h$','FontSize',16,'Rotation',0,'Interpreter','latex');
set(gca,'FontSize',14,'TickLabelInterpreter','latex');
axis equal;
xlim([-1,1]);
ylim([0,1]);
box on;

% ---- C ----
% axes(axes_HC(2)); 
axes_HC(2) = nexttile(layout_HC,2);
hold on;
xlabel('$x$','FontSize',16,'Interpreter','latex');
ylabel('$c$','FontSize',16,'Rotation',0,'Interpreter','latex');
set(gca,'FontSize',14,'TickLabelInterpreter','latex');
axis equal;
xlim([-1,1]);
ylim(C_ylim);
yticks(C_yticks);
box on;

hH = gobjects(numel(idx),1);
hC = gobjects(numel(idx),1);


for j = 1:numel(idx)
    data = snapshots{idx(j)};
    x = data(:,1);
    H = data(:,2);
    C = data(:,3);

    dx = x(2)-x(1);

    axes(axes_HC(1));
    hH(j) = plot(x,H,linestyles{j},'LineWidth',2);

    axes(axes_HC(2));
    hC(j) = plot(x,C,linestyles{j},'LineWidth',2);

end

%% --- Legends ---
labels = arrayfun(@(t) sprintf('$t=%g$',t),times(idx),'UniformOutput',false);

axes(axes_HC(1));
legend(hH,labels,'Interpreter','latex','Location','best');

axes(axes_HC(2));
legend(hC,labels,'Interpreter','latex','Location','best');

%% --- Save ---
set(gcf,'Color','w');
set(gcf,'Units','inches','Position',[1 1 6 6]);

exportgraphics(gcf,filename_figure,'ContentType','vector');

