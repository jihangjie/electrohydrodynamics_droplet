% visualization for the surfactant concentration C and height function H


filename = fullfile(param.folderName, 'out.dat');
filename_figure = fullfile(param.folderName, 'HC_selected_times.pdf');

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

target_times = [0, 0.5, 1];
idx = zeros(size(target_times));

for j = 1:length(target_times)
    [~, idx(j)] = min(abs(times - target_times(j)));
end

%% --- Plot ---
figure(1); clf;

linestyles = {'-','--',':'};

% ---- H ----
subplot(2,1,1); hold on;
xlabel('$x$','FontSize',16,'Interpreter','latex');
ylabel('$h$','FontSize',16,'Rotation',0,'Interpreter','latex');
set(gca,'FontSize',14,'TickLabelInterpreter','latex');
xlim([-1,1]);
ylim([0,1]);
box on;

% ---- C ----
subplot(2,1,2); hold on;
xlabel('$x$','FontSize',16,'Interpreter','latex');
ylabel('$c$','FontSize',16,'Rotation',0,'Interpreter','latex');
set(gca,'FontSize',14,'TickLabelInterpreter','latex');
xlim([-1,1]);
ylim(C_ylim);
yticks(C_yticks);
box on;

hH = gobjects(3,1);
hC = gobjects(3,1);


for j = 1:3
    data = snapshots{idx(j)};
    x = data(:,1);
    H = data(:,2);
    C = data(:,3);

    dx = x(2)-x(1);

    subplot(2,1,1);
    hH(j) = plot(x,H,'k','LineWidth',2,'LineStyle',linestyles{j});

    subplot(2,1,2);
    hC(j) = plot(x,C,'k','LineWidth',2,'LineStyle',linestyles{j});

end

%% --- Legends ---
labels = {'$t=0$','$t=0.5$','$t=1$'};

subplot(2,1,1);
legend(hH,labels,'Interpreter','latex','Location','best');

subplot(2,1,2);
legend(hC,labels,'Interpreter','latex','Location','best');

%% --- Save ---
set(gcf,'Color','w');
set(gcf,'Units','inches','Position',[1 1 6 6]);

exportgraphics(gcf,filename_figure,'ContentType','vector');
