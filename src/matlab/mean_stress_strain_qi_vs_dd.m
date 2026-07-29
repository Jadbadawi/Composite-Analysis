clear; clc; close all;

%% ---------------- SETTINGS ----------------
file_qi = 'mean_stress_curve_dispersed_qi.xlsx';
file_dd = 'mean_stress_curve_dispersed_dd.xlsx';

label_qi = 'QI mean';
label_dd = 'DD mean';

output_png = 'QI_vs_DD_Mean_Stress_Strain_Poster.png';
output_pdf = 'QI_vs_DD_Mean_Stress_Strain_Poster.pdf';
output_fig = 'QI_vs_DD_Mean_Stress_Strain_Poster.fig';

%% ---------------- PATHS ----------------
% Inputs come from data/tensile-tests/, figures are written to
% results/figures/tensile/, both resolved from the repository root.
dataFolder   = fullfile(repo_root(), 'data', 'tensile-tests');
outputFolder = fullfile(repo_root(), 'results', 'figures', 'tensile');
if ~isfolder(outputFolder)
    mkdir(outputFolder);
end

path_qi = fullfile(dataFolder, file_qi);
path_dd = fullfile(dataFolder, file_dd);

if ~isfile(path_qi)
    error('Could not find file: %s', path_qi);
end

if ~isfile(path_dd)
    error('Could not find file: %s', path_dd);
end

%% ---------------- READ EXCEL FILES ----------------
T_qi = readtable(path_qi);
T_dd = readtable(path_dd);

requiredVars = {'Strain_percent','MeanStress_MPa','StdStress_MPa'};

for i = 1:numel(requiredVars)
    if ~ismember(requiredVars{i}, T_qi.Properties.VariableNames)
        error('File %s is missing column: %s', file_qi, requiredVars{i});
    end
    if ~ismember(requiredVars{i}, T_dd.Properties.VariableNames)
        error('File %s is missing column: %s', file_dd, requiredVars{i});
    end
end

%% ---------------- EXTRACT DATA ----------------
x_qi = T_qi.Strain_percent;
y_qi = T_qi.MeanStress_MPa;
s_qi = T_qi.StdStress_MPa;

x_dd = T_dd.Strain_percent;
y_dd = T_dd.MeanStress_MPa;
s_dd = T_dd.StdStress_MPa;

%% ---------------- CLEAN / SORT ----------------
valid_qi = isfinite(x_qi) & isfinite(y_qi) & isfinite(s_qi);
x_qi = x_qi(valid_qi);
y_qi = y_qi(valid_qi);
s_qi = s_qi(valid_qi);

valid_dd = isfinite(x_dd) & isfinite(y_dd) & isfinite(s_dd);
x_dd = x_dd(valid_dd);
y_dd = y_dd(valid_dd);
s_dd = s_dd(valid_dd);

[x_qi, idx_qi] = sort(x_qi);
y_qi = y_qi(idx_qi);
s_qi = s_qi(idx_qi);

[x_dd, idx_dd] = sort(x_dd);
y_dd = y_dd(idx_dd);
s_dd = s_dd(idx_dd);

%% ---------------- COLORS ----------------
col_qi = [0 0.4470 0.7410];
col_dd = [0.8500 0.3250 0.0980];

fill_qi = [0.65 0.82 0.95];
fill_dd = [0.95 0.75 0.65];

%% ---------------- MAKE FIGURE ----------------
fig = figure( ...
    'Name','Comparison of Mean Stress-Strain Curves', ...
    'Color','w', ...
    'Units','pixels', ...
    'Position',[100 100 1200 760]);

ax = axes(fig);
hold(ax,'on');

%% ---------------- SHADED STD BANDS ----------------
% QI shaded region
if ~isempty(x_qi)
    xFill_qi = [x_qi; flipud(x_qi)];
    yFill_qi = [y_qi - s_qi; flipud(y_qi + s_qi)];

    fill(ax, xFill_qi, yFill_qi, fill_qi, ...
        'EdgeColor', 'none', ...
        'FaceAlpha', 0.18, ...
        'HandleVisibility', 'off');
end

% DD shaded region
if ~isempty(x_dd)
    xFill_dd = [x_dd; flipud(x_dd)];
    yFill_dd = [y_dd - s_dd; flipud(y_dd + s_dd)];

    fill(ax, xFill_dd, yFill_dd, fill_dd, ...
        'EdgeColor', 'none', ...
        'FaceAlpha', 0.18, ...
        'HandleVisibility', 'off');
end

%% ---------------- MEAN CURVES ----------------
p1 = plot(ax, x_qi, y_qi, '-', ...
    'LineWidth', 4.0, ...
    'Color', col_qi, ...
    'DisplayName', label_qi);

p2 = plot(ax, x_dd, y_dd, '-', ...
    'LineWidth', 4.0, ...
    'Color', col_dd, ...
    'DisplayName', label_dd);

%% ---------------- OPTIONAL PEAK MARKERS ----------------
[~, idxPeak_qi] = max(y_qi);
[~, idxPeak_dd] = max(y_dd);

plot(ax, x_qi(idxPeak_qi), y_qi(idxPeak_qi), 'o', ...
    'MarkerSize', 8, ...
    'MarkerFaceColor', col_qi, ...
    'MarkerEdgeColor', 'w', ...
    'HandleVisibility', 'off');

plot(ax, x_dd(idxPeak_dd), y_dd(idxPeak_dd), 'o', ...
    'MarkerSize', 8, ...
    'MarkerFaceColor', col_dd, ...
    'MarkerEdgeColor', 'w', ...
    'HandleVisibility', 'off');

%% ---------------- FORMATTING ----------------
xlabel(ax, 'Strain, %', ...
    'FontName','Arial', ...
    'FontSize', 20, ...
    'FontWeight','bold');

ylabel(ax, 'Stress, MPa', ...
    'FontName','Arial', ...
    'FontSize', 20, ...
    'FontWeight','bold');

ax.FontName = 'Arial';
ax.FontSize = 16;
ax.LineWidth = 1.6;
ax.XColor = [0.1 0.1 0.1];
ax.YColor = [0.1 0.1 0.1];
ax.TickDir = 'out';
ax.TickLength = [0.012 0.012];
ax.Layer = 'top';

grid(ax,'on');
box(ax,'off');

ax.GridColor = [0.82 0.82 0.82];
ax.GridAlpha = 0.35;
ax.MinorGridAlpha = 0.18;
ax.XMinorGrid = 'off';
ax.YMinorGrid = 'off';

xlim(ax,[0 inf]);
ylim(ax,[0 inf]);

% Slight padding for nicer poster appearance
xL = xlim(ax);
yL = ylim(ax);
xlim(ax,[0 xL(2)*1.02]);
ylim(ax,[0 yL(2)*1.04]);

%% ---------------- LEGEND ----------------
lgd = legend(ax, [p1 p2], ...
    'Location','northoutside', ...
    'Orientation','horizontal', ...
    'Box','off', ...
    'FontName','Arial', ...
    'FontSize',16);

lgd.ItemTokenSize = [32 14];

%% ---------------- FINAL LAYOUT ----------------
set(ax, 'Position', [0.11 0.12 0.84 0.75]);

hold(ax,'off');
drawnow;

%% ---------------- SAVE ----------------
savefig(fig, fullfile(outputFolder, output_fig));

exportgraphics(fig, fullfile(outputFolder, output_png), ...
    'Resolution', 600, ...
    'BackgroundColor', 'white');

exportgraphics(fig, fullfile(outputFolder, output_pdf), ...
    'ContentType', 'vector', ...
    'BackgroundColor', 'white');

fprintf('\nFigure saved as:\n%s\n', fullfile(outputFolder, output_png));
fprintf('PDF saved as:\n%s\n', fullfile(outputFolder, output_pdf));
fprintf('MATLAB figure saved as:\n%s\n', fullfile(outputFolder, output_fig));