function plottingoutofplane
% plottingoutofplane.m (CLEAN + POSTER READY)
% - Robust column finding (works with weird headers)
% - Combined curves (S13/S23/S33) with edge points removed
% - Peak & mean magnitude bar charts (4 laminates)
% - Big clean text (~28 pt) and high-quality export (PNG 600 dpi + vector PDF)

clear; clc;

% outofplanedata2.xlsx is the later revision of the extraction; outofplanedata.xlsx
% is the earlier one and is kept alongside it.
file = fullfile(repo_root(), 'data', 'abaqus-extracted', 'outofplanedata2.xlsx');
T = readtable(file,'VariableNamingRule','preserve');

excludeEdges = true;   % exclude min/max x points when computing peak/mean
FS = 28;               % target font size for poster (approx 28 pt in PPT)

% Clean variable names (handles line breaks/spaces)
namesRaw = string(T.Properties.VariableNames);
namesClr = lower(regexprep(namesRaw, "\s+", " "));

findCol   = @(pat) find(contains(namesClr, lower(pat)), 1, 'first');
findMMleft= @(idx) find_mm_left(namesClr, idx);

% Find stress columns
idx_s13_1 = findCol("s13.1");  idx_s23_1 = findCol("s23.1");  idx_s33_1 = findCol("s33.1");  % QI dispersed
idx_s13_2 = findCol("s13.2");  idx_s23_2 = findCol("s23.2");  idx_s33_2 = findCol("s33.2");  % DD dispersed (split)
idx_s13_3 = findCol("s13.3");  idx_s23_3 = findCol("s23.3");  idx_s33_3 = findCol("s33.3");  % DD blocked
idx_s13_4 = findCol("s13.4");  idx_s23_4 = findCol("s23.4");  idx_s33_4 = findCol("s33.4");  % QI blocked

% X vectors
x_qid  = T{:, findMMleft(idx_s13_1)};
x_ddd1 = T{:, findMMleft(idx_s13_2)};  % DD disp x for S13
x_ddd2 = T{:, findMMleft(idx_s23_2)};  % DD disp x for S23/S33
x_ddb  = T{:, findMMleft(idx_s13_3)};
x_qib  = T{:, findMMleft(idx_s13_4)};

% Stress vectors
S13_qid = T{:, idx_s13_1}; S23_qid = T{:, idx_s23_1}; S33_qid = T{:, idx_s33_1};
S13_ddd = T{:, idx_s13_2}; S23_ddd = T{:, idx_s23_2}; S33_ddd = T{:, idx_s33_2};
S13_ddb = T{:, idx_s13_3}; S23_ddb = T{:, idx_s23_3}; S33_ddb = T{:, idx_s33_3};
S13_qib = T{:, idx_s13_4}; S23_qib = T{:, idx_s23_4}; S33_qib = T{:, idx_s33_4};

% ==========================
% A) Combined curves (magnitude) – CLEAN (edge points removed)
% ==========================
plotCombinedPoster(x_qid, abs(S13_qid), x_ddd1, abs(S13_ddd), x_ddb, abs(S13_ddb), x_qib, abs(S13_qib), ...
    '|S13| vs width', '|S13| (MPa)', 'S13_all_MAG', FS);

plotCombinedPoster(x_qid, abs(S23_qid), x_ddd2, abs(S23_ddd), x_ddb, abs(S23_ddb), x_qib, abs(S23_qib), ...
    '|S23| vs width', '|S23| (MPa)', 'S23_all_MAG', FS);

plotCombinedPoster(x_qid, abs(S33_qid), x_ddd2, abs(S33_ddd), x_ddb, abs(S33_ddb), x_qib, abs(S33_qib), ...
    '|S33| vs width', '|S33| (MPa)', 'S33_all_MAG', FS);

% ==========================
% B) Peak & mean magnitude summaries (4 laminates)
% ==========================
lamNames = {'QI disp','DD disp','DD blk','QI blk'};

[p1,m1] = peakMeanMag(x_qid,  S13_qid, excludeEdges);
[p2,m2] = peakMeanMag(x_ddd1, S13_ddd, excludeEdges);
[p3,m3] = peakMeanMag(x_ddb,  S13_ddb, excludeEdges);
[p4,m4] = peakMeanMag(x_qib,  S13_qib, excludeEdges);
barSummaryPoster([p1 p2 p3 p4], lamNames, 'Peak |S13| (MPa)', 'Peak_S13', FS);
barSummaryPoster([m1 m2 m3 m4], lamNames, 'Mean |S13| (MPa)', 'Mean_S13', FS);

[p1,m1] = peakMeanMag(x_qid,  S23_qid, excludeEdges);
[p2,m2] = peakMeanMag(x_ddd2, S23_ddd, excludeEdges);
[p3,m3] = peakMeanMag(x_ddb,  S23_ddb, excludeEdges);
[p4,m4] = peakMeanMag(x_qib,  S23_qib, excludeEdges);
barSummaryPoster([p1 p2 p3 p4], lamNames, 'Peak |S23| (MPa)', 'Peak_S23', FS);
barSummaryPoster([m1 m2 m3 m4], lamNames, 'Mean |S23| (MPa)', 'Mean_S23', FS);

[p1,m1] = peakMeanMag(x_qid,  S33_qid, excludeEdges);
[p2,m2] = peakMeanMag(x_ddd2, S33_ddd, excludeEdges);
[p3,m3] = peakMeanMag(x_ddb,  S33_ddb, excludeEdges);
[p4,m4] = peakMeanMag(x_qib,  S33_qib, excludeEdges);
barSummaryPoster([p1 p2 p3 p4], lamNames, 'Peak |S33| (MPa)', 'Peak_S33', FS);
barSummaryPoster([m1 m2 m3 m4], lamNames, 'Mean |S33| (MPa)', 'Mean_S33', FS);

disp("Done. Exported PNG (600 dpi) + PDF (vector) for each figure.");
end

% ===================== helper functions =====================

function mmIdx = find_mm_left(namesClr, idxStress)
mmIdx = idxStress - 1;
while mmIdx >= 1 && ~contains(namesClr(mmIdx), "mm")
    mmIdx = mmIdx - 1;
end
if mmIdx < 1
    error("Could not find an 'mm' column to the left of stress column index %d.", idxStress);
end
end

function [p,m] = peakMeanMag(x,y,excludeEdges)
if excludeEdges
    xmin = min(x); xmax = max(x);
    mask = (x > xmin) & (x < xmax);
else
    mask = true(size(x));
end
yy = abs(y(mask));
p = max(yy);
m = mean(yy);
end

function plotCombinedPoster(x1,y1,x2,y2,x3,y3,x4,y4,~,ylab,baseName,FS)
% Remove edge points from each curve for clean visibility
[x1,y1] = dropEdgePoints(x1,y1);
[x2,y2] = dropEdgePoints(x2,y2);
[x3,y3] = dropEdgePoints(x3,y3);
[x4,y4] = dropEdgePoints(x4,y4);

% Poster colors: QI=grey, DD=Bristol red; dispersed=solid, blocked=dashed
bristolRed = [176 28 46]/255;
darkGrey   = [60 60 60]/255;

figure('Color','w'); hold on; grid on; box on;

plot(x1,y1,'-','Color',darkGrey,   'LineWidth',3, 'DisplayName','QI dispersed');
plot(x2,y2,'-','Color',bristolRed, 'LineWidth',3, 'DisplayName','DD dispersed');
plot(x3,y3,'--','Color',bristolRed,'LineWidth',3, 'DisplayName','DD blocked');
plot(x4,y4,'--','Color',darkGrey,  'LineWidth',3, 'DisplayName','QI blocked');

xlabel('Distance across width (mm)','FontSize',FS);
ylabel(ylab,'FontSize',FS);

ax = gca; ax.FontSize = FS;

lgd = legend('Location','northwest');
lgd.Box = 'off';
lgd.FontSize = FS;

% No title (poster cleaner)

exportgraphics(gcf,[baseName '.png'],'Resolution',600);
exportgraphics(gcf,[baseName '.pdf'],'ContentType','vector');
end

function barSummaryPoster(vals,names,ylab,baseName,FS)
bristolRed = [176 28 46]/255;
darkGrey   = [60 60 60]/255;
midGrey    = [130 130 130]/255;

figure('Color','w');
b = bar(vals); grid on; box on
b.CData = [darkGrey; bristolRed; midGrey; darkGrey];

set(gca,'XTickLabel',names,'FontSize',FS);
xtickangle(15);
ylabel(ylab,'FontSize',FS);

for i = 1:numel(vals)
    text(i, vals(i), sprintf('%.3g', vals(i)), ...
        'HorizontalAlignment','center','VerticalAlignment','bottom','FontSize',FS);
end
ylim([0, max(vals)*1.25 + eps])

exportgraphics(gcf,[baseName '.png'],'Resolution',600);
exportgraphics(gcf,[baseName '.pdf'],'ContentType','vector');
end

function [xOut,yOut] = dropEdgePoints(xIn,yIn)
[~,iMin] = min(xIn);
[~,iMax] = max(xIn);
keep = true(size(xIn));
keep([iMin iMax]) = false;
xOut = xIn(keep);
yOut = yIn(keep);
end