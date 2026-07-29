% free_edge_signed_stress.m
% Free-edge interlaminar stresses across the coupon width, plotted SIGNED (no abs),
% with trapezoidal integration of signed S33 printed to the console.
%
% Input:  data/abaqus-extracted/free_edge_path_stresses.xlsx
% Note:   the x sampling positions below are hard-coded to match that extraction.
%         If the path is re-extracted in Abaqus, xpts must be updated to match.

clear; clc; close all;

file = fullfile(repo_root(), 'data', 'abaqus-extracted', 'free_edge_path_stresses.xlsx');
sheetName = 'Sheet1';
FS = 12;

A = readmatrix(file, 'Sheet', sheetName);

% Latest x-points from your current tables
xpts = [0.00 0.15 0.35 0.60 0.90 1.30 1.90 2.90 4.40 6.40 ...
        9.60 11.60 13.10 14.10 14.70 15.10 15.40 15.65 15.85 16.00]';

% =========================
% READ DATA
% =========================

% QI dispersed: cols 1:7
qid.point    = xpts;
qid.s13_def  = A(1:numel(xpts),2);
qid.s13_unde = A(1:numel(xpts),3);
qid.s23_def  = A(1:numel(xpts),4);
qid.s23_unde = A(1:numel(xpts),5);
qid.s33_def  = A(1:numel(xpts),6);
qid.s33_unde = A(1:numel(xpts),7);

% QI blocked: cols 9:15
qib.point    = xpts;
qib.s13_def  = A(1:numel(xpts),10);
qib.s13_unde = A(1:numel(xpts),11);
qib.s23_def  = A(1:numel(xpts),12);
qib.s23_unde = A(1:numel(xpts),13);
qib.s33_def  = A(1:numel(xpts),14);
qib.s33_unde = A(1:numel(xpts),15);

% DD dispersed: cols 17:23
ddd.point    = xpts;
ddd.s13_def  = A(1:numel(xpts),18);
ddd.s13_unde = A(1:numel(xpts),19);
ddd.s23_def  = A(1:numel(xpts),20);
ddd.s23_unde = A(1:numel(xpts),21);
ddd.s33_def  = A(1:numel(xpts),22);
ddd.s33_unde = A(1:numel(xpts),23);

% DD blocked: cols 25:31
ddb.point    = xpts;
ddb.s13_def  = A(1:numel(xpts),26);
ddb.s13_unde = A(1:numel(xpts),27);
ddb.s23_def  = A(1:numel(xpts),28);
ddb.s23_unde = A(1:numel(xpts),29);
ddb.s33_def  = A(1:numel(xpts),30);
ddb.s33_unde = A(1:numel(xpts),31);

lamNames = {'QI dispersed','DD dispersed','DD blocked','QI blocked'};

%% =========================
% TRAPEZOIDAL INTEGRATION OF SIGNED S33
% =========================
trap_qid_def  = trapz(qid.point, qid.s33_def);
trap_qid_unde = trapz(qid.point, qid.s33_unde);

trap_qib_def  = trapz(qib.point, qib.s33_def);
trap_qib_unde = trapz(qib.point, qib.s33_unde);

trap_ddd_def  = trapz(ddd.point, ddd.s33_def);
trap_ddd_unde = trapz(ddd.point, ddd.s33_unde);

trap_ddb_def  = trapz(ddb.point, ddb.s33_def);
trap_ddb_unde = trapz(ddb.point, ddb.s33_unde);

fprintf('\nTrapezoidal integration of signed S33 across width (units: MPa*mm)\n');
fprintf('QI dispersed : def = %+12.6f, unde = %+12.6f\n', trap_qid_def, trap_qid_unde);
fprintf('QI blocked   : def = %+12.6f, unde = %+12.6f\n', trap_qib_def, trap_qib_unde);
fprintf('DD dispersed : def = %+12.6f, unde = %+12.6f\n', trap_ddd_def, trap_ddd_unde);
fprintf('DD blocked   : def = %+12.6f, unde = %+12.6f\n', trap_ddb_def, trap_ddb_unde);

%% =========================
% A) FULL UNDEFORMED PLOTS (SIGNED)
% =========================
plotActualPoints( ...
    qid.point, qid.s13_unde, ...
    ddd.point, ddd.s13_unde, ...
    ddb.point, ddb.s13_unde, ...
    qib.point, qib.s13_unde, ...
    'Distance across width (mm)', 'S_{13} Undeformed (MPa)', FS);

plotActualPoints( ...
    qid.point, qid.s23_unde, ...
    ddd.point, ddd.s23_unde, ...
    ddb.point, ddb.s23_unde, ...
    qib.point, qib.s23_unde, ...
    'Distance across width (mm)', 'S_{23} Undeformed (MPa)', FS);

plotActualPoints( ...
    qid.point, qid.s33_unde, ...
    ddd.point, ddd.s33_unde, ...
    ddb.point, ddb.s33_unde, ...
    qib.point, qib.s33_unde, ...
    'Distance across width (mm)', 'S_{33} Undeformed (MPa)', FS);

%% =========================
% B) FIRST-POINT BAR CHART (SIGNED)
% =========================
edgeUnde = [
    firstPointValue(qid.s13_unde), firstPointValue(qid.s23_unde), firstPointValue(qid.s33_unde);
    firstPointValue(ddd.s13_unde), firstPointValue(ddd.s23_unde), firstPointValue(ddd.s33_unde);
    firstPointValue(ddb.s13_unde), firstPointValue(ddb.s23_unde), firstPointValue(ddb.s33_unde);
    firstPointValue(qib.s13_unde), firstPointValue(qib.s23_unde), firstPointValue(qib.s33_unde)
];

groupedBarStressPoster(edgeUnde, lamNames, {'S13','S23','S33'}, ...
    'First-point Interlaminar Stress Undeformed (MPa)', FS);

%% =========================
% C) EXTRA FIGURE 1
% DD dispersed vs QI dispersed
% DD blocked   vs QI blocked
% =========================
fig1 = figure('Color','w','Position',[100 100 1100 760]);
tiledlayout(2,3,'TileSpacing','loose','Padding','compact');

compareTwo(qid.point, qid.s13_unde, ddd.point, ddd.s13_unde, ...
    'QI dispersed', 'DD dispersed', 'S_{13} (MPa)', FS, 1);

compareTwo(qid.point, qid.s23_unde, ddd.point, ddd.s23_unde, ...
    'QI dispersed', 'DD dispersed', 'S_{23} (MPa)', FS, 1);

compareTwo(qid.point, qid.s33_unde, ddd.point, ddd.s33_unde, ...
    'QI dispersed', 'DD dispersed', 'S_{33} (MPa)', FS, 1);

compareTwo(qib.point, qib.s13_unde, ddb.point, ddb.s13_unde, ...
    'QI blocked', 'DD blocked', 'S_{13} (MPa)', FS, 1);

compareTwo(qib.point, qib.s23_unde, ddb.point, ddb.s23_unde, ...
    'QI blocked', 'DD blocked', 'S_{23} (MPa)', FS, 1);

compareTwo(qib.point, qib.s33_unde, ddb.point, ddb.s33_unde, ...
    'QI blocked', 'DD blocked', 'S_{33} (MPa)', FS, 1);

exportgraphics(fig1,'FEA_QI_vs_DD_by_stacking_style_signed.png','Resolution',600);

%% =========================
% D) EXTRA FIGURE 2
% DD dispersed vs DD blocked
% QI dispersed vs QI blocked
% =========================
fig2 = figure('Color','w','Position',[120 120 1100 760]);
tiledlayout(2,3,'TileSpacing','loose','Padding','compact');

compareTwo(ddd.point, ddd.s13_unde, ddb.point, ddb.s13_unde, ...
    'DD dispersed', 'DD blocked', 'S_{13} (MPa)', FS, 0);

compareTwo(ddd.point, ddd.s23_unde, ddb.point, ddb.s23_unde, ...
    'DD dispersed', 'DD blocked', 'S_{23} (MPa)', FS, 0);

compareTwo(ddd.point, ddd.s33_unde, ddb.point, ddb.s33_unde, ...
    'DD dispersed', 'DD blocked', 'S_{33} (MPa)', FS, 0);

compareTwo(qid.point, qid.s13_unde, qib.point, qib.s13_unde, ...
    'QI dispersed', 'QI blocked', 'S_{13} (MPa)', FS, 0);

compareTwo(qid.point, qid.s23_unde, qib.point, qib.s23_unde, ...
    'QI dispersed', 'QI blocked', 'S_{23} (MPa)', FS, 0);

compareTwo(qid.point, qid.s33_unde, qib.point, qib.s33_unde, ...
    'QI dispersed', 'QI blocked', 'S_{33} (MPa)', FS, 0);

exportgraphics(fig2,'FEA_blocked_vs_dispersed_by_family_signed.png','Resolution',600);

disp('Done. Exported the two 2x3 comparison figures as full PNG files with no titles.');

%% ===================== helper functions =====================

function v = firstPointValue(y)
    v = y(1);
end

function plotActualPoints(x1,y1,x2,y2,x3,y3,x4,y4,xlab,ylab,FS)

    bristolRed = [176 28 46]/255;
    darkGrey   = [70 70 70]/255;

    figure('Color','w','Position',[100 100 760 520]);
    hold on; grid on; box on;

    plot(x1,y1,'-o','Color',darkGrey,   'LineWidth',1.8, 'MarkerSize',4, 'DisplayName','QI dispersed');
    plot(x2,y2,'-o','Color',bristolRed, 'LineWidth',1.8, 'MarkerSize',4, 'DisplayName','DD dispersed');
    plot(x3,y3,'--s','Color',bristolRed,'LineWidth',1.8, 'MarkerSize',4, 'DisplayName','DD blocked');
    plot(x4,y4,'--s','Color',darkGrey,  'LineWidth',1.8, 'MarkerSize',4, 'DisplayName','QI blocked');

    xlabel(xlab,'FontSize',FS,'FontWeight','bold');
    ylabel(ylab,'FontSize',FS,'FontWeight','bold');

    ax = gca;
    ax.FontSize = FS;
    ax.LineWidth = 1.1;
    ax.TickDir = 'out';

    lgd = legend('Location','best');
    lgd.Box = 'off';
    lgd.FontSize = FS-1;
end

function compareTwo(x1,y1,x2,y2,name1,name2,ylab,FS,useGreyRed)
    nexttile;
    hold on; grid on; box on;

    bristolRed = [176 28 46]/255;
    darkGrey   = [70 70 70]/255;
    blueCol    = [0.20 0.45 0.80];
    orangeCol  = [0.90 0.45 0.10];

    if useGreyRed == 1
        c1 = darkGrey;
        c2 = bristolRed;
    else
        c1 = blueCol;
        c2 = orangeCol;
    end

    plot(x1,y1,'-o','Color',c1,'LineWidth',1.8,'MarkerSize',4,'DisplayName',name1);
    plot(x2,y2,'--s','Color',c2,'LineWidth',1.8,'MarkerSize',4,'DisplayName',name2);

    xlabel('Distance across width (mm)','FontSize',FS,'FontWeight','bold');
    ylabel(ylab,'FontSize',FS,'FontWeight','bold');

    ax = gca;
    ax.FontSize = FS-1;
    ax.LineWidth = 1.0;
    ax.TickDir = 'out';

    lgd = legend('Location','best');
    lgd.Box = 'off';
    lgd.FontSize = FS-2;
end

function groupedBarStressPoster(vals,names,legendNames,ylab,FS)
    figure('Color','w','Position',[120 120 820 520]);
    b = bar(vals,'grouped');
    hold on; grid on; box on;

    b(1).FaceColor = [70 70 70]/255;
    b(2).FaceColor = [150 150 150]/255;
    b(3).FaceColor = [176 28 46]/255;

    for k = 1:numel(b)
        b(k).EdgeColor = 'none';
    end

    set(gca,'XTickLabel',names,'FontSize',FS);
    xtickangle(15);
    ylabel(ylab,'FontSize',FS,'FontWeight','bold');

    ax = gca;
    ax.LineWidth = 1.1;
    ax.TickDir = 'out';

    lgd = legend(legendNames,'Location','best');
    lgd.Box = 'off';
    lgd.FontSize = FS-1;

    for k = 1:numel(b)
        xEnd = b(k).XEndPoints;
        yEnd = b(k).YEndPoints;
        labels = arrayfun(@(v) sprintf('%+.2f',v), b(k).YData, 'UniformOutput', false);
        text(xEnd, yEnd, labels, ...
            'HorizontalAlignment','center', ...
            'VerticalAlignment','bottom', ...
            'FontSize', FS-2);
    end

    yMin = min(vals(:));
    yMax = max(vals(:));
    pad = 0.12*(yMax - yMin + eps);
    ylim([yMin-pad, yMax+pad]);
end