clear; clc; close all;



%% ===================== INPUT DATA =====================

% ---------------- DISPERSED: ALL ----------------

% Strain (%) from your critical ply table
QI_disp_strain = 1.4245;
DD_disp_strain = 1.1550;

% Experimental stress (MPa)
QI_disp_stress = [474.543, 498.005, 514.914, 487.014, 486.591];
DD_disp_stress = [522.101, 523.158, 500.331, 529.711, 529.077];

%% ===================== REFERENCE VALUES =====================

% Reference strain (%)
QI_ref_strain = 1.50;
DD_ref_strain = 1.50;

% Reference stress (MPa)
QI_ref_stress = 565.917;
DD_ref_stress = 694.444;

%% ===================== SAME SIZE SETTINGS =====================

FIG_POS = [100 100 950 680];
AX_POS  = [0.13 0.14 0.82 0.80];

%% ===================== PLOTS =====================

% ----- STRAIN -----
plot_strain_avg_vs_ref( ...
    QI_disp_strain, DD_disp_strain, ...
    QI_ref_strain, DD_ref_strain, ...
    'Critical local ply \epsilon_{11} at failure, %', ...
    [1.10 1.58], ...
    FIG_POS, AX_POS);

% ----- STRESS -----
plot_exp_vs_ref( ...
    QI_disp_stress, DD_disp_stress, ...
    QI_ref_stress, DD_ref_stress, ...
    'Failure stress, MPa', ...
    [], ...
    FIG_POS, AX_POS);

%% ===================== FUNCTIONS =====================

function plot_strain_avg_vs_ref(QI_exp, DD_exp, QI_ref, DD_ref, yLabelText, yLimits, FIG_POS, AX_POS)

    % Percentage decrease from reference
    QI_drop = (QI_ref - QI_exp) / QI_ref * 100;
    DD_drop = (DD_ref - DD_exp) / DD_ref * 100;

    % Bar values
    barVals = [QI_exp, QI_ref, DD_exp, DD_ref];

    fig = figure('Color','w','Position',FIG_POS);
    hold on;

    % x positions
    x = [1 2 4 5];

    % Bars
    b = bar(x, barVals, 0.7);
    b.FaceColor = 'flat';
    b.CData(1,:) = [0.2 0.45 0.85];   % QI Exp
    b.CData(2,:) = [0.75 0.75 0.75];  % QI Ref
    b.CData(3,:) = [0.85 0.35 0.10];  % DD Exp
    b.CData(4,:) = [0.75 0.75 0.75];  % DD Ref

    % Annotation positions
    yMidQI = (QI_exp + QI_ref)/2;
    yMidDD = (DD_exp + DD_ref)/2;

    yRange = max(barVals) - min(barVals);
    if yRange == 0
        yRange = 1;
    end
    offset = 0.05 * yRange;

    % Percentage decrease annotations
    text(1.5, yMidQI, sprintf('\\downarrow %.1f%%', QI_drop), ...
        'HorizontalAlignment', 'center', ...
        'FontWeight', 'bold', ...
        'FontSize', 16);

    text(4.5, yMidDD, sprintf('\\downarrow %.1f%%', DD_drop), ...
        'HorizontalAlignment', 'center', ...
        'FontWeight', 'bold', ...
        'FontSize', 16);

    % Labels above bars
    text(1, QI_exp + offset, 'Experimental', ...
        'HorizontalAlignment', 'center', ...
        'FontWeight', 'bold', ...
        'FontSize', 15);

    text(2, QI_ref + offset, 'Reference', ...
        'HorizontalAlignment', 'center', ...
        'FontWeight', 'bold', ...
        'FontSize', 15);

    text(4, DD_exp + offset, 'Experimental', ...
        'HorizontalAlignment', 'center', ...
        'FontWeight', 'bold', ...
        'FontSize', 15);

    text(5, DD_ref + offset, 'Reference', ...
        'HorizontalAlignment', 'center', ...
        'FontWeight', 'bold', ...
        'FontSize', 15);

    % Axis formatting
    xlim([0.2 5.8]);
    xticks([1.5 4.5]);
    xticklabels({'QI dispersed', 'DD dispersed'});
    ylabel(yLabelText, 'FontSize', 17, 'FontWeight', 'bold');

    grid on;
    box on;

    if ~isempty(yLimits)
        ylim(yLimits);
    else
        yMin = min([QI_exp, DD_exp, QI_ref, DD_ref]);
        yMax = max([QI_exp, DD_exp, QI_ref, DD_ref]);
        pad = 0.15*(yMax - yMin);
        if pad == 0
            pad = 1;
        end
        ylim([yMin - 0.05*pad, yMax + pad]);
    end

    ax = gca;
    ax.Position = AX_POS;
    ax.FontSize = 15;
    ax.LineWidth = 1.2;

    legend(b, {'Bars (experimental/reference)'}, ...
        'Location', 'northwest', 'FontSize', 14);

    set(fig, 'PaperPositionMode', 'auto');
    hold off;
end

function plot_exp_vs_ref(QI_exp, DD_exp, QI_ref, DD_ref, yLabelText, yLimits, FIG_POS, AX_POS)

    % Means
    mean_QI = mean(QI_exp);
    mean_DD = mean(DD_exp);

    % Standard deviations
    std_QI = std(QI_exp);
    std_DD = std(DD_exp);

    % Percentage decrease from reference
    QI_drop = (QI_ref - mean_QI) / QI_ref * 100;
    DD_drop = (DD_ref - mean_DD) / DD_ref * 100;

    % Bar values
    barVals = [mean_QI, QI_ref, mean_DD, DD_ref];

    fig = figure('Color','w','Position',FIG_POS);
    hold on;

    % x positions
    x = [1 2 4 5];

    % Bars
    b = bar(x, barVals, 0.7);
    b.FaceColor = 'flat';
    b.CData(1,:) = [0.2 0.45 0.85];   % QI Exp
    b.CData(2,:) = [0.75 0.75 0.75];  % QI Ref
    b.CData(3,:) = [0.85 0.35 0.10];  % DD Exp
    b.CData(4,:) = [0.75 0.75 0.75];  % DD Ref

    % Error bars
    errorbar(1, mean_QI, std_QI, 'k', 'LineStyle', 'none', 'LineWidth', 1.8, 'CapSize', 10);
    errorbar(4, mean_DD, std_DD, 'k', 'LineStyle', 'none', 'LineWidth', 1.8, 'CapSize', 10);

    % Individual points
    rng(1);
    jq = 0.12*(rand(size(QI_exp)) - 0.5);
    jd = 0.12*(rand(size(DD_exp)) - 0.5);

    hSc1 = scatter(1 + jq, QI_exp, 55, 'k', 'filled', 'MarkerFaceAlpha', 0.80);
    scatter(4 + jd, DD_exp, 55, 'k', 'filled', 'MarkerFaceAlpha', 0.80);

    % Annotation positions
    yMidQI = (mean_QI + QI_ref)/2;
    yMidDD = (mean_DD + DD_ref)/2;

    yRange = max(barVals) - min(barVals);
    if yRange == 0
        yRange = 1;
    end
    offset = 0.05 * yRange;

    % Percentage decrease annotations
    text(1.5, yMidQI, sprintf('\\downarrow %.1f%%', QI_drop), ...
        'HorizontalAlignment', 'center', ...
        'FontWeight', 'bold', ...
        'FontSize', 16);

    text(4.5, yMidDD, sprintf('\\downarrow %.1f%%', DD_drop), ...
        'HorizontalAlignment', 'center', ...
        'FontWeight', 'bold', ...
        'FontSize', 16);

    % Labels above bars
    text(1, mean_QI + std_QI + offset, 'Experimental', ...
        'HorizontalAlignment', 'center', ...
        'FontWeight', 'bold', ...
        'FontSize', 15);

    text(2, QI_ref + offset, 'Reference', ...
        'HorizontalAlignment', 'center', ...
        'FontWeight', 'bold', ...
        'FontSize', 15);

    text(4, mean_DD + std_DD + offset, 'Experimental', ...
        'HorizontalAlignment', 'center', ...
        'FontWeight', 'bold', ...
        'FontSize', 15);

    text(5, DD_ref + offset, 'Reference', ...
        'HorizontalAlignment', 'center', ...
        'FontWeight', 'bold', ...
        'FontSize', 15);

    % Axis formatting
    xlim([0.2 5.8]);
    xticks([1.5 4.5]);
    xticklabels({'QI dispersed', 'DD dispersed'});
    ylabel(yLabelText, 'FontSize', 17, 'FontWeight', 'bold');

    grid on;
    box on;

    if ~isempty(yLimits)
        ylim(yLimits);
    else
        yMin = min([QI_exp(:); DD_exp(:); QI_ref; DD_ref]);
        yMax = max([QI_exp(:); DD_exp(:); QI_ref; DD_ref]);
        pad = 0.15*(yMax - yMin);
        if pad == 0
            pad = 1;
        end
        ylim([yMin - 0.05*pad, yMax + pad]);
    end

    ax = gca;
    ax.Position = AX_POS;
    ax.FontSize = 15;
    ax.LineWidth = 1.2;

    legend([b, hSc1], {'Bars (experimental/reference)', 'Individual tests'}, ...
        'Location', 'northwest', 'FontSize', 14);

    set(fig, 'PaperPositionMode', 'auto');
    hold off;
end