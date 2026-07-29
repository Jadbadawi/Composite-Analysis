clear; clc; close all;

% File and sheet
fileName  = fullfile(repo_root(), 'results', 'tables', 'Welch_Holm_Tests_All_Groups.xlsx');
sheetName = 'WelchHolm_AllData';

% Read table
T = readtable(fileName, 'Sheet', sheetName, 'VariableNamingRule', 'preserve');

% Print all column names clearly
disp('Detected column names in Excel sheet:')
for i = 1:numel(T.Properties.VariableNames)
    fprintf('%2d. %s\n', i, T.Properties.VariableNames{i});
end

% Group order used in heatmaps
groupOrder  = {'d qi','d dd','qi b','dd b'};
groupLabels = {'dis QI','dis DD','Blo QI','Blo DD'};

% Variables to plot
varList = {'Failure Force (N)', 'Max Stress (MPa)', 'Failure Strain (%)'};

% Output image names
rawOut = {'failure_force_rawp_heatmap.png', ...
          'max_stress_rawp_heatmap.png', ...
          'failure_strain_rawp_heatmap.png'};

holmOut = {'failure_force_holm_heatmap.png', ...
           'max_stress_holm_heatmap.png', ...
           'failure_strain_holm_heatmap.png'};

%% ---------- FIND IMPORTANT COLUMNS ROBUSTLY ----------
varNames = T.Properties.VariableNames;
varNamesLower = lower(string(varNames));

% Try to find raw p-value column
rawCol = "";
rawIdx = find(contains(varNamesLower, "raw") & contains(varNamesLower, "p"), 1);

if isempty(rawIdx)
    rawIdx = find(contains(varNamesLower, "p-value"), 1);
end
if isempty(rawIdx)
    rawIdx = find(contains(varNamesLower, "p value"), 1);
end
if isempty(rawIdx)
    rawIdx = find(contains(varNamesLower, "unadjust"), 1);
end
if isempty(rawIdx)
    rawIdx = find(contains(varNamesLower, "welch") & contains(varNamesLower, "p"), 1);
end
if isempty(rawIdx)
    rawIdx = find(strcmp(varNamesLower, "pvalue"), 1);
end
if isempty(rawIdx)
    rawIdx = find(strcmp(varNamesLower, "p"), 1);
end

if ~isempty(rawIdx)
    rawCol = string(varNames{rawIdx});
end

% Holm-adjusted p-value column
holmCol = "";
holmIdx = find(contains(varNamesLower, "holm") & contains(varNamesLower, "adjust"), 1);
if isempty(holmIdx)
    holmIdx = find(strcmp(varNamesLower, "padjusted_holm"), 1);
end
if isempty(holmIdx)
    holmIdx = find(contains(varNamesLower, "holm") & contains(varNamesLower, "p"), 1);
end
if ~isempty(holmIdx)
    holmCol = string(varNames{holmIdx});
end

% Significance column
sigCol = "";
sigIdx = find(contains(varNamesLower, "significant") & contains(varNamesLower, "holm"), 1);
if isempty(sigIdx)
    sigIdx = find(strcmp(varNamesLower, "significant_holm"), 1);
end
if ~isempty(sigIdx)
    sigCol = string(varNames{sigIdx});
end

fprintf('\nDetected raw p-value column: %s\n', rawCol);
fprintf('Detected Holm-adjusted p-value column: %s\n', holmCol);
fprintf('Detected significance column: %s\n\n', sigCol);

if rawCol == ""
    error(['Could not find the raw p-value column automatically. ', ...
           'Look at the printed column names above and match it manually.']);
end

if holmCol == ""
    warning('Could not find Holm-adjusted p-value column automatically.');
end

%% ---------- KEEP GROUPS AS STRINGS ----------
T.Group1 = strtrim(lower(string(T.Group1)));
T.Group2 = strtrim(lower(string(T.Group2)));

%% ---------- PRINT TABLES IN MATLAB ----------
fprintf('\n============================================================\n');
fprintf('APPENDIX TABLES\n');
fprintf('============================================================\n');

for v = 1:numel(varList)
    thisVar = varList{v};
    idxVar = strcmp(string(T.Variable), thisVar);
    subT = T(idxVar, :);

    fprintf('\n%s\n', thisVar);

    wantedCols = {'Group1','Group2'};
    if rawCol ~= "",  wantedCols{end+1} = char(rawCol); end
    if holmCol ~= "", wantedCols{end+1} = char(holmCol); end
    if ismember('CI_Lower', T.Properties.VariableNames), wantedCols{end+1} = 'CI_Lower'; end
    if ismember('CI_Upper', T.Properties.VariableNames), wantedCols{end+1} = 'CI_Upper'; end
    if ismember('EffectSize', T.Properties.VariableNames), wantedCols{end+1} = 'EffectSize'; end
    if sigCol ~= "", wantedCols{end+1} = char(sigCol); end

    keepCols = wantedCols(ismember(wantedCols, subT.Properties.VariableNames));
    disp(subT(:, keepCols));
end

%% ---------- HEATMAPS ----------
for v = 1:numel(varList)

    thisVar = varList{v};
    idxVar = strcmp(string(T.Variable), thisVar);
    subT = T(idxVar, :);

    nG = numel(groupOrder);

    Praw  = nan(nG, nG);
    Pholm = nan(nG, nG);
    Sig   = strings(nG, nG);

    for i = 1:height(subT)

        g1 = subT.Group1(i);
        g2 = subT.Group2(i);

        r = find(strcmp(groupOrder, g1), 1);
        c = find(strcmp(groupOrder, g2), 1);

        if isempty(r) || isempty(c)
            fprintf('Skipped unmatched pair: "%s" vs "%s"\n', g1, g2);
            continue
        end

        % Raw p-value
        pRaw = subT.(char(rawCol))(i);
        if ~isnan(pRaw)
            Praw(r,c) = pRaw;
            Praw(c,r) = pRaw;
        end

        % Holm-adjusted p-value
        if holmCol ~= ""
            pHolm = subT.(char(holmCol))(i);
            if ~isnan(pHolm)
                Pholm(r,c) = pHolm;
                Pholm(c,r) = pHolm;
            end
        end

        % Significance
        isSig = false;
        if sigCol ~= ""
            s = subT.(char(sigCol))(i);
            if islogical(s)
                isSig = s;
            elseif isnumeric(s)
                isSig = logical(s);
            elseif isstring(s) || ischar(s)
                isSig = any(strcmpi(string(s), ["true","1","yes"]));
            end
        elseif holmCol ~= ""
            isSig = subT.(char(holmCol))(i) < 0.05;
        end

        if isSig
            Sig(r,c) = "*";
            Sig(c,r) = "*";
        end
    end

    % ---------- RAW WELCH HEATMAP ----------
    figure('Color','w','Position',[100 100 700 600]);
    imagesc(Praw, [0 1]);
    axis equal tight;
    colormap(parula);
    colorbar;
    title(sprintf('Raw Welch t-test p-values\n%s', thisVar), 'FontWeight','bold');

    set(gca, 'XTick', 1:nG, 'XTickLabel', groupLabels, ...
             'YTick', 1:nG, 'YTickLabel', groupLabels, ...
             'XTickLabelRotation', 25, 'FontSize', 11);

    xlabel('Group');
    ylabel('Group');

    hold on;
    for k = 0.5:1:nG+0.5
        xline(k, 'k-', 'LineWidth', 0.5);
        yline(k, 'k-', 'LineWidth', 0.5);
    end

    for r = 1:nG
        for c = 1:nG
            if r == c
                txt = '—';
            elseif isnan(Praw(r,c))
                txt = 'NA';
            else
                txt = sprintf('%.3f', Praw(r,c));
            end
            text(c, r, txt, 'HorizontalAlignment','center', ...
                'VerticalAlignment','middle', 'FontSize', 10, ...
                'Color', 'k', 'FontWeight', 'bold');
        end
    end
    hold off;

    exportgraphics(gcf, rawOut{v}, 'Resolution', 300);

    % ---------- HOLM HEATMAP ----------
    if holmCol ~= ""
        figure('Color','w','Position',[150 150 700 600]);
        imagesc(Pholm, [0 1]);
        axis equal tight;
        colormap(parula);
        colorbar;
        title(sprintf('Holm-adjusted Welch t-test p-values\n%s', thisVar), 'FontWeight','bold');

        set(gca, 'XTick', 1:nG, 'XTickLabel', groupLabels, ...
                 'YTick', 1:nG, 'YTickLabel', groupLabels, ...
                 'XTickLabelRotation', 25, 'FontSize', 11);

        xlabel('Group');
        ylabel('Group');

        hold on;
        for k = 0.5:1:nG+0.5
            xline(k, 'k-', 'LineWidth', 0.5);
            yline(k, 'k-', 'LineWidth', 0.5);
        end

        for r = 1:nG
            for c = 1:nG
                if r == c
                    txt = '—';
                elseif isnan(Pholm(r,c))
                    txt = 'NA';
                else
                    txt = sprintf('%.3f%s', Pholm(r,c), Sig(r,c));
                end
                text(c, r, txt, 'HorizontalAlignment','center', ...
                    'VerticalAlignment','middle', 'FontSize', 10, ...
                    'Color', 'k', 'FontWeight', 'bold');
            end
        end
        hold off;

        exportgraphics(gcf, holmOut{v}, 'Resolution', 300);
    end
end

fprintf('\nDone.\n');