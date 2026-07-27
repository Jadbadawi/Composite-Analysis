%% Statistical tests for laminate groups
%% Works with the detailed per-specimen Excel table

clear; clc;

%% ---------------- PICK FILE ----------------
[fileName, filePath] = uigetfile({'*.xlsx;*.xls','Excel Files (*.xlsx, *.xls)'}, ...
    'Select the detailed per-specimen Excel file');

if isequal(fileName,0)
    error('No file selected.');
end

fullFile = fullfile(filePath, fileName);

%% ---------------- SHOW SHEETS ----------------
[~, sheetNames] = xlsfinfo(fullFile);

if isempty(sheetNames)
    error('Could not read sheet names from the selected workbook.');
end

fprintf('Available sheets in %s:\n', fileName);
for i = 1:numel(sheetNames)
    fprintf('  %d. %s\n', i, sheetNames{i});
end

sheetIdx = input('Enter the sheet number that contains the detailed specimen table: ');

if isempty(sheetIdx) || sheetIdx < 1 || sheetIdx > numel(sheetNames)
    error('Invalid sheet selection.');
end

sheetName = sheetNames{sheetIdx};

%% ---------------- READ TABLE ----------------
T = readtable(fullFile, 'Sheet', sheetName);

fprintf('\nLoaded %d rows from sheet "%s"\n', height(T), sheetName);
disp('Variables found:')
disp(T.Properties.VariableNames')

%% ---------------- BASIC CHECK ----------------
if height(T) < 8
    error(['This sheet only has %d rows, so it still looks like a summary table, not the detailed specimen table. ' ...
           'Choose the sheet that contains all 23 specimen rows.'], height(T));
end

%% ---------------- OPTIONAL: KEEP ONLY GOOD ROWS ----------------
useOnlyKeepRows = false;   % change to true if you want only rows marked "Keep"

if useOnlyKeepRows && ismember('FlagStatus', T.Properties.VariableNames)
    T = T(strcmpi(strtrim(string(T.FlagStatus)), "Keep"), :);
    fprintf('After keeping only "Keep" rows: %d specimens remain\n', height(T));
end

%% ---------------- ASSIGN GROUPS ----------------
% Based on your screenshot:
% rows 1:5   = d qi
% rows 6:11  = d dd
% rows 12:18 = qi b
% rows 19:23 = dd b

nRows = height(T);
if nRows ~= 23
    warning('Expected 23 rows from your current detailed table, but found %d. Check row order before trusting the grouping.', nRows);
end

Group = strings(nRows,1);

if nRows >= 5
    Group(1:min(5,nRows)) = "d qi";
end
if nRows >= 11
    Group(6:min(11,nRows)) = "d dd";
end
if nRows >= 18
    Group(12:min(18,nRows)) = "qi b";
end
if nRows >= 23
    Group(19:min(23,nRows)) = "dd b";
end

T.Group = categorical(Group, {'d qi','d dd','qi b','dd b'});

% Remove any unassigned rows
T = T(T.Group ~= categorical(""), :);

%% ---------------- VARIABLES TO TEST ----------------
candidateVars = { ...
    'FailureForce_N', ...
    'FailureStrain_percent_or_Ydisp', ...
    'MaxStress_MPa', ...
    'ElasticModulus_GPa', ...
    'SecantModulusToFailure_GPa'};

varsToTest = {};
for i = 1:numel(candidateVars)
    if ismember(candidateVars{i}, T.Properties.VariableNames)
        varsToTest{end+1} = candidateVars{i}; %#ok<SAGROW>
    end
end

if isempty(varsToTest)
    error('None of the requested variables were found in the selected sheet.');
end

disp('Variables that will be tested:')
disp(varsToTest')

%% ---------------- GROUP SUMMARY ----------------
groups = categories(T.Group);
summaryResults = table();

for v = 1:numel(varsToTest)
    varName = varsToTest{v};

    for g = 1:numel(groups)
        x = T{T.Group == groups{g}, varName};
        x = x(isfinite(x));

        newRow = table( ...
            string(varName), ...
            string(groups{g}), ...
            numel(x), ...
            mean(x), ...
            std(x), ...
            min(x), ...
            max(x), ...
            'VariableNames', {'Variable','Group','N','Mean','Std','Min','Max'});

        summaryResults = [summaryResults; newRow]; %#ok<AGROW>
    end
end

disp('================ GROUP SUMMARY ================');
disp(summaryResults);

%% ---------------- ONE-WAY ANOVA ----------------
anovaResults = table();

for v = 1:numel(varsToTest)
    varName = varsToTest{v};

    x = T.(varName);
    g = T.Group;

    valid = isfinite(x) & ~isundefined(g);
    x = x(valid);
    g = g(valid);

    p = anova1(x, g, 'off');

    anovaResults = [anovaResults; table( ...
        string(varName), ...
        p, ...
        p < 0.05, ...
        'VariableNames', {'Variable','ANOVA_pValue','Significant'})]; %#ok<AGROW>
end

disp('================ ONE-WAY ANOVA RESULTS ================');
disp(anovaResults);

%% ---------------- PAIRWISE WELCH T-TESTS ----------------
pairwiseResults = table();

for v = 1:numel(varsToTest)
    varName = varsToTest{v};

    for i = 1:numel(groups)-1
        for j = i+1:numel(groups)
            g1 = groups{i};
            g2 = groups{j};

            x1 = T{T.Group == g1, varName};
            x2 = T{T.Group == g2, varName};

            x1 = x1(isfinite(x1));
            x2 = x2(isfinite(x2));

            if numel(x1) < 2 || numel(x2) < 2
                continue;
            end

            [h,p,ci,stats] = ttest2(x1, x2, 'Vartype', 'unequal');

            newRow = table( ...
                string(varName), ...
                string(g1), ...
                string(g2), ...
                numel(x1), ...
                numel(x2), ...
                mean(x1), ...
                mean(x2), ...
                std(x1), ...
                std(x2), ...
                mean(x1) - mean(x2), ...
                stats.tstat, ...
                stats.df, ...
                p, ...
                h, ...
                ci(1), ...
                ci(2), ...
                'VariableNames', { ...
                'Variable','Group1','Group2', ...
                'N1','N2', ...
                'Mean1','Mean2','Std1','Std2', ...
                'MeanDifference', ...
                'tStat','DF','pValue_raw','Significant_raw', ...
                'CI_Lower','CI_Upper'});

            pairwiseResults = [pairwiseResults; newRow]; %#ok<AGROW>
        end
    end
end

%% ---------------- HOLM CORRECTION ----------------
pairwiseResults.pAdjusted_Holm = nan(height(pairwiseResults),1);
pairwiseResults.Significant_Holm = false(height(pairwiseResults),1);

for v = 1:numel(varsToTest)
    mask = pairwiseResults.Variable == string(varsToTest{v});
    pvals = pairwiseResults.pValue_raw(mask);

    if isempty(pvals)
        continue;
    end

    [sortedP, idx] = sort(pvals);
    m = numel(sortedP);
    adj = nan(size(sortedP));

    for k = 1:m
        adj(k) = min(1, sortedP(k) * (m-k+1));
    end

    for k = m-1:-1:1
        adj(k) = max(adj(k), adj(k+1));
    end

    tmp = nan(size(pvals));
    tmp(idx) = adj;

    pairwiseResults.pAdjusted_Holm(mask) = tmp;
    pairwiseResults.Significant_Holm(mask) = tmp < 0.05;
end

disp('================ PAIRWISE WELCH T-TEST RESULTS ================');
disp(pairwiseResults);

%% ---------------- SAVE RESULTS ----------------
outSummary  = fullfile(filePath, 'Stats_Group_Summary.xlsx');
outAnova    = fullfile(filePath, 'Stats_ANOVA.xlsx');
outPairwise = fullfile(filePath, 'Stats_Pairwise_Welch_ttests.xlsx');

writetable(summaryResults, outSummary);
writetable(anovaResults, outAnova);
writetable(pairwiseResults, outPairwise);

fprintf('\nSaved files:\n');
fprintf('  %s\n', outSummary);
fprintf('  %s\n', outAnova);
fprintf('  %s\n', outPairwise);