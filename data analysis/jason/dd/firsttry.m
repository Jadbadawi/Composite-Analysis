%% Plot Analogue vs Time, Strain vs Time, Analogue vs Strain
%% Exclude No.4 and No.8 and compute peak Analogue mean

clear; clc; close all;

%% Pick folder
folderPath = uigetdir(pwd, 'Select folder containing No.* files');
if isequal(folderPath,0)
    error('No folder selected.');
end

%% Files to exclude
excludeFiles = {'No.4', 'No.4.csv', 'No.4.xlsx', 'No.4.xls', ...
                'No.8', 'No.8.csv', 'No.8.xlsx', 'No.8.xls'};

%% Find files
allEntries = dir(fullfile(folderPath, 'No.*'));
allEntries = allEntries(~[allEntries.isdir]);

fileList = [];
for k = 1:numel(allEntries)
    [~,name,ext] = fileparts(allEntries(k).name);
    fullName = [name ext];

    if ismember(lower(ext), {'.csv','.xls','.xlsx'}) && ...
       ~ismember(fullName, excludeFiles) && ...
       ~ismember(name, excludeFiles)
        fileList = [fileList; allEntries(k)]; %#ok<AGROW>
    end
end

if isempty(fileList)
    error('No CSV/XLS/XLSX files starting with "No." were found after exclusion.');
end

disp('Files found:');
disp({fileList.name}');

%% Storage
allData = struct();
peakAnalogue = NaN(numel(fileList),1);
fileNames = strings(numel(fileList),1);

%% Read and clean each file
for k = 1:numel(fileList)
    filename = fullfile(folderPath, fileList(k).name);
    fileNames(k) = string(fileList(k).name);

    opts = detectImportOptions(filename, 'VariableNamingRule', 'preserve');
    opts.DataLines = [4 Inf];   % based on your file layout
    opts = setvaropts(opts, opts.VariableNames, ...
        'TreatAsMissing', {'Invalid','invalid','NA','N/A',''});

    T = readtable(filename, opts);

    % Keep first 5 columns only
    T = T(:,1:min(width(T),5));
    T.Properties.VariableNames = {'Analogue','Time','Distance1','Distance2','Strain1'};

    % Convert to numeric
    for i = 1:width(T)
        T.(i) = str2double(string(T.(i)));
    end

    % Clean
    T(all(ismissing(T),2),:) = [];
    T(T.Analogue > 10000,:) = [];
    T(isnan(T.Time),:) = [];

    % Sort and zero time
    T = sortrows(T,'Time');
    T.Time = T.Time - T.Time(1);

    % Store
    [~,name,~] = fileparts(fileList(k).name);
    safeName = matlab.lang.makeValidName(name);
    allData.(safeName) = T;

    % Peak analogue
    peakAnalogue(k) = max(T.Analogue, [], 'omitnan');
end

fields = fieldnames(allData);

%% 1) Analogue vs Time
figure('Name','Analogue vs Time');
hold on;
for k = 1:numel(fields)
    T = allData.(fields{k});
    plot(T.Time, T.Analogue, 'LineWidth', 1.3, 'DisplayName', fields{k});
end
xlabel('Time');
ylabel('Analogue');
title('Analogue vs Time');
legend('Location','best');
grid on;
hold off;

%% 2) Strain vs Time
figure('Name','Strain vs Time');
hold on;
for k = 1:numel(fields)
    T = allData.(fields{k});
    plot(T.Time, T.Strain1, 'LineWidth', 1.3, 'DisplayName', fields{k});
end
xlabel('Time');
ylabel('Strain');
title('Strain vs Time');
legend('Location','best');
grid on;
hold off;

%% 3) Analogue vs Strain
figure('Name','Analogue vs Strain');
hold on;
for k = 1:numel(fields)
    T = allData.(fields{k});
    plot(T.Strain1, T.Analogue, 'LineWidth', 1.3, 'DisplayName', fields{k});
end
xlabel('Strain');
ylabel('Analogue');
title('Analogue vs Strain');
set(gca, 'XDir', 'reverse');   % biggest to smallest strain
legend('Location','best');
grid on;
hold off;

%% Peak Analogue table
resultsTable = table(fileNames, peakAnalogue, ...
    'VariableNames', {'FileName','PeakAnalogue'});

disp('Peak Analogue for each file:');
disp(resultsTable);

%% Mean peak Analogue
meanPeakAnalogue = mean(peakAnalogue, 'omitnan');
fprintf('\nMean Peak Analogue = %.4f\n', meanPeakAnalogue);

%% Save results
writetable(resultsTable, fullfile(folderPath, 'Peak_Analogue_Results.xlsx'));
writetable(resultsTable, fullfile(folderPath, 'Peak_Analogue_Results.csv'));

summaryTable = table(meanPeakAnalogue, 'VariableNames', {'MeanPeakAnalogue'});
writetable(summaryTable, fullfile(folderPath, 'Mean_Peak_Analogue.xlsx'));
writetable(summaryTable, fullfile(folderPath, 'Mean_Peak_Analogue.csv'));