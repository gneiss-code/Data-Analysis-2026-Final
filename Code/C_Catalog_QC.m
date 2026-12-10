
%% C_CATALOG_QC
% Basic QC of all geographically filtered earthquake catalogs
% No events are removed or modified

% JUST HIT RUN TO QC ALL REGIONS

clear; close all; clc;

% bigger font on figures for reporting purposes
set(groot, 'defaultAxesFontSize', 12)
set(groot, 'defaultAxesLabelFontSizeMultiplier', 14/12)
set(groot, 'defaultAxesTitleFontSizeMultiplier', 16/12)
set(groot, 'defaultTextFontSize', 14, 'defaultTextFontSizeMode', 'manual')
set(groot, 'defaultLegendFontSize', 14, 'defaultLegendFontSizeMode', 'manual')

%% SETTINGS

% directories
scriptFolder = fileparts(mfilename('fullpath'));
projectFolder = fileparts(scriptFolder);

dataFolder = fullfile(projectFolder, 'Data');
outputFolder = fullfile(projectFolder, 'Report', 'QC');

% Regions and filename suffixes
regions = {'SoCal', 'Japan', 'Nepal', 'NewMadrid'};
fileSuffixes = {'CA_USGS', 'JP_USGS', 'NP_USGS', 'NM_USGS'};

startYear = 2000;
endYear = 2025;
years = (startYear:endYear)';
nRegions = numel(regions);

%% INITIALIZE STORAGE

summary = cell(nRegions, 1);    % summary statistics
catalogs = cell(nRegions, 1);   % catalog table for each region

% row: years; columns: regions; values: EQ counts
annualCounts = zeros(length(years), nRegions);

typeRegion = {};    % region associated with the count
typeName = {};      % mag type: ML, mb, md, Mw
typeCount = [];

annualTypeRegion = {}; 
annualTypeYear = [];
annualTypeName = {};
annualTypeCount = [];

%% INVESTIGATE CATALOGS

% Printing statistics for each region by looping through them
for r = 1:nRegions
    %% IMPORT region
    region = regions{r};
    suffix = fileSuffixes{r};

    fprintf('\n%s', region);
    fprintf('\n======================================\n');
    
    filename = sprintf('%s_%s_%d_%d_Geographic.csv', ...
        region, suffix, startYear, endYear); % geographically filtered csv
    inputFile = fullfile(dataFolder, region, ...
        'Processed', filename); % build full file name

    T = readtable(inputFile);
    catalogs{r} = T;
    N = height(T); % number of events

    %% BASIC CATALOG QC

    % Magnitude statistics
    minMag = min(T.mag);
    maxMag = max(T.mag);

    % Depth statistics
    minDepth = min(T.depth);
    maxDepth = max(T.depth);
    
    % Count negative depth EQs
    negativeDepth = sum(T.depth < 0);

    %% MAGNITUDE TYPE
    
    % magnitude types for region
    magTypes = T.magType;
    uniqueTypes = unique(magTypes);
    fprintf('\nMagnitude types:\n');

    % Count each magnitude type
    for j = 1:numel(uniqueTypes)

        idx = strcmp(magTypes, uniqueTypes{j});
        count = sum(idx);

        fprintf('%s: %d (%.2f%%)\n', ...
            uniqueTypes{j}, count, 100*count/N);

        typeRegion{end+1,1} = region;
        typeName{end+1,1} = uniqueTypes{j};
        typeCount(end+1,1) = count;

    end

    %% ANNUAL EVENT COUNTS

    % Extract year from USGS timestamps
    eventYear = nan(N,1);
    
    for i = 1:N
        timeValue = T.time{i};
        eventYear(i) = str2double(timeValue(1:4));
    end

    % Count events in each year
    for y = 1:length(years)
        annualCounts(y,r) = sum(eventYear == years(y));
    end

    %% ANNUAL MAGNITUDE TYPE COUNTS

    % Check whether magnitude reporting changes over time
    for j = 1:numel(uniqueTypes)

        for y = 1:length(years)
            idx = strcmp(magTypes, uniqueTypes{j}) & ...
                  eventYear == years(y);
            count = sum(idx);

            if count > 0
                annualTypeRegion{end+1,1} = region;
                annualTypeYear(end+1,1) = years(y);
                annualTypeName{end+1,1} = uniqueTypes{j};
                annualTypeCount(end+1,1) = count;
            end

        end
    end

    %% REGIONAL SUMMARY

    summary{r} = {region, N, negativeDepth, ...
        minMag, maxMag, minDepth, maxDepth};

    fprintf('\nEvents: %d\n', N);
    fprintf('Magnitude range: %.2f to %.2f\n', minMag, maxMag);
    fprintf('Depth range: %.2f to %.2f km\n', minDepth, maxDepth);
    fprintf('Negative depths: %d\n', negativeDepth);

end

%% EXPORT SUMMARY TABLES

% Regional statistics
summaryData = vertcat(summary{:});

summaryTable = cell2table(summaryData, ...
    'VariableNames', {'Region','Events','NegativeDepth', ...
    'MinMagnitude','MaxMagnitude', 'MinDepth','MaxDepth'});
disp(summaryTable);
writetable(summaryTable, ...
    fullfile(outputFolder, 'QC_Regional_Summary.csv'));

% Magnitude type counts
typeTable = table(typeRegion, typeName, typeCount, ...
    'VariableNames', {'Region','MagnitudeType','Events'});
writetable(typeTable, ...
    fullfile(outputFolder, 'QC_Magnitude_Types.csv'));

% Annual magnitude type counts
annualTypeTable = table(annualTypeRegion, annualTypeYear, ...
    annualTypeName, annualTypeCount, ...
    'VariableNames', {'Region','Year','MagnitudeType','Events'});
writetable(annualTypeTable, ...
    fullfile(outputFolder, 'QC_Annual_Magnitude_Types.csv'));

%% MAGNITUDE HISTOGRAM

figure(1)

for r = 1:nRegions

    subplot(2,2,r);
    histogram(catalogs{r}.mag, 'BinWidth', 0.2);

    title(regions{r});
    xlabel('Magnitude');
    ylabel('Number of Events');
    grid on;

end

sgtitle('Earthquake Magnitude Distributions by Region');

exportgraphics(gcf, ...
    fullfile(outputFolder, 'QC_Magnitude_Distributions.jpg'), ...
    'Resolution', 300);


%% ANNUAL EARTHQUAKE COUNTS

figure(2)

for r = 1:nRegions

    subplot(2,2,r);
    bar(years, annualCounts(:,r));

    title(regions{r});
    xlabel('Year');
    ylabel('Number of Events');

    xlim([startYear-0.5 endYear+0.5]);
    grid on;

end

sgtitle('Annual Earthquake Counts by Region');

exportgraphics(gcf, ...
    fullfile(outputFolder, 'QC_Annual_Event_Counts.jpg'), ...
    'Resolution', 300);
