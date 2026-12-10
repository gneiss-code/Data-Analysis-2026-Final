%% EARTHQUAKE CATALOG PREPROCESSING

% **NOTE** This was made while still downloading data which is why areas 
% are handled independently. this process was kept intact rather than
% streamlining once everything was completed since this step only need to
% be completed once per region
% CHANGE REGION ON LINES 17-18

% Combine data files if multiple
% Inspect, clean if needed

clear all; close all; clc

%% SETTINGS

% Dataset settings
region = 'SoCal'; % OPTIONS: SoCal, Japan, Nepal, NewMadrid
fileSuffix = 'CA_USGS'; % OPTIONS: CA, JP, NP, NM

% Final Project/
    % Data/
        % [Region]/         LINE 24
            % Raw/          csv location
            % Processed/    output folder
    % Code/     where this script should be

% Project directory
scriptFolder = fileparts(mfilename('fullpath'));
projectFolder = fileparts(scriptFolder);
baseFolder = fullfile(projectFolder, 'Data');

% Study period for output file name
startYear = 2000;
endYear = 2025;

dataFolder = fullfile(baseFolder, region, 'Raw');
outputFolder = fullfile(baseFolder, region, 'Processed');

%% IMPORT AND COMBINE CATALOGS

% all files in folder with suffix defined in first section
files = dir(fullfile(dataFolder, [fileSuffix '_*.csv']));
catalog = table();

% each file is imported as a matlab table and appended to one catalog
for i = 1:numel(files)
    % print file name to make sure it's getting all of them
    fprintf('Importing %s\n', files(i).name);
    % import current CSV file
    T = readtable(fullfile(dataFolder, files(i).name));
    % append to catalog we're building
    catalog = [catalog; T];
end

%% REMOVE DUPLICATE EVENTS

% hopefully no duplicate event but just in case
[~, idx] = unique(catalog.id, 'stable');
catalog = catalog(sort(idx), :);

%% SORT 
% chronologically
catalog = sortrows(catalog, 'time');

%% PRINT BASICS

fprintf('\nCATALOG SUMMARY\n');

fprintf('Unique events: %d\n', height(catalog));

fprintf('Region: %s\n', region);
fprintf('Magnitude range: %.2f to %.2f\n',...
    min(catalog.mag), max(catalog.mag));

fprintf('Depth range: %.2f to %.2f km\n',...
    min(catalog.depth), max(catalog.depth));

fprintf('Negative depth events: %d\n',...
    sum(catalog.depth < 0)); % Not automatically removing

fprintf('Missing magnitudes: %d\n', ...
    sum(ismissing(catalog.mag)));

fprintf('\nMagnitude types:\n');
disp(groupsummary(catalog, 'magType')); % counts for each mag type

%% SAVE COMBINED CATALOG

outputFile = fullfile(outputFolder, ...
    sprintf('%s_%s_%d_%d_Combined.csv', ...
    region, fileSuffix, startYear, endYear));

writetable(catalog, outputFile);
fprintf('\nCatalog saved: %s\n', outputFile);
