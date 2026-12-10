%% D_MAGNITUDE_TYPE_FILTER
% Retain one magnitude type for each region
% JUST HIT RUN
clear; clc;

%% PATHS

codeFolder = fileparts(mfilename('fullpath'));
projectFolder = fileparts(codeFolder);
dataFolder = fullfile(projectFolder, 'Data');

%% SETTINGS

regions = {'SoCal', 'Japan', 'Nepal', 'NewMadrid'};
suffixes = {'CA_USGS', 'JP_USGS', 'NP_USGS', 'NM_USGS'};
magTypes = {'ml', 'mb', 'mb', 'md'}; % dominant type for each region

%% FILTER CATALOGS

for r = 1:length(regions)

    % import geographic catalog
    filename = [regions{r} '_' suffixes{r} '_2000_2025_Geographic.csv'];
    inputFile = fullfile(dataFolder, regions{r}, 'Processed', filename);
    T = readtable(inputFile);

    % retain selected magnitude type (ignore capitalization)
    keep = strcmpi(strtrim(string(T.magType)), magTypes{r});
    T = T(keep, :);

    % save filtered catalog
    outputName = [regions{r} '_' suffixes{r} '_2000_2025_' magTypes{r} '.csv'];
    outputFile = fullfile(dataFolder, regions{r}, 'Processed', outputName);
    writetable(T, outputFile);

    % to make sure it agrees with results from C_Catalog_QC
    fprintf('%s: %d events retained (%s)\n', ...
        regions{r}, height(T), magTypes{r});

end
