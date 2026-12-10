%% GEOGRAPHIC FILTER

% USGS uses a rectangle search, this script is meant to change the area to
% a suitable polygon for the study

% **NOTE** This was made while still downloading data which is why areas 
% are handled independently. this process was kept intact rather than
% streamlining once everything was completed since this step only need to
% be completed once per region

clear all; close all; clc;

% bigger font on figures for reporting purposes
set(groot, 'defaultAxesFontSize', 12)
set(groot, 'defaultAxesLabelFontSizeMultiplier', 14/12)
set(groot, 'defaultAxesTitleFontSizeMultiplier', 16/12)
set(groot, 'defaultTextFontSize', 14, 'defaultTextFontSizeMode', 'manual')
set(groot, 'defaultLegendFontSize', 14, 'defaultLegendFontSizeMode', 'manual')

%% SETTINGS - CHNAGE FOR EACH REGION

% Dataset settings
region = 'NewMadrid';   % SoCo, Japan, Nepal, NewMadrid
fileSuffix = 'NM_USGS'; % CA, JP, NP, NM

% Study period for output file name
startYear = 2000;
endYear = 2025;

%% FILE HANDLING

% Final Project/
    % Data/
        % Region/
            % Raw/          raw csvs
            % Processed/    combined csv, output csv
    % Code/     where this script should be
    
% directories
scriptFolder = fileparts(mfilename('fullpath'));
projectFolder = fileparts(scriptFolder);
baseFolder = fullfile(projectFolder, 'Data');
dataFolder = fullfile(baseFolder, region, 'Processed');

% For figure saving
reportFolder = fullfile(projectFolder, 'Report'); 
outputFigure = fullfile(reportFolder, ...
    sprintf('B_%s_%s_%d_%d_Geographic.jpg', ...
    region, fileSuffix, startYear, endYear));

%% POLYGONS
    % Keep closed (last point = first)
    % At least three points, all in decimal degrees
    
% CALIFORNIA
if strcmp(region, 'SoCal')
    boundaryName = 'SCSN Reporting Boundary';
    % Latitude coordinates
    polygonLat = [35.8000; 34.0815; 32.0000; 32.0000; ...
                  34.5000; 37.2167; 36.6847; 35.8000];
    % Longitude coordinates
    polygonLon = [-116.4000; -114.4717; -114.3333; ...
                  -120.5000; -121.2500; -118.0167; ...
                  -117.7930; -116.4000];
              
% JAPAN
elseif strcmp(region, 'Japan') 
    boundaryName = 'Japan Trench - Northern and Central Segments';
    polygonLat = [37.5; 38.0; 39.0; 40.0; 41.2; ...
                  41.2; 40.0; 39.0; 38.0; 37.5; 37.5];
    polygonLon = [140.5; 140.6; 140.8; 141.0; 141.3; ...
                  145.8; 145.8; 145.3; 144.8; 144.5; 140.5];
              
% NEPAL - same as search rectangle, just confirms
elseif strcmp(region, 'Nepal')
    boundaryName = 'Central Nepal Himalaya - Central-II Zone';
    polygonLat = [26.3; 26.3; 30.0; 30.0; 26.3];
    polygonLon = [82.9; 88.4; 88.4; 82.9; 82.9];              
    

% NEW MADRID
elseif strcmp(region, 'NewMadrid')
    boundaryName = 'Core New Madrid Seismic Zone - Reelfoot Rift';
    polygonLat = [37.5; 37.5; 37.0; 36.5; 35.0; ...
                  35.0; 35.0; 36.0; 37.0; 37.5];
    polygonLon = [-91.5; -89.0; -88.5; -88.5; -89.0;...
                  -90.0; -91.5; -91.5; -91.5; -91.5 ];
        
else
    error('No geographic polygon defined for region: %s', region);
    
end

%% IMPORT COMBINED CATALOG

inputFile = sprintf('%s_%s_%d_%d_Combined.csv', ...
    region, fileSuffix, startYear, endYear);
inputPath = fullfile(dataFolder, inputFile);
catalog = readtable(inputPath);

fprintf('Imported catalog: %s\n', inputFile); % check!!
fprintf('Original number of events: %d\n', height(catalog));

%% GEOGRAPHIC FILTERING

% IN = inpolygon(X,Y,XV,YV) returns a matrix IN the size of X and Y.
%     IN(p,q) = 1 if the point (X(p,q), Y(p,q)) is either strictly inside or
%     on the edge of the polygonal region whose vertices are specified by the
%     vectors XV and YV; otherwise IN(p,q) = 0.

IN = inpolygon( ...          % returns indices
    catalog.longitude, ...   % Long is x-coord
    catalog.latitude, ...    % Lat is y-coord
    polygonLon, polygonLat); % vertices for bounds

filteredCatalog = catalog(IN, :); % geographically filtered!

% RESULTS ==========================================

totalEvents = height(catalog);
retainedEvents = height(filteredCatalog);
excludedEvents = totalEvents - retainedEvents;

fprintf('\nGEOGRAPHIC FILTER RESULTS\n');

fprintf('Region: %s\n', region);
fprintf('Boundary: %s\n', boundaryName);

fprintf('Original events: %d\n', totalEvents);
fprintf('Events retained: %d\n', retainedEvents);
fprintf('Events excluded: %d\n', excludedEvents);

% SAVE FILTERED CATALOG ==========================================

% Save the geographically filtered catalog separately
% so the combined input catalog remains unchanged

outputFile = sprintf('%s_%s_%d_%d_Geographic.csv', ...
    region, fileSuffix, startYear, endYear);

outputPath = fullfile(dataFolder, outputFile);

writetable(filteredCatalog, outputPath);

%% PLOT RESULTS

% Visual check
figure(1)

% All earthquake locations from USGS search
scatter(catalog.longitude, catalog.latitude, ...
    3, [0.75 0.75 0.75], 'filled'); hold on;

% Retained earthquake locations
scatter(filteredCatalog.longitude, filteredCatalog.latitude, ...
    3, [0.1 0.35 0.8], 'filled');

% Geographic polygon
plot(polygonLon, polygonLat, 'k-', 'LineWidth', 1.5);

xlabel('Longitude (degrees)');
ylabel('Latitude (degrees)');
title(sprintf('%s: %s', region, boundaryName));
legend('All events', 'Retained events', 'Study boundary', 'Location', 'best');

axis equal;
grid on;
hold off;
exportgraphics(gcf, outputFigure, 'Resolution', 300);
