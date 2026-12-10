
%% GUTENBERG-RICHTER ANALYSIS
% Compare magnitude-frequency relationships between tectonic settings

clear; clc; close all;

% bigger font on figures for reporting purposes
set(groot, 'defaultAxesFontSize', 12)
set(groot, 'defaultAxesLabelFontSizeMultiplier', 14/12)
set(groot, 'defaultAxesTitleFontSizeMultiplier', 16/12)
set(groot, 'defaultTextFontSize', 14, 'defaultTextFontSizeMode', 'manual')
set(groot, 'defaultLegendFontSize', 14, 'defaultLegendFontSizeMode', 'manual')

%% PATHS

codeFolder = fileparts(mfilename('fullpath'));
projectFolder = fileparts(codeFolder);
dataFolder = fullfile(projectFolder, 'Data');
outputFolder = fullfile(projectFolder, 'Report', 'Gutenberg_Richter');

if ~exist(outputFolder, 'dir')
    mkdir(outputFolder);
end

%% SETTINGS

regions = {'SoCal', 'Japan', 'Nepal', 'NewMadrid'};
suffixes = {'CA_USGS', 'JP_USGS', 'NP_USGS', 'NM_USGS'};
magTypes = {'ml', 'mb', 'mb', 'md'}; % mag scale being used for each region

% Mc values from the magnitude completeness analysis (MAXC)
Mc = [1.35; 4.75; 4.25; 1.85];

binWidth = 0.1;       % interval for cumulative distribution
deltaM = 0.1;         % magnitude reporting interval
catalogYears = 26;    % 2000-2025 used for rates later
nRegions = length(regions);

%% INITIALIZE STORAGE

% Gutenberg-Richter
b_MLE = nan(nRegions,1);    % b-values calculated
a_Total = nan(nRegions,1);  % a values for entire catalog
a_Annual = nan(nRegions,1); % a values based on annual rate

% Regresison
b_Regression = nan(nRegions,1); % slope
a_Regression = nan(nRegions,1); % intercept
regressionR2 = nan(nRegions,1); % coeff of determination

eventsAboveMc = zeros(nRegions,1);  % # of events above threshold
maximumMagnitude = nan(nRegions,1); % largest EQ mag

%% GUTENBERG-RICHTER ANALYSIS

figure('Position', [100 100 1000 750]);

for r = 1:nRegions

    %% LOAD CATALOG

    fileName = sprintf('%s_%s_2000_2025_%s.csv', ...
        regions{r}, suffixes{r}, magTypes{r}); % magnitude filtered csv

    filePath = fullfile(dataFolder, regions{r}, ...
        'Processed', fileName); % Data/Region/Processed/csv

    if ~isfile(filePath) % it better exist though
        error('Could not find catalog: %s', filePath);
    end

    T = readtable(filePath);
    mag = T.mag; % EQ magnitudes

    % only keep earthquakes at or above Mc
    selectedMag = mag(mag >= Mc(r));
    N = length(selectedMag);
    eventsAboveMc(r) = N;
    maximumMagnitude(r) = max(selectedMag);

    %% CALCULATE b-VALUE

    % Aki-Utsu maximum-likelihood estimate
    % half-bin correction accounts for rounded magnitudes

    b_MLE(r) = log10(exp(1)) / ... % constant
        (mean(selectedMag) - ...   % average of all magns above Mc
        (Mc(r) - deltaM/2));       % half bin adjustment

    %% CALCULATE a-VALUES

    % Ttotal number of events over the catalog period
    a_Total(r) = log10(N) + b_MLE(r)*Mc(r); % log_{10}N = a-bM

    % annnualized earthquake rate
    % total earthquake count divided by the catalog duration
    a_Annual(r) = log10(N/catalogYears) + b_MLE(r)*Mc(r);

    %% G-R FREQ-MAGNITUDE DIST

    % x axis: magnitude values for EQ counts to be calculated
    magThresholds = Mc(r):binWidth:max(selectedMag);

    % in case the maximum is not an incrememnt of 0.1
    if magThresholds(end) < max(selectedMag)
        magThresholds = [magThresholds, max(selectedMag)];
    end

    cumulativeCounts = zeros(size(magThresholds));

    % number of EQs at or above corresponding magnitude threshold
    for k = 1:length(magThresholds)
        cumulativeCounts(k) = sum(selectedMag >= magThresholds(k));
    end

    %% LINEAR REGRESSION

    % Fit a straight line to log10 cumulative earthquake counts
    % for comparsion

    % log_{10}N = a-bM
    x = magThresholds;
    y = log10(cumulativeCounts);

    p = polyfit(x, y, 1);

    b_Regression(r) = -p(1); % slope
    a_Regression(r) = p(2);  % intercept 

    predicted = polyval(p, x);

    % calculate R-squared
    regressionR2(r) = 1 - sum((y-predicted).^2) / ...
        sum((y-mean(y)).^2);

    %% PLOT RELATIONSHIPS

    subplot(2,2,r);

    % Observed cumulative distribution
    semilogy(magThresholds, cumulativeCounts, ...
        'ko', 'MarkerSize', 4);
    hold on;

    % Aki-Utsu MLE fit
    fitMag = linspace(Mc(r), max(selectedMag), 100);
    fitMLE = N .* 10.^(-b_MLE(r).*(fitMag-Mc(r)));
    semilogy(fitMag, fitMLE, 'r-', 'LineWidth', 1.5);

    % linear regression fit
    fitRegression = 10.^(polyval(p, fitMag));
    semilogy(fitMag, fitRegression, ...
        'b--', 'LineWidth', 1.5);

    % Mark magnitude of completeness
    xline(Mc(r), 'k:', 'Mc', 'LineWidth', 1.2);

    % aesthetics
    xlabel('Magnitude');
    ylabel('Cumulative Number of Events');
    title(regions{r});

    legend('Observed', 'MLE fit', 'Regression fit', 'Mc', ...
        'Location', 'southwest');

    grid on;
    hold off;

end

sgtitle('Gutenberg-Richter Relationships by Tectonic Setting');

exportgraphics(gcf, ...
    fullfile(outputFolder, 'Gutenberg_Richter_Comparison.jpg'), ...
    'Resolution', 300);

%% EXPORT SUMMARY TABLE

summaryTable = table(regions', magTypes', Mc, maximumMagnitude, ...
    eventsAboveMc, b_MLE, b_Regression, regressionR2, ...
    a_Total, a_Annual, ...
    'VariableNames', {'Region','MagnitudeType','Mc', ...
    'MaximumMagnitude','EventsAboveMc','b_MLE', ...
    'b_Regression','Regression_R2','a_Total','a_Annual'});

disp(summaryTable);

writetable(summaryTable, ...
    fullfile(outputFolder, 'Gutenberg_Richter_Summary.csv'));

% aaahHHHH done