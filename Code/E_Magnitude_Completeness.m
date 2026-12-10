%% Magnitude of Completeness
% minimum magnitude above which all earthquakes within a certain 
% region are reliably recorded

clear; clc; close all;

% bigger font on figures for reporting purposes
set(groot, 'defaultAxesFontSize', 12)
set(groot, 'defaultAxesLabelFontSizeMultiplier', 14/12)
set(groot, 'defaultAxesTitleFontSizeMultiplier', 16/12)
set(groot, 'defaultTextFontSize', 14, 'defaultTextFontSizeMode', 'manual')
set(groot, 'defaultLegendFontSize', 14, 'defaultLegendFontSizeMode', 'manual')

%% PATHS

% folders
codeFolder = fileparts(mfilename('fullpath'));
projectFolder = fileparts(codeFolder);
dataFolder = fullfile(projectFolder, 'Data');
outputFolder = fullfile(projectFolder, 'Report', 'Magnitude_Completeness');

% make Report/Magnitude_Completeness folder if it doesn't exist
if ~exist(outputFolder, 'dir')
    mkdir(outputFolder);
end

% regions, file suffixes, and selected magnitude types
regions = {'SoCal', 'Japan', 'Nepal', 'NewMadrid'};
suffixes = {'CA_USGS', 'JP_USGS', 'NP_USGS', 'NM_USGS'};
magTypes = {'ml', 'mb', 'mb', 'md'};

% settings
binWidth = 0.1;     % for magnitude groups
fitLevel = 90;      % minimum goodness of fit required

%% INITIALIZE STORAGE

nRegions = length(regions);

Mc_MAXC = nan(nRegions, 1);     % storess MAXC estimate
Mc_GFT = nan(nRegions, 1);      % GFT estimate
% NaN if estimate has not been calculated

eventCount = zeros(nRegions, 1); % number of eqs in each filtered catalog

gftMag = cell(nRegions, 1);     % candidate magnitudes for GFT
gftScore = cell(nRegions, 1);   % corresponding GFT percentages
catalogMag = cell(nRegions, 1); % mag values for each region

%% COMPLETENESS CALCULATIONS

figure('Position', [100 100 600 500]);

for r = 1:nRegions
    %% Load Catalog
    fileName = [regions{r} '_' suffixes{r} '_2000_2025_' magTypes{r} '.csv'];
    filePath = fullfile(dataFolder, regions{r}, 'Processed', fileName);

    T = readtable(filePath); % import catalog as table
    mag = T.mag; % extract magnitudes

    eventCount(r) = length(mag); % number of EQs
    catalogMag{r} = mag; % save this

    %% Magnitude Distribution
    edges = binWidth * (floor(min(mag)/binWidth):ceil(max(mag)/binWidth)+1);
        % to make sure it uses 0.1 multiples for edges
        
    % incremental frequency distribution
    counts = histcounts(mag, edges); % counts number of EQ in each interval
    magBins = edges(1:end-1) + binWidth/2; % center
    
    % culumalitive freq dist ( counts EQs at and above each magnitude )
    cumulativeCounts = fliplr(cumsum(fliplr(counts)));

    %% Method 1: MAXC
    % Woessner and Wiemer (2005)
    [~, maxIndex] = max(counts); % bin with the most eqs
    Mc_MAXC(r) = magBins(maxIndex) + 0.2; % MAXC + 0.2 correction

    %% Method 2: GFT 
    % Wiemer and Wyss (2000)
    candidateMag = [];
    scores = []; % corresponding goodness %

    % Test mulitple candidate magnitudes cutoffs against theoretical G-R dist
    for i = 1:length(magBins)-4 
       
        % require at least 50 events above threshold
        if cumulativeCounts(i) < 50
            continue
        end

        % require at least 5 NONZERO bins above cutoff
        fitBins = i:length(magBins);
        fitBins = fitBins(cumulativeCounts(fitBins) > 0);
        
        if length(fitBins) < 5
            continue
        end

        % calculate b-value above candidate Mc
        Mc = magBins(i); % current candidate (center of bin)
        selectMag = mag(mag >= Mc - binWidth/2); % EQs above lower edge of bin

        b = log10(exp(1)) / (mean(selectMag) - (Mc - binWidth/2));
            % Aki (1965) maximum-likelihood estimator with a 
            % half-bin correction for discrete magnitudes

        % theoretical G-R distribution using calculated b-value
        observed = cumulativeCounts(fitBins);
        predicted = observed(1) .*... % 1st is used as the ref point
            10.^(-b .* (magBins(fitBins) - Mc)); % exponential decreas

        % agreement between observed and predicted
        goodness = 100 * (1 - ...
            sum(abs(observed - predicted)) / sum(observed));

        % store GFT for every candidate mag
        candidateMag(end+1,1) = Mc;
        scores(end+1,1) = goodness;

        % save the first candidate that passes using the criertia
        if isnan(Mc_GFT(r)) && goodness >= fitLevel
            Mc_GFT(r) = Mc;
        end        
        % continue evaluating after passing though for plotting
        
    end

    gftMag{r} = candidateMag;
    gftScore{r} = scores;


    %% PLOTTING

    % Magnitude Completeness by region
    subplot(2, 2, r);

    % incremental frequency distribution
    validCounts = counts > 0;
    hIncr = bar(magBins(validCounts), counts(validCounts), 1, ...
        'FaceColor', [0.75 0.65 0.95], 'EdgeColor', [0.5 0.2 0.8]);
    hold on;

    % cumulative frequency distribution
    valid = cumulativeCounts > 0;
    hCum = semilogy(magBins(valid), cumulativeCounts(valid), ...
        'ko-', 'MarkerFaceColor', [0.4 0.1 0.8], ...
        'MarkerSize', 4, 'LineWidth', 1);

    % completeness lines
    hMAXC = xline(Mc_MAXC(r), '--b', 'LineWidth', 1.2);
    hGFT = [];

    if ~isnan(Mc_GFT(r))
        hGFT = xline(Mc_GFT(r), '--r', 'LineWidth', 1.2);
    end

    % legend on first plot only
    if r == 1
        if ~isempty(hGFT)
            legend([hCum hIncr hMAXC hGFT], ...
                {'Cumulative', 'Incremental', 'MAXC', 'GFT 90%'}, ...
                'Location', 'northeast');
        else
            legend([hCum hIncr hMAXC], ...
                {'Cumulative', 'Incremental', 'MAXC'}, ...
                'Location', 'northeast');
        end
    end

    set(gca, 'YScale', 'log');

    xlabel('Magnitude');
    ylabel('Number of Earthquakes');
    title(regions{r});
    grid on;
    hold off;

    fprintf('%s: MAXC = %.2f, GFT = %.2f\n', ...
        regions{r}, Mc_MAXC(r), Mc_GFT(r));

end

% save frequency-magnitude figure
sgtitle('Magnitude Completeness by Region');
saveas(gcf, fullfile(outputFolder, 'Magnitude_Completeness.jpg'));

%% GFT PlOTS BY REGION
figure('Position', [100 100 600 500]);

for r = 1:nRegions

    subplot(2, 2, r);

    plot(gftMag{r}, gftScore{r}, 'ko-', 'MarkerSize', 4);
    hold on;

    yline(90, '--', '90%', 'Color', [0 0.5 0]);

    if ~isnan(Mc_GFT(r))
        xline(Mc_GFT(r), '--r', 'Mc'); % first candidate
    end

    ylim([50 100])
    xlabel('Candidate Magnitude of Completeness');
    ylabel('Goodness of Fit (%)');
    title(regions{r});
    grid on;
    hold off;
end

sgtitle('GFT Goodness of Fit by Region');
saveas(gcf, fullfile(outputFolder, 'GFT_Goodness_of_Fit.jpg'));

%% STABILITY ANALYSIS
% how G-R b-value changes as the min magnitude cutoff increases

% Initialize storage
bMag = cell(nRegions, 1);    % mag cutoffs tested
bValues = cell(nRegions, 1); % corresponding b-value
bEventCount = cell(nRegions, 1); % number of EQs above this mag

b_MAXC = nan(nRegions, 1);   % b-value at MAXC cutoff
b_GFT = nan(nRegions, 1);    % b-value at GFT cutoff
n_MAXC = zeros(nRegions, 1); % number of EQs above MAXC cutoff
n_GFT = zeros(nRegions, 1);  % and GFT 

figure('Position', [100 100 600 500]);

% performing stability analysis for each region
for r = 1:nRegions

    mag = catalogMag{r}; % magnitude data stored earlier for the region

    % start at center of minimum magnitude bin
    startMc = floor(min(mag)/binWidth)*binWidth + binWidth/2;

    % evaluating at discrete magnitudes (defined by bin width)
    cutoffs = startMc:binWidth:max(mag);
    lower = cutoffs - binWidth/2; % lower bin edge
    
    % storage
    b = nan(size(cutoffs));
    nEvents = zeros(size(cutoffs)); % above cutoff

    % Caclculate b-values at each cuttoff
    % ======================================
    for i = 1:length(cutoffs)

        selectMag = mag(mag >= cutoffs(i));
        nEvents(i) = length(selectMag);

        if nEvents(i) >= 50
            b(i) = log10(exp(1)) / ...
                (mean(selectMag) - (cutoffs(i) - binWidth/2));
        end
    end
    % ======================================

    % Store results
    bMag{r} = cutoffs;
    bValues{r} = b;
    bEventCount{r} = nEvents;

    % b-value and event count at MAXC
    idx = find(cutoffs == Mc_MAXC(r), 1);
    b_MAXC(r) = b(idx);
    n_MAXC(r) = nEvents(idx);

    % b-value and event count at GFT
    if ~isnan(Mc_GFT(r))
        idx = find(cutoffs == Mc_GFT(r), 1);
        b_GFT(r) = b(idx);
        n_GFT(r) = nEvents(idx);
    end

    % plot stability
    subplot(2, 2, r);
    plot(cutoffs, b, 'ko-', 'MarkerSize', 4);
    hold on;
    xline(Mc_MAXC(r), '--b', 'MAXC','LabelVerticalAlignment', 'bottom');

    if ~isnan(Mc_GFT(r))
        xline(Mc_GFT(r), '--r', 'GFT');
    end

    xlabel('Magnitude Cutoff');
    ylabel('b-value');
    ylim([0.2 2]);
    title(regions{r});
    grid on;
end

sgtitle('b-value Stability by Region');
saveas(gcf, fullfile(outputFolder, 'b_Value_Stability.jpg'));

% save stability results
stabilityRegion = [];
stabilityMc = [];
stabilityB = [];
stabilityN = [];

for r = 1:nRegions
    n = length(bMag{r});

    stabilityRegion = [stabilityRegion; repmat(regions(r), n, 1)];
    stabilityMc = [stabilityMc; bMag{r}(:)];
    stabilityB = [stabilityB; bValues{r}(:)];
    stabilityN = [stabilityN; bEventCount{r}(:)];
end

stabilityResults = table(stabilityRegion, stabilityMc, ...
    stabilityB, stabilityN, ...
    'VariableNames', {'Region', 'MagnitudeCutoff', ...
    'bValue', 'EventsAboveCutoff'});
writetable(stabilityResults, fullfile(outputFolder, ...
    'b_Value_Stability.csv'));

% compare MAXC and GFT
McComparison = table(regions', Mc_MAXC, Mc_GFT, ...
    b_MAXC, b_GFT, n_MAXC, n_GFT, ...
    'VariableNames', {'Region', 'Mc_MAXC', 'Mc_GFT', ...
    'b_MAXC', 'b_GFT', 'Events_MAXC', 'Events_GFT'});
writetable(McComparison, fullfile(outputFolder, ...
    'MAXC_GFT_Comparison.csv'));

disp(McComparison);


%% EXPORT CSVs

gftRegion = {};
gftCandidate = [];
gftFit = [];

for r = 1:nRegions
    n = length(gftMag{r});

    gftRegion = [gftRegion; repmat(regions(r), n, 1)];
    gftCandidate = [gftCandidate; gftMag{r}];
    gftFit = [gftFit; gftScore{r}];
end

gftResults = table(gftRegion, gftCandidate, gftFit, ...
    'VariableNames', {'Region', 'CandidateMc', 'GoodnessOfFit'});
writetable(gftResults, fullfile(outputFolder, ...
    'GFT_Goodness_of_Fit.csv'));

% save summary
results = table(regions', eventCount, Mc_MAXC, Mc_GFT, ...
    'VariableNames', {'Region', 'TotalEvents', 'Mc_MAXC', ...
    'Mc_GFT_90'});
writetable(results, fullfile(outputFolder, ...
    'Magnitude_Completeness_Summary.csv'));

disp(results);