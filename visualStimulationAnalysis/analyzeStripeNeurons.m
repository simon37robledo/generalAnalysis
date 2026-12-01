function results = analyzeStripeNeurons(exList, params)
% analyzeStripeNeurons  Compare stripe-classified neurons (MB vs SB) and
%                       look at their cortical depths.
%
%   Loads the cached SpatialTuningIndex table for the given exList /
%   parameter combination, joins it with cortical depths obtained via
%   getUnitDepths (source coorZ; was getNeuronDepths until 2026-11-12), and produces two figures:
%
%     (1) Stripeness swarm plot:
%         MB stripeBestScore  vs  SB stripeBestScore  for the union of
%         neurons classified as stripe in EITHER stim type.  Paired
%         difference column shown; p-value via hierBoot on the per-neuron
%         differences (two-tailed).
%
%     (2) Depth swarm plot:
%         Four groups, side by side:
%             MB stripe   |  SB stripe   |  MB resp (non-stripe)  |  SB resp (non-stripe)
%         Bootstrap means and 95% CIs overlaid.  Pairwise two-tailed
%         hierBoot p-values reported for:
%             MB stripe   vs  MB resp
%             SB stripe   vs  SB resp
%             MB stripe   vs  SB stripe
%
%   PARAMETERS (must match the SpatialTuningIndex run that produced the cache)
%       indexType, onOff, sizeIdx, lumValue      condition filter (lumValue = pixel value, 255 = white)
%       useRF, prefDir, allResponsive, unionResponsive   filename-tag flags
%       nBoot      number of bootstrap resamples for hierBoot          (10000)
%       Alpha      transparency for swarm dots                          (0.4)
%       plot       generate and save figures                            (true)
%       saveDepthMap   cache the (exp,phyID) → depth lookup in tbl     (true)
%
%   OUTPUTS  (struct)
%       stripeData   long-format table fed to the swarm plot
%       depthData    long-format table for the depth plot
%       pStripe      paired-difference p-value (MB vs SB stripeness)
%       pDepth       struct of pairwise depth comparison p-values
%       figSwarm     handle to the stripeness swarm figure
%       figDepth     handle to the depth swarm figure
%       joinedTbl    full tbl with depth_um column appended (saved to disk)

arguments
    exList   double
    params.indexType        string  = "L_amplitude_diff"
    params.onOff            double  = 1
    params.sizeIdx          double  = 1
    params.lumValue         double  = 255   % luminance (pixel value) kept by SpatialTuningIndex
    params.useRF            logical = true
    params.prefDir          logical = true
    params.allResponsive    logical = false
    params.unionResponsive  logical = false
    params.splitHalf        logical = true    % must match the SpatialTuningIndex run (cache-name tag)
    params.nBoot            double  = 10000
    params.Alpha            double  = 0.4
    params.plot             logical = true
    params.plotLegend       logical = false
    params.PaperFig         logical = false
    params.zStim            string  = "linearlyMovingBall"  % "linearlyMovingBall" | "rectGrid" | "both"
    params.idxStim          string  = "linearlyMovingBall"  % "linearlyMovingBall" | "rectGrid" | "both"
    params.exclusionList    cell    = {}   % manual QC overrides: N x 3 cell, one
                                            % row per unit to drop from the stripe
                                            % group: {stimulus, experimentNum, phyID}
                                            % e.g. {"rectGrid", 49, 185; "rectGrid", 84, 576}
    params.dirTuningFile    char    = 'W:\Large_scale_mapping_NP\Paper_figs\Fig5_directionTuning_units.mat'
                                            % Figure 5 per-unit tuning table (U): OSI/DSIcorr/pDSI source
    params.outDir           char    = 'W:\Large_scale_mapping_NP\Paper_figs'   % where the per-direction panel and CSVs are saved (PaperFig)
end

rng(0, 'twister');                                % reproducible hierarchical bootstraps (unseeded until 2026-11-12)

% =========================================================================
% 1.  Locate and load the cached SpatialTuningIndex results
% =========================================================================
NP_first = loadNPclassFromTable(exList(1));
vs_first = linearlyMovingBallAnalysis(NP_first, MultipleOffsets=false);   % paths only: any MB session
saveDir  = fullfile(npDataRoot(), 'lizards', 'Combined_lizard_analysis');   % W: (sil3) for every recording, 2026-11-18

stimTypes    = ["linearlyMovingBall", "rectGrid"];
stimLabel    = strjoin(stimTypes, '-');
rfLabel      = ''; if params.useRF,           rfLabel      = '_RF';      end
prefLabel    = ''; if params.prefDir,         prefLabel    = '_prefDir'; end
allRespLabel = ''; if params.allResponsive,   allRespLabel = '_allResp'; end
unionLabel   = ''; if params.unionResponsive, unionLabel   = '_union';   end
splitLabel   = ''; if params.splitHalf,       splitLabel   = '_splitHalf'; end   % split-half index
nameOfFile   = sprintf('\\Ex_%d-%d_SpatialTuningIndex_%s%s%s%s%s%s_presence.mat', ...
    exList(1), exList(end), stimLabel, rfLabel, prefLabel, allRespLabel, unionLabel, splitLabel);  % same name as SpatialTuningIndex writes
fullPath = [saveDir nameOfFile];

if ~exist(fullPath, 'file')
    error(['SpatialTuningIndex cache not found:\n  %s\n' ...
           'Run SpatialTuningIndex with detectStripe=true and matching params first.'], ...
           fullPath);
end
S   = load(fullPath);
tbl = S.tbl;
fprintf('Loaded %s\n', fullPath);

if ~ismember('isStripe', tbl.Properties.VariableNames)
    error('Cached table lacks stripe columns. Re-run SpatialTuningIndex with detectStripe=true.');
end
assert(isfield(S, 'stripeMBRatioThr') && abs(S.stripeMBRatioThr - figureDesign().stripeMBRatioThr) < 1e-12, ...
    'analyzeStripeNeurons:stripeCalibration', ['%s holds MB stripes without the empirical threshold (cache from before ' ...
    '2026-11-29): rerun Fig2_SpatialTuning.'], fullPath);           % never report the uncalibrated MB stripes

% Apply the same condition filter that SpatialTuningIndex uses for plotting
if ~ismember('lumValue', tbl.Properties.VariableNames)          % cache from before the luminance fix (index 1 = black there)
    error('Cached table lacks lumValue (old cache). Re-run SpatialTuningIndex.');
end
idxCond = tbl.onOff == params.onOff & tbl.sizeIdx == params.sizeIdx & tbl.lumValue == params.lumValue;   % luminance by value
tbl     = tbl(idxCond, :);

% =========================================================================
% 1b.  Manual QC exclusions (params.exclusionList)
%      Overrides isStripe -> false for specific (stimulus, exp, phyID)
%      units without deleting their row from tbl, so RF data for excluded
%      units stays available in results.joinedTbl (filter on
%      isStripe | stripeExcluded to recover the full stripe-candidate set).
%      Excluded units fall into the "responsive non-stripe" group used by
%      every downstream comparison, since isStripe is the exact column
%      that group split is keyed on in section 3 below.
% =========================================================================
tbl.stripeExcluded = false(height(tbl), 1);
for ei = 1:size(params.exclusionList, 1)
    exStim = string(params.exclusionList{ei,1});
    exExp  = params.exclusionList{ei,2};
    exPhy  = params.exclusionList{ei,3};

    match = tbl.stimulus == exStim & ...
            str2double(string(tbl.experimentNum)) == exExp & ...
            tbl.phyID == exPhy;

    if ~any(match)
        warning('exclusionList entry [%s, exp %d, phy %d] matched no rows in tbl (already filtered out, or a typo).', ...
            exStim, exExp, exPhy);
        continue
    end

    tbl.isStripe(match)       = false;   % reclassify as non-stripe for stats/plots
    tbl.stripeExcluded(match) = true;    % audit trail: this unit was manually dropped
end
if any(tbl.stripeExcluded)
    fprintf('  Manually excluded %d unit(s) from stripe classification via exclusionList.\n', ...
        sum(tbl.stripeExcluded));
end

% =========================================================================
% 2.  Load (or compute) cortical depths and join into tbl
% =========================================================================
% Depths from getUnitDepths (Kilosort channel from cluster_info.tsv looked up in
% channel_positions.npy; source coorZ, as Figure 6). Replaces getNeuronDepths, which
% indexed the channel layout with convertPhySorting2tIc's ic(1,:): off by one channel
% in most recordings and by 180-1080 um on 4-shank probes (recs 41, 51-53; checked
% 2026-11-12), and it left 126 of 484 Figure 2 rows without a depth.
depthFile = fullfile(saveDir, 'UnitDepths_coorZ.mat');           % cache of getUnitDepths(..., source="coorZ")
if isfile(depthFile)
    D = load(depthFile, 'D').D;                                  % cached per-unit depth table
    missingEx = setdiff(exList, unique(D.exp));                  % recordings requested but absent from the cache
    if ~isempty(missingEx)                                       % stale cache: recompute rather than leave NaN depths
        warning('analyzeStripeNeurons:depthCache', ...
            'UnitDepths cache lacks experiment(s) %s: recomputing with getUnitDepths.', mat2str(missingEx));
        D = getUnitDepths(exList, source="coorZ");               % depth per good unit
        save(depthFile, 'D');                                    % refresh the cache
    else
        fprintf('Loaded cached depths from %s\n', depthFile);
    end
else
    fprintf('Depth cache not found: running getUnitDepths...\n');
    D = getUnitDepths(exList, source="coorZ");                   % depth per good unit
    save(depthFile, 'D');                                        % cache for later runs
end
D = D(ismember(D.exp, exList), :);                               % requested recordings only
assert(height(unique(D(:, {'exp','phyID'}))) == height(D), ...
    'analyzeStripeNeurons: duplicate (experiment, phyID) keys in the depth table.');   % one depth per unit
if any(~D.depthValid)                                            % surface reference wrong for that insertion
    warning('analyzeStripeNeurons:invalidDepth', ...
        '%d units in recordings %s have depthValid = false (units above the surface): their depth is set to NaN.', ...
        sum(~D.depthValid), mat2str(unique(D.exp(~D.depthValid))'));   % explicit: these rows lose their depth
end

% Build (experiment, phyID) → depth lookup (the SpatialTuningIndex table uses phyID)
depthMap = containers.Map('KeyType', 'char', 'ValueType', 'double');
for k = 1:height(D)
    dk = D.depthUm(k);                                           % depth below the surface (um)
    if ~D.depthValid(k), dk = NaN; end                           % unusable surface reference
    depthMap(sprintf('%d_%d', D.exp(k), D.phyID(k))) = dk;       % key: experiment_phyID
end

% Append depth_um column
tbl.depth_um = nan(height(tbl), 1);
for ri = 1:height(tbl)
    ex_ri = str2double(string(tbl.experimentNum(ri)));
    key   = sprintf('%d_%d', ex_ri, tbl.phyID(ri));
    if depthMap.isKey(key)
        tbl.depth_um(ri) = depthMap(key);
    end
end
nDepthOK = sum(~isnan(tbl.depth_um));
fprintf('  Depth assigned to %d/%d rows (%d missing).\n', ...
    nDepthOK, height(tbl), height(tbl)-nDepthOK);

% =========================================================================
% 2b. Responsiveness z-score: the Figure-1 statistics (cached ZScoreU),
%     read per experiment×stimulus, then joined by phyID. Must run
%     before section 3 so the four group tables inherit the zResp column.
% =========================================================================
zp = struct();              % no settings: z comes from the StatisticsPerNeuron cache

tbl.zResp = nan(height(tbl), 1);
zCache    = containers.Map('KeyType','char','ValueType','any');   % key 'exp_stim'
unmatchedZPhy = containers.Map('KeyType','char','ValueType','any');  % key 'exp_stim' -> phyIDs that failed to match (for the loud warning below)

for ri = 1:height(tbl)
    ex_ri   = str2double(string(tbl.experimentNum(ri)));
    stim_ri = string(tbl.stimulus(ri));
    key     = sprintf('%d_%s', ex_ri, stim_ri);

    if ~zCache.isKey(key)
        try
            NP_ri = loadNPclassFromTable(ex_ri);
            switch stim_ri
                case "linearlyMovingBall", obj_ri = linearlyMovingBallAnalysis(NP_ri);
                case "rectGrid",           obj_ri = rectGridAnalysis(NP_ri);
                otherwise,                 obj_ri = [];
            end
            if isempty(obj_ri)
                zCache(key) = struct('z', [], 'phy', []);
            else
                [z_ri, phy_ri] = computeResponsivenessZ(obj_ri, zp);
                zCache(key) = struct('z', z_ri, 'phy', phy_ri);
            end
        catch ME
            if strcmp(ME.identifier, 'StatisticsPerNeuron:staleCacheVersion')
                rethrow(ME);                                   % outdated statistics: never skip silently
            end
            warning('z-score failed for exp %d %s: %s', ex_ri, stim_ri, ME.message);
            zCache(key) = struct('z', [], 'phy', []);
        end
    end

    zc = zCache(key);
    if ~isempty(zc.phy)
        idx = find(zc.phy == tbl.phyID(ri), 1);
        if ~isempty(idx)
            tbl.zResp(ri) = zc.z(idx);
        else
            % phyID from the cached SpatialTuningIndex table was not found
            % among this experiment's freshly-loaded good units (e.g. the
            % spike sorting/curation changed since the cache was built).
            % This is the silent path that produces NaN with no warning —
            % record it here so we can report it once per (exp,stim) below
            % instead of one warning per row.
            if ~unmatchedZPhy.isKey(key), unmatchedZPhy(key) = []; end
            unmatchedZPhy(key) = [unmatchedZPhy(key), tbl.phyID(ri)];
        end
    end
end
fprintf('  z-score assigned to %d/%d rows.\n', sum(~isnan(tbl.zResp)), height(tbl));

% Loudly report every (experiment,stim) with at least one unmatched phyID —
% a silent identity mismatch here is otherwise indistinguishable from a
% legitimate "not responsive" NaN.
unmatchedZKeys = keys(unmatchedZPhy);
for ki = 1:numel(unmatchedZKeys)
    k = unmatchedZKeys{ki};
    warning('zResp: %d phyID(s) not found in good-unit list for %s: %s', ...
        numel(unmatchedZPhy(k)), k, mat2str(unmatchedZPhy(k)));
end

% =========================================================================
% 2c. Direction/orientation tuning (OSI, DSIcorr, pDSI) for MB neurons.
%     From the Figure 5 per-unit table (directionTuningUnits: MB at the
%     RF-cell crossing, per-unit speed), joined on (experiment, phyID).
%     rectGrid has no direction category, so SB rows stay NaN.
% =========================================================================
tbl.OSI     = nan(height(tbl), 1);                               % orientation selectivity (Figure 5)
tbl.DSIcorr = nan(height(tbl), 1);                               % DSI minus its shuffled-label mean (Figure 5)
tbl.pDSI    = nan(height(tbl), 1);                               % direction-label permutation p (Figure 5)

if ~exist(params.dirTuningFile, 'file')                          % Figure 5 must have run first
    error('analyzeStripeNeurons:noDirTuning', ...
        'Figure 5 tuning table not found:\n  %s\nRun Fig5_DirectionTuning.m first.', params.dirTuningFile);
end
F5 = load(params.dirTuningFile, 'U');                            % per-unit table U
U5 = F5.U(F5.U.stim == "MB", {'exp','phyID','OSI','DSIcorr','pDSI','responsive','present'});   % MB rows only
assert(height(unique(U5(:, {'exp','phyID'}))) == height(U5), ...
    'analyzeStripeNeurons: duplicate (exp, phyID) keys in the Figure 5 MB table.');   % one row per unit

isMB  = tbl.stimulus == "linearlyMovingBall";                    % MB rows of the stripe table
mbKey = table(str2double(string(tbl.experimentNum(isMB))), tbl.phyID(isMB), find(isMB), ...
    'VariableNames', {'exp','phyID','row'});                     % categorical experimentNum -> number
[J, ~, iU] = innerjoin(mbKey, U5, 'Keys', {'exp','phyID'});      % pair by key, not by row position
tbl.OSI(J.row)     = J.OSI;                                      % copy the Figure 5 values
tbl.DSIcorr(J.row) = J.DSIcorr;
tbl.pDSI(J.row)    = J.pDSI;
fprintf('  OSI/DSIcorr assigned to %d/%d MB rows (Figure 5 table).\n', height(J), height(mbKey));

nSel = sum(~(U5.responsive(iU) & U5.present(iU)));               % joined units outside the Figure 5 unit set
if nSel > 0                                                      % Figure 2 and Figure 5 selections disagree
    warning('analyzeStripeNeurons:dirTuningSelection', ...
        'OSI/DSI: %d MB unit(s) are not responsive+present in the Figure 5 table.', nSel);
end

% Loudly report every experiment with at least one unmatched phyID.
unmatched = mbKey(~ismember(mbKey.row, J.row), :);               % MB rows without a Figure 5 match
for ex_u = unique(unmatched.exp)'
    warning('OSI/DSI: %d phyID(s) not found in the Figure 5 MB table for exp %d: %s', ...
        sum(unmatched.exp == ex_u), ex_u, mat2str(unmatched.phyID(unmatched.exp == ex_u)'));
end

% =========================================================================
% 3.  Split rows into the four groups of interest
% =========================================================================
mbAll    = tbl(tbl.stimulus == "linearlyMovingBall", :);
sbAll    = tbl(tbl.stimulus == "rectGrid",           :);
mbStripe = mbAll(mbAll.isStripe,  :);
sbStripe = sbAll(sbAll.isStripe,  :);
mbNonStr = mbAll(~mbAll.isStripe, :);
sbNonStr = sbAll(~sbAll.isStripe, :);

fprintf('\nStripe summary (condition onOff=%d, size=%d, lum=%d):\n', ...
    params.onOff, params.sizeIdx, params.lumValue);              % luminance as pixel value
fprintf('  MB stripe: %4d / %4d responsive (%.1f%%)\n', ...
    height(mbStripe), height(mbAll), 100*height(mbStripe)/max(1,height(mbAll)));
fprintf('  SB stripe: %4d / %4d responsive (%.1f%%)\n', ...
    height(sbStripe), height(sbAll), 100*height(sbStripe)/max(1,height(sbAll)));

% =========================================================================
% 4.  STRIPENESS SWARM — MB stripe vs SB stripe (two independent groups)
%     Uses stripeBestScore of neurons that PASSED the stripe test only.
%     With allResponsive=true the two pools are independent, so we use a
%     two-sample hierBoot rather than a paired difference.
% =========================================================================

% Add value column pointing at stripeBestScore
mbStripe.value     = mbStripe.stripeBestScore;
mbStripe.insertion = mbStripe.experimentNum;
sbStripe.value     = sbStripe.stripeBestScore;
sbStripe.insertion = sbStripe.experimentNum;

% Rename stimulus labels to short forms
mbStripe.stimulus(mbStripe.stimulus == "linearlyMovingBall") = "MB";
sbStripe.stimulus(sbStripe.stimulus == "rectGrid")           = "SB";

% Overwrite NeurID with the phy cluster ID (phyID), not the raw cache's
% running index — matches the convention used by every other output
% table below (depthData, zData, tuneData, idxData), and is required so
% NeurID can actually be traced back to a real neuron.
mbStripe.NeurID = mbStripe.phyID;
sbStripe.NeurID = sbStripe.phyID;

% Long-format table — two independent groups, no NaN rows
tblStripe = [mbStripe(:, {'value','stimulus','insertion','animal','NeurID'}); ...
             sbStripe(:, {'value','stimulus','insertion','animal','NeurID'})];


% Descriptive only, no p-value: both groups are selected BY this score
% (they passed the stripe test), and the MB score is a maximum over
% directions while SB has one map, so the two are not comparable by test.
% (The swarm plot still shows each group's hierarchical-bootstrap CI.)
pStripe = NaN;                                                % no test


fprintf('\n  Stripeness MB (n=%d) vs SB (n=%d): two-sample two-tailed p = %.4f\n', ...
    height(mbStripe), height(sbStripe), pStripe);

results.stripeData = tblStripe;
results.pStripe    = pStripe;

% --- Section 4 plot: stripeness swarm ---
if params.plot
    yMaxVis = max(tblStripe.value, [], 'omitnan') * 1.15;  % ensure all dots visible
    pairs   = {'MB','SB'};
    figSwarm = plotSwarmBootstrapWithComparisons(tblStripe, pairs, pStripe, {'value'}, ...
        yLegend         = 'Stripe score S', ...                % short label so it is not clipped (2026-11-30 layout fix)
        yMaxVis         = yMaxVis, ...
        diff            = false, ...
        showBothAndDiff = false, ...
        Alpha           = params.Alpha, ...
        plotMeanSem     = true, ...
        drawLines       = false);

    ax = gca;
    ax.YAxis.FontSize = figStyle().axes;  ax.YAxis.FontName = 'helvetica';   % shared axes font size (2026-11-30 talk feedback)
    ax.XAxis.FontSize = figStyle().axes;  ax.XAxis.FontName = 'helvetica';   % shared axes font size (2026-11-30 talk feedback)
    set(figSwarm, 'Units', 'centimeters', 'Position', [10 10 5 5]);

   if params.PaperFig
        vs_first.printFig(figSwarm, sprintf('StripeNeurons-swarm-%s', params.indexType), ...
            PaperFig = params.PaperFig);
    end

    results.figSwarm = figSwarm;
end

% =========================================================================
% 5.  DEPTH PLOT (4 groups: stripe vs responsive non-stripe for MB and SB)
% =========================================================================
groupOrder = {'MB stripe', 'SB stripe', 'MB resp', 'SB resp'};
groupRows  = {mbStripe,    sbStripe,    mbNonStr,  sbNonStr};

% Build long-format depth table — one row per neuron per group
depthData = table([], categorical([]), categorical([]), categorical([]), [], ...
    'VariableNames', {'depth','group','insertion','animal','NeurID'});
for gi = 1:numel(groupOrder)
    rows = groupRows{gi};
    if isempty(rows), continue; end
    keep = ~isnan(rows.depth_um);
    if ~any(keep), continue; end
    addTbl = table(rows.depth_um(keep), ...
        categorical(repmat(groupOrder(gi), sum(keep), 1)), ...
        rows.experimentNum(keep), ...
        rows.animal(keep), ...
        rows.phyID(keep), ...
        'VariableNames', {'depth','group','insertion','animal','NeurID'});
    depthData = [depthData; addTbl]; %#ok<AGROW>
end

fprintf('\nDepth groups (rows with depth):\n');
for gi = 1:numel(groupOrder)
    fprintf('  %-10s n=%d\n', groupOrder{gi}, sum(depthData.group == groupOrder{gi}));
end

results.depthData = depthData;

% Pairwise hierBoot (two-tailed) — three comparisons of interest
results.pDepth.MBstripe_vs_MBresp   = compareGroupsHB(depthData, 'depth', 'MB stripe', 'MB resp',   params.nBoot);
results.pDepth.SBstripe_vs_SBresp   = compareGroupsHB(depthData, 'depth', 'SB stripe', 'SB resp',   params.nBoot);
results.pDepth.MBstripe_vs_SBstripe = compareGroupsHB(depthData, 'depth', 'MB stripe', 'SB stripe', params.nBoot);

fprintf('\nDepth comparisons (two-tailed hierBoot p):\n');
fprintf('  MB stripe  vs  MB resp   : p = %.4f\n', results.pDepth.MBstripe_vs_MBresp);
fprintf('  SB stripe  vs  SB resp   : p = %.4f\n', results.pDepth.SBstripe_vs_SBresp);
fprintf('  MB stripe  vs  SB stripe : p = %.4f\n', results.pDepth.MBstripe_vs_SBstripe);

% --- Section 5 plot: depth swarm with significance brackets ---
if params.plot
    figDepth = figure('Units','centimeters','Position',[5 5 14 8]);
    hold on;
    nG = numel(groupOrder);

    % Global animal → color mapping (consistent across all four groups)
    allAnimalNames = categories(removecats(depthData.animal));
    nAnimals       = numel(allAnimalNames);
    animalCmap     = lines(max(nAnimals, 1));

    for gi = 1:nG
        rows = depthData(depthData.group == groupOrder{gi}, :);
        if isempty(rows), continue; end

        [~, animalIdx] = ismember(string(rows.animal), allAnimalNames);
        dotColors = animalCmap(animalIdx, :);

        swarmchart(gi * ones(height(rows), 1), rows.depth, ...
            16, dotColors, 'filled', ...
            'XJitter',         'density', ...
            'XJitterWidth',    0.35, ...
            'MarkerFaceAlpha', 0.65, ...
            'MarkerEdgeColor', 'none');

        try
            bM = hierBootMatchFreq(rows.depth, params.nBoot, ...
                          double(rows.animal), double(rows.insertion));   % levels: animal (top), then insertion
            m  = mean(bM);
            ci = prctile(bM, [2.5 97.5]);
            errorbar(gi, m, m-ci(1), ci(2)-m, 'k', ...
                'LineWidth', 1.5, 'CapSize', 8);
            plot(gi, m, 'ko', 'MarkerFaceColor','w', ...
                'MarkerSize', 7, 'LineWidth', 1.5);
        catch ME
            warning('hierBoot failed for %s: %s', groupOrder{gi}, ME.message);
        end
    end

    % Significance brackets (reversed Y-axis: smaller depth = top of plot)
    allDepths   = depthData.depth(~isnan(depthData.depth));
    yMin        = min(allDepths);
    yMax        = max(allDepths);
    yRange      = yMax - yMin;
    bracketStep = yRange * 0.06;
    tickH       = yRange * 0.015;

    comps = {
        1, 2, results.pDepth.MBstripe_vs_SBstripe, 1;
        1, 3, results.pDepth.MBstripe_vs_MBresp,   2;
        2, 4, results.pDepth.SBstripe_vs_SBresp,   3;
        };
   
    % Significance brackets — only drawn when p < 0.05
    for ci = 1:size(comps, 1)
        g1 = comps{ci,1};  g2 = comps{ci,2};
        pV = comps{ci,3};  lv = comps{ci,4};

        if isnan(pV) || pV >= 0.05
            continue;   % skip non-significant comparisons — no clutter
        end

        yB = yMin - lv * bracketStep;
        plot([g1 g2], [yB yB],        'k-', 'LineWidth', 1);
        plot([g1 g1], [yB, yB+tickH], 'k-', 'LineWidth', 1);
        plot([g2 g2], [yB, yB+tickH], 'k-', 'LineWidth', 1);
        text((g1+g2)/2, yB+tickH*2.5, sigStars(pV), ...
            'HorizontalAlignment', 'center', ...
            'VerticalAlignment',   'bottom', ...
            'FontSize', 11, 'FontWeight', 'bold');
    end

    % Reserve vertical space only for the highest significant bracket level,
    % plus one extra step of padding so the label isn't clipped at the edge.
    maxSigLevel = 0;
    for ci = 1:size(comps, 1)
        if ~isnan(comps{ci,3}) && comps{ci,3} < 0.05
            maxSigLevel = max(maxSigLevel, comps{ci,4});
        end
    end
    % Extra 2 bracket-steps above the highest significant bracket so the
    % bracket line itself and any tick are never at the very edge.
    ylim([yMin - (maxSigLevel + 2) * bracketStep,  yMax + bracketStep]);


    % Animal legend
    lgdH = gobjects(nAnimals, 1);
    for ai = 1:nAnimals
        lgdH(ai) = plot(nan, nan, 'o', ...
            'Color', animalCmap(ai,:), 'MarkerFaceColor', animalCmap(ai,:), ...
            'MarkerSize', 6, 'DisplayName', allAnimalNames{ai});
    end
    
    if params.plotLegend
        legend(lgdH, 'Location','best', 'FontSize',figStyle().legend, 'Box','off');   % shared legend font size (2026-11-30 talk feedback)
    end

    set(gca, 'XTick',1:nG, 'XTickLabel',groupOrder, ...
        'YDir','reverse', 'XLim',[0.5 nG+0.5], ...
        'FontSize',figStyle().axes, 'FontName','helvetica');   % shared axes font size (2026-11-30 talk feedback)
    ylabel('Depth (\mum)', 'FontSize', figStyle().label);   % shared label font size (2026-11-30 talk feedback)
    xtickangle(20);
    if figStyle().stimIcons, iconGroupTicks(gca, groupOrder); end   % stimulus icons + unit-set word instead of the text ticks (switch off by default)
    title('Depth: stripe vs responsive non-stripe', 'FontSize', figStyle().title);   % shared title font size (2026-11-30 talk feedback)
    box on;  hold off;


    if params.PaperFig
        vs_first.printFig(figDepth, sprintf('StripeNeurons_depth_%s', params.indexType), ...
            PaperFig = params.PaperFig);
    end

    
    results.figDepth = figDepth;
end

% =========================================================================
% 7.  STRIPE DIRECTION DISTRIBUTION  (MB only) — flat histogram
%     stripeBestDir = index of the highest-SCORE passing direction.
%     Converted to radians, then matched to the 4 cardinal ball directions.
%     Convention: 0 = up, pi/2 = left, pi = down, 3*pi/2 = right (VST trajectories:
%     pi/2 moves x 1560 -> 368 px; as directionTuningUnits and Fig 5). Until 2026-11-12
%     the labels here had left and right swapped.
% =========================================================================
if ~isempty(mbStripe) && ismember('stripeBestDir', mbStripe.Properties.VariableNames)

    dirCache     = containers.Map('KeyType','double','ValueType','any');
    stripeDirRad = nan(height(mbStripe), 1);

    for ri = 1:height(mbStripe)
        ex_ri  = str2double(string(mbStripe.experimentNum(ri)));
        dirIdx = mbStripe.stripeBestDir(ri);
        if isnan(dirIdx), continue; end

        if ~dirCache.isKey(ex_ri)
            try
                NP_ri    = loadNPclassFromTable(ex_ri);
                obj_ri   = linearlyMovingBallAnalysis(NP_ri);
                S_rf_ri  = obj_ri.CalculateReceptiveFields;
                rfSpeed  = S_rf_ri.params.speed;
                NR_ri    = obj_ri.ResponseWindow;
                NV_ri    = NR_ri.(sprintf('Speed%d', rfSpeed)).NeuronVals;
                uDirs_ri = unique(NV_ri(1,:,6));   % sorted unique directions (rad)
                dirCache(ex_ri) = uDirs_ri;
            catch ME
                warning('Could not load directions for exp %d: %s', ex_ri, ME.message);
                dirCache(ex_ri) = [];
            end
        end

        uDirsRad = dirCache(ex_ri);
        if ~isempty(uDirsRad) && dirIdx >= 1 && dirIdx <= numel(uDirsRad)
            stripeDirRad(ri) = uDirsRad(dirIdx);
        end
    end

    results.stripeDirRad = stripeDirRad;

    if params.plot
        validDir = stripeDirRad(~isnan(stripeDirRad));
        if ~isempty(validDir)
            % Reference directions and their cardinal labels
            dirRadRef = [0,    pi/2,    pi,    3*pi/2];
            dirNames  = {'up', 'left', 'down', 'right'};                   % screen motion of 0, pi/2, pi, 3pi/2 (was right/left swapped)

            % Count neurons per direction (tolerance match, wrapped to [0,2pi))
            counts = zeros(1, numel(dirRadRef));
            for k = 1:numel(dirRadRef)
                counts(k) = sum(abs(mod(validDir, 2*pi) - dirRadRef(k)) < 1e-3);
            end

            figDir = figure('Units','centimeters','Position',[5 5 8 6]);
            bar(counts, 0.6, 'FaceColor', [0.85 0.2 0.2], 'EdgeColor', 'none');
            set(gca, 'XTick', 1:numel(dirNames), 'XTickLabel', dirNames, ...
                'FontSize', figStyle().axes, 'FontName', 'helvetica');   % shared axes font size (2026-11-30 talk feedback)
            ylabel('Number of stripe neurons', 'FontSize', figStyle().label);   % shared label font size (2026-11-30 talk feedback)
            xlabel('Ball direction', 'FontSize', figStyle().label);   % shared label font size (2026-11-30 talk feedback)
            title(sprintf('MB stripe best direction (n=%d)', numel(validDir)), ...
                'FontSize', figStyle().title);   % shared title font size (2026-11-30 talk feedback)
            box off;


            if params.PaperFig
                vs_first.printFig(figDir, sprintf('StripeNeurons_dirDist_%s', params.indexType), ...
                    PaperFig = params.PaperFig);
            end
 
            results.figDir = figDir;
        end
    end
end

% =========================================================================
% 7b. STRIPE DIRECTION DISTRIBUTION PER INSERTION — swarm plot + stats
%     Companion to §7's pooled bar chart: instead of one count per
%     direction across all MB stripe neurons, count them separately for
%     each insertion (experiment) so between-insertion/animal variability
%     is visible and testable with this file's hierarchical-bootstrap
%     machinery. Every insertion with >=1 direction-classified MB stripe
%     neuron gets a count-point in ALL FOUR direction groups (0 allowed),
%     keeping the groups paired on the same insertion set — required for
%     a fair hierBootMatchFreq comparison across directions.
% =========================================================================
if exist('stripeDirRad', 'var') && any(~isnan(stripeDirRad))

    % Independent copy of §7's reference directions/labels (those locals
    % only get assigned when params.plot is true there).
    dirRadRef = [0, pi/2, pi, 3*pi/2];    % 0=up, pi/2=left, pi=down, 3pi/2=right (screen motion)
    dirNames  = {'up', 'left', 'down', 'right'};                           % labels in that order (was right/left swapped)

    validMask = ~isnan(stripeDirRad);     % rows with a resolved stripe direction

    % Fixed insertion set shared by all four direction groups (paired design).
    insertionsValid = unique(mbStripe.experimentNum(validMask));
    nInsValid        = numel(insertionsValid);

    % Long-format accumulator table: one row per insertion x direction.
    dirCountData = table([], categorical([]), categorical([]), categorical([]), ...
        'VariableNames', {'count','group','insertion','animal'});

    for ii = 1:nInsValid
        insID    = insertionsValid(ii);                              % this insertion's experimentNum
        insMask  = mbStripe.experimentNum == insID & validMask;      % its valid-direction stripe rows
        insRows  = mbStripe(insMask, :);
        insDirs  = stripeDirRad(insMask);                            % their resolved directions (rad)

        % Hard assertion: an insertion must map to exactly one animal —
        % alignment invariant. A violation means experimentNum collided
        % across animals (see CLAUDE.md note on globally-unique insertion IDs).
        insAnimals = unique(insRows.animal);
        assert(isscalar(insAnimals), ...
            'analyzeStripeNeurons:mixedAnimalInsertion', ...
            'Insertion %s maps to %d animals (%s) — experimentNum must be globally unique per animal.', ...
            string(insID), numel(insAnimals), strjoin(string(insAnimals), ', '));
        thisAnimal = insAnimals(1);

        % Count this insertion's stripe neurons per direction, including
        % zeros, so all four direction groups share the same insertion set.
        for k = 1:numel(dirRadRef)
            cnt_k  = sum(abs(mod(insDirs, 2*pi) - dirRadRef(k)) < 1e-3);   % tolerance match, same as §7
            newRow = table(cnt_k, categorical(dirNames(k)), insID, thisAnimal, ...
                'VariableNames', {'count','group','insertion','animal'});
            dirCountData = [dirCountData; newRow]; %#ok<AGROW>
        end
    end

    results.dirCountData = dirCountData;

    % Pairwise two-tailed hierBootMatchFreq comparisons, all 6 direction
    % pairs. Raw p-values, no multiple-comparison correction — matches this
    % file's existing convention in §5/§8/§9/§10.
    dirPairs = nchoosek(1:4, 2);      % increasing-index pairs: (1,2)(1,3)(1,4)(2,3)(2,4)(3,4)
    pDirVals = nan(size(dirPairs,1), 1);
    results.pDirCount = struct();
    fprintf('\nMB stripe direction counts per insertion (two-tailed hierBoot p):\n');
    for pp = 1:size(dirPairs,1)
        dA = dirNames{dirPairs(pp,1)};
        dB = dirNames{dirPairs(pp,2)};
        pV = compareGroupsHB(dirCountData, 'count', dA, dB, params.nBoot);
        pDirVals(pp) = pV;
        results.pDirCount.(matlab.lang.makeValidName([dA '_vs_' dB])) = pV;
        fprintf('  %-5s vs %-5s : p = %.4f\n', dA, dB, pV);
    end

    % --- Section 7b plot: per-insertion direction swarm with significance brackets ---
    if params.plot
        figDirSwarm = figure('Units','centimeters','Position',[5 5 14 8]);
        hold on;

        % Global animal -> color mapping, consistent across all four columns.
        allAnimalNames = categories(removecats(dirCountData.animal));
        nAnimals       = numel(allAnimalNames);
        animalCmap     = lines(max(nAnimals, 1));

        for gi = 1:numel(dirNames)
            rows = dirCountData(dirCountData.group == dirNames{gi}, :);
            if isempty(rows), continue; end

            [~, animalIdx] = ismember(string(rows.animal), allAnimalNames);
            dotColors = animalCmap(animalIdx, :);

            swarmchart(gi * ones(height(rows), 1), rows.count, ...
                16, dotColors, 'filled', ...
                'XJitter',         'density', ...
                'XJitterWidth',    0.35, ...
                'MarkerFaceAlpha', 0.65, ...
                'MarkerEdgeColor', 'none');

            try
                bM  = hierBootMatchFreq(rows.count, params.nBoot, ...
                              double(rows.animal), double(rows.insertion));   % levels: animal (top), then insertion
                m   = mean(bM);
                ciB = prctile(bM, [2.5 97.5]);
                errorbar(gi, m, m-ciB(1), ciB(2)-m, 'k', ...
                    'LineWidth', 1.5, 'CapSize', 8);
                plot(gi, m, 'ko', 'MarkerFaceColor','w', ...
                    'MarkerSize', 7, 'LineWidth', 1.5);
            catch ME
                warning('hierBoot failed for %s: %s', dirNames{gi}, ME.message);
            end
        end

        % Significance brackets, stacked outward by direction-index span,
        % drawn only for pairs with p < 0.05 (adjacent pairs innermost,
        % opposite corner up-vs-left outermost).
        yMaxC       = max(dirCountData.count);
        yRangeC     = max(yMaxC, 1);            % guard against all-zero counts
        bracketStep = yRangeC * 0.12;
        tickH       = yRangeC * 0.03;

        for pp = 1:size(dirPairs,1)
            g1 = dirPairs(pp,1);  g2 = dirPairs(pp,2);
            pV = pDirVals(pp);    lv = g2 - g1;        % span = bracket stacking level

            if isnan(pV) || pV >= 0.05
                continue;   % skip non-significant comparisons — no clutter
            end

            yB = yMaxC + lv * bracketStep;
            plot([g1 g2], [yB yB],        'k-', 'LineWidth', 1);
            plot([g1 g1], [yB-tickH, yB], 'k-', 'LineWidth', 1);
            plot([g2 g2], [yB-tickH, yB], 'k-', 'LineWidth', 1);
            text((g1+g2)/2, yB+tickH*0.5, sigStars(pV), ...
                'HorizontalAlignment', 'center', ...
                'VerticalAlignment',   'bottom', ...
                'FontSize', 11, 'FontWeight', 'bold');
        end

        % Reserve vertical space only up to the highest significant bracket.
        maxSigLevel = 0;
        for pp = 1:size(dirPairs,1)
            if ~isnan(pDirVals(pp)) && pDirVals(pp) < 0.05
                maxSigLevel = max(maxSigLevel, dirPairs(pp,2) - dirPairs(pp,1));
            end
        end
        ylim([-bracketStep*0.5, yMaxC + (maxSigLevel + 1.5) * bracketStep]);

        % Animal legend
        lgdH = gobjects(nAnimals, 1);
        for ai = 1:nAnimals
            lgdH(ai) = plot(nan, nan, 'o', ...
                'Color', animalCmap(ai,:), 'MarkerFaceColor', animalCmap(ai,:), ...
                'MarkerSize', 6, 'DisplayName', allAnimalNames{ai});
        end
        if params.plotLegend
            legend(lgdH, 'Location','best', 'FontSize',figStyle().legend, 'Box','off');   % shared legend font size (2026-11-30 talk feedback)
        end

        set(gca, 'XTick', 1:numel(dirNames), 'XTickLabel', dirNames, ...
            'XLim', [0.5 numel(dirNames)+0.5], ...
            'FontSize', figStyle().axes, 'FontName', 'helvetica');   % shared axes font size (2026-11-30 talk feedback)
        ylabel('Stripe neurons per insertion', 'FontSize', figStyle().label);   % shared label font size (2026-11-30 talk feedback)
        xlabel('Ball direction', 'FontSize', figStyle().label);   % shared label font size (2026-11-30 talk feedback)
        xtickangle(20);
        title(sprintf('MB stripe direction, per insertion (n=%d insertions)', nInsValid), ...
            'FontSize', figStyle().title);   % shared title font size (2026-11-30 talk feedback)
        box on;  hold off;

        if params.PaperFig
            vs_first.printFig(figDirSwarm, sprintf('StripeNeurons_dirDist_perInsertion_%s', params.indexType), ...
                PaperFig = params.PaperFig);
        end

        results.figDirSwarm = figDirSwarm;
    end
end

% =========================================================================
% 7c. PER-DIRECTION STRIPE SCORE (MB) — descriptive, no p-values
%     Replaces the best-direction bar count (user, 2026-11-17). For every
%     MB-responsive unit: the stripe score of each direction map divided by
%     the unit's alpha = 0.05 threshold (95th percentile of the null of the
%     MAXIMUM over directions). A ratio > 1 means that direction's map alone
%     exceeds the max-statistic threshold (family-wise over directions).
%     "Above threshold" ignores the angle and excitatory-peak filters, which
%     detectStripeRF applies to the best map only, so it is not "stripe".
%     No test: stripe units are selected on these same maps.
% =========================================================================
if ~ismember('stripeDirScores', mbAll.Properties.VariableNames)  % cache from before 2026-11-18
    error('analyzeStripeNeurons:noDirScores', ...
        'Cached table lacks stripeDirScores: re-run SpatialTuningIndex with detectStripe=true, overwrite=true.');
end
dirRefDeg  = [0, 90, 180, 270];                                  % sorted MB directions (deg): 0 up, 90 left, 180 down, 270 right
dirNamesS  = {'up', 'left', 'down', 'right'};                    % labels in that order (as sections 7/7b)
nDS        = numel(dirRefDeg);                                   % number of directions in Figure 2 recordings
assert(~isempty(mbAll) && all(~isnan(mbAll.stripeNullThr)), ...
    'analyzeStripeNeurons: MB rows without a stripe null threshold (detection skipped?).');   % every MB unit was tested
assert(all(abs(mbAll.stripeDirDeg(:, 1:nDS) - dirRefDeg) < 1e-6, 'all') && ...
    all(isnan(mbAll.stripeDirDeg(:, nDS+1:end)), 'all'), ...
    'analyzeStripeNeurons: MB stripe maps are not exactly the 4 directions [0 90 180 270] deg.');   % column k = dirNamesS{k}
dirScoreS  = mbAll.stripeDirScores(:, 1:nDS);                    % [nUnits x 4] score of each direction map
ratioS     = dirScoreS ./ mbAll.stripeNullThr;                   % score relative to the unit's threshold
assert(all(isfinite(ratioS), 'all'), 'analyzeStripeNeurons: non-finite per-direction stripe ratio.');   % threshold > 0 and scores present
[~, bestColS] = max(dirScoreS, [], 2);                           % direction with the highest score
assert(isequal(bestColS, mbAll.stripeBestDir), ...
    'analyzeStripeNeurons: stripeDirScores disagree with stripeBestDir.');   % same maps as the stripe test
isStrS     = mbAll.isStripe;                                     % stripe units (after exclusionList)
thrMB      = figureDesign().stripeMBRatioThr;                    % MB score threshold (empirical calibration, 2026-11-29; 1 = pixel test)
nBelow     = sum(isStrS & max(ratioS, [], 2) <= thrMB);          % stripe units whose best map is not above the calibrated threshold
if nBelow > 0                                                    % p < 0.05 (>= ties) vs percentile interpolation can differ at the margin
    warning('analyzeStripeNeurons:stripeBelowThr', ...
        '%d stripe unit(s) have a best-direction ratio <= %.3f (threshold vs p-value at the margin).', nBelow, thrMB);
end
insS       = str2double(string(mbAll.experimentNum));            % insertion = recording number (globally unique)
anS        = findgroups(string(mbAll.animal));                   % animal codes for the bootstrap
rngSaved   = rng;                                                % keep the stream of later sections unchanged
rng(1, 'twister');                                               % reproducible bootstrap of this panel
perDir = table();                                                % one row per direction
for k = 1:nDS
    above = ratioS(:, k) > thrMB;                                % map k above the calibrated MB threshold
    b     = hierBootMatchFreq(double(above), params.nBoot, anS, insS);   % (data, nrep, ANIMAL, INSERTION)
    perDir = [perDir; table(string(dirNamesS{k}), dirRefDeg(k), height(mbAll), numel(unique(anS)), numel(unique(insS)), ...
        sum(above), mean(above), prctile(b, 2.5), prctile(b, 97.5), sum(above & isStrS), ...
        sum(isStrS & bestColS == k), sum(isStrS), median(ratioS(:, k)), median(ratioS(isStrS, k)), ...
        'VariableNames', {'direction','dirDeg','nUnits','nAnimals','nInsertions','nAboveThr','fracAboveThr', ...
        'ciLo95','ciHi95','nAboveThrStripe','nStripeBestDir','nStripe','medianRatio','medianRatioStripe'})];   %#ok<AGROW>
end
rng(rngSaved);                                                   % restore the generator for sections 8+
disp(perDir);                                                    % per-direction summary
results.perDirScore = perDir;                                    % summary table
results.perDirRatio = [mbAll(:, {'experimentNum','phyID','animal','isStripe','stripeBestDir'}), ...
    array2table(ratioS, 'VariableNames', strcat('ratio_', dirNamesS))];   % per-unit ratios

if params.plot
    animalsS = categories(removecats(mbAll.animal));             % animals with MB units
    colS     = animalColours(animalsS);                          % fixed animal colours
    [~, aIdx] = ismember(string(mbAll.animal), string(animalsS)); % animal of each unit
    figPD = figure('Units', 'centimeters', 'Position', [5 5 17 7]);   % new panel: score | fraction (wider, 2026-11-30 layout fix)
    tiledlayout(figPD, 1, 2, 'TileSpacing', 'loose');             % loose spacing so the right y label clears the left tile
    ax1 = nexttile; hold(ax1, 'on');                              % tile 1: per-unit ratio swarm
    for k = 1:nDS
        ns = ~isStrS;                                             % non-stripe units: open circles
        swarmchart(ax1, k * ones(sum(ns), 1), ratioS(ns, k), 8, colS(aIdx(ns), :), ...
            'XJitter', 'density', 'XJitterWidth', 0.6, 'LineWidth', 0.5);   % open markers, edge in animal colour
        swarmchart(ax1, k * ones(sum(isStrS), 1), ratioS(isStrS, k), 12, colS(aIdx(isStrS), :), 'filled', ...
            'XJitter', 'density', 'XJitterWidth', 0.6, 'MarkerEdgeColor', 'k', 'LineWidth', 0.3);   % stripe units: filled
    end
    yline(ax1, thrMB, '--k', 'LineWidth', 0.8);                   % calibrated MB threshold (5% of non-responsive units pass)
    set(ax1, 'XTick', 1:nDS, 'XTickLabel', dirNamesS, 'XLim', [0.4 nDS+0.6], 'FontSize', figStyle().axes, 'FontName', 'helvetica');   % shared axes font size (2026-11-30 talk feedback)
    ylabel(ax1, 'Stripe score / threshold', 'FontSize', figStyle().label);   % ratio; dashed = calibrated threshold (short label so it is not clipped)
    xlabel(ax1, 'Ball direction', 'FontSize', figStyle().label);   % shared label size
    fprintf('Per-direction stripe score: MB, %d units (filled: %d stripe)\n', height(mbAll), sum(isStrS));   % was the left panel title; console only (it collided with the right y label)
    ax2 = nexttile; hold(ax2, 'on');                              % tile 2: fraction above threshold
    bar(ax2, 1:nDS, 100 * perDir.fracAboveThr, 0.6, 'FaceColor', [0.75 0.75 0.75], 'EdgeColor', 'none');   % pooled percent
    errorbar(ax2, 1:nDS, 100 * perDir.fracAboveThr, 100 * (perDir.fracAboveThr - perDir.ciLo95), ...
        100 * (perDir.ciHi95 - perDir.fracAboveThr), 'k.', 'LineWidth', 1, 'CapSize', 4);   % 95% hierarchical-bootstrap CI
    fAll = zeros(numel(animalsS), nDS);                           % per-animal percentages (for the label height)
    for a = 1:numel(animalsS)                                     % per-animal fraction, for directional consistency
        inA = aIdx == a;                                          % this animal's units
        fA  = 100 * mean(ratioS(inA, :) > thrMB, 1);              % percent above the calibrated threshold per direction
        fAll(a, :) = fA;                                          % keep for the label height
        plot(ax2, (1:nDS) + (a - (numel(animalsS) + 1) / 2) * 0.05, fA, 'o', 'MarkerSize', 3, ...
            'MarkerFaceColor', colS(a, :), 'MarkerEdgeColor', 'none');   % small offset per animal
    end
    yLab = max([100 * perDir.ciHi95; fAll(:)]) * 1.04;            % top of the data (CIs and animal points)
    for k = 1:nDS
        fprintf('  direction %d: %d/%d units above threshold\n', k, perDir.nAboveThr(k), perDir.nUnits(k));   % counts to the console, not above the bars
    end
    set(ax2, 'XTick', 1:nDS, 'XTickLabel', dirNamesS, 'XLim', [0.4 nDS+0.6], 'FontSize', figStyle().axes, 'FontName', 'helvetica');   % shared axes font size (2026-11-30 talk feedback)
    ylim(ax2, [0, max(yLab * 1.1, 1)]);                           % small headroom (no count labels any more)
    ylabel(ax2, '% above threshold', 'FontSize', figStyle().label);   % percentage of MB-responsive units (short label so it is not clipped)
    xlabel(ax2, 'Ball direction', 'FontSize', figStyle().label);  % shared label size
    % (the 'Descriptive (CIs only)' title was removed 2026-11-30: selection uses the same maps, CIs only, no test)
    results.figPerDir = figPD;                                    % handle
    if params.PaperFig                                           % paper panel and numbers
        exportgraphics(figPD, fullfile(params.outDir, [paperFigPrefix() 'StripeNeurons_perDirectionScore.jpg']), 'Resolution', 300);
        writetable(perDir, fullfile(params.outDir, 'Fig2_stripe_perDirectionScore.csv'));               % per-direction summary
        writetable(results.perDirRatio, fullfile(params.outDir, 'Fig2_stripe_perDirectionScore_units.csv'));   % per-unit ratios
    end
end


% =========================================================================
% 8.  RESPONSIVENESS Z-SCORE: stripe vs responsive non-stripe
% =========================================================================
% Choose which stimulus/stimuli to show, since RG has few stripe neurons
switch params.zStim
    case "linearlyMovingBall"
        groupOrder = {'MB stripe', 'MB resp'};
        groupRows  = {mbStripe,    mbNonStr};
        zComps     = { 1, 2, [], 1 };          % MB stripe vs MB resp
    case "rectGrid"
        groupOrder = {'SB stripe', 'SB resp'};
        groupRows  = {sbStripe,    sbNonStr};
        zComps     = { 1, 2, [], 1 };          % SB stripe vs SB resp
    case "both"
        groupOrder = {'MB stripe', 'SB stripe', 'MB resp', 'SB resp'};
        groupRows  = {mbStripe,    sbStripe,    mbNonStr,  sbNonStr};
        zComps     = { 1, 3, [], 1;  2, 4, [], 2 };   % MB & SB stripe-vs-resp
end

zData = table([], categorical([]), categorical([]), categorical([]), [], ...
    'VariableNames', {'z','group','insertion','animal','NeurID'});
for gi = 1:numel(groupOrder)
    rows = groupRows{gi};
    if isempty(rows) || ~ismember('zResp', rows.Properties.VariableNames), continue; end
    keep = ~isnan(rows.zResp);
    if ~any(keep), continue; end
    zData = [zData; table(rows.zResp(keep), ...
        categorical(repmat(groupOrder(gi), sum(keep), 1)), ...
        rows.experimentNum(keep), rows.animal(keep), rows.phyID(keep), ...
        'VariableNames', {'z','group','insertion','animal','NeurID'})]; %#ok<AGROW>
end
results.zData = zData;

results.pZ = struct();
for ci = 1:size(zComps,1)
    gA = groupOrder{zComps{ci,1}};
    gB = groupOrder{zComps{ci,2}};
    pV = compareGroupsHB(zData, 'z', gA, gB, params.nBoot);
    zComps{ci,3} = pV;
    results.pZ.(matlab.lang.makeValidName([gA '_vs_' gB])) = pV;
    fprintf('  z: %s vs %s : p = %.4f\n', gA, gB, pV);
end

if params.plot && ~isempty(zData)
    figZ = figure('Units','centimeters','Position',[5 5 14 8]);
    hold on;
    nG = numel(groupOrder);
    allAnimalNames = categories(removecats(zData.animal));
    nAnimals       = numel(allAnimalNames);
    animalCmap     = lines(max(nAnimals,1));

    for gi = 1:nG
        rows = zData(zData.group == groupOrder{gi}, :);
        if isempty(rows), continue; end
        [~, aIdx] = ismember(string(rows.animal), allAnimalNames);
        swarmchart(gi*ones(height(rows),1), rows.z, 16, animalCmap(aIdx,:), 'filled', ...
            'XJitter','density', 'XJitterWidth',0.35, ...
            'MarkerFaceAlpha',0.65, 'MarkerEdgeColor','none');
        try
            bM = hierBootMatchFreq(rows.z, params.nBoot, double(rows.animal), double(rows.insertion));   % levels: animal (top), then insertion
            m = mean(bM);  ci = prctile(bM,[2.5 97.5]);
            errorbar(gi, m, m-ci(1), ci(2)-m, 'k', 'LineWidth',1.5, 'CapSize',8);
            plot(gi, m, 'ko', 'MarkerFaceColor','w', 'MarkerSize',7, 'LineWidth',1.5);
        catch ME
            warning('hierBoot failed for %s: %s', groupOrder{gi}, ME.message);
        end
    end

    % Significance brackets — normal Y-axis: brackets ABOVE the data
    yMax = max(zData.z);  yMin = min(zData.z);  zR = yMax - yMin;
    bStep = zR*0.10;  tickH = zR*0.025;
    % comps = {
    %     1, 2, results.pZ.MBstripe_vs_SBstripe, 1;
    %     1, 3, results.pZ.MBstripe_vs_MBresp,   2;
    %     2, 4, results.pZ.SBstripe_vs_SBresp,   3;
    % };
    maxSig = 0;
    for ci = 1:size(zComps,1)
        g1=zComps{ci,1}; g2=zComps{ci,2}; pV=zComps{ci,3}; lv=zComps{ci,4};
        if isnan(pV) || pV >= 0.05, continue; end
        yB = yMax + lv*bStep;                       % above data
        plot([g1 g2],[yB yB],        'k-','LineWidth',1);
        plot([g1 g1],[yB, yB-tickH], 'k-','LineWidth',1);   % ticks point DOWN to data
        plot([g2 g2],[yB, yB-tickH], 'k-','LineWidth',1);
        text((g1+g2)/2, yB, sigStars(pV), ...
            'HorizontalAlignment','center','VerticalAlignment','bottom', ...
            'FontSize',11,'FontWeight','bold');
        maxSig = max(maxSig, lv);
    end
    ylim([yMin - bStep, yMax + (maxSig+1.5)*bStep]);

    if params.plotLegend
        lgdH = gobjects(nAnimals,1);
        for ai = 1:nAnimals
            lgdH(ai) = plot(nan,nan,'o','Color',animalCmap(ai,:), ...
                'MarkerFaceColor',animalCmap(ai,:),'MarkerSize',6, ...
                'DisplayName',allAnimalNames{ai});
        end
        legend(lgdH,'Location','best','FontSize',figStyle().legend,'Box','off');   % shared legend font size (2026-11-30 talk feedback)
    end

    set(gca,'XTick',1:nG,'XTickLabel',groupOrder, ...
        'XLim',[0.5 nG+0.5],'FontSize',figStyle().axes,'FontName','helvetica');   % shared axes font size (2026-11-30 talk feedback)
    ylabel('Responsiveness (z-score)','FontSize',figStyle().label);   % shared label font size (2026-11-30 talk feedback)
    xtickangle(20);
    if figStyle().stimIcons, iconGroupTicks(gca, groupOrder); end   % stimulus icons + unit-set word instead of the text ticks (switch off by default)
    title('Responsiveness: stripe vs non-stripe','FontSize',figStyle().title);   % shared title font size (2026-11-30 talk feedback)
    box on; hold off;

    if params.PaperFig
        vs_first.printFig(figZ, sprintf('StripeNeurons-zscore-%s', params.indexType), ...
            PaperFig = params.PaperFig);
    end
    results.figZ = figZ;
end

% =========================================================================
% 9.  TUNING INDEX: MB stripe vs MB responsive non-stripe (OSI and DSIcorr)
%     MB-only — rectGrid has no direction tuning. Values from the Figure 5
%     table (section 2c). Descriptive: group means with hierarchical-bootstrap
%     95% CIs, no p-value (stripe groups are selected on the same RFs).
%     Columns: [OSI stripe | OSI resp | DSIcorr stripe | DSIcorr resp]
% =========================================================================
tuneOrder  = {'OSI stripe', 'OSI resp', 'DSIcorr stripe', 'DSIcorr resp'};
tuneSrc    = {mbStripe,     mbNonStr,   mbStripe,         mbNonStr};
tuneMetric = {'OSI',        'OSI',      'DSIcorr',        'DSIcorr'};

tuneData = table([], categorical([]), categorical([]), categorical([]), [], ...
    'VariableNames', {'val','group','insertion','animal','NeurID'});
for gi = 1:numel(tuneOrder)
    rows = tuneSrc{gi};
    mcol = tuneMetric{gi};
    if isempty(rows) || ~ismember(mcol, rows.Properties.VariableNames), continue; end
    vals = rows.(mcol);
    keep = ~isnan(vals);
    if ~any(keep), continue; end
    tuneData = [tuneData; table(vals(keep), ...
        categorical(repmat(tuneOrder(gi), sum(keep), 1)), ...
        rows.experimentNum(keep), rows.animal(keep), rows.phyID(keep), ...
        'VariableNames', {'val','group','insertion','animal','NeurID'})]; %#ok<AGROW>
end
results.tuneData = tuneData;

% Descriptive only (as the Figure 2 header states): per-group observed mean
% and 95% percentile CI of the hierarchical bootstrap (animal, then insertion).
results.pTune.OSI     = NaN;                                     % no test
results.pTune.DSIcorr = NaN;                                     % no test
tuneCI = table('Size', [numel(tuneOrder), 6], 'VariableTypes', {'string','double','double','double','double','double'}, ...
    'VariableNames', {'group','n','nAnimals','mean','ciLo95','ciHi95'});   % one row per group
fprintf('\nTuning index (descriptive, hierarchical-bootstrap 95%% CI):\n');
for gi = 1:numel(tuneOrder)
    rows = tuneData(tuneData.group == tuneOrder{gi}, :);         % this group
    tuneCI.group(gi) = tuneOrder{gi};                            % group label
    tuneCI.n(gi)     = height(rows);                             % units
    tuneCI.nAnimals(gi) = numel(unique(rows.animal));            % animals
    tuneCI{gi, {'mean','ciLo95','ciHi95'}} = NaN;                % filled below when the group has units
    if isempty(rows), continue; end
    ins = str2double(string(rows.insertion));                    % recording number (globally unique)
    an  = findgroups(string(rows.animal));                       % animal codes
    bM  = hierBootMatchFreq(rows.val, params.nBoot, an, ins);    % (data, nrep, ANIMAL, INSERTION)
    tuneCI{gi, {'mean','ciLo95','ciHi95'}} = [mean(rows.val), prctile(bM, [2.5 97.5])];   % observed mean, CI
    fprintf('  %-15s n=%3d  mean %.3f [%.3f, %.3f]\n', tuneOrder{gi}, tuneCI.n(gi), ...
        tuneCI.mean(gi), tuneCI.ciLo95(gi), tuneCI.ciHi95(gi));
end
results.tuneCI = tuneCI;

if params.plot && ~isempty(tuneData)
    figTune = figure('Units','centimeters','Position',[5 5 12 8]);
    hold on;
    nG = numel(tuneOrder);
    allAnimalNames = categories(removecats(tuneData.animal));
    nAnimals       = numel(allAnimalNames);
    animalCmap     = lines(max(nAnimals,1));

    for gi = 1:nG
        rows = tuneData(tuneData.group == tuneOrder{gi}, :);
        if isempty(rows), continue; end
        [~, aIdx] = ismember(string(rows.animal), allAnimalNames);
        swarmchart(gi*ones(height(rows),1), rows.val, 16, animalCmap(aIdx,:), 'filled', ...
            'XJitter','density', 'XJitterWidth',0.35, ...
            'MarkerFaceAlpha',0.65, 'MarkerEdgeColor','none');
        m = tuneCI.mean(gi);                                     % observed group mean
        errorbar(gi, m, m - tuneCI.ciLo95(gi), tuneCI.ciHi95(gi) - m, 'k', 'LineWidth',1.5, 'CapSize',8);   % 95% CI
        plot(gi, m, 'ko', 'MarkerFaceColor','w', 'MarkerSize',7, 'LineWidth',1.5);
        text(gi, min(tuneData.val), sprintf('n=%d', height(rows)), 'HorizontalAlignment','center', ...
            'VerticalAlignment','top', 'FontSize',figStyle().small);            % units per group   % shared small font size (2026-11-30 talk feedback)
    end

    % No comparison brackets: the stripe vs non-stripe comparison is descriptive
    yMax = max(tuneData.val);  yMin = min([0; tuneData.val]);  vR = yMax - yMin;
    ylim([yMin - 0.08*vR, yMax + 0.05*vR]);                      % room for the n labels

    if params.plotLegend
        lgdH = gobjects(nAnimals,1);
        for ai = 1:nAnimals
            lgdH(ai) = plot(nan,nan,'o','Color',animalCmap(ai,:), ...
                'MarkerFaceColor',animalCmap(ai,:),'MarkerSize',6, ...
                'DisplayName',allAnimalNames{ai});
        end
        legend(lgdH,'Location','best','FontSize',figStyle().legend,'Box','off');   % shared legend font size (2026-11-30 talk feedback)
    end

    set(gca,'XTick',1:nG,'XTickLabel',tuneOrder, ...
        'XLim',[0.5 nG+0.5],'FontSize',figStyle().axes,'FontName','helvetica');   % shared axes font size (2026-11-30 talk feedback)
    ylabel('Selectivity index','FontSize',figStyle().label);   % shared label font size (2026-11-30 talk feedback)
    xtickangle(20);
    title('Direction/orientation tuning: MB stripe vs non-stripe','FontSize',figStyle().title);   % shared title font size (2026-11-30 talk feedback)
    box on; hold off;

    if params.PaperFig
        vs_first.printFig(figTune, sprintf('StripeNeurons-tuning-%s', params.indexType), ...
            PaperFig = params.PaperFig);
    end
    results.figTune = figTune;
end

% =========================================================================
% 10.  SPATIAL TUNING INDEX: stripe vs responsive non-stripe
%      Uses params.indexType at each neuron's preferred direction (same for
%      both groups — symmetric). NOT stripeBestDir, to keep the comparison
%      apples-to-apples (non-stripe neurons have no stripe direction).
% =========================================================================
switch params.idxStim
    case "linearlyMovingBall"
        idxOrder = {'MB stripe', 'MB resp'};
        idxRows  = {mbStripe,    mbNonStr};
        idxComps = { 1, 2, [], 1 };
    case "rectGrid"
        idxOrder = {'SB stripe', 'SB resp'};
        idxRows  = {sbStripe,    sbNonStr};
        idxComps = { 1, 2, [], 1 };
    case "both"
        idxOrder = {'MB stripe', 'SB stripe', 'MB resp', 'SB resp'};
        idxRows  = {mbStripe,    sbStripe,    mbNonStr,  sbNonStr};
        idxComps = { 1, 3, [], 1;  2, 4, [], 2 };
end

idxData = table([], categorical([]), categorical([]), categorical([]), [], ...
    'VariableNames', {'val','group','insertion','animal','NeurID'});
for gi = 1:numel(idxOrder)
    rows = idxRows{gi};
    if isempty(rows), continue; end
    vals = rows.(params.indexType);          % the tuning index, already at prefDir
    keep = ~isnan(vals);
    if ~any(keep), continue; end
    idxData = [idxData; table(vals(keep), ...
        categorical(repmat(idxOrder(gi), sum(keep), 1)), ...
        rows.experimentNum(keep), rows.animal(keep), rows.phyID(keep), ...
        'VariableNames', {'val','group','insertion','animal','NeurID'})]; %#ok<AGROW>
end
results.idxData = idxData;

results.pIdx = struct();
for ci = 1:size(idxComps,1)
    gA = idxOrder{idxComps{ci,1}};
    gB = idxOrder{idxComps{ci,2}};
    % Descriptive only, no p-value: stripe status and the tuning index are
    % measured on the same receptive fields, so the groups are not independent
    % of the index being compared.
    pV = NaN;                                                 % group CIs are still plotted
    idxComps{ci,3} = pV;
    results.pIdx.(matlab.lang.makeValidName([gA '_vs_' gB])) = pV;
    fprintf('  idx: %s vs %s : p = %.4f\n', gA, gB, pV);
end

if params.plot && ~isempty(idxData) && any(~isnan(idxData.val))
    figIdx = figure('Units','centimeters','Position',[5 5 12 8]);
    hold on;
    nG = numel(idxOrder);
    allAnimalNames = categories(removecats(idxData.animal));
    nAnimals       = numel(allAnimalNames);
    animalCmap     = lines(max(nAnimals,1));

    for gi = 1:nG
        rows = idxData(idxData.group == idxOrder{gi}, :);
        if isempty(rows), continue; end
        [~, aIdx] = ismember(string(rows.animal), allAnimalNames);
        swarmchart(gi*ones(height(rows),1), rows.val, 16, animalCmap(aIdx,:), 'filled', ...
            'XJitter','density', 'XJitterWidth',0.35, ...
            'MarkerFaceAlpha',0.65, 'MarkerEdgeColor','none');
        vv = rows.val(~isnan(rows.val));
        if numel(vv) < 3, continue; end
        try
            bM = hierBootMatchFreq(vv, params.nBoot, ...
                double(rows.animal(~isnan(rows.val))), ...        % level 1 (top): animal
                double(rows.insertion(~isnan(rows.val))));        % level 2: insertion
            m = mean(bM);  ci2 = prctile(bM,[2.5 97.5]);
            errorbar(gi, m, m-ci2(1), ci2(2)-m, 'k', 'LineWidth',1.5, 'CapSize',8);
            plot(gi, m, 'ko', 'MarkerFaceColor','w', 'MarkerSize',7, 'LineWidth',1.5);
        catch ME
            warning('hierBoot failed for %s: %s', idxOrder{gi}, ME.message);
        end
    end

    allVals = idxData.val(~isnan(idxData.val));
    yMax = max(allVals);  yMin = min([0; allVals]);  vR = yMax - yMin;
    bStep = vR*0.10;  tickH = vR*0.025;  maxSig = 0;
    for ci = 1:size(idxComps,1)
        g1 = idxComps{ci,1};  g2 = idxComps{ci,2};
        pV = idxComps{ci,3};  lv = idxComps{ci,4};
        if isnan(pV) || pV >= 0.05, continue; end
        yB = yMax + lv*bStep;
        plot([g1 g2],[yB yB],        'k-','LineWidth',1);
        plot([g1 g1],[yB, yB-tickH], 'k-','LineWidth',1);
        plot([g2 g2],[yB, yB-tickH], 'k-','LineWidth',1);
        text((g1+g2)/2, yB, sigStars(pV), ...
            'HorizontalAlignment','center','VerticalAlignment','bottom', ...
            'FontSize',11,'FontWeight','bold');
        maxSig = max(maxSig, lv);
    end
    ylim([yMin, yMax + (maxSig+1.5)*bStep]);

    if params.plotLegend
        lgdH = gobjects(nAnimals,1);
        for ai = 1:nAnimals
            lgdH(ai) = plot(nan,nan,'o','Color',animalCmap(ai,:), ...
                'MarkerFaceColor',animalCmap(ai,:),'MarkerSize',6, ...
                'DisplayName',allAnimalNames{ai});
        end
        legend(lgdH,'Location','best','FontSize',figStyle().legend,'Box','off');   % shared legend font size (2026-11-30 talk feedback)
    end

    set(gca,'XTick',1:nG,'XTickLabel',idxOrder, ...
        'XLim',[0.5 nG+0.5],'FontSize',figStyle().axes,'FontName','helvetica');   % shared axes font size (2026-11-30 talk feedback)
    ylabel(params.indexType, 'FontSize',figStyle().label, 'Interpreter','none');   % shared label font size (2026-11-30 talk feedback)
    xtickangle(20);
    if figStyle().stimIcons, iconGroupTicks(gca, idxOrder); end   % stimulus icons + unit-set word instead of the text ticks (switch off by default)
    title('Spatial tuning index: stripe vs non-stripe','FontSize',figStyle().title);   % shared title font size (2026-11-30 talk feedback)
    box on; hold off;

    if params.PaperFig
        vs_first.printFig(figIdx, sprintf('StripeNeurons-tuningIndex-%s', params.indexType), ...
            PaperFig = params.PaperFig);
    end
    results.figIdx = figIdx;
end

% =========================================================================
% 11.  STRIPENESS (continuous score) vs RESPONSIVENESS (z) CORRELATION
%      Uses stripeBestScore (computed for EVERY neuron, not just isStripe
%      passers) against zResp (also computed for every neuron), across the
%      full per-stim-type population — a graded test of whether "how
%      stripe-like" a neuron's RF is predicts its responsiveness, rather
%      than the binary stripe/non-stripe split used elsewhere in this file.
%      Not circular: stripeBestScore feeds into isStripe, zResp never does.
% =========================================================================

% Which stim type(s) to correlate — reuses params.zStim since this is the
% same zResp column that section 8 already gates on that parameter.
switch params.zStim
    case "linearlyMovingBall"
        stimSpecs = {struct('label','MB', 'tbl',mbAll)};
    case "rectGrid"
        stimSpecs = {struct('label','SB', 'tbl',sbAll)};
    case "both"
        stimSpecs = {struct('label','MB','tbl',mbAll), struct('label','SB','tbl',sbAll)};
end

% Long-format accumulator across stim types, matching this file's
% established convention (§4/§5/§8/§9/§10).
corrData = table([], [], categorical([]), categorical([]), categorical([]), [], ...
    'VariableNames', {'score','zResp','group','insertion','animal','NeurID'});

results.rhoStripeZ = struct();
for si = 1:numel(stimSpecs)
    label   = stimSpecs{si}.label;
    stimTbl = stimSpecs{si}.tbl;

    % Keep only rows with both a valid stripe score and a valid z-score —
    % NaN filtering must be joint so score/z stay paired.
    keep = ~isnan(stimTbl.stripeBestScore) & ~isnan(stimTbl.zResp);
    n    = sum(keep);

    % Append to the long-format plotting table regardless of n, so the
    % table always reflects what was attempted (even if the fit was skipped).
    corrData = [corrData; table(stimTbl.stripeBestScore(keep), stimTbl.zResp(keep), ...
        categorical(repmat({label}, n, 1)), stimTbl.experimentNum(keep), ...
        stimTbl.animal(keep), stimTbl.phyID(keep), ...
        'VariableNames', {'score','zResp','group','insertion','animal','NeurID'})]; %#ok<AGROW>

    % Guard against too few pairs for a meaningful correlation/bootstrap —
    % mirrors compareGroupsHB's small-sample guard.
    if n < 5
        warning('analyzeStripeNeurons:corrTooFewPairs', ...
            '%s: only %d valid (score,z) pairs — skipping correlation.', label, n);
        results.rhoStripeZ.(label) = struct('rho',NaN,'ci',[NaN NaN],'p',NaN,'n',n);
        continue;
    end

    x    = stimTbl.stripeBestScore(keep);
    y    = stimTbl.zResp(keep);
    lvl1 = double(stimTbl.animal(keep));          % animal grouping for the bootstrap
    lvl2 = double(stimTbl.experimentNum(keep));    % insertion grouping (globally unique across animals)

    % Point estimate: raw full-sample Spearman rho (standard practice —
    % NOT the bootstrap-mean convention used for group means elsewhere in
    % this file). The bootstrap below is used only for the CI and p-value.
    rho = corr(x, y, 'Type', 'Spearman');

    try
        btrho = hierBootCorrSpearman(x, y, params.nBoot, lvl1, lvl2);
        btrho = btrho(~isnan(btrho));              % drop degenerate (constant-vector) reps
        ci    = prctile(btrho, [2.5 97.5]);
        pOne  = mean(btrho >= 0);
        pVal  = 2 * min(pOne, 1 - pOne);
    catch ME
        warning('hierBootCorrSpearman failed for %s: %s', label, ME.message);
        ci = [NaN NaN]; pVal = NaN;
    end

    results.rhoStripeZ.(label) = struct('rho',rho, 'ci',ci, 'p',pVal, 'n',n);
    fprintf('  stripeBestScore vs zResp (%s): rho = %.3f, 95%% CI [%.3f, %.3f], p = %.4f, n = %d\n', ...
        label, rho, ci(1), ci(2), pVal, n);

    % --- Section 11 plot: animal-colored scatter for this stim type ---
    if params.plot
        figCorr = figure('Units','centimeters','Position',[5 5 10 8]);
        hold on;

        allAnimalNames = categories(removecats(stimTbl.animal(keep)));
        nAnimals       = numel(allAnimalNames);
        animalCmap     = lines(max(nAnimals, 1));
        [~, animalIdx] = ismember(string(stimTbl.animal(keep)), allAnimalNames);
        dotColors      = animalCmap(animalIdx, :);

        scatter(x, y, 16, dotColors, 'filled', 'MarkerFaceAlpha', 0.65);

        if params.plotLegend
            lgdH = gobjects(nAnimals, 1);
            for ai = 1:nAnimals
                lgdH(ai) = plot(nan, nan, 'o', ...
                    'Color', animalCmap(ai,:), 'MarkerFaceColor', animalCmap(ai,:), ...
                    'MarkerSize', 6, 'DisplayName', allAnimalNames{ai});
            end
            legend(lgdH, 'Location','best', 'FontSize',figStyle().legend, 'Box','off');   % shared legend font size (2026-11-30 talk feedback)
        end

        set(gca, 'FontSize', figStyle().axes, 'FontName', 'helvetica');   % shared axes font size (2026-11-30 talk feedback)
        xlabel('Stripe score (stripeBestScore)', 'FontSize', figStyle().label);   % shared label font size (2026-11-30 talk feedback)
        ylabel('Responsiveness z-score', 'FontSize', figStyle().label);   % shared label font size (2026-11-30 talk feedback)
        title(sprintf('%s: rho=%.3f, 95%%CI[%.3f,%.3f], p=%.4f, n=%d', ...
            label, rho, ci(1), ci(2), pVal, n), 'FontSize', figStyle().title);   % shared title font size (2026-11-30 talk feedback)
        box on;  hold off;

        if params.PaperFig
            vs_first.printFig(figCorr, sprintf('StripeNeurons_scoreZcorr_%s_%s', label, params.indexType), ...
                PaperFig = params.PaperFig);
        end
        results.figCorr.(label) = figCorr;
    end
end
results.corrData = corrData;

% =========================================================================
% 6.  Save the joined table to disk for downstream use
% =========================================================================
results.joinedTbl = tbl;
joinedPath = fullfile(saveDir, sprintf('StripeNeurons_joinedTbl_%s.mat', params.indexType));
save(joinedPath, '-struct', 'results');
fprintf('\nJoined table + results saved to:\n  %s\n', joinedPath);

end


% =========================================================================
%  LOCAL FUNCTIONS
% =========================================================================
function pVal = compareGroupsHB(dataTbl, valCol, grpA, grpB, nBoot)
rowsA = dataTbl(dataTbl.group == grpA, :);
rowsB = dataTbl(dataTbl.group == grpB, :);
rowsA = rowsA(~isnan(rowsA.(valCol)), :);     % drop NaN
rowsB = rowsB(~isnan(rowsB.(valCol)), :);
if height(rowsA) < 3 || height(rowsB) < 3
    pVal = NaN;
    return
end
try
    bA = hierBootMatchFreq(rowsA.(valCol), nBoot, double(rowsA.animal), double(rowsA.insertion));   % levels: animal (top), then insertion
    bB = hierBootMatchFreq(rowsB.(valCol), nBoot, double(rowsB.animal), double(rowsB.insertion));   % levels: animal (top), then insertion
    pOne = mean(bA >= bB);
    pVal = 2 * min(pOne, 1 - pOne);
catch
    pVal = NaN;
end
end

function btrho = hierBootCorrSpearman(x, y, nrep, lvl1, lvl2)
% Joint hierarchical bootstrap for a Spearman correlation between paired
% vectors x and y. Mirrors hierBootMatchFreq's 3-level animal -> insertion
% -> observation resampling (see hierBootMatchFreq.m for the reference
% implementation this is derived from), but stores row INDICES per
% (animal, insertion) bucket instead of raw values, so the same resampled
% index set is applied to x and y together each rep — keeping the pairs
% intact — and Spearman rho is computed per rep instead of a single-vector
% mean. Requires lvl2 (insertion) IDs to be globally unique across animals,
% same requirement as hierBootMatchFreq.
btrho = nan(1, nrep);                              % preallocate bootstrap rho values

grp1   = unique(lvl1);                             % distinct animals
ngrps1 = length(grp1);

lvls = struct();
for k = 1:ngrps1                                   % build animal -> insertion -> index map
    lvls(k).id = grp1(k);
    grp2 = unique(lvl2(lvl1==lvls(k).id));          % insertions belonging to this animal
    for n = 1:length(grp2)
        lvls(k).lvl2(n).id  = grp2(n);
        lvls(k).lvl2(n).idx = find(lvl2==grp2(n));  % row indices for this insertion (not values)
    end
end

for j = 1:nrep                                      % bootstrap repetitions
    tmpIdx   = [];                                   % accumulated resampled row indices for this rep
    res1_ind = randi(ngrps1, ngrps1, 1);              % resample animals with replacement

    for k = 1:length(res1_ind)                        % loop over resampled animals
        ngrps2   = length(lvls(res1_ind(k)).lvl2);
        res2_ind = randi(ngrps2, ngrps2, 1);           % resample insertions within this animal

        for m = 1:ngrps2                                % loop over resampled insertions
            pool     = lvls(res1_ind(k)).lvl2(res2_ind(m)).idx;
            res3_ind = randi(length(pool), size(pool));  % resample observations within this insertion
            tmpIdx   = [tmpIdx; pool(res3_ind)];          %#ok<AGROW>
        end
    end

    try
        btrho(j) = corr(x(tmpIdx), y(tmpIdx), 'Type', 'Spearman');
    catch
        % degenerate resample (e.g. constant x or y) — leave as NaN
    end
end
end

function s = sigStars(p)
% Convert a p-value to a significance star string for bracket annotation.
if     isnan(p) || p >= 0.05,  s = 'ns';
elseif p < 0.001,               s = '***';
elseif p < 0.01,                s = '**';
else,                           s = '*';
end
end

function [zScore, phyIDg] = computeResponsivenessZ(vsObj, zp) %#ok<INUSD>
% Responsiveness z-score per good unit: the Figure-1 statistics (cached
% StatisticsPerNeuron ZScoreU), so stripe and non-stripe units carry the
% same z as every other figure. MB: grid test at the figure speed (mbSpeedIndex);
% RG: ON/OFF test. (Replaces a separate z that took each trial's maximum
% over sliding windows before the sign flip, which is biased upward.)

    p      = vsObj.dataObj.convertPhySorting2tIc(vsObj.spikeSortingFolder);   % spike sorting
    label  = string(p.label');                                    % unit labels
    phyIDg = p.phy_ID(label == 'good');                           % phy IDs of good units

    Stats = vsObj.StatisticsPerNeuron;                            % bare call: Figure-1 cache (errors if stale)
    spF   = fieldnames(Stats); spF = spF(startsWith(string(spF), "Speed"));   % MB speed sub-fields
    if isempty(spF)
        zScore = Stats.ZScoreU(:);                                % flat struct (RG)
    else
        allP = cell2mat(cellfun(@(f) Stats.(f).pvalsResponse(:), spF', 'UniformOutput', false));  % [nUnits x nSpeeds]
        allZ = cell2mat(cellfun(@(f) Stats.(f).ZScoreU(:),       spF', 'UniformOutput', false));  % same layout
        best = repmat(mbSpeedIndex(spF, vsObj.ResponseWindow), size(allP, 1), 1);   % figure speed (500 px/s if two), every unit
        zScore = allZ(sub2ind(size(allZ), (1:size(allZ, 1))', best));   % z at that speed
    end
    assert(numel(zScore) == numel(phyIDg), ...
        'computeResponsivenessZ: %d z-scores for %d good units.', numel(zScore), numel(phyIDg));  % unit alignment
end

function iconGroupTicks(ax, groups)
% iconGroupTicks  Replace 'MB stripe' / 'SB resp' style x tick text by the stimulus icon plus the unit-set word under it
% (2026-11-30 talk feedback). Groups whose first word is not a stimulus keep their text ticks.
g = string(groups(:))';                                           % row of group names
stim = strings(size(g)); rest = strings(size(g));                 % stimulus word and unit-set word of each group
for i = 1:numel(g)                                                % split each name at its first space
    tok = strsplit(char(g(i)), ' ');                              % words of the name
    stim(i) = string(tok{1}); rest(i) = string(strjoin(tok(2:end), ' '));   % stimulus, remainder ('stripe' / 'resp')
end
if ~all(ismember(stim, ["MB" "SB" "MG" "SG" "MBR" "FFF"])), return; end   % not a stimulus group: keep the text ticks
ax.Units = 'normalized'; p = ax.Position;                         % current axes box
top = p(2) + p(4); p(2) = 0.24; p(4) = top - 0.24; ax.Position = p;   % raise the bottom to 24% of the figure, keep the top
drawnow;                                                          % settle the layout before icons are placed
stimIconTicks(ax, stim, ticks=1:numel(g));                        % icons under the columns (removes the tick text)
xlI = xlim(ax);                                                   % x limits, to place the text under each column
oldU = ax.Units; ax.Units = 'centimeters'; hCm = ax.Position(4); ax.Units = oldU;   % axes height in cm
for i = 1:numel(g)
    text(ax, (i - xlI(1)) / (xlI(2) - xlI(1)), -(0.15 + 0.75 + 0.12) / hCm, rest(i), 'Units', 'normalized', ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', 'FontSize', figStyle().axes, 'Clipping', 'off');   % unit-set word under the icon
end
end
