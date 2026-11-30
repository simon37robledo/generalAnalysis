function d = figureDesign()
% figureDesign  Shared statistics design for every paper figure.
%
%   d = figureDesign()
%
%   Each stimulus has ONE StatisticsPerNeuron cache per recording, so every
%   figure must request identical statistics for a given stimulus; otherwise a
%   later figure silently recomputes (and overwrites) the cache an earlier
%   figure was built from. All figure scripts take their AllExpAnalysis
%   arguments from here.
%
%   Design (validated against a null simulation, see checkMovingWindowNullFPR
%   and checkLayoutNullFPR):
%     - 300 ms response windows and 300 ms pre-trial baseline (SpatialGridMode
%       forces BaseRespWindow = 300 for every stimulus in the call).
%     - MB: spatial-grid test (9 x 9 cells, window from each ball crossing).
%     - RG: ON window plus OFF window from each recording's offset.
%     - MBR: 9 equal segments across the sweep, matched-length baseline.
%     - Others (FFF): single 300 ms window from onset. (Natural images and videos are not in the paper.)
%     - Gratings: SDGs 1000 ms from static onset, SDGm 1923 ms from motion
%       onset (one period of the slowest temporal frequency: 300 ms missed
%       the slow, sustained drifting responses), both vs a blank pre-trial
%       baseline of the same length capped by the ITI (900 ms; 400 ms in
%       recordings 40-43). The per-category round must use the same windows.
%     - Responsiveness = best condition (maxCategory), permutation p < 0.05,
%       no FDR; units present throughout every compared block only.
%     - Luminosity locked to 255 for MB and RG (the only stimuli with levels).
%     - MB speed: 500 px/s (mbSpeedIndex). Recordings 49, 51, 53 also show 125 px/s;
%       until 2026-11-27 each unit took the speed with the lower p (uncorrected).
%
%   Fields
%     exps        recording list used by every figure
%     expsSDG     recording list for grating (SDGm/SDGs) analyses: exps without 1 and 8
%     expsAtlas   recordings with a brain-clearing atlas alignment (Figure 6); atlasDir = their tables
%     paperFigs   figure / struct output folder
%     statsArgs   name-value cell for AllExpAnalysis (append ComparePairs, Lock)
%     lock        @(stims) per-stimulus Lock cell for AllExpAnalysis
%     structPath  @(exps, stims) path of the *_analysisStruct.mat AllExpAnalysis writes
%     rasterArgs  name-value cell shared by the plotRaster_MultiExp calls
%     psthArgs    name-value cell shared by the plotPSTH_MultiExp calls
%     setArg      @(args, name, value) replace one name-value pair in such a cell

d.exps      = [1, 8, 40:43, 49:54, 64:66, 68:85, 87:97];          % all recordings (stimuli absent from one are skipped)
% MB = the 9x9 session (parallel trajectories) where one exists: 84, 88, 96 use session 2.
% Recordings 1 and 8 have only a single-trajectory MB (8 directions): it is used in every
% figure except Figure 2 (receptive-field maps need 9x9 coverage; Fig2 lists its recordings
% and asserts 9 trajectories). Sensitivity without 1 and 8: Sensitivity_NoRecs1_8.m.
d.expsSDG   = setdiff(d.exps, [1 8]);                             % recordings for every grating analysis (Figs 3-6, dataset summary)
% Recordings 1 and 8 (PV103, PV27) are excluded from all grating analyses: their gratings
% used a different protocol (8 directions, 20% contrast, black background) from the
% other recordings (decided 2026-11-06; no all-recordings grating result is reported).
assert(~any(ismember([1 8], d.expsSDG)) && numel(d.expsSDG) == numel(d.exps) - 2, ...
    'figureDesign: expsSDG must be exps without recordings 1 and 8.');   % both must have been in exps
% Recordings with a brain-clearing atlas alignment (PV97, PV132, PV140, PV233; 2026-11-19): Figure 6 (depth, region, position).
% Rec 67 (PV132 #4) has an atlas table but is not in d.exps; the other 31 are.
d.expsAtlas = [49:54, 64:66, 68:72, 73:83, 92:97];                % atlas-aligned recordings (all inside d.exps)
assert(all(ismember(d.expsAtlas, d.exps)), 'figureDesign: expsAtlas must be a subset of exps.');   % every atlas recording is analysed
d.atlasDir  = 'W:\Large_scale_mapping_NP\atlas_alignments\recording_tables';   % atlas channel tables (one folder per animal)
d.paperFigs = 'W:\Large_scale_mapping_NP\Paper_figs';             % where AllExpAnalysis saves figures and structs
if ~isempty(analysisVariant())                                    % sensitivity run (analysisVariant): its own subfolder
    d.paperFigs = fullfile(d.paperFigs, ['Sensitivity_' analysisVariant()]);
end

d.statsArgs = { ...
    'overwrite',          true, ...                               % rebuild the pooled tables
    'PaperFig',           true, ...                               % save figures and the analysis struct
    'overwriteResponse',  false, ...                              % response windows are design-independent
    'overwriteStats',     true, ...                               % recompute per-recording statistics
    'useFDR',             false, ...                              % p < 0.05 per unit, no FDR
    'SpatialGridMode',    true, ...                               % MB grid test; forces 300 ms windows
    'maxCategory',        true, ...                               % best condition
    'useTtest',           false, ...                              % permutation p-values (primary criterion)
    'offWindowStims',     {'RG'}, ...                             % ON + OFF windows
    'segmentStims',       {'MBR'}, ...                            % segmented test
    'nSegments',          9, ...                                  % 9 segments (as the 9 x 9 grid)
    'sdgWindows',         [1000 1923]};                           % gratings [static drifting] (ms): drifting = one period
                                                                  % of the slowest TF (1/0.52 Hz); static = the longest
                                                                  % window inside every static phase (1000-1500 ms)

d.mbSpeed    = mbSpeedIndex();                                    % MB figure speed (px/s), applied by every consumer via mbSpeedIndex
d.stripeMBRatioThr = 1.1271139552;                                % MB stripe threshold (2026-11-29, user: empirical threshold): 95th
                                                                  % percentile of score / own pixel-shuffle threshold over the 276
                                                                  % non-responsive MB units (Fig2_SpatialTuning re-derives and asserts it),
                                                                  % so 5% of non-responsive units pass the score test (pixel shuffle: 14%)
d.lock       = @lockFor;                                          % per-stimulus Lock cell
d.structPath = @(exps, stims) fullfile(d.paperFigs, ...
    sprintf('Ex_%d-%d_Combined_%s_analysisStruct.mat', exps(1), exps(end), strjoin(stims, '-')));  % AllExpAnalysis naming

% Population PSTHs and rasters (decided 2026-11-10): per unit, the best condition is
% chosen on one half of the repetitions and shown with the other half's trials, and
% vice versa (trialSel="splitHalf": the split of DeltaRateCV, splitHalfMR), so the
% panels are free of the selection bias of plotting the best condition on its own
% trials. Main panels align MB to trial onset (mbAlign="onset"); the crossing-aligned
% MB panels are supplementary (override with d.setArg(..., 'mbAlign', "crossing")).
d.rasterArgs = { ...
    'TakeTopPercentTrials', [], 'PaperFig', true, 'zScore', true, 'postStim', 500, ...
    'prefCatPSTH', false, 'statPrefCatPSTH', false, 'sdFloorPrctile', 25, 'speed', "best", ...
    'useCompleteWindow', false, 'MarkFPnFN', false, 'useTtest', false, 'sortBy', "meanZScore", ...
    'binWidth', 20, 'trialSel', "splitHalf", 'mbAlign', "onset", ... % shared raster settings; 20 ms columns (10 ms rows were noisy)
    'colormap', "diverging", 'climNeg', 1, 'climPos', 3};         % same z scale in every raster (2026-11-13): blue = suppression
                                                                  % down to z -1, white = 0, red up to z 3 (was [0, 90th pct], grey)
d.psthArgs = { ...
    'zScore', true, 'TakeTopPercentTrials', [], 'PaperFig', true, 'byDepth', false, ...
    'binWidth', 50, 'postStim', 500, 'trialSel', "splitHalf", 'mbAlign', "onset"};  % shared PSTH settings
d.setArg = @setArg;                                               % replace one name-value pair (figure scripts: no duplicate names)
% PSTH bin rule: 50 ms bins for windows <= 1 s, 100 ms for 2 s windows (fewer
% recordings and slower responses: smaller bins are noise).
sdgW = d.statsArgs{find(strcmp(d.statsArgs, 'sdgWindows')) + 1}; % [static drifting] test windows (ms)
d.psthArgsSDG = setArg(setArg(d.psthArgs, 'postStim', 2000), 'binWidth', 100);   % drifting-grating comparisons (0-2 s)
d.psthArgsSDG = [d.psthArgsSDG, {'capMs', struct('SDGs', sdgW(1), 'SDGm', sdgW(2))}];   % each grating drawn only over its test
                                                                  % window (SDGs 1000 ms, SDGm 1923 ms; SDGm ran to 2000 ms until 2026-11-13)
d.psthArgsStatic = [setArg(d.psthArgs, 'postStim', 1000), {'capMs', struct('SDGs', sdgW(1))}];  % RG vs SDGs (0-1 s)
% Raster windows for gratings, matching the PSTHs: grid-tested MB keeps its own
% window after the RF crossing (gridPostMs); onset-tested panels use postStim.
d.rasterArgsSDG    = setArg(d.rasterArgs, 'postStim', 2000);     % MB vs SDGm: drifting grating 0-2 s (test window 1923 ms)
d.rasterArgsStatic = setArg(d.rasterArgs, 'postStim', sdgW(1));  % RG vs SDGs: 0-1 s (static test window 1000 ms)
end

function a = setArg(a, name, value)
% Replace the value of one name-value pair in a cell of arguments.
k = find(strcmp(a(1:2:end), name), 1);                            % pair index
assert(~isempty(k), 'figureDesign: argument %s not found.', name);
a{2*k} = value;                                                   % new value
end

function L = lockFor(stims)
% Lock luminosity 255 for MB and RG (white stimuli); no lock for the others.
L = cell(1, numel(stims));                                        % one entry per stimulus
for k = 1:numel(stims)
    if ismember(stims{k}, {'MB', 'RG'})
        L{k} = {"luminosities", 255};                             % white ball / white squares only
    else
        L{k} = {};                                                % no luminosity levels to lock
    end
end
end
