function results = StatisticsPerNeuron(obj, params)
% StatisticsPerNeuron - Computes per-neuron response statistics vs baseline.
%
% For each neuron this function outputs:
%   pvalsResponse : p-value from a max-statistic sign-flip permutation test.
%                   Tests H0: no stimulus category drives a response above baseline.
%                   The max-statistic controls family-wise error rate across categories
%                   without requiring Bonferroni correction.
%
%   ZScoreU       : Data-driven z-score of neuronal response normalised by pooled
%                   baseline SD. Three modes controlled by MovingWindow and UseLOO:
%                   - MovingWindow=true : peak 300ms sliding window at preferred
%                     category (argmax of MW), baseline corrected.
%                   - MovingWindow=false, UseLOO=true : LOO cross-validated mean
%                     Diff at preferred category — unbiased across stimuli.
%                   - MovingWindow=false, UseLOO=false : direct mean Diff at
%                     preferred category — faster but subject to winner's curse.
%
%   ZScorePermutation : Permutation z-score — observed max-statistic normalised
%                   by the mean and SD of its own null distribution.
%                   Quantifies how many SDs above the null the observed response is.
%                   More comparable across stimuli than ZScoreU when stimulus
%                   durations or category counts differ substantially.
%                   Note: still partially affected by nCats and duration since
%                   nullSD scales with both. Use alongside ZScoreU, not instead.
%
%   prefCat       : Consensus preferred category index [1 × nNeurons].
%
%   validCats     : [nCats × nNeurons] logical mask. False where a category has
%                   >= EmptyTrialPerc fraction of zero-spike trials.
%
%   pValTTest     : p-value from one-sample t-test against zero, pooled across
%                   all valid categories per neuron.
%
%   tStat         : t-statistic corresponding to pValTTest [1 × nNeurons].
%
% Usage:
%   results = obj.StatisticsPerNeuron()
%   results = obj.StatisticsPerNeuron(nBoot=5000, UseLOO=false, overwrite=true)
%
% Reference for sign-flip permutation test:
%   Nichols & Holmes (2002) Human Brain Mapping 15:1-25

arguments (Input)
    obj
    params.nBoot                = 10000  % number of permutation iterations for null distribution
    params.EmptyTrialPerc       = 0.7    % exclude category if fraction of zero-spike trials >= this threshold
    params.FilterEmptyResponses = false  % whether to apply empty-trial category filtering
    params.overwrite            = false  % if true, recompute even if a saved file already exists
    params.randomSeed           = 42     % fixed seed for reproducible permutation results (required for publication)
    params.MovingWindowPVal     = true   % if true: use per-trial sliding window max for
                                         % permutation test. If false: use segmented approach
                                         % for moving ball (nSegments equal epochs) or full
                                         % duration mean for all other stimuli.
    params.durationWindow       = []    % Length of moving window      
    params.nSegments            = 5      % number of equal non-overlapping segments to divide
                                         % the moving ball stimulus into when MovingWindowPVal=false.
                                         % Each segment is stimDur/nSegments ms long.
                                         % Max-statistic is taken across both categories and
                                         % segments simultaneously, controlling FWER across both.
                                         % Only applies to stimuli with Speed field (moving ball).
                                         % Ignored for all other stimulus types.
    params.UseLOO               = false   % if true: LOO cross-validated z-score (recommended)
                                         % if false: direct z-score at preferred category (faster, inflated)
                                         % ignored when MovingWindow=true (prefCat from argmax of MW)
    params.CapStimDuration      = false   % if true: cap stimulus duration at MaxStimDuration ms
                                         % before building response matrix. Ensures comparable
                                         % analysis windows across stimuli with different durations.
    params.MaxStimDuration      = 500    % maximum stimulus duration in ms when CapStimDuration=true.
                                         % Should be set to the duration of the shortest stimulus
                                         % (e.g. 500ms for rectGrid) for cross-stimulus comparability.
    params.ApplyFDR             = false  % Benjamini-Hochberg FDR correction reduces the number of false positives. 
    params.PermutationZScoreBio   = true %It uses the observed stat in the perumutation and the baseline std to calculate biological z-score
                                         %SDs above THE UNIT'S BASELINE NOISE   
    params.PermutationZScoreStat  = false  %It uses the observed stat in the perumutation and the baseline std to calculate statistical z-score 
                                          % SDs above the null PERMUTED distribution
    params.SpatialGridMode = false        % if true: use StatisticsPerNeuronSpatialGrid
                                          % only applies to linearlyMovingBall
                                          % ignored for other stimuli
    params.BaseRespWindow = 300         %Fixed window for baseline and response
    params.useSegments = false           %Use segmented approach
    params.maxCategory = true            %Use the max category to calculate the observed statistic and the null distribution across bootstrap iterations
    params.CategoryLevels = "all"   % factors kept separate (their crossing = response levels);
                                    % "all" -> every parameter separate (legacy). Unnamed factors pool.
    params.Lock           = {}      % {name,value,...} lock factors to fixed values (pre-filter); {} = none
    params.returnDefaults = false   % internal: return the resolved default params (bare-call detection)
    params.OffWindow      = false   % add an OFF window [offset, offset+BaseRespWindow) as a second segment;
                                    % the max-statistic then runs over categories x {ON, OFF}
    params.SDGWindows     = []      % [static moving] response windows (ms) for StaticDriftingGrating;
                                    % [] = BaseRespWindow for both phases. Each window is capped at its
                                    % phase duration; the blank baseline is min(window, ITI-100).
    params.cacheTag       = ""      % suffix of the cache file name (StatisticsPerNeuron_<tag>.mat); "" = the
                                    % figure cache. Required for any Lock other than the figure lock
                                    % {"luminosities",255} (or {}), so a side analysis never overwrites a figure cache.
    params.ExcludeOnsetsMs = []     % onsets (ms) of trials dropped before the test (sensitivity analyses, e.g.
                                    % SA5 MB trials with diode activity before onset); [] = all trials.
                                    % Grid test (SpatialGridMode) only; requires cacheTag.

end

% -------------------------------------------------------------------------
% Code version of the statistics, stored in params and therefore in the cache.
% Bump it whenever a code change alters results without changing any
% parameter: computationParamsMatch then rejects every older cache.
%   v2: permutation null is per neuron (v1 pooled the null across all neurons
%       of a recording through a transposed reshape).
%   v3: with durationWindow=[] every condition uses the fixed response window
%       (v2 gave the first condition of a stimulus its full duration instead).
%   v4: adds DeltaRateCV (split-half cross-validated peak delta rate).
%   v5: grid results also store trialOnsets/trialDirections/crossingMs, used
%       to align MB rasters and PSTHs to the ball crossing (gridAlignedMR).
%   v6: segmented statistics fixed (category x segment arrays were reshaped
%       neuron-mixed); OffWindow option; prefCat/prefSeg in segmented mode.
%   v7: baseline length capped by the inter-trial interval (it could overrun
%       stimulus onset); static-grating baseline gets the same cap.
%   v8: drifting-grating (Moving) baseline is the blank pre-trial window, not
%       the static-grating phase.
%   v9: per-block unit presence (present, presenceRatio) stored per condition;
%       segmented tests use a baseline of the same length as each segment.
%   v10: MB grid test looks up each trial's trajectory from its own (direction,
%       offset); black+white recordings had most trials on the wrong trajectory.
% -------------------------------------------------------------------------
params.statsVersion = 10;                                          % current statistics code version

% -------------------------------------------------------------------------
% Without a sliding-window width the sliding-window mode cannot run. Resolve
% this once, before the cache check and the condition loop, so every condition
% of a stimulus uses the same fixed response window (BaseRespWindow from
% onset), and the saved params equal those of a repeat call.
% -------------------------------------------------------------------------
if isempty(params.durationWindow)
    params.MovingWindowPVal = false;                               % fixed-window mode
end
if params.OffWindow
    assert(~params.MovingWindowPVal, ...
        'OffWindow requires the fixed-window mode (durationWindow=[]).');   % ON/OFF windows are fixed windows
    assert(~params.useSegments, 'OffWindow and useSegments are mutually exclusive.');  % one segment scheme at a time
end

% -------------------------------------------------------------------------
% Load cached results — but only if the stored computation params match.
% Prevents silently loading a result computed under a different focus / stat
% configuration (CategoryLevels, Lock, maxCategory, nBoot, seed, ...).
%
% A bare call (obj.StatisticsPerNeuron, no name-value pairs) must return
% whatever was last computed, not recompute against internal defaults: many
% plotting/summary functions read the cache this way, and a recompute would
% overwrite a focused (CategoryLevels/Lock) result.
% A bare call is recognised by its params equalling the defaults. nargin
% cannot be used: with an arguments block it does not count name-value
% arguments, so it is 1 for every call. An explicit call whose values all
% equal the defaults is therefore also served the cache as-is.
% -------------------------------------------------------------------------
if params.returnDefaults
    results = params;                                              % resolved defaults (only flag differs)
    return
end
defaults   = obj.StatisticsPerNeuron(returnDefaults=true);         % every param at its default value
calledBare = computationParamsMatch(defaults, params);             % true iff no param differs from its default

% -------------------------------------------------------------------------
% Cache file (2026-11-27). The figures use one cache per stimulus object, with
% Lock {} or {"luminosities",255}. Any other Lock (e.g. black ball, one size)
% must write a separately named cache (cacheTag), or it would overwrite the
% figure cache that every paper figure reads.
% -------------------------------------------------------------------------
cacheFile = obj.getAnalysisFileName;                               % <analysis folder>\StatisticsPerNeuron.mat
params.cacheTag = string(params.cacheTag);                         % accept char or string
assert(isscalar(params.cacheTag), 'StatisticsPerNeuron: cacheTag must be a single string.');   % one suffix
if strlength(params.cacheTag) > 0
    assert(isvarname(char("x" + params.cacheTag)), ...
        'StatisticsPerNeuron: cacheTag "%s" must contain only letters, digits and underscores.', params.cacheTag);  % safe file name
    [cDir, cBase, cExt] = fileparts(cacheFile);                    % split folder, name and extension (touches only the file name)
    cacheFile = fullfile(cDir, [cBase '_' char(params.cacheTag) cExt]);   % e.g. StatisticsPerNeuron_lum1.mat
end
isFigureLock = isempty(params.Lock) || ...                         % no lock (stimuli without levels), or
    (numel(params.Lock) == 2 && strcmpi(string(params.Lock{1}), "luminosities") && ...
     isequal(double(params.Lock{2}), 255));                        % the figure lock: white only
if ~isFigureLock && strlength(params.cacheTag) == 0
    error('StatisticsPerNeuron:lockNeedsCacheTag', ...
        ['StatisticsPerNeuron: Lock differs from the figure lock {"luminosities",255} but cacheTag is empty; ', ...
         'this would overwrite the figure cache %s. Pass cacheTag="<suffix>".'], cacheFile);   % fail loudly
end
if isempty(params.ExcludeOnsetsMs)                                 % any empty input
    params.ExcludeOnsetsMs = [];                                   % becomes the default [] (0x0), as in old caches
else
    params.ExcludeOnsetsMs = sort(double(params.ExcludeOnsetsMs(:)));   % one shape and order, so saved and requested params compare equal
end
if ~isempty(params.ExcludeOnsetsMs) && strlength(params.cacheTag) == 0
    error('StatisticsPerNeuron:excludeNeedsCacheTag', ...
        ['StatisticsPerNeuron: ExcludeOnsetsMs drops trials but cacheTag is empty; ', ...
         'this would overwrite the figure cache %s. Pass cacheTag="<suffix>".'], cacheFile);   % never write a trial subset to the figure cache
end

if isfile(cacheFile) && ~params.overwrite
    cached = load(cacheFile);                                      % peek at the saved result
    % A bare call skips the params check, so it must refuse a cache written by
    % older statistics code instead of silently returning outdated p-values.
    cachedVersion = 1;                                             % caches without the field predate versioning
    if isfield(cached, 'params') && isfield(cached.params, 'statsVersion')
        cachedVersion = cached.params.statsVersion;                % version that wrote this cache
    end
    if calledBare && cachedVersion < params.statsVersion
        error('StatisticsPerNeuron:staleCacheVersion', ...
              ['StatisticsPerNeuron: cache for %s was written by statistics v%d ', ...
               '(current v%d). Recompute it with an explicit call ', ...
               '(e.g. AllExpAnalysis with overwriteStats=true) before reading it bare.'], ...
              obj.dataObj.recordingName, cachedVersion, params.statsVersion);  % fail loudly
    end
    if calledBare ||(isfield(cached, 'params') && computationParamsMatch(cached.params, params))
        if nargout == 1
            fprintf('Loading saved results from file.\n');
            results = cached;                                     % bare call, or params match -> return cached
        else
            fprintf('Analysis already exists (use overwrite option to recalculate).\n');
        end
        return                                                    % cache valid -> done
    else
        fprintf('Computation params changed — recomputing.\n');   % stale cache -> fall through
    end
end


% -------------------------------------------------------------------------
% Route to spatial grid analysis for moving ball when enabled
% SpatialGridMode only applies to linearlyMovingBall — other stimuli ignore it.
% Caching is handled HERE, not in the grid function: the result is tagged with
% the full params (SpatialGridMode, Lock, statsVersion) and saved to this
% method's cache file, so the params check above governs grid results too.
% -------------------------------------------------------------------------
if params.SpatialGridMode && isequal(obj.stimName, 'linearlyMovingBall')
    gridAll = isempty(params.CategoryLevels) || ...                   % no factor subset requested, or
        (isscalar(string(params.CategoryLevels)) && string(params.CategoryLevels) == "all");  % explicit "all"
    assert(gridAll, 'CategoryLevels is not supported with SpatialGridMode=true (Lock is).');  % grid defines its own categories
    fprintf('Routing to StatisticsPerNeuronSpatialGrid for moving ball analysis.\n');
    results = StatisticsPerNeuronSpatialGrid(obj, ...
        nBoot              = params.nBoot, ...
        randomSeed         = params.randomSeed, ...
        GridSize           = 9, ...
        GridAnalysisWindow = 300, ...
        MinTrialsPerCell   = 3, ...
        ApplyFDR           = params.ApplyFDR, ...
        Lock               = params.Lock, ...                       % same trial lock as the standard path
        ExcludeOnsetsMs    = params.ExcludeOnsetsMs);               % trials dropped before the test ([] = none)
    if isempty(results)                                             % recording without somatic units
        results = buildEmptyStruct(obj, obj.ResponseWindow);        % consistent empty output struct
    end
    if isfield(results, 'params')
        results.gridParams = results.params;                        % keep the grid function's own settings
    end
    results.params = params;                                        % full params for computationParamsMatch
    save(cacheFile, '-struct', 'results');                          % one cache file per stimulus object (and cacheTag)
    return
end

% -------------------------------------------------------------------------
% The moving-ball sliding-window test takes each trial's best response window
% (~2,000 positions) minus a single baseline window BEFORE the sign flip, so the
% per-trial difference is positive under H0. Null simulation
% (checkMovingWindowNullFPR) gives a ~100% false-positive rate. Refuse it.
% -------------------------------------------------------------------------
if isequal(obj.stimName, 'linearlyMovingBall') && params.MovingWindowPVal && ~isempty(params.durationWindow)
    error(['StatisticsPerNeuron: the moving-ball sliding-window test (durationWindow set) ', ...
           'is invalid (~100% false positives under H0). Use SpatialGridMode=true, ', ...
           'or durationWindow=[] for the full-duration mean.']);   % fail loudly instead of producing invalid p-values
end
assert(isempty(params.ExcludeOnsetsMs), 'StatisticsPerNeuron:excludeGridOnly', ...
    'StatisticsPerNeuron: ExcludeOnsetsMs is implemented for the grid test (SpatialGridMode, moving ball) only.');   % not silently ignored here


% -------------------------------------------------------------------------
% Fix random seed for reproducibility
% Required for published code so permutation results are identical across runs
% -------------------------------------------------------------------------
rng(params.randomSeed);

% -------------------------------------------------------------------------
% Load spike-sorted units
% -------------------------------------------------------------------------
p     = obj.dataObj.convertPhySorting2tIc(obj.spikeSortingFolder);  % load kilosort/phy output
label = string(p.label');                                             % unit quality labels as strings
goodU = p.ic(:, label == 'good');                                     % keep only somatic ('good') units
responseParams = obj.ResponseWindow;                                  % stimulus timing and category structure

% -------------------------------------------------------------------------
% Handle case with no somatic neurons — save empty struct and return
% -------------------------------------------------------------------------
if isempty(goodU)
    warning('%s has no somatic neurons, skipping experiment.\n', obj.dataObj.recordingName);
    S        = buildEmptyStruct(obj, responseParams);  % consistent empty output struct
    S.params = params;
    save(cacheFile, '-struct', 'S');                               % figure cache, or the tagged one
    results = S;
    return
end

% -------------------------------------------------------------------------
% Sync diode triggers for stimulus alignment
% Wrapped in try/catch because trigger files may need to be regenerated
% on first run or after recording issues
% -------------------------------------------------------------------------
try
    obj.getSyncedDiodeTriggers;
catch
    obj.getSessionTime("overwrite", true);                                               % regenerate session time file
    obj.getDiodeTriggers("extractionMethod", 'digitalTriggerDiode', 'overwrite', true);  % re-extract diode triggers
    obj.getSyncedDiodeTriggers;                                                          % retry sync
end

% -------------------------------------------------------------------------
% Parse stimulus timing per condition
% Stimulus type determines loop structure:
%   linearlyMovingBall/Bar → one or two speed conditions (Speed1, Speed2)
%   StaticDriftingGrating  → Static and Moving phases
%   all others (rectGrid)  → single condition
% -------------------------------------------------------------------------
if isfield(responseParams, "Speed1")
    % BUG FIX: original code used length(obj.VST.speed) which returns total
    % number of trials — corrected to numel(unique(...)) for distinct speeds
    nSpeeds = numel(unique(obj.VST.speed));

    Times.Speed1      = responseParams.Speed1.C(:,1)';
    Durations.Speed1  = responseParams.Speed1.stimDur;
    trialsCats.Speed1 = round(numel(Times.Speed1) / size(responseParams.Speed1.NeuronVals, 2));
    MWs.Speed1        = responseParams.Speed1.NeuronVals(:,:,4)';  % [nCats × nNeurons]

    if nSpeeds > 1
        Times.Speed2      = responseParams.Speed2.C(:,1)';
        Durations.Speed2  = responseParams.Speed2.stimDur;
        trialsCats.Speed2 = round(numel(Times.Speed2) / size(responseParams.Speed2.NeuronVals, 2));
        MWs.Speed2        = responseParams.Speed2.NeuronVals(:,:,4)';
    end

    x = nSpeeds;

elseif isequal(obj.stimName, 'StaticDriftingGrating')
    Times.Moving      = responseParams.C(:,1)' + obj.VST.static_time * 1000;
    Durations.Moving  = responseParams.Moving.stimDur;
    trialsCats.Moving = round(numel(Times.Moving) / size(responseParams.Moving.NeuronVals, 2));
    MWs.Moving        = responseParams.Moving.NeuronVals(:,:,4)';

    Times.Static      = responseParams.C(:,1)';
    Durations.Static  = responseParams.Static.stimDur;
    trialsCats.Static = round(numel(Times.Static) / size(responseParams.Static.NeuronVals, 2));
    MWs.Static        = responseParams.Static.NeuronVals(:,:,4)';

    FieldNames = {'Static', 'Moving'};
    x = 2;

elseif isequal(obj.stimName, 'movie')
    stimDur          = responseParams.stimDur; 
    MW               = responseParams.NeuronVals(:,:,4)';  % [nCats × nNeurons]
    x = 1;
    directimesSorted = responseParams.C(:,1)'; %% Get center of movement
    trialsCat        = round(numel(directimesSorted) / size(responseParams.NeuronVals, 2));


elseif isequal(obj.stimName, 'image')
    directimesSorted = responseParams.C(:,1)';
    stimDur          = responseParams.stimDur;
    trialsCat        = round(numel(directimesSorted) / size(responseParams.NeuronVals, 2));
    MW               = responseParams.NeuronVals(:,:,4)';  % [nCats × nNeurons]
    %Select only lizards
    directimesSorted = directimesSorted([1:15 61:75]);
    x = 1;

else
    directimesSorted = responseParams.C(:,1)';
    stimDur          = responseParams.stimDur;
    trialsCat        = round(numel(directimesSorted) / size(responseParams.NeuronVals, 2));
    MW               = responseParams.NeuronVals(:,:,4)';  % [nCats × nNeurons]
    x = 1;
end

% =========================================================================
% Main loop over stimulus conditions
% =========================================================================
for s = 1:x



    % --- Assign condition-specific variables ---
    if isfield(responseParams, "Speed1")
        fieldName        = sprintf('Speed%d', s);
        directimesSorted = Times.(fieldName);
        stimDur          = Durations.(fieldName);
        trialsCat        = trialsCats.(fieldName);
        MW               = MWs.(fieldName);
    end

    if isequal(obj.stimName, 'StaticDriftingGrating')
        fieldName        = FieldNames{s};
        directimesSorted = Times.(fieldName);
        stimDur          = Durations.(fieldName);
        trialsCat        = trialsCats.(fieldName);
        MW               = MWs.(fieldName);
    end

    % -------------------------------------------------------------------------
    % Cap stimulus duration if requested
    % Ensures the response matrix covers the same time span across stimuli,
    % preventing winner's curse inflation in moving window analyses caused by
    % longer stimuli providing more windows to search over.
    % For moving ball (2.3s) vs rectGrid (0.5s), capping at 500ms makes the
    % number of sliding window positions comparable.
    % Warning is issued when capping occurs so the user is aware.
    % -------------------------------------------------------------------------
    if params.CapStimDuration && stimDur > params.MaxStimDuration
        fprintf(['Warning: stimulus duration (%.0f ms) exceeds MaxStimDuration ' ...
            '(%.0f ms) — capping response window for %s.\n'], ...
            stimDur, params.MaxStimDuration, obj.stimName);
        effectiveStimDur = params.MaxStimDuration;  % capped duration used for Mr on1. ly
    elseif params.MovingWindowPVal
        effectiveStimDur = stimDur;  % full duration — no capping needed
    else
        effectiveStimDur = params.BaseRespWindow;
        if isequal(obj.stimName, 'StaticDriftingGrating') && ~isempty(params.SDGWindows)
            assert(numel(params.SDGWindows) == 2, 'SDGWindows must be [static moving] in ms.');   % one window per phase
            W = params.SDGWindows(1 + strcmpi(fieldName, 'Moving'));       % this phase's window (ms)
            effectiveStimDur = min(W, floor(stimDur));                     % never past the end of this phase
            if effectiveStimDur < 0.99 * W
                warning('%s %s: response window capped at the phase duration (%d of %d ms).', ...
                    obj.dataObj.recordingName, fieldName, effectiveStimDur, W);   % explicit, not silent
            end
            if strcmpi(fieldName, 'Moving') && effectiveStimDur < floor(1000 / min(obj.VST.tfSequence))
                warning('%s: drifting window %d ms is shorter than one period of the slowest grating (%.0f ms).', ...
                    obj.dataObj.recordingName, effectiveStimDur, 1000 / min(obj.VST.tfSequence));   % design check
            end
        end
    end

    % --- Unit presence during this stimulus block ---
    % Units drift in and out within a session; a unit counts for this stimulus
    % only if present throughout its block (per-block presence ratio, unitPresence).
    blockStart = min(directimesSorted);                                % first trial onset (ms)
    blockEnd   = max(directimesSorted) + stimDur;                      % last trial offset (ms)
    [presentU, presenceRatioU] = unitPresence(p.t, goodU, blockStart, blockEnd);  % [1 × nNeurons] each

    % --- Build spike count matrices ---
    % Mr: response window — capped at effectiveStimDur if CapStimDuration=true
    % Capping takes first MaxStimDuration ms of each trial, starting at stimulus onset
    Mr = BuildBurstMatrix(goodU, ...
        round(p.t), ...
        round(directimesSorted), ...
        round(effectiveStimDur));  % capped or full duration

    if isequal(obj.stimName, 'StaticDriftingGrating')
        % Both phases use the blank pre-trial baseline [staticOnset - bl, staticOnset),
        % inside the inter-trial interval. For the moving phase the trial starts
        % static_time before motion onset, so SDGm is tested against the blank
        % screen (like every other stimulus), not against the static grating.
        staticOnsets = directimesSorted;                                   % static phase: trial onset = response onset
        if strcmpi(fieldName, 'Moving')
            staticOnsets = directimesSorted - obj.VST.static_time * 1000;  % moving phase: back to trial onset (s -> ms)
        end
        baseLen = params.BaseRespWindow;                                   % default baseline length (ms)
        if ~isempty(params.SDGWindows), baseLen = effectiveStimDur; end    % per-phase window: baseline of the same length
        bl = min([baseLen responseParams.stimInter-100]);                  % baseline length (ms), capped by the ITI
        if bl < baseLen
            warning('%s %s: baseline shortened to %d ms (inter-trial interval %d ms).', ...
                obj.dataObj.recordingName, fieldName, bl, responseParams.stimInter);  % explicit, not silent
        end
        Mb = BuildBurstMatrix(goodU, round(p.t), round(staticOnsets - bl), round(bl));  % pre-trial blank baseline
    else
        % Baseline [onset - bl, onset): start AND length are capped by the
        % inter-trial interval, so the window always ends at stimulus onset
        % (previously the length stayed BaseRespWindow and could overrun onset).
        bl = min([params.BaseRespWindow responseParams.stimInter-100]);       % baseline length (ms)
        if bl < params.BaseRespWindow
            warning('%s: baseline shortened to %d ms (inter-trial interval %d ms).', ...
                obj.dataObj.recordingName, bl, responseParams.stimInter);      % explicit, not silent
        end
        Mb = BuildBurstMatrix(goodU, round(p.t), round(directimesSorted - bl), round(bl));
    end

    % -------------------------------------------------------------------------
    % Always compute full-duration means for z-score and empty-trial filtering
    % -------------------------------------------------------------------------
    responses = mean(Mr, 3);   % mean spikes/ms over capped response window: [nTrials × nNeurons]
    baselines = mean(Mb, 3);   % mean spikes/ms over baseline window: [nTrials × nNeurons]
    Diff      = responses - baselines;  % full-duration Diff — always used for z-score

    % -------------------------------------------------------------------------
    % Compute DiffPVal — used only for permutation test
    %
    % Three cases:
    %   MovingWindowPVal=true            : per-trial sliding window max (all stimuli)
    %   MovingWindowPVal=false, moving ball : nSegments equal epochs of stimDur/nSegments ms
    %                                        max-statistic taken across cats AND segments
    %   MovingWindowPVal=false, other stimuli: mean over the response window
    %                                        (BaseRespWindow from onset), same as Diff
    % -------------------------------------------------------------------------

    % Flag: use segmented approach for moving ball when sliding window disabled
    %useSegments = ~params.MovingWindowPVal && isfield(responseParams, "Speed1");
    segMode = params.useSegments || params.OffWindow;   % segmented statistics (equal epochs, or ON/OFF windows)
    prefSeg = [];                                       % preferred segment; set only in segmented mode

    if params.MovingWindowPVal && isequal(obj.stimName, 'linearlyMovingBall')
        % --- Sliding window approach ---
        winSize = params.durationWindow;  % sliding window size in ms/bins

        assert(size(Mr,3) >= winSize, ...
            'Response window (%d ms) shorter than durationWindow (%d ms).', ...
            size(Mr,3), winSize);
        assert(size(Mb,3) >= winSize, ...
            'Baseline window (%d ms) shorter than durationWindow (%d ms).', ...
            size(Mb,3), winSize);

        mrMov       = movmean(Mr, winSize, 3, 'Endpoints', 'discard');  % [nTrials × nNeurons × nStepsR]
        mbMov       = movmean(Mb, winSize, 3, 'Endpoints', 'discard');  % [nTrials × nNeurons × nStepsB]
        responsesMW = max(mrMov, [], 3);   % [nTrials × nNeurons] per-trial max window response
        baselinesMW = max(mbMov, [], 3);   % [nTrials × nNeurons] per-trial max window baseline
        DiffPVal    = responsesMW - baselinesMW;  % [nTrials × nNeurons]

    elseif params.OffWindow
        % --- ON and OFF windows as two segments ---
        % ON  = the fixed response window already in Diff: [onset, onset + W)
        % OFF = [offset, offset + W), offset = onset + this recording's measured
        %       stimulus duration. Both against the same pre-trial baseline; the
        %       segmented permutation test below maximises over categories x {ON, OFF}
        %       after the sign flip, so the second window is paid for in the null.
        W = params.BaseRespWindow;                                       % window length (ms), same for ON and OFF
        assert(size(Mr,3) == W, 'ON window (%d ms) must equal BaseRespWindow (%d ms).', size(Mr,3), W);  % fixed-window mode
        assert(W + params.BaseRespWindow <= responseParams.stimInter, ...
            ['OFF window (%d ms) plus the next trial''s baseline (%d ms) exceed the ', ...
             'inter-trial interval (%d ms).'], W, params.BaseRespWindow, responseParams.stimInter);  % no overlap with next trial
        nSegs   = 2;                                                     % ON, OFF
        MrOff   = BuildBurstMatrix(goodU, round(p.t), ...
            round(directimesSorted + stimDur), round(W));                % [nTrials × nNeurons × W] after offset
        DiffSeg = cat(3, Diff, mean(MrOff, 3) - baselines);             % [nTrials × nNeurons × 2] (ON, OFF)
        DiffPVal = [];                                                   % handled by the segmented permutation block
        fprintf('ON/OFF windows of %d ms (offset at %.0f ms) for %s permutation test.\n', ...
            W, stimDur, obj.stimName);

    elseif params.useSegments
        % --- Segmented approach for moving ball ---
        % Divide full stimulus duration (before capping) into nSegments equal epochs.
        % Each segment is stimDur/nSegments ms — e.g. 2300/5 = 460ms.
        % Response matrix for each segment built independently from BuildBurstMatrix.
        % Baseline is shared across all segments (same pre-trial window per trial).
        % Max-statistic permutation test will take max across both categories and
        % segments simultaneously, controlling FWER across both dimensions.
        segDur  = stimDur / params.nSegments;  % duration of each segment in ms
        nSegs   = params.nSegments;            % number of segments (e.g. 9)

        fprintf('Using %d segments of %.1f ms for %s permutation test.\n', ...
            nSegs, segDur, obj.stimName);

        % Pre-allocate: mean response per trial per segment [nTrials × nNeurons × nSegs]
        MrSegs = zeros(size(Mr,1), size(Mr,2), nSegs);

        for seg = 1:nSegs
            % Onset of this segment: shift trial onsets by (seg-1)*segDur ms
            segOnsets    = round(directimesSorted + (seg-1) * segDur);  % [1 × nTrials]
            MrSeg        = BuildBurstMatrix(goodU, round(p.t), segOnsets, round(segDur));
            MrSegs(:,:,seg) = mean(MrSeg, 3);  % mean over time bins: [nTrials × nNeurons]
        end

        % Baseline of the SAME length as a segment: the last segDur ms before
        % onset. With unequal lengths one spike moves the segment rate and the
        % baseline rate by different amounts, so the per-trial difference is not
        % sign-symmetric under H0 and the sign-flip test turns liberal for sparse
        % units (null simulation: 9-10% FPR at 0.5-1 Hz, ~5% once matched).
        segLen = round(segDur);                                          % segment length in whole ms
        assert(segLen <= size(Mb, 3), ['Segment (%d ms) longer than the baseline (%d ms): ' ...
            'use more segments or a longer BaseRespWindow.'], segLen, size(Mb, 3));  % cannot match lengths
        baselinesSeg = mean(Mb(:, :, end-segLen+1:end), 3);              % [nTrials × nNeurons] matched-length baseline

        % DiffSeg: response minus matched baseline per segment [nTrials × nNeurons × nSegs]
        DiffSeg  = MrSegs - baselinesSeg;  % baseline broadcast across the segment dimension
        DiffPVal = [];  % not used as flat matrix — handled separately in permutation block

    else
        % --- Full duration mean (non-moving-ball stimuli) ---
        DiffPVal = Diff;  % same as z-score Diff — no special treatment needed
    end

    % -------------------------------------------------------------------------
    % Category focus (optional): rebuild response categories from C.
    % Inactive by default -> legacy block layout is used unchanged.
    % -------------------------------------------------------------------------
    isAll       = isempty(params.CategoryLevels) || ...                    % no level factors named, or
        (isscalar(string(params.CategoryLevels)) && string(params.CategoryLevels)=="all");
    focusActive = ~isempty(params.Lock) || ~isAll;                        % lock and/or a real subset

    if focusActive
        % Per-condition C (the same matrix that built directimesSorted).
        if exist('fieldName','var') && isfield(responseParams, fieldName) ...
                && isfield(responseParams.(fieldName), 'C')
            Ccond = responseParams.(fieldName).C;                          % speed/phase sub-field
        else
            Ccond = responseParams.C;                                      % flat / shared
        end
        colNamesCond = responseParams.colNames{1}(5:end);                 % parameter names (strip 4 bookkeeping cols)

        % HARD alignment guard: Diff rows came from directimesSorted = C(:,1)'.
        assert(isequal(round(Ccond(:,1)'), round(directimesSorted)), ...
            'C and Diff are not row-aligned — focus grouping would misalign trials.');

        % Effective categories: lock filter + separate/pool grouping.
        [keepMask, catID, catTable, sepNames] = ...
            applyCategoryFocus(Ccond, colNamesCond, params.CategoryLevels, params.Lock);

        % Re-order kept trials into contiguous category blocks.
        keptIdx            = find(keepMask);                              % original kept row indices
        [catIDsorted, ord] = sort(catID);                                % contiguous blocks per category
        rowOrder           = keptIdx(ord);                               % final row order into original trials
        rowTrial           = rowOrder;                                   % original trial of each Diff row (stored for split-half plots)

        % Apply the same selection+order to every trial-indexed matrix.
        Diff      = Diff(rowOrder, :);                                    % [nKept × nNeurons]
        responses = responses(rowOrder, :);                              % keep aligned (empty-trial filter)
        baselines = baselines(rowOrder, :);                              % keep aligned
        if ~isempty(DiffPVal),                          DiffPVal = DiffPVal(rowOrder, :);    end
        if exist('DiffSeg','var') && ~isempty(DiffSeg), DiffSeg  = DiffSeg(rowOrder, :, :); end

        % New balanced block dimensions (designs are fully crossed, equal-rep).
        counts    = accumarray(catIDsorted, 1);                          % trials per category
        assert(all(counts == counts(1)), ...                             % balance required for the vectorised null
            'Focus produced unequal trials per category (%s) — design not balanced.', mat2str(counts'));
        trialsCat = counts(1);                                           % trials per effective category
    else
        catTable = [];  sepNames = strings(1,0);                         % no focus -> empty decode table
        rowTrial = (1:numel(directimesSorted))';                         % legacy blocks: Diff rows are the trials in C order
    end
    % Trial timing of each Diff row, stored so plots can rebuild the split-half trials
    rowAlignMs = directimesSorted(rowTrial);                             % start of the test window (trial onset; motion onset for SDGm)
    if isequal(obj.stimName, 'StaticDriftingGrating')
        rowBaseMs = staticOnsets(rowTrial);                              % blank pre-trial baseline ends at the static onset
    else
        rowBaseMs = rowAlignMs;                                          % baseline ends at the trial onset
    end

    nNeurons = size(goodU, 2);
    nCats    = round(size(Diff,1) / trialsCat);
    DiffReshaped  = reshape(Diff, trialsCat, nCats, nNeurons);

    assert(size(Diff,1) == nCats * trialsCat, ...
        'Trial count (%d) not evenly divisible by trialsCat (%d).', ...
        size(Diff,1), trialsCat);

    % -------------------------------------------------------------------------
    % Category-level empty-trial filtering
    % Always based on full-duration responses — unaffected by permutation mode
    % -------------------------------------------------------------------------
    validCats = true(nCats, nNeurons);

    if params.FilterEmptyResponses
        responsesReshaped = reshape(responses, trialsCat, nCats, nNeurons);
        for c = 1:nCats
            for u = 1:nNeurons
                emptyTrials = responsesReshaped(:, c, u) == 0;
                perc        = sum(emptyTrials) / trialsCat;
                if perc >= params.EmptyTrialPerc
                    validCats(c, u) = false;
                end
            end
        end
    end

    noValidCat = all(~validCats, 1);  % [1 × nNeurons]

    % -------------------------------------------------------------------------
    % Observed max-statistic and permutation test
    %
    % Segmented case: max taken across both categories AND segments simultaneously
    %                 controls FWER across both dimensions in one test
    % All other cases: max taken across categories only (as before)
    % -------------------------------------------------------------------------

    % Generate sign vectors: [nTrials × nBoot], values ±1
    % Same signs used regardless of permutation mode — trial-level pairing preserved
    signs  = 2 * randi(2, size(Diff,1), params.nBoot) - 3;
    signsR = reshape(signs, trialsCat, nCats, params.nBoot);  % [trialsCat × nCats × nBoot]

    if segMode
        % --- Segmented permutation test ---
        % ObsStat: max mean DiffSeg across valid categories AND segments [1 × nNeurons]
        % DiffSeg: [nTrials × nNeurons × nSegs]

        % Category means per segment: [nCats × nNeurons × nSegs]
        DiffSegReshaped  = reshape(DiffSeg, trialsCat, nCats, nNeurons, nSegs);  % [trialsCat × nCats × nNeurons × nSegs]
        catSegMeans      = reshape(mean(DiffSegReshaped, 1), nCats, nNeurons, nSegs);

        % Mask invalid categories across all segments
        validCatsSeg                = repmat(validCats, 1, 1, nSegs);  % [nCats × nNeurons × nSegs]
        catSegMeans(~validCatsSeg)  = -Inf;

        % Max across both categories and segments: [1 × nNeurons]. Permute to
        % [nCats × nSegs × nNeurons] first so each column holds ONE neuron
        % (row index = cat + (seg-1)*nCats); reshaping [nCats × nNeurons × nSegs]
        % directly would mix neurons within a column.
        [ObsStat, prefIdx] = max(reshape(permute(catSegMeans, [1 3 2]), nCats*nSegs, nNeurons), [], 1);
        prefSeg = ceil(prefIdx / nCats);                 % preferred segment (ON = 1, OFF = 2 in OffWindow mode)
        prefCat = prefIdx - (prefSeg - 1) * nCats;       % preferred category within that segment

        % Null distribution: loop over segments, accumulate running max
        % Each segment uses pagemtimes for efficient vectorisation over nBoot.
        % Loop runs nSegs=5 times — negligible cost relative to nBoot iterations.
        nullMax = -Inf(params.nBoot, nNeurons);  % initialise at -Inf for running max

        for seg = 1:nSegs
            % Diff for this segment: [nTrials × nNeurons]
            DiffSegS  = DiffSeg(:,:,seg);

            % Reshape into category structure: [trialsCat × nCats × nNeurons]
            DiffSegSR = reshape(DiffSegS, trialsCat, nCats, nNeurons);

            % Permute for pagemtimes
            DiffRp  = permute(DiffSegSR, [3 1 2]);   % [nNeurons × trialsCat × nCats]
            signsRp = permute(signsR,    [1 3 2]);    % [trialsCat × nBoot    × nCats]

            % Batched category means under H0: [nNeurons × nBoot × nCats]
            catMeansPermSeg = pagemtimes(DiffRp, signsRp) / trialsCat;

            % Permute to [nCats × nNeurons × nBoot], mask invalid categories
            catMeansPermSeg                = permute(catMeansPermSeg, [3 1 2]);
            validCats3D                    = repmat(validCats, 1, 1, params.nBoot);
            catMeansPermSeg(~validCats3D)  = -Inf;

            % Max across categories for this segment: [nBoot × nNeurons]
            % max over cats is [1 × nNeurons × nBoot]: reshape neuron-major, then
            % transpose, so each column holds ONE neuron's null (not a pooled mix)
            nullMaxSeg = reshape(max(catMeansPermSeg, [], 1), nNeurons, params.nBoot).';

            % Running max across segments — equivalent to max across cats AND segs
            nullMax = max(nullMax, nullMaxSeg);
        end

    else
        % --- Standard permutation test (sliding window or full duration) ---
        DiffPValReshaped = reshape(DiffPVal, trialsCat, nCats, nNeurons);
        catMeans         = reshape(mean(DiffPValReshaped, 1), nCats, nNeurons);

        catMeansMasked             = catMeans;
        catMeansMasked(~validCats) = -Inf;
        [ObsStat, prefCat ]                    = max(catMeansMasked, [], 1);  % [1 × nNeurons]

        DiffRp  = permute(DiffPValReshaped, [3 1 2]);
        signsRp = permute(signsR,           [1 3 2]);

        catMeansAll = pagemtimes(DiffRp, signsRp) / trialsCat;
        catMeansAll = permute(catMeansAll, [3 1 2]);

        validCats3D               = repmat(validCats, 1, 1, params.nBoot);
        catMeansAll(~validCats3D) = -Inf;

        % max over cats is [1 × nNeurons × nBoot]: reshape neuron-major, then
        % transpose to [nBoot × nNeurons] so column u is neuron u's own null
        nullMax = reshape(max(catMeansAll, [], 1), nNeurons, params.nBoot).';

        if ~params.maxCategory

            ObsStat = mean(catMeansMasked, 1);
            nullMax = reshape(mean(catMeansAll, 1), nNeurons, params.nBoot).';  % same neuron-major reshape + transpose

        end

    end

  

    % p-value and permutation z-score — identical for both cases
    pVal             = mean(nullMax >= ObsStat, 1);       % [1 × nNeurons]
    pVal(noValidCat) = NaN;

    if  params.ApplyFDR 
        [pVal, ~, ~,~] = fdr_BH(pVal, 0.05);

    end

    % -------------------------------------------------------------------------
    % Permutation z-score
    % Observed stat normalised by the mean and SD of its own null distribution.
    % Answers: "how many SDs above the null is this neuron's observed response?"
    % Saved as a separate field from ZScoreU — the two metrics complement each
    % other and are appropriate for different comparisons.
    % Note: nullSD still partially scales with nCats and stimulus duration,
    % so this metric is not perfectly comparable across stimuli — see methods.
    % -------------------------------------------------------------------------
    nullMean          = mean(nullMax, 1);              % [1 × nNeurons] expected max under H0
    nullSD            = std(nullMax,  1);              % [1 × nNeurons] variability of null max
    zPerm             = (ObsStat - nullMean) ./ nullSD;% [1 × nNeurons] permutation z-score
    zPerm(nullSD==0)  = 0;    % degenerate null — set to 0
    zPerm(noValidCat) = NaN;  % undefined for fully invalid neurons

    sdBase = std(baselines, 0, 1);  % [1 × nNeurons] pooled baseline SD across all trials

    if params.PermutationZScoreBio

        z_mean = ObsStat;
        z = (ObsStat - nullMean) ./ sdBase;
        %z = ObsStat ./ sdBase;
        z(sdBase == 0) = 0;
        z(noValidCat)  = NaN;

    elseif params.PermutationZScoreStat

        z_mean = ObsStat;
        z = (ObsStat -nullMean) ./ std(nullMax, 0, 1);
        z(sdBase == 0) = 0;
        z(noValidCat)  = NaN;

    else

        % -------------------------------------------------------------------------
        % Data z-score (ZScoreU)
        % Three modes depending on MovingWindow and UseLOO flags:
        %
        % MovingWindow=true:
        %   prefCat = argmax(MW) — MW is [nCats × nNeurons] peak firing rate
        %   per category from sliding window already computed in ResponseWindow.
        %   z_mean = MW at prefCat minus mean baseline (both in spikes/ms).
        %   UseLOO is ignored in this mode.
        %
        % MovingWindow=false, UseLOO=true (recommended):
        %   LOO cross-validated mean Diff at preferred category.
        %   Preferred category identified on n-1 trials per fold.
        %   Prevents winner's curse inflation that scales with nCats.
        %
        % MovingWindow=false, UseLOO=false:
        %   Direct mean Diff at preferred category from all trials.
        %   Faster but inflated when nCats is large — exploration only.
        %
        % All modes normalised by pooled baseline SD across all trials,
        % more stable than per-category SD with few trials per category.
        % -------------------------------------------------------------------------
     

        if segMode                                         % equal epochs or ON/OFF windows

            if params.UseLOO
                % -------------------------------------------------------------------------
                % Segmented LOO z-score — only when useSegments=true (moving ball,
                % MovingWindowPVal=false). Preferred category AND segment identified
                % jointly by LOO, capturing the trajectory epoch where the ball crosses
                % the RF. Winner's curse controlled across the joint cat×seg search space.
                % -------------------------------------------------------------------------

                % Pre-compute per-category per-segment trial sums for efficient LOO
                % totalSum: [nCats × nNeurons × nSegs]
                totalSum = zeros(nCats, nNeurons, nSegs);
                for seg = 1:nSegs
                    for c = 1:nCats
                        rows              = (c-1)*trialsCat + 1 : c*trialsCat;  % trial rows for category c
                        totalSum(c,:,seg) = sum(DiffSeg(rows,:,seg), 1);         % sum over trials
                    end
                end

                z_loo_acc    = zeros(1, nNeurons);             % accumulates held-out diff at preferred cat×seg
                prefCatCount = zeros(nCats*nSegs, nNeurons);   % tallies preferred cat×seg selections per fold

                for k = 1:trialsCat
                    % LOO mean across all categories and segments: [nCats × nNeurons × nSegs]
                    looMean = zeros(nCats, nNeurons, nSegs);
                    for seg = 1:nSegs
                        kthRow           = (0:nCats-1)*trialsCat + k;    % kth trial row of each category
                        looMean(:,:,seg) = (totalSum(:,:,seg) - DiffSeg(kthRow,:,seg)) / (trialsCat-1);
                    end

                    % Flatten to [nCats*nSegs × nNeurons] for joint max across cats and segs
                    looMeanFlat               = reshape(permute(looMean, [1 3 2]), nCats*nSegs, nNeurons);  % one neuron per column (row = cat + (seg-1)*nCats)
                    validCatsSegs             = repmat(validCats, nSegs, 1);    % [nCats*nSegs × nNeurons]
                    looMeanFlat(~validCatsSegs) = -Inf;                          % exclude invalid categories

                    % Preferred cat×seg for this fold: [1 × nNeurons]
                    [~, prefIdxLOO] = max(looMeanFlat, [], 1);

                    % Tally preferred cat×seg selection across folds
                    idx               = prefIdxLOO + (0:nNeurons-1) * nCats*nSegs;
                    prefCatCount(idx) = prefCatCount(idx) + 1;

                    % Held-out trial at preferred cat×seg
                    % Build flat [nCats*nSegs × nNeurons] matrix of kth trial per cat×seg
                    testValsFlat = zeros(nCats*nSegs, nNeurons);
                    for seg = 1:nSegs
                        kthRow   = (0:nCats-1)*trialsCat + k;               % kth trial of each category
                        segVals  = DiffSeg(kthRow,:,seg);                    % [nCats × nNeurons]
                        testValsFlat((seg-1)*nCats+1:seg*nCats,:) = segVals; % insert into flat matrix
                    end

                    z_loo_acc = z_loo_acc + testValsFlat(idx);  % accumulate held-out diff at preferred cat×seg
                end

                z_mean       = z_loo_acc / trialsCat;            % mean held-out diff [1 × nNeurons]
                [~, prefIdx] = max(prefCatCount, [], 1);          % consensus preferred cat×seg index

                % Convert flat index back to category and segment
                prefSeg = ceil(prefIdx / nCats);                  % preferred segment [1 × nNeurons]
                prefCat = prefIdx - (prefSeg-1) * nCats;          % preferred category [1 × nNeurons]

            else
                % --- Direct segmented z-score (no LOO) ---
                % Select best category×segment combination from all trials.
                % Subject to winner's curse across nCats×nSegs combinations.
                % Use for exploration only — LOO recommended for publication.

                % Category means per segment: [nCats*nSegs × nNeurons]
                catSegMeansFlat             = reshape(permute(catSegMeans, [1 3 2]), nCats*nSegs, nNeurons);  % one neuron per column (row = cat + (seg-1)*nCats)
                validCatsSegs               = repmat(validCats, nSegs, 1);  % [nCats*nSegs × nNeurons]
                catSegMeansFlat(~validCatsSegs) = -Inf;

                % Best cat×seg combination per neuron
                [bestVal, prefIdx] = max(catSegMeansFlat, [], 1);  % [1 × nNeurons]

                % Convert flat index to category and segment
                prefSeg = ceil(prefIdx / nCats);               % preferred segment [1 × nNeurons]
                prefCat = prefIdx - (prefSeg-1) * nCats;       % preferred category [1 × nNeurons]

                z_mean  = bestVal - mean(nullMax, 1);  % [1 × nNeurons] mean Diff at preferred cat×seg
            end
        else
            % -------------------------------------------------------------------------
            % Standard z-score — full duration capped Diff, LOO or direct
            % Used for all non-segmented cases:
            %   - moving ball with MovingWindowPVal=true (sliding window p-value)
            %   - all other stimuli (rectGrid, gratings) regardless of flags
            % -------------------------------------------------------------------------
            if nCats == 1
                % Single category — preferred is trivially category 1
                prefCat = ones(1, nNeurons);
                z_mean  = mean(Diff, 1);           % mean over all trials [1 × nNeurons]

            elseif params.UseLOO
                % LOO cross-validated z-score at preferred category
                totalSum = zeros(nCats, nNeurons);
                for c = 1:nCats
                    rows          = (c-1)*trialsCat + 1 : c*trialsCat;
                    totalSum(c,:) = sum(Diff(rows,:), 1);
                end

                z_loo_acc    = zeros(1, nNeurons);
                prefCatCount = zeros(nCats, nNeurons);

                for k = 1:trialsCat
                    looMean               = (totalSum - Diff((0:nCats-1)*trialsCat + k,:)) / (trialsCat-1);
                    looMeanMasked         = looMean;
                    looMeanMasked(~validCats) = -Inf;

                    [~, prefCatLOO] = max(looMeanMasked, [], 1);           % [1 × nNeurons]
                    idx               = prefCatLOO + (0:nNeurons-1) * nCats;
                    prefCatCount(idx) = prefCatCount(idx) + 1;

                    testVals  = Diff((0:nCats-1)*trialsCat + k, :);        % [nCats × nNeurons]
                    z_loo_acc = z_loo_acc + testVals(idx);
                end

                z_mean       = z_loo_acc / trialsCat;
                [~, prefCat] = max(prefCatCount, [], 1);

            else
                % Direct z-score — subject to winner's curse, exploration only
                catMeansDir             = reshape(mean(DiffReshaped, 1), nCats, nNeurons);
                catMeansDir(~validCats) = -Inf;
                [~, prefCat]            = max(catMeansDir, [], 1);
                idx                     = prefCat + (0:nNeurons-1) * nCats;
                z_mean                  = catMeansDir(idx)- mean(nullMax, 1);
            end
            prefSeg = [];  % not applicable outside segmented mode — set to empty
        end

        % -------------------------------------------------------------------------
        % Normalise by pooled baseline SD — applies to both segmented and standard
        % -------------------------------------------------------------------------
        z              = z_mean ./ sdBase;
        z(sdBase == 0) = 0;
        z(noValidCat)  = NaN;

    end

   % -------------------------------------------------------------------------
    % % -------------------------------------------------------------------------
    % One-sample right-tailed t-test (enhancement only, H1: mean(Diff) > 0)
    %
    % Two modes, selected by params.maxCategory (mirrors the permutation test):
    %   maxCategory = false : pooled across all valid categories — overall net
    %                         drive. Same trials throughout, no selection step,
    %                         so it is valid as-is (conservative, secondary).
    %   maxCategory = true  : preferred-category test with a SPLIT-HALF guard.
    %                         Preferred category chosen on a SELECTION half;
    %                         t-test run on the disjoint TEST half. This removes
    %                         the circularity of argmax-then-test on the same
    %                         trials, so the p-value is valid for inference.
    %
    % NOTE: this split is independent of the z-score's prefCat (LOO on all
    % trials), so the preferred category here may differ from the stored
    % prefCat — expected, as the two answer different questions.
    % -------------------------------------------------------------------------
    pValTTest = nan(1, nNeurons);                  % preallocate p-values [1 × nNeurons]; NaN = undefined
    tStat     = nan(1, nNeurons);                  % preallocate t-stats  [1 × nNeurons]; NaN = undefined

    if params.maxCategory                           % ---------- split-half preferred-category mode ----------
        % Reproducible within-category trial split, shared across all neurons.
        % A private RandStream is used so the global RNG state (and downstream
        % reproducibility) is left untouched.
        rs            = RandStream('twister', 'Seed', params.randomSeed);  % private seeded stream
        permWithinCat = randperm(rs, trialsCat);    % shuffled trial positions 1:trialsCat
        nSel          = floor(trialsCat / 2);       % selection-half size; test half takes the remainder
        selPos        = permWithinCat(1:nSel);      % within-category positions -> selection half
        testPos       = permWithinCat(nSel+1:end);  % within-category positions -> test half (disjoint)

        DiffR = reshape(Diff, trialsCat, nCats, nNeurons);  % category-structured Diff [trialsCat × nCats × nNeurons]

        % Preferred category from the SELECTION half only.
        catMeansSel             = reshape(mean(DiffR(selPos, :, :), 1), nCats, nNeurons);  % selection-half means [nCats × nNeurons]
        catMeansSel(~validCats) = -Inf;             % invalid categories cannot be preferred
        [~, prefCatTT]          = max(catMeansSel, [], 1);  % [1 × nNeurons] preferred category per neuron

        for u = 1:nNeurons                          % loop over neurons (columns of Diff)
            if noValidCat(u)                        % no valid category -> test undefined
                continue                            % leave NaN (preallocated)
            end
            cPref    = prefCatTT(u);                % this neuron's preferred category (from selection half)
            testDiff = DiffR(testPos, cPref, u);    % test-half trials of that category [nTest × 1]
            assert(all(isfinite(testDiff)), ...     % guard: a NaN/Inf trial would make ttest return p = NaN silently
                'Non-finite test-half Diff for neuron %d.', u);
            [~, pValTTest(u), ~, stats] = ttest(testDiff, 0, 'Tail', 'right');  % right-tailed test on held-out half
            tStat(u) = stats.tstat;                 % store t-statistic
        end

    else                                            % ---------- pooled mode (unchanged behaviour) ----------
        for u = 1:nNeurons                          % loop over neurons
            if noValidCat(u)                        % no valid category -> undefined
                continue                            % leave NaN (preallocated)
            end
            validRows = false(size(Diff, 1), 1);    % [nTrials × 1] inclusion mask, all-false
            for c = 1:nCats                         % loop over categories
                if validCats(c, u)                  % include only valid categories for this neuron
                    rows            = (c-1)*trialsCat + 1 : c*trialsCat;  % contiguous block for category c
                    validRows(rows) = true;         % mark this category's trials
                end
            end
            DiffValid = Diff(validRows, u);         % pooled valid trials [nValid × 1]
            assert(all(isfinite(DiffValid)), ...    % guard against silent NaN p-values
                'Non-finite Diff in valid trials for neuron %d.', u);
            [~, pValTTest(u), ~, stats] = ttest(DiffValid, 0, 'Tail', 'right');  % pooled right-tailed test
            tStat(u) = stats.tstat;                 % store t-statistic
        end
    end
    % (noValidCat neurons remain NaN from preallocation — the old trailing
    %  pValTTest(noValidCat)=NaN / tStat(noValidCat)=NaN lines are now redundant
    %  and have been removed.)

    % -------------------------------------------------------------------------
    % Split-half cross-validated peak delta rate (spikes/s)
    % The preferred category is chosen on the odd repetitions of each category
    % and measured on the even ones (and vice versa), on the same response
    % window as Diff. Free of the winner's-curse inflation of z_mean (a plain
    % max over categories); invalid categories cannot be chosen.
    % -------------------------------------------------------------------------
    if trialsCat >= 2
        grpCat  = repelem((1:nCats)', trialsCat);                  % category of each Diff row (contiguous blocks)
        halfCat = repmat(2 - mod((1:trialsCat)', 2), nCats, 1);    % 1 = odd repetition, 2 = even repetition
        if segMode
            DiffCV = DiffSeg;                                      % [nTrials × nNeurons × nSegs]: choose category x segment
        else
            DiffCV = Diff;                                         % [nTrials × nNeurons]: choose category
        end
        invalidRows = repmat(~repelem(validCats, trialsCat, 1), 1, 1, size(DiffCV, 3));  % invalid (category, neuron), every segment
        DiffCV(invalidRows) = NaN;                                 % exclude invalid (category, neuron) pairs
        [DeltaRateCV, cvSel] = splitHalfDelta(DiffCV, grpCat, halfCat);  % [1 × nNeurons] spikes/s; cvSel [2 × nNeurons] category (+ segment) picked on each half
    else
        warning('%s: %d trial per category, split-half delta rate undefined (NaN).', ...
            obj.dataObj.recordingName, trialsCat);                 % a single repetition cannot be split
        DeltaRateCV = nan(1, nNeurons);                            % undefined without two halves
        cvSel = []; grpCat = []; halfCat = [];                     % no split to store
    end
    if segMode
        ObsDiffSeg = DiffSeg;                                      % [nTrials × nNeurons × nSegs] per-segment response minus baseline (Diff-row order)
    else
        ObsDiffSeg = [];                                           % not segmented: ObsDiff is the only window
    end
    cvInfo = struct( ...                                           % everything needed to rebuild the split-half trials
        'cvSel',     cvSel, ...                                    % [2 × nNeurons] category + (segment-1)*nCats picked on half 1 / half 2
        'cvGrp',     grpCat, ...                                   % [nRows × 1] category of each Diff row
        'cvHalf',    halfCat, ...                                  % [nRows × 1] half of each Diff row (1 odd, 2 even repetition)
        'cvAlignMs', rowAlignMs(:), ...                            % [nRows × 1] start of the test window (ms)
        'cvBaseMs',  rowBaseMs(:), ...                             % [nRows × 1] end of the pre-trial baseline (ms)
        'cvStimDur', stimDur);                                     % stimulus duration (ms): offset = cvAlignMs + cvStimDur

    % -------------------------------------------------------------------------
    % Store results for this condition
    % -------------------------------------------------------------------------
    if isfield(responseParams, "Speed1") || isequal(obj.stimName, 'StaticDriftingGrating')
        S.(fieldName).pvalsResponse      = pVal;        % [1 × nNeurons] permutation p-values
        S.(fieldName).ZScoreU            = z;            % [1 × nNeurons] data z-score (LOO/direct/MW)
        S.(fieldName).ZScorePermutation  = zPerm;        % [1 × nNeurons] permutation z-score
        S.(fieldName).ObsDiff            = Diff;         % [nTrials × nNeurons] response minus baseline
        S.(fieldName).ObsResponse        = responses;    % [nTrials × nNeurons] full-duration response
        S.(fieldName).ObsBaseline        = baselines;    % [nTrials × nNeurons] baseline spike counts
        S.(fieldName).prefCat            = prefCat;      % [1 × nNeurons] preferred category index
        S.(fieldName).validCats          = validCats;    % [nCats × nNeurons] category validity mask
        S.(fieldName).MaxMovWinResponse  = max(MW,[],1); % [1 × nNeurons] peak MW response across cats
        S.(fieldName).pValTTest          = pValTTest;    % [1 × nNeurons] t-test p-values
        S.(fieldName).tStat              = tStat;        % [1 × nNeurons] t-statistics
        S.(fieldName).prefSeg            = prefSeg;      % [1 × nNeurons] preferred segment (ON=1, OFF=2 with OffWindow; empty if not segmented)
        S.(fieldName).z_mean             = z_mean.*1000;   % [1 × nNeurons] mean spikes/sec difference (resp-base) of preferred segment (empty if not segmented)
        S.(fieldName).DeltaRateCV        = DeltaRateCV;  % [1 × nNeurons] split-half peak delta rate, spikes/s
        S.(fieldName).ObsDiffSeg         = ObsDiffSeg;   % [nTrials × nNeurons × nSegs] per-segment Diff (segmented mode only)
        S.(fieldName).cvInfo             = cvInfo;       % split-half selection and trial timing (splitHalfMR)
        S.(fieldName).present            = presentU;     % [1 × nNeurons] present throughout this block
        S.(fieldName).presenceRatio      = presenceRatioU; % [1 × nNeurons] per-block presence ratio
        S.(fieldName).catTable    = catTable;    % [nCats × nSep] level combo per category (prefCat decoder)
        S.(fieldName).catColNames = sepNames;    % [1 × nSep] separating-factor names
        S.(fieldName).focusSpec   = struct('CategoryLevels', {params.CategoryLevels}, 'Lock', {params.Lock});
    else
        S.pvalsResponse     = pVal;
        S.ZScoreU           = z;
        S.ZScorePermutation = zPerm;
        S.ObsDiff           = Diff;
        S.ObsResponse       = responses;
        S.ObsBaseline       = baselines;
        S.prefCat           = prefCat;
        S.prefSeg           = prefSeg;     % preferred segment (ON=1, OFF=2 with OffWindow; empty if not segmented)
        S.validCats         = validCats;
        S.MaxMovWinResponse = max(MW,[],1);
        S.pValTTest         = pValTTest;
        S.tStat             = tStat;
        S.z_mean            = z_mean.*1000;
        S.DeltaRateCV       = DeltaRateCV;   % [1 × nNeurons] split-half peak delta rate, spikes/s
        S.ObsDiffSeg        = ObsDiffSeg;    % [nTrials × nNeurons × nSegs] per-segment Diff (segmented mode only)
        S.cvInfo            = cvInfo;        % split-half selection and trial timing (splitHalfMR)
        S.present           = presentU;      % [1 × nNeurons] present throughout this block
        S.presenceRatio     = presenceRatioU; % [1 × nNeurons] per-block presence ratio
        S.catTable    = catTable;    % [nCats × nSep] level combo per category (prefCat decoder)
        S.catColNames = sepNames;    % [1 × nSep] separating-factor names
        S.focusSpec   = struct('CategoryLevels', {params.CategoryLevels}, 'Lock', {params.Lock});
    end

    S.params = params;  % store parameters alongside results for reproducibility

end % end condition loop

% --- Save and return ---
fprintf('Saving results to file.\n');
save(cacheFile, '-struct', 'S');                                   % figure cache, or the tagged one (cacheTag)
results = S;

end % end main function


% =========================================================================
%% Local helper: build empty output struct when no neurons are found
% =========================================================================
function S = buildEmptyStruct(obj, responseParams)
% buildEmptyStruct - Returns empty results struct with correct field names.
% Ensures downstream code receives a consistent struct regardless of neuron count.

emptyFields = {'pvalsResponse','ZScoreU','ZScorePermutation','ObsDiff', ...
               'ObsResponse','ObsBaseline','prefCat','prefSeg','validCats', ...
               'MaxMovWinResponse','pValTTest','tStat', ...
               'z_mean','DeltaRateCV','present','presenceRatio'};      % fields consumers read (empty: no units)

if isequal(obj.stimName, 'linearlyMovingBall') || isequal(obj.stimName, 'linearlyMovingBar')
    for f = emptyFields
        S.Speed1.(f{1}) = [];
    end
    if isfield(responseParams, "Speed2")
        for f = emptyFields
            S.Speed2.(f{1}) = [];
        end
    end

elseif isequal(obj.stimName, 'StaticDriftingGrating')
    for cond = {'Static', 'Moving'}
        for f = emptyFields
            S.(cond{1}).(f{1}) = [];
        end
    end

else
    for f = emptyFields
        S.(f{1}) = [];
    end
end
end

function tf = computationParamsMatch(pSaved, pNew)
% computationParamsMatch  True iff every computation-relevant param matches.
%   Generic (compares all fields) so new params are covered automatically;
%   only non-computational flags are ignored. isequaln handles NaN and the
%   nested cells in CategoryLevels/Lock.
    ignore = {'overwrite', 'inputParams', 'returnDefaults'};      % flags that don't affect the result
    % cacheTag (added 2026-11-27) only names the file: caches written before it
    % existed are untagged figure caches, so a missing field counts as "".
    if ~isfield(pSaved, 'cacheTag'), pSaved.cacheTag = ""; end    % pre-cacheTag cache = untagged
    if ~isfield(pNew,   'cacheTag'), pNew.cacheTag   = ""; end    % same for the requested params
    pSaved.cacheTag = string(pSaved.cacheTag);                    % char and string compare equal
    pNew.cacheTag   = string(pNew.cacheTag);
    % ExcludeOnsetsMs (added 2026-11-29): caches written before it used every trial.
    if ~isfield(pSaved, 'ExcludeOnsetsMs'), pSaved.ExcludeOnsetsMs = []; end   % pre-option cache = no exclusion
    if ~isfield(pNew,   'ExcludeOnsetsMs'), pNew.ExcludeOnsetsMs   = []; end   % same for the requested params
    fn = union(fieldnames(pSaved), fieldnames(pNew));             % all fields on either struct
    tf = true;                                                    % assume match until proven otherwise
    for i = 1:numel(fn)
        f = fn{i};                                                % current field name
        if any(strcmp(f, ignore)), continue; end                 % skip ignored flags
        if ~isfield(pSaved, f) || ~isfield(pNew, f) || ...        % field missing on one side, or
                ~isequaln(pSaved.(f), pNew.(f))                   % values differ (NaN-safe, recursive)
            tf = false; return;                                   % any mismatch -> stale
        end
    end
end