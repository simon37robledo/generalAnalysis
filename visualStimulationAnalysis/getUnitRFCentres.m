function T = getUnitRFCentres(exList, params)
% getUnitRFCentres  Receptive-field centre on the 9x9 stimulus grid for every good unit.
%
%   T = getUnitRFCentres(exList)
%
%   Uses the cached receptive fields of CalculateReceptiveFields (moving ball: 9x9 session, each unit
%   at the figure speed, mbSpeedIndex = 500 px/s; static ball: rectGrid ON maps), white luminance only, exactly as
%   SpatialTuningIndex loads them (its local loadRF / keepLuminance / toGrid are reproduced below; any
%   change there must be copied here). Map = RF minus its shuffle, block-averaged to 9x9 cells.
%   MB maps are averaged over directions (a latency shift along the motion direction cancels between
%   opposite directions). Centre = mean (column, row) of the top-percent cells (default 10%, the rule of
%   the April 2025 analysis; the Figure 2 tuning index uses the top 5% of the raw map), in grid cells 1-9
%   (row 1 = first row of the RF map). Map slicing checked against the cached Figure 2 tuning index
%   (rec 74, top 5%, split half: identical for SB, max difference 8e-7 for MB; 2026-11-24).
%   The centre is also computed on odd and on even repetitions (split-half reliability).
%
%   Output: one row per unit x stimulus: exp, animal, phyID, stim ("MB" / "RG"), rfX, rfY (all
%   repetitions), rfXodd, rfYodd, rfXeven, rfYeven, halfDist (distance between the two half centres).

arguments
    exList (1,:) double                                            % recording numbers (Excel rows)
    params.topPercent (1,1) double = 10                            % top cells defining the centre (as the tuning index)
    params.lumValue (1,1) double = 255                             % luminance kept (pixel value)
    params.nGrid (1,1) double = 9                                  % grid cells per side
end

T = table();                                                       % accumulates all recordings
for ex = exList
    NP = loadNPclassFromTable(ex);                                 % recording object
    nameParts = split(NP.recordingName, '_'); animalName = string(nameParts{1});   % animal = first token of the name
    for stim = ["MB", "RG"]
        if stim == "MB"
            obj = linearlyMovingBallAnalysis(NP);                  % default MultipleOffsets=true: the 9x9 session
            Stats = obj.StatisticsPerNeuron;                       % Figure-1 statistics (bare call: default parameters)
            spF = fieldnames(Stats); spF = spF(startsWith(string(spF), "Speed"));   % Speed1, Speed2, ...
            allP = cell2mat(cellfun(@(f) Stats.(f).pvalsResponse(:), spF', 'UniformOutput', false));   % [units x speeds]
            bestSpeed = repmat(mbSpeedIndex(spF, obj.ResponseWindow), size(allP, 1), 1);   % figure speed (500 px/s if two), every unit
        else
            obj = rectGridAnalysis(NP);                            % static ball (rectangle grid)
            bestSpeed = [];                                        % no speeds
        end
        p = NP.convertPhySorting2tIc(obj.spikeSortingFolder);      % spike sorting
        phyG = p.phy_ID(string(p.label') == 'good'); phyG = phyG(:);   % good-unit phy IDs = RF unit dimension
        if stim == "MB"
            assert(numel(bestSpeed) == numel(phyG), 'Exp %d: MB stats cover %d units, sorting has %d good units.', ex, numel(bestSpeed), numel(phyG));   % same universe
        end
        C = struct();                                              % centres per repetition set
        for half = ["all", "odd", "even"]
            G = gridMaps(obj, stim, half, bestSpeed, numel(phyG), params);   % [9, 9, nGood] map minus shuffle
            [C.(half + "X"), C.(half + "Y")] = topCentre(G, params.topPercent);   % centre of the top cells
        end
        n = numel(phyG);                                           % units of this recording
        R = table(repmat(ex, n, 1), repmat(animalName, n, 1), phyG, repmat(stim, n, 1), ...
            C.allX, C.allY, C.oddX, C.oddY, C.evenX, C.evenY, ...
            'VariableNames', {'exp', 'animal', 'phyID', 'stim', 'rfX', 'rfY', 'rfXodd', 'rfYodd', 'rfXeven', 'rfYeven'});   % one row per good unit
        R.halfDist = hypot(R.rfXodd - R.rfXeven, R.rfYodd - R.rfYeven);   % split-half disagreement (grid cells)
        T = [T; R]; %#ok<AGROW>
        fprintf('getUnitRFCentres: exp %d %s, %d units, median half distance %.2f cells.\n', ex, stim, n, median(R.halfDist, 'omitnan'));   % progress
    end
end
assert(height(unique(T(:, {'exp', 'phyID', 'stim'}))) == height(T), 'getUnitRFCentres: duplicate (exp, phyID, stim) rows.');   % key uniqueness
end

% =========================================================================
function G = gridMaps(obj, stim, half, bestSpeed, nGood, params)
% 9x9 shuffle-subtracted RF maps of all good units [nGrid, nGrid, nGood] (white only).
if stim == "RG"
    S = obj.CalculateReceptiveFields(AllResponsiveNeurons=false, trialHalf=half);   % all good units (cached)
    assert(size(S.RFu, 6) == nGood, 'RG RFs cover %d units, expected %d good units (%s).', size(S.RFu, 6), nGood, half);   % unit dimension
    lums = unique(obj.VST.rectLuminosity(obj.VST.luminosities));   % luminance levels in RF order (as SpatialTuningIndex keepLuminance)
    k = find(lums == params.lumValue); assert(isscalar(k), 'RG luminance %d not presented.', params.lumValue);   % white slice
    rf = squeeze(S.RFu(1, k, 1, :, :, :)) - squeeze(S.RFuShuffMean(1, k, 1, :, :, :));   % ON, size 1, minus shuffle: [sr, sr, nGood]
else
    S = obj.CalculateReceptiveFields(AllResponsiveNeurons=false, trialHalf=half, speed=1);   % speed-1 maps of all good units
    assert(isfield(S, 'RFuSTDirSizeLum'), 'MB RF cache (%s) has an old format: rerun SpatialTuningIndex first.', half);   % no silent recompute here
    for sp = setdiff(unique(bestSpeed(:))', 1)                    % other speeds some units use
        S2 = obj.CalculateReceptiveFields(AllResponsiveNeurons=false, trialHalf=half, speed=sp);   % that speed's maps
        assert(isequal(size(S2.RFuSTDirSizeLum), size(S.RFuSTDirSizeLum)), 'MB RFs of speed %d and 1 differ in size.', sp);   % same grid
        u = bestSpeed(:) == sp;                                    % units at speed sp
        S.RFuSTDirSizeLum(:, :, :, :, :, u) = S2.RFuSTDirSizeLum(:, :, :, :, :, u);   % their maps
        S.RFuShuffST(:, :, u) = S2.RFuShuffST(:, :, u);            % and shuffles
    end
    assert(size(S.RFuSTDirSizeLum, 6) == nGood && size(S.RFuShuffST, 3) == nGood, 'MB RFs cover %d units, expected %d (%s).', size(S.RFuSTDirSizeLum, 6), nGood, half);   % unit dimension
    lums = unique(obj.ResponseWindow.Speed1.C(:, 6));             % luminance levels in RF order
    nLum = size(S.RFuSTDirSizeLum, 3); assert(numel(lums) == nLum, 'MB luminance levels differ from the trials.');   % same levels
    k = find(lums == params.lumValue); assert(isscalar(k), 'MB luminance %d not presented.', params.lumValue);   % white slice
    rfDir = S.RFuSTDirSizeLum(:, 1, k, :, :, :) * nLum;           % size 1, white; x nLum restores the per-condition scale (as keepLuminance)
    rf = squeeze(mean(rfDir, 1)) - S.RFuShuffST;                   % mean over directions minus shuffle: [rfY, rfX, nGood]
end
rf = reshape(rf, size(rf, 1), size(rf, 2), nGood);                 % keep 3 dimensions when nGood = 1
G = toGrid(rf, params.nGrid);                                      % 9x9 block averages
end

function G = toGrid(A, nGrid)
% Block-average the first two (square) dimensions of A [s, s, n] to [nGrid, nGrid, n] (as SpatialTuningIndex toGrid).
sz = size(A); bs = sz(1) / nGrid;                                  % pixels per grid cell
assert(sz(1) == sz(2) && bs == round(bs), 'toGrid: %dx%d map not divisible into %d cells.', sz(1), sz(2), nGrid);   % fail loudly
G = reshape(A, bs, nGrid, bs, nGrid, []);                          % split rows and columns into blocks
G = reshape(mean(mean(G, 1), 3), nGrid, nGrid, []);                % average inside each block
end

function [cx, cy] = topCentre(G, topPercent)
% Mean column (x) and row (y) of the cells at or above the (100 - topPercent) percentile, per unit.
nU = size(G, 3); cx = nan(nU, 1); cy = nan(nU, 1);                 % outputs (NaN for an empty map)
for u = 1:nU
    m = G(:, :, u);                                                % this unit's map
    if all(m(:) == 0) || any(isnan(m(:))), continue, end           % no spikes or undefined map: no centre
    [r, c] = find(m >= prctile(m(:), 100 - topPercent));           % top cells (same threshold as tuningIndices)
    cx(u) = mean(c); cy(u) = mean(r);                              % centre in grid cells
end
nBad = sum(isnan(cx));                                             % units without a centre
if nBad > 0, warning('getUnitRFCentres:noCentre', '%d of %d units have an empty or undefined RF map.', nBad, nU); end   % explicit
end
