function R = stripeSplitNull(experimentNum, params)
% STRIPESPLITNULL  Null distribution for the still-vs-moving stripe check (checkStripeEyeMovement).
%
%   R = stripeSplitNull(81)
%
%   Statistic D = (Figure 2 stripe units still classified as stripes in half B) minus (in half A),
%   with stripe detection rerun on MB receptive fields built from each half (Figure 2 settings).
%   Two eye splits, each with its own null of random splits of the same structure:
%     1. eye split within condition: A = trials with eye displacement <= their condition's median,
%        B = the rest. Null: random within-condition halves of the same sizes (nRandom splits).
%     2. time-matched eye split: within each condition, consecutive repetitions are paired and the
%        trial of each pair with the larger eye displacement goes to B (removes the confound with
%        time in the session: in rec 81 eye movement grows over the session). Null: random
%        assignment within each pair (nPair splits).
%   p = (1 + #(|D_null| >= |D_obs|)) / (1 + nNull), two-sided. Also reported: the median
%   score / null-threshold ratio of the Figure 2 stripe units in each half.
%   Receptive fields of every subset are cached with their own subsetTag (~1.5 MB each).

arguments
    experimentNum (1,1) double                                                       % recording (Excel row)
    params.nRandom double = 15                                                       % random within-condition splits
    params.nPair double = 10                                                         % random within-pair splits
    params.seed double = 1                                                           % reproducible splits
    params.nSurr double = 1000                                                       % stripe-detection surrogates (Figure 2)
    params.lumValue double = 255                                                     % analysed luminance (Figure 2)
    params.unitsCsv string = "W:\Large_scale_mapping_NP\Paper_figs\Fig2_stripe_perDirectionScore_units.csv"   % Fig 2 MB-responsive units
end

U = readtable(params.unitsCsv); U = U(U.experimentNum == experimentNum, :);          % this recording's Fig 2 units
assert(height(U) > 0 && any(U.isStripe), 'stripeSplitNull:noStripes', 'Recording %d has no Figure 2 stripe units.', experimentNum);
NP = loadNPclassFromTable(experimentNum); mb = linearlyMovingBallAnalysis(NP);       % recording, 9x9 MB session
V = mb.VST;                                                                          % trial parameters
assert(numel(unique(V.speeds)) == 1, 'stripeSplitNull:speeds', 'Recording %d has several MB speeds.', experimentNum);
[E, calib] = getEyePosition(experimentNum); Tr = eyeTrialMetrics(mb, E, calib);      % per-trial eye displacement
lum = 255 * ones(height(Tr), 1); if isfield(V, 'Luminosities'), lum = V.Luminosities(:); end   % luminosity per trial
cond = findgroups(V.directions(:), V.offsets(:), V.ballSizes(:), V.speeds(:), lum);  % condition per trial
ok = Tr.stim_kept & isfinite(Tr.stim_dispPx);                                        % trials with usable eye data
disp_ = Tr.stim_dispPx;                                                              % whole-trial eye displacement [px]
rs = RandStream('mt19937ar', 'Seed', params.seed);                                   % own stream for the splits: detectStripeRF
                                                                                     % resets the global rng (rng(42+u)), which made every
                                                                                     % global-rng split identical (first run, 2026-11-20)

%% Splits: logical [nTrials x 1] for half A; half B = ok & ~A (pairs: B = paired & ~A)
eyeA = false(height(Tr), 1); pairA = false(height(Tr), 1); paired = false(height(Tr), 1);   % eye split, time-matched split
pairs = zeros(0, 2);                                                                 % [trial, trial] per adjacent pair
for c = unique(cond)'
    k = find(cond == c & ok);                                                        % usable trials of the condition, in time order
    eyeA(k) = disp_(k) <= median(disp_(k));                                          % 1. below-median movement
    for j = 1:2:numel(k) - 1                                                         % 2. consecutive repetitions in pairs
        pr = k(j:j+1);                                                               % the two trials
        [~, lo] = min(disp_(pr)); pairA(pr(lo)) = true; paired(pr) = true;           % less movement -> A
        pairs(end+1, :) = pr'; %#ok<AGROW>
    end
end
fprintf('Rec %d: eye split A %d / B %d trials; time-matched split %d pairs.\n', experimentNum, nnz(eyeA), nnz(ok & ~eyeA), size(pairs, 1));

lums = unique(mb.ResponseWindow.Speed1.C(:, 6)); kL = find(lums == params.lumValue);   % analysed luminance index
assert(isscalar(kL), 'stripeSplitNull:lum', 'Luminance %d not presented.', params.lumValue);
p = NP.convertPhySorting2tIc(mb.spikeSortingFolder, 0, 1, 1);                        % unit labels and phy IDs
phyG = p.phy_ID(string(p.label') == 'good');                                         % RF unit order
uIdx = arrayfun(@(id) find(phyG == id), U.phyID);                                    % RF index of each Fig 2 unit (errors if not unique)
isF2 = U.isStripe == 1;                                                              % Figure 2 stripe units

    function [nKept, medRatio] = halfStripes(A, tag)
        % Stripes of the Figure 2 stripe units in the receptive fields of trial subset A.
        S = mb.CalculateReceptiveFields(AllResponsiveNeurons=false, keepOnsetsMs=Tr.onMs(A), subsetTag=tag);   % cached per tag
        assert(size(S.RFuSTDirSizeLum, 6) == numel(phyG), 'stripeSplitNull:units', 'RF unit dimension mismatch.');
        isS = false(numel(uIdx), 1); ratio = nan(numel(uIdx), 1);                   % per unit
        for i = find(isF2)'                                                          % Figure 2 stripe units only
            stack = zeros(9, 9, size(S.RFuSTDirSizeLum, 1));                         % 9x9 map per direction
            for d = 1:size(stack, 3)
                m = squeeze(S.RFuSTDirSizeLum(d, 1, kL, :, :, uIdx(i))) * numel(lums) - S.RFuShuffST(:, :, uIdx(i));   % white map minus shuffle
                stack(:, :, d) = toGrid(m, 9);                                       % stimulus-grid resolution
            end
            r = detectStripeRF(stack, 'angleStep', 5, 'nSurrogates', params.nSurr, 'alpha', 0.05, ...
                'minStripeAngle', 20, 'maxStripeAngle', 55, 'diagonalDirection', "both", 'rngSeed', 42 + uIdx(i));   % Figure 2 settings
            isS(i) = r.isStripe; ratio(i) = r.stripeScore / prctile(r.nullScores, 95);   % classification, score / threshold
        end
        nKept = nnz(isS(isF2)); medRatio = median(ratio(isF2));                      % summary over the Fig 2 stripes
    end

%% Observed splits
[a1, ra1] = halfStripes(eyeA, "eyeStill"); [b1, rb1] = halfStripes(ok & ~eyeA, "eyeMove");          % 1. eye split
[a2, ra2] = halfStripes(pairA, "eyePairStill"); [b2, rb2] = halfStripes(paired & ~pairA, "eyePairMove");   % 2. time-matched
D1 = b1 - a1; D2 = b2 - a2;                                                          % moving minus still

%% Null 1: random within-condition halves with the eye split's sizes
null1 = nan(params.nRandom, 1);                                                      % D under random splits
allA1 = false(height(Tr), params.nRandom); allA2 = false(height(Tr), params.nPair);   % the random splits (must all differ)
for s = 1:params.nRandom
    A = false(height(Tr), 1);                                                        % random half A
    for c = unique(cond)'
        k = find(cond == c & ok);                                                    % usable trials of the condition
        A(k(randperm(rs, numel(k), nnz(eyeA(k))))) = true;                           % same size as the eye split's A
    end
    allA1(:, s) = A;                                                                 % keep the split (distinctness check)
    assert(s == 1 || size(unique(allA1(:, 1:s)', 'rows'), 1) == s, 'stripeSplitNull:sameSplit', 'Random split %d repeats an earlier one.', s);
    a = halfStripes(A, sprintf("rsC%02dA", s)); b = halfStripes(ok & ~A, sprintf("rsC%02dB", s));   % rs* tags: the null* caches held identical splits
    null1(s) = b - a;                                                                % random D
    fprintf('  null 1, split %d: D = %d\n', s, null1(s));
end

%% Null 2: random assignment within the same pairs
null2 = nan(params.nPair, 1);
for s = 1:params.nPair
    A = false(height(Tr), 1);                                                        % random half A
    flip = rand(rs, size(pairs, 1), 1) < 0.5;                                        % which trial of each pair goes to A
    A(pairs(flip, 1)) = true; A(pairs(~flip, 2)) = true;                             % one trial per pair
    allA2(:, s) = A;                                                                 % keep the split (distinctness check)
    assert(s == 1 || size(unique(allA2(:, 1:s)', 'rows'), 1) == s, 'stripeSplitNull:sameSplit', 'Pair split %d repeats an earlier one.', s);
    a = halfStripes(A, sprintf("rsP%02dA", s)); b = halfStripes(paired & ~A, sprintf("rsP%02dB", s));
    null2(s) = b - a;                                                                % random D
    fprintf('  null 2, split %d: D = %d\n', s, null2(s));
end

pv = @(d, n) (1 + nnz(abs(n) >= abs(d))) / (1 + numel(n));                          % two-sided permutation p
R = struct('experimentNum', experimentNum, 'nFig2Stripes', nnz(isF2), ...
    'eyeSplit', [a1 b1], 'eyeSplitRatio', [ra1 rb1], 'D1', D1, 'null1', null1, 'p1', pv(D1, null1), ...
    'timeMatched', [a2 b2], 'timeMatchedRatio', [ra2 rb2], 'D2', D2, 'null2', null2, 'p2', pv(D2, null2));   % results
fprintf(['Rec %d (%d Fig 2 stripes). Eye split: still %d, moving %d (D = %d); random within-condition D: %s; p = %.3f.\n' ...
    'Time-matched: still %d, moving %d (D = %d); random within-pair D: %s; p = %.3f.\n'], experimentNum, nnz(isF2), ...
    a1, b1, D1, mat2str(null1'), R.p1, a2, b2, D2, mat2str(null2'), R.p2);
end

function G = toGrid(A, nGrid)
% Block-average a square map to nGrid x nGrid (as SpatialTuningIndex).
bs = size(A, 1) / nGrid;                                                             % pixels per grid cell
assert(size(A, 1) == size(A, 2) && bs == round(bs), 'toGrid: map not divisible into %dx%d cells.', nGrid, nGrid);
G = squeeze(mean(mean(reshape(A, bs, nGrid, bs, nGrid), 1), 3));                    % average within each block
end
