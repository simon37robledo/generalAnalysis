function T = checkStripeEyeMovement(experimentNum, params)
% CHECKSTRIPEEYEMOVEMENT  Do a recording's moving-ball stripe RFs survive when the trials with the
% most eye movement are left out?
%
%   T = checkStripeEyeMovement(81)
%
%   MB receptive fields are rebuilt from four halves of the trials, each about half of every
%   condition's repetitions:
%     still   trials whose whole-trial eye displacement is <= their condition's median
%     move    the other trials (above the median)
%     odd/even  alternate repetitions (the Figure 2 split halves): how often a stripe survives
%             halving the trials for reasons unrelated to the eye
%   and stripe detection (detectStripeRF, Figure 2 settings: both diagonals, 20-55 deg, 1000
%   pixel permutations, max over directions) is rerun on each, for every MB-responsive unit of
%   the recording (Fig2_stripe_perDirectionScore_units.csv). If eye movement created the stripes,
%   they survive in "move" but not in "still", more often than odd vs even differ.
%   Conditions = direction x offset x size x speed x luminosity; trials without usable eye data
%   (< 80% valid frames) are in neither eye half. Luminance 255 only (as Figure 2).

arguments
    experimentNum (1,1) double                                                       % recording (Excel row)
    params.unitsCsv string = "W:\Large_scale_mapping_NP\Paper_figs\Fig2_stripe_perDirectionScore_units.csv"   % Fig 2 MB-responsive units (analyzeStripeNeurons)
    params.nSurr double = 1000                                                       % pixel-permutation surrogates (Figure 2)
    params.lumValue double = 255                                                     % analysed luminance (Figure 2)
end

U = readtable(params.unitsCsv);                                                      % Fig 2 MB-responsive units
U = U(U.experimentNum == experimentNum, :);                                          % this recording
assert(height(U) > 0, 'checkStripeEyeMovement:noUnits', 'Recording %d has no Figure 2 MB units.', experimentNum);

NP = loadNPclassFromTable(experimentNum);                                            % recording
mb = linearlyMovingBallAnalysis(NP);                                                 % the 9x9 MB session (default)
V = mb.VST;                                                                          % trial parameters
assert(numel(unique(V.speeds)) == 1, 'checkStripeEyeMovement:speeds', ...
    'Recording %d has %d MB speeds; this check handles one.', experimentNum, numel(unique(V.speeds)));   % RF speed 1 = all trials

%% Eye halves (within condition)
[E, calib] = getEyePosition(experimentNum);                                          % eye position on the ephys clock
Tr = eyeTrialMetrics(mb, E, calib);                                                  % per-trial eye metrics (presentation order)
lum = 255 * ones(height(Tr), 1); if isfield(V, 'Luminosities'), lum = V.Luminosities(:); end   % luminosity per trial
cond = findgroups(V.directions(:), V.offsets(:), V.ballSizes(:), V.speeds(:), lum);  % condition per trial
ok = Tr.stim_kept & isfinite(Tr.stim_dispPx);                                        % trials with usable eye data
still = false(height(Tr), 1);                                                        % below-median movement
for c = unique(cond)'
    k = find(cond == c & ok);                                                        % usable trials of this condition
    assert(numel(k) >= 2, 'checkStripeEyeMovement:fewTrials', 'Condition %d has %d usable trials.', c, numel(k));
    still(k) = Tr.stim_dispPx(k) <= median(Tr.stim_dispPx(k));                       % lower half by eye displacement
end
move = ok & ~still;                                                                  % upper half
toDeg = @(px) asind(min(px ./ calib.RPx, 1)) + 0 * calib.RPx;                        % px -> deg (NaN without calibration)
fprintf('Rec %d: %d trials, still %d (median %.2f deg), moving %d (median %.2f deg), %d without eye data.\n', experimentNum, ...
    height(Tr), nnz(still), median(toDeg(Tr.stim_dispPx(still))), nnz(move), median(toDeg(Tr.stim_dispPx(move))), nnz(~ok));

%% Receptive fields per half (good units; cached per subset)
S.all  = mb.CalculateReceptiveFields(AllResponsiveNeurons=false);                    % all trials
S.odd  = mb.CalculateReceptiveFields(AllResponsiveNeurons=false, trialHalf="odd");   % Figure 2 split half
S.even = mb.CalculateReceptiveFields(AllResponsiveNeurons=false, trialHalf="even");  % Figure 2 split half
S.still = mb.CalculateReceptiveFields(AllResponsiveNeurons=false, keepOnsetsMs=Tr.onMs(still), subsetTag="eyeStill");   % low eye movement
S.move  = mb.CalculateReceptiveFields(AllResponsiveNeurons=false, keepOnsetsMs=Tr.onMs(move),  subsetTag="eyeMove");    % high eye movement

lums = unique(mb.ResponseWindow.Speed1.C(:, 6));                                     % luminance order of the RF dimension
kL = find(lums == params.lumValue); assert(isscalar(kL), 'Luminance %d not presented.', params.lumValue);
p = NP.convertPhySorting2tIc(mb.spikeSortingFolder, 0, 1, 1);                        % unit labels and phy IDs
phyG = p.phy_ID(string(p.label') == 'good');                                         % phy ID of each good unit (RF unit order)

%% Stripe detection per unit and half
halves = ["all" "odd" "even" "still" "move"];                                        % columns
T = table(U.phyID, U.isStripe == 1, 'VariableNames', {'phyID', 'fig2Stripe'});      % one row per unit
for h = halves
    T.("stripe_" + h) = false(height(U), 1); T.("score_" + h) = nan(height(U), 1); T.("ratio_" + h) = nan(height(U), 1);
end
for i = 1:height(U)
    u = find(phyG == U.phyID(i));                                                    % unit index in the RF dimension
    assert(isscalar(u), 'checkStripeEyeMovement:unit', 'phy %d is not a unique good unit.', U.phyID(i));   % key match
    for h = halves
        R = S.(h);                                                                   % this half's RFs
        assert(size(R.RFuSTDirSizeLum, 6) == numel(phyG), 'RF unit dimension (%d) ~= good units (%d).', size(R.RFuSTDirSizeLum, 6), numel(phyG));
        nDir = size(R.RFuSTDirSizeLum, 1);                                           % directions
        stack = zeros(9, 9, nDir);                                                   % 9x9 map per direction
        for d = 1:nDir
            m = squeeze(R.RFuSTDirSizeLum(d, 1, kL, :, :, u)) * numel(lums) - R.RFuShuffST(:, :, u);   % white maps (rescaled as keepLuminance) minus shuffle
            stack(:, :, d) = toGrid(m, 9);                                           % stimulus-grid resolution
        end
        r = detectStripeRF(stack, 'angleStep', 5, 'nSurrogates', params.nSurr, 'alpha', 0.05, ...
            'minStripeAngle', 20, 'maxStripeAngle', 55, 'diagonalDirection', "both", 'rngSeed', 42 + u);   % Figure 2 settings
        T.("stripe_" + h)(i) = r.isStripe;                                           % classified as stripe
        T.("score_" + h)(i) = r.stripeScore;                                         % max anisotropy over directions
        T.("ratio_" + h)(i) = r.stripeScore / prctile(r.nullScores, 95);             % score / null threshold
    end
end

fprintf('Rec %d, %d MB-responsive units (%d Fig 2 stripes). Stripes per half: all %d, odd %d, even %d, still %d, move %d.\n', ...
    experimentNum, height(T), nnz(T.fig2Stripe), nnz(T.stripe_all), nnz(T.stripe_odd), nnz(T.stripe_even), nnz(T.stripe_still), nnz(T.stripe_move));
f = T.fig2Stripe;                                                                    % the Figure 2 stripe units
fprintf('Of the Fig 2 stripes: kept in still %d, move %d, odd %d, even %d; median score/threshold still %.2f, move %.2f, odd %.2f, even %.2f.\n', ...
    nnz(T.stripe_still & f), nnz(T.stripe_move & f), nnz(T.stripe_odd & f), nnz(T.stripe_even & f), ...
    median(T.ratio_still(f)), median(T.ratio_move(f)), median(T.ratio_odd(f)), median(T.ratio_even(f)));
end

function G = toGrid(A, nGrid)
% Block-average a square map to nGrid x nGrid (as SpatialTuningIndex).
bs = size(A, 1) / nGrid;                                                             % pixels per grid cell
assert(size(A, 1) == size(A, 2) && bs == round(bs), 'toGrid: map not divisible into %dx%d cells.', nGrid, nGrid);
G = squeeze(mean(mean(reshape(A, bs, nGrid, bs, nGrid), 1), 3));                    % average within each block
end
