%% SUPPLEMENTARY to Figure 2 - is the calibrated moving-ball stripe threshold valid? (2026-11-30)
% The MB stripe test (pixel permutation, detectStripeRF) passed 14% of NON-responsive units, so a MB
% stripe also needs score / own 95th-percentile null > d.stripeMBRatioThr (1.127, the 95th percentile
% of the non-responsive units' ratio). Non-responsive units are noise maps; the null that matters for
% RESPONSIVE units is a unit with a localized (spot) receptive field, whose map is smeared along the
% ball path by the convolution. Here simulated units are run through the real pipeline on the real
% trial layouts: simulated spikes -> CalculateReceptiveFields (simSorting, no cache) -> shuffle-
% subtracted 9x9 maps per direction (as SpatialTuningIndex) -> detectStripeRF with the Figure-2 settings.
%   null : no response (Bernoulli at r0)                      -> false-positive rate (expect ~14% raw)
%   spot : Gaussian RF (sigma 0.8 cells) at a random cell      -> false-positive rate (the key number)
%   band : 45 deg diagonal band RF (sigma 0.6 cells)           -> detection power
% Decision rule (plan 2026-11-30): the threshold stands if the spot FPR with the calibration is <= 5%;
% otherwise stop and report before any result changes. Writes only this script's CSV and panel.

d = figureDesign();                                               % shared design (stripeMBRatioThr, paperFigs)
paperFigPrefix('sfig2');                                          % panels named sfig2_<panel>
tblDir = fullfile(npDataRoot(), 'Paper_figs', 'Stats summary tables');   % CSV folder
exps   = [74 81];                                                 % PV140 9x9 one-speed white recordings (81 = most stripes)
nPer   = 100;                                                     % simulated units per condition and recording
chunk  = 50;                                                      % units per CalculateReceptiveFields call
nGrid  = 9;                                                       % stimulus grid
% conditions: model, baseline rate (Hz), peak added rate at the RF centre (spikes/s), latency (ms)
cond = table(["null";"null";"null"; repmat("spot", 8, 1); repmat("band", 4, 1)], ...
    [2; 5; 10; 5*ones(12, 1)], ...
    [0; 0; 0; 5; 10; 20; 40; 5; 10; 20; 40; 5; 10; 20; 40], ...
    [0; 0; 0; 250*ones(4, 1); 100*ones(4, 1); 250*ones(4, 1)], ...
    'VariableNames', {'model', 'r0', 'gain', 'latMs'});           % 15 conditions
stripeOpts = {'angleStep', 5, 'nSurrogates', 1000, 'alpha', 0.05, 'minStripeAngle', 20, ...
    'maxStripeAngle', 55, 'diagonalDirection', "both"};          % SpatialTuningIndex defaults used by Figure 2
if exist('quickTest', 'var') && quickTest                         % smoke test (set quickTest = true before running)
    exps = exps(1); nPer = 4; chunk = 4; cond = cond([1 7 15], :);   % one recording, 3 conditions, 4 units
    tblDir = tempdir;                                             % smoke-test tables never reach Paper_figs
end
rng(20261130);                                                    % reproducible simulation

R = table();                                                      % one row per simulated unit
for ex = exps
    NP = loadNPclassFromTable(ex);                                % recording object
    vs = linearlyMovingBallAnalysis(NP);                          % the 9x9 MB session (MultipleOffsets default)
    rw = vs.ResponseWindow.Speed1;                                % cached layout (C, stimDur)
    C  = rw.C;                                                    % [onset dir offset ... lum] per trial
    assert(numel(unique(C(:, 3))) == nGrid, 'Exp %d: %d offsets, expected 9.', ex, numel(unique(C(:, 3))));   % 9x9 layout
    assert(isequal(unique(C(:, 6))', 255), 'Exp %d: not a white-only MB recording.', ex);   % one luminance (keepLuminance no-op)
    [crossF, ~, ~] = computeBallGridCrossings(vs, 1, struct('GridSize', nGrid));   % [nTrials x 81] closest-approach frame
    assert(size(crossF, 1) == size(C, 1), 'Exp %d: crossings and C not row-aligned.', ex);   % alignment invariant
    nFr = vs.VST.nFrames;                                         % frames per (offset, direction)
    if ndims(nFr) == 3, nFr = reshape(nFr(1, :, :), size(nFr, 2), size(nFr, 3)); end   % one speed
    uDir = unique(C(:, 2)); uOff = unique(C(:, 3));               % direction and offset levels
    nFrT = arrayfun(@(t) nFr(uOff == C(t, 3), uDir == C(t, 2)), (1:size(C, 1))');   % frames of each trial
    msPerFr = rw.stimDur ./ nFrT;                                 % ms per frame per trial
    crossMs = (crossF - 1) .* msPerFr;                            % closest-approach time of every cell (ms after onset)
    dwellMs = rw.stimDur / nGrid;                                 % time the ball needs to cross one cell
    [cr, cc] = ind2sub([nGrid nGrid], 1:nGrid^2);                 % cell coordinates (orientation-free: both diagonals accepted)
    for k = 1:height(cond)
        for c0 = 1:chunk:nPer
            nU = min(chunk, nPer - c0 + 1);                       % units in this call
            [sim, cellW] = simulateUnits(C, rw.stimDur, crossMs, dwellMs, cr, cc, cond(k, :), nU);   % spikes + RF weights
            S = vs.CalculateReceptiveFields(simSorting=sim, AllResponsiveNeurons=false, speed=1);   % real pipeline, no cache
            assert(size(S.RFuSTDirSizeLum, 6) == nU && size(S.RFuSTDirSizeLum, 3) == 1, 'RF size mismatch.');   % one map set per unit
            nDir = size(S.RFuSTDirSizeLum, 1);                    % directions
            for u = 1:nU
                stack = zeros(nGrid, nGrid, nDir);                % shuffle-subtracted 9x9 map per direction
                for dd = 1:nDir
                    m = squeeze(S.RFuSTDirSizeLum(dd, 1, 1, :, :, u));   % [rfY, rfX] map of direction dd
                    stack(:, :, dd) = toGrid(m - S.RFuShuffST(:, :, u), nGrid);   % as SpatialTuningIndex:766
                end
                res = detectStripeRF(stack, stripeOpts{:}, 'rngSeed', 42 + u);   % Figure-2 detection
                ratio = res.stripeScore / prctile(res.nullScores, 95);   % score / own 95th percentile
                R = [R; table(ex, cond.model(k), cond.r0(k), cond.gain(k), cond.latMs(k), res.isStripe, ...
                    res.isStripe && ratio > d.stripeMBRatioThr, ratio, max(cellW(:, u)), ...
                    'VariableNames', {'exp', 'model', 'r0', 'gain', 'latMs', 'isPixel', 'isCalibrated', ...
                    'ratio', 'maxW'})];                           %#ok<AGROW> one row per simulated unit
            end
        end
        fprintf('Exp %d, %s r0=%g gain=%g lat=%g: raw %.3f, calibrated %.3f\n', ex, cond.model(k), cond.r0(k), ...
            cond.gain(k), cond.latMs(k), mean(R.isPixel(end-nPer+1:end)), mean(R.isCalibrated(end-nPer+1:end)));   % progress
    end
end

%% Summary per condition (both recordings pooled), Clopper-Pearson 95% CIs
[G, Tg] = findgroups(R(:, {'model', 'r0', 'gain', 'latMs'}));     % condition groups
n = splitapply(@numel, R.isPixel, G);                             % units per condition
kRaw = splitapply(@sum, R.isPixel, G); kCal = splitapply(@sum, R.isCalibrated, G);   % stripe counts
[~, ciRaw] = binofit(kRaw, n); [~, ciCal] = binofit(kCal, n);     % exact binomial CIs
Tg.n = n; Tg.rawRate = kRaw ./ n; Tg.rawLo = ciRaw(:, 1); Tg.rawHi = ciRaw(:, 2);   % raw pixel test
Tg.calRate = kCal ./ n; Tg.calLo = ciCal(:, 1); Tg.calHi = ciCal(:, 2);            % with the calibration
Tg.medianRatio = splitapply(@median, R.ratio, G);                 % typical score / threshold
disp(Tg);                                                         % console summary
writetable(Tg, fullfile(tblDir, 'SFig2_stripe_null_check.csv'));  % summary table
writetable(R, fullfile(tblDir, 'SFig2_stripe_null_check_units.csv'));   % per simulated unit
spotFPR = max(Tg.calRate(Tg.model == "spot"));                    % worst spot-RF false-positive rate
fprintf('Decision: worst spot-RF FPR with the calibration = %.3f (rule: <= 0.05).\n', spotFPR);   % plan rule
if spotFPR > 0.05
    warning('SFig2_StripeNullCheck:spotFPR', ...
        'Spot receptive fields pass the calibrated stripe test in %.1f%% (> 5%%): the threshold is not sufficient.', 100 * spotFPR);
end

%% Panel: stripe rate vs response size, raw and calibrated
s = figStyle();                                                   % shared font sizes
f = figure('Color', 'w', 'Position', [100 100 760 330]);          % one row, two panels
tl = tiledlayout(f, 1, 2, 'TileSpacing', 'compact');              % false positives | power
ax = nexttile(tl); hold(ax, 'on');                                % false-positive panel
mk = {'spot', 250, '-o'; 'spot', 100, '--s'};                     % spot RFs at two latencies
for i = 1:2
    rr = Tg(Tg.model == mk{i, 1} & Tg.latMs == mk{i, 2}, :);     % this latency
    errorbar(ax, rr.gain, rr.rawRate, rr.rawRate - rr.rawLo, rr.rawHi - rr.rawRate, mk{i, 3}, 'Color', [0.6 0.6 0.6], ...
        'DisplayName', sprintf('pixel test, %d ms', mk{i, 2}));  % raw pixel test
    errorbar(ax, rr.gain, rr.calRate, rr.calRate - rr.calLo, rr.calHi - rr.calRate, mk{i, 3}, 'Color', 'k', ...
        'DisplayName', sprintf('calibrated, %d ms', mk{i, 2}));  % with the calibration
end
yline(ax, 0.05, 'r--', 'HandleVisibility', 'off');               % nominal 5%
xlabel(ax, 'Peak response of a spot RF (spikes/s)', 'FontSize', s.label);   % x label with unit
ylabel(ax, 'Fraction called stripe', 'FontSize', s.label);        % false-positive rate
legend(ax, 'Location', 'northwest', 'FontSize', s.legend, 'Box', 'off');   % legend
ax.FontSize = s.axes; ax.XScale = 'log'; ax.XTick = [5 10 20 40];   % log response axis
ax = nexttile(tl); hold(ax, 'on');                                % power panel
rr = Tg(Tg.model == "band", :);                                   % true diagonal bands
errorbar(ax, rr.gain, rr.rawRate, rr.rawRate - rr.rawLo, rr.rawHi - rr.rawRate, '-o', 'Color', [0.6 0.6 0.6], 'DisplayName', 'pixel test');
errorbar(ax, rr.gain, rr.calRate, rr.calRate - rr.calLo, rr.calHi - rr.calRate, '-o', 'Color', 'k', 'DisplayName', 'calibrated');
xlabel(ax, 'Peak response of a band RF (spikes/s)', 'FontSize', s.label);   % x label with unit
ylabel(ax, 'Fraction detected', 'FontSize', s.label);             % power
legend(ax, 'Location', 'southeast', 'FontSize', s.legend, 'Box', 'off');   % legend
ax.FontSize = s.axes; ax.XScale = 'log'; ax.XTick = [5 10 20 40]; ylim(ax, [0 1]);   % log response axis
if ~(exist('quickTest', 'var') && quickTest)                      % no panel from a smoke test
    vs.printFig(f, 'StripeNullCheck', PaperFig=true);             % sfig2_StripeNullCheck.jpg
end

%% ---------------------------------------------------------------------------------------------
function [sim, W] = simulateUnits(C, stimDur, crossMs, dwellMs, cr, cc, cnd, nU)
% Bernoulli spikes (1 ms) for nU units on the real trials: r0 everywhere in [onset - 500, onset + stimDur
% + 500) ms, plus a response when the ball is near the unit's RF: for every cell the ball crosses, a
% temporal Gaussian (SD = half a cell's crossing time) centred latMs after the closest approach,
% weighted by the cell's RF weight. Returns a convertPhySorting2tIc-like struct (t in ms, ic, label, phy_ID).
nG = sqrt(numel(cr));                                             % grid size
W = zeros(numel(cr), nU);                                         % RF weight of every cell per unit
for u = 1:nU
    switch cnd.model
        case "spot"
            c0 = randi([2 nG-1], 1, 2);                           % interior RF centre (row, col)
            W(:, u) = exp(-((cr - c0(1)).^2 + (cc - c0(2)).^2) / (2 * 0.8^2));   % Gaussian spot, sigma 0.8 cells
        case "band"
            off = randi([-2 2]);                                  % band position across the diagonal
            W(:, u) = exp(-((cc - cr - off) / sqrt(2)).^2 / (2 * 0.6^2));   % 45 deg band, sigma 0.6 cells
    end                                                           % "null": all weights 0
end
pre = 500; post = 500;                                            % simulated margin around each trial (ms)
tAll = cell(1, nU);                                               % spike times per unit
for u = 1:nU
    tu = [];                                                      % this unit's spikes
    for tr = 1:size(C, 1)
        tt = (-pre:stimDur + post - 1)';                          % 1 ms bins relative to onset
        rate = cnd.r0 * ones(size(tt));                           % baseline rate (Hz)
        if cnd.model ~= "null"
            hit = find(~isnan(crossMs(tr, :)) & W(:, u)' > 0.01); % crossed cells inside the RF
            for c = hit
                rate = rate + cnd.gain * W(c, u) * exp(-(tt - crossMs(tr, c) - cnd.latMs).^2 / (2 * (dwellMs / 2)^2));   % response bump
            end
        end
        sp = tt(rand(size(tt)) < rate / 1000);                    % Bernoulli spikes in 1 ms bins
        tu = [tu; C(tr, 1) + sp + rand(size(sp))];                %#ok<AGROW> absolute times (ms), sub-ms jitter
    end
    tAll{u} = sort(tu);                                           % sorted spike times
end
nSp = cellfun(@numel, tAll);                                      % spikes per unit
ic = zeros(4, nU);                                                % [channel; unit on channel; first idx; last idx]
ic(1, :) = 1:nU; ic(2, :) = 1;                                    % one unit per pseudo-channel
ic(4, :) = cumsum(nSp); ic(3, :) = ic(4, :) - nSp + 1;            % index range of each unit in t
sim = struct('t', vertcat(tAll{:})', 'ic', ic, 'label', {repmat({'good'}, 1, nU)}, 'phy_ID', 1:nU);   % sorting-like struct
end

function G = toGrid(A, nGrid)
% Block-average the first two (square) dimensions of A to nGrid x nGrid (copy of SpatialTuningIndex:2276).
sz = size(A);                                                     % [rfY, rfX, ...]
bs = sz(1) / nGrid;                                               % pixels per grid cell
assert(sz(1) == sz(2) && bs == round(bs), 'toGrid: %dx%d map is not divisible into %dx%d cells.', sz(1), sz(2), nGrid, nGrid);
rest = sz(3:end);                                                 % trailing dimensions
G = reshape(A, [bs, nGrid, bs, nGrid, prod(rest)]);               % split rows and columns into blocks
G = mean(mean(G, 1), 3);                                          % average within each block
G = reshape(G, [nGrid, nGrid, rest, 1]);                          % [nGrid, nGrid, ...]
end
