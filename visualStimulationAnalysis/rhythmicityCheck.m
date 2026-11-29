function out = rhythmicityCheck(src, opts)
% rhythmicityCheck  Test for rhythmic (4-20 Hz) spiking in the moving-ball (MB) block of one recording.
%
%   out = rhythmicityCheck(experimentNum)      real recording (MB 9x9 session, all good units)
%   out = rhythmicityCheck(simStruct)          simulated recording (null calibration)
%   out = rhythmicityCheck(..., Name=Value)    options below
%
%   Question (supervisor feedback, 2026-11-28): the example rasters show bouts of
%   spiking about every 100 ms. Is that rhythm typical, or particular to the examples?
%
%   Periods. Stimulus = each MB trial, onset to offset. Baseline = each inter-trial
%   interval from offset + baseSkipMs (no offset response) to the next onset.
%
%   Population test. All good units' spikes summed in binMs bins; Welch spectrum of
%   each period (Hann windows of winMs, 50% overlap, only windows that fit inside one
%   segment, window mean removed). Surrogates: every spike jittered uniformly by
%   +/- jitterMs (independently per spike), nSurr times. Jitter keeps rate changes
%   slower than ~2.5 Hz and destroys finer timing, so the 4-20 Hz band is compared
%   with a spike train of the same slow rate profile and no rhythm.
%
%   Statistic (same for population and units). Per frequency, the observed power as a
%   z-score against the surrogates, Z(f) = (P(f) - mean_surr) / sd_surr. Statistic
%   S = max over the band of Z - max(0, median over refBand of Z). The max over the band is
%   in the observed statistic and in the null alike (max-statistic). Subtracting the
%   reference-band median removes broadband excess that is not a rhythm (bursts,
%   refractoriness add flat power at all frequencies). Null: the same S for each
%   surrogate against the other nSurr-1 (leave-one-out); p = (1 + #{S_surr >= S}) /
%   (1 + nSurr). A "significant peak" needs p < 0.05 AND the band maximum strictly
%   inside the band (not at its edge): a maximum at 4 Hz is the tail of slow,
%   non-rhythmic structure (e.g. evoked transients), not a peak.
%
%   Unit test. computeACG of the unit's spikes inside each period (segments laid end
%   to end with gaps > the ACG window, so no pair spans two segments), +/- winMs, binMs
%   bins; its spectrum by Blackman-Tukey (Hann lag taper, ACG mean removed). Same
%   surrogates (each unit's own jittered spikes), same statistic S = rhythmicity index.
%
%   Options
%     nSurr       200      jitter surrogates
%     jitterMs    100      jitter half-width (ms, uniform)
%     binMs       5        bin width (ms) for spectra and ACG
%     winMs       500      Welch window and ACG half-window (ms) -> 2 Hz resolution
%     band        [4 20]   tested band (Hz)
%     refBand     [40 90]  reference band (Hz) for broadband excess
%     baseSkipMs  250      baseline starts this long after each offset (ms)
%     unitLevel   true     run the unit test
%     minSpikes   100      units with fewer spikes in a period get NaN there
%     seed        NaN      rng seed; NaN = experimentNum (or simStruct.seed)
%
%   simStruct fields: spikes (cell of spike-time vectors, ms), on, off (trial onsets /
%   offsets, ms), name (string); optional seed.
%
%   Output
%     out.pop     table, one row per period: nUnits, nSpikes, nWin, peakHz, peakDb
%                 (observed / surrogate-mean power at the peak, dB), S, p, interior, sig
%     out.units   table, one row per unit x period: unitIdx, phyID, nSpikes, rateHz,
%                 peakHz, S, p, interior, sig
%     out.f, out.popZ (2 x nf), out.popP, out.popPsurr  population spectra (rows: baseline, stimulus)
%     out.acgLag, out.acg (nUnits x nLag x 2)  observed ACGs (single); out.unitZ (nUnits x nf x 2)
%     out.blockRateHz (nUnits x 1), out.on, out.off, out.name, out.animal, out.realIns, out.opts

arguments
    src                                      % experimentNum or simulated-recording struct
    opts.nSurr      (1,1) double = 200       % jitter surrogates
    opts.jitterMs   (1,1) double = 100       % jitter half-width (ms)
    opts.binMs      (1,1) double = 5         % bin width (ms)
    opts.winMs      (1,1) double = 500       % Welch window / ACG half-window (ms)
    opts.band       (1,2) double = [4 20]    % tested band (Hz)
    opts.refBand    (1,2) double = [40 90]   % reference band (Hz)
    opts.baseSkipMs (1,1) double = 250       % skip after each offset (ms)
    opts.unitLevel  (1,1) logical = true     % run the unit test
    opts.minSpikes  (1,1) double = 100       % minimum spikes per unit and period
    opts.seed       (1,1) double = NaN       % rng seed (NaN: experimentNum / sim seed)
end

%% Load spikes and trial times
if isstruct(src)                                                    % simulated recording
    spikes = src.spikes(:);                                         % spike times per unit (ms)
    on = src.on(:); off = src.off(:);                               % trial onsets / offsets (ms)
    name = string(src.name); animal = "sim"; realIns = NaN;         % labels
    phyID = (1:numel(spikes))';                                     % stand-in unit IDs
    seed = opts.seed;                                               % requested seed
    if isnan(seed) && isfield(src, 'seed'), seed = src.seed; end    % or the struct's own
    if isnan(seed), seed = 1; end                                   % fallback seed
else                                                                % real recording
    ex = src;                                                       % experimentNum
    NP = loadNPclassFromTable(ex);                                  % recording object
    vs = linearlyMovingBallAnalysis(NP);                            % MB block (9x9 session where one exists, as every figure)
    D = vs.getSyncedDiodeTriggers;                                  % diode-synced trial times (ms)
    on = D.stimOnFlipTimes(:); off = D.stimOffFlipTimes(:);         % onsets / offsets
    p = NP.convertPhySorting2tIc(vs.spikeSortingFolder);            % Kilosort/phy sorting (t in ms, ic = [ch; unit; first; last])
    good = string(p.label') == "good";                              % BombCell somatic units, the stats' unit universe
    ic = p.ic(:, good);                                             % index ranges of good units, in the stats' order
    phyID = p.phy_ID(good); phyID = phyID(:);                       % phy cluster IDs of the good units
    spikes = cell(size(ic, 2), 1);                                  % spike times per good unit
    for u = 1:size(ic, 2)
        spikes{u} = double(p.t(ic(3, u):ic(4, u)));                 % this unit's spike times (ms)
        spikes{u} = spikes{u}(:);                                   % column
    end
    name = string(NP.recordingName);                                % recording name
    animal = string(regexp(NP.recordingName, '(PV|SA)\d+', 'match', 'once'));   % animal ID
    tok = regexp(NP.recordingName, '_(\d+)$', 'tokens', 'once');    % trailing insertion number
    assert(~isempty(tok), 'rhythmicityCheck:name', 'Recording name %s does not end in an insertion number.', name);
    realIns = str2double(tok{1});                                   % within-animal insertion number
    seed = opts.seed;                                               % requested seed
    if isnan(seed), seed = ex; end                                  % default: the experimentNum
end
assert(numel(on) == numel(off) && numel(on) >= 2, 'rhythmicityCheck:trials', ...
    '%s: %d onsets vs %d offsets.', name, numel(on), numel(off));   % one offset per onset
[on, ord] = sort(on); off = off(ord);                               % trials in time order
assert(all(off > on), 'rhythmicityCheck:trials', '%s: an offset precedes its onset.', name);
assert(all(off(1:end-1) < on(2:end)), 'rhythmicityCheck:trials', '%s: trials overlap.', name);
nU = numel(spikes);                                                 % units
assert(nU >= 1, 'rhythmicityCheck:noUnits', '%s: no good units.', name);
rng(seed, 'twister');                                               % reproducible jitter

%% Segments and block range
segs = {[on, off], ...                                              % stimulus: onset -> offset
        [off(1:end-1) + opts.baseSkipMs, on(2:end)]};               % baseline: offset + skip -> next onset
segs{2} = segs{2}(diff(segs{2}, 1, 2) > 0, :);                      % drop intervals shorter than the skip
periods = ["baseline" "stimulus"];                                  % row order of every output
segs = segs([2 1]);                                                 % baseline first, as periods
tA = on(1) - 2000; tB = off(end) + 2000;                            % block range (2 s margin; segments sit >= 2 s inside)
nb = round(opts.winMs / opts.binMs);                                % bins per Welch window
assert(abs(nb * opts.binMs - opts.winMs) < 1e-9 && mod(nb, 2) == 0, ...
    'rhythmicityCheck:bins', 'winMs must be an even multiple of binMs.');
f = (0:nb/2) * 1000 / opts.winMs;                                   % frequencies (Hz) of the one-sided spectrum
inBand = f >= opts.band(1) & f <= opts.band(2);                     % tested band
inRef = f >= opts.refBand(1) & f <= opts.refBand(2);                % reference band
assert(any(inBand) && any(inRef), 'rhythmicityCheck:band', 'Empty band or reference band.');
nBins = ceil((tB - tA) / opts.binMs);                               % bins in the block
W = cell(1, 2);                                                     % Welch window bin indices per period
for k = 1:2
    W{k} = windowIndex(segs{k}, tA, opts.binMs, nb);                % nWin x nb bin indices
    assert(~isempty(W{k}), 'rhythmicityCheck:noWindows', '%s: no %s window of %g ms.', name, periods(k), opts.winMs);
end
taper = hann(nb, 'periodic')';                                      % Hann taper (row)

%% Spikes inside the block, one pooled vector with unit labels
for u = 1:nU
    spikes{u} = spikes{u}(spikes{u} >= tA & spikes{u} < tB);        % keep the block only
end
nSpkU = cellfun(@numel, spikes);                                    % spikes per unit in the block
allT = vertcat(spikes{:});                                          % pooled spike times
lab = repelem((1:nU)', nSpkU);                                      % unit label of each pooled spike
blockRateHz = nSpkU / ((off(end) - on(1)) / 1000);                  % block mean rate per unit (Hz)

%% ACG set-up (unit level)
acgWin = opts.winMs;                                                % ACG half-window (ms)
[~, acgLag] = computeACG([], 1000, acgWin, opts.binMs);             % lag centres (ms)
lagTaper = 0.5 * (1 + cos(pi * acgLag / acgWin));                   % Hann lag window (1 at 0, 0 at +/- acgWin)
cosM = cos(2 * pi * f(:) * acgLag / 1000);                          % nf x nLag cosine transform (ACG is even)
gap = 2 * acgWin + 1;                                               % gap between laid-out segments (ms): no pair spans two
layout = cell(1, 2);                                                % per period: segment edges and laid-out offsets
for k = 1:2
    sg = segs{k};                                                   % segments [start end]
    len = sg(:, 2) - sg(:, 1);                                      % segment lengths
    layout{k} = struct('edges', reshape(sg', [], 1), ...            % interleaved [s1 e1 s2 e2 ...] for discretize
        'shift', [0; cumsum(len(1:end-1) + gap)] - sg(:, 1));       % added to times of segment j to lay it out
end

%% Observed and surrogate spectra
nS = opts.nSurr;                                                    % surrogates
popP = zeros(2, numel(f)); popPs = zeros(nS, numel(f), 2);          % population spectra
nf = numel(f); nLag = numel(acgLag);                                % sizes
acgObs = zeros(nU, nLag, 2, 'single');                              % observed ACGs
if opts.unitLevel
    uP = zeros(nU, nf, 2); uPs = zeros(nU, nf, 2, nS);              % unit spectra, observed and surrogate
    uN = zeros(nU, 2);                                              % unit spikes per period
end
for s = 0:nS                                                        % s = 0: observed; 1..nS: surrogates
    if s == 0
        t = allT;                                                   % observed times
    else
        t = allT + (2 * rand(size(allT)) - 1) * opts.jitterMs;      % every spike jittered by U(-jitter, +jitter)
    end
    b = floor((t - tA) / opts.binMs) + 1;                           % bin of each spike
    okB = b >= 1 & b <= nBins;                                      % jitter can push a spike past the margin
    cnt = accumarray(b(okB), 1, [nBins 1])';                        % population counts per bin (row)
    for k = 1:2
        X = cnt(W{k});                                              % nWin x nb windows
        X = (X - mean(X, 2)) .* taper;                              % remove each window's mean, taper
        F = fft(X, [], 2);                                          % spectrum of each window
        P = mean(abs(F(:, 1:nb/2+1)).^2, 1);                        % Welch average (one-sided, unnormalised)
        if s == 0, popP(k, :) = P; else, popPs(s, :, k) = P; end    % store
    end
    if opts.unitLevel                                               % unit ACG spectra
        for k = 1:2
            idx = discretize(t, layout{k}.edges);                   % interval index: odd = inside segment (idx+1)/2
            in = ~isnan(idx) & mod(idx, 2) == 1;                    % spikes inside a segment of this period
            tl = t(in) + layout{k}.shift((idx(in) + 1) / 2);        % laid-out times
            lu = lab(in);                                           % their units
            [lu, o] = sort(lu); tl = tl(o);                         % group by unit
            ends = cumsum(accumarray(lu, 1, [nU 1]));               % last index of each unit
            starts = [1; ends(1:end-1) + 1];                        % first index of each unit
            for u = 1:nU
                tu = tl(starts(u):ends(u));                         % this unit's laid-out spikes
                c = computeACG(tu, 1000, acgWin, opts.binMs);       % ACG (ms in, fs = 1000)
                Pu = cosM * ((c - mean(c)) .* lagTaper)';           % Blackman-Tukey spectrum (nf x 1)
                if s == 0
                    uP(u, :, k) = Pu; uN(u, k) = numel(tu);         % observed spectrum and spike count
                    acgObs(u, :, k) = single(c);                    % observed ACG
                else
                    uPs(u, :, k, s) = Pu;                           % surrogate spectrum
                end
            end
        end
    end
end

%% Population statistics
pop = table();                                                      % one row per period
popZ = zeros(2, nf); popPsurr = zeros(2, nf);                       % whitened and surrogate-mean spectra
for k = 1:2
    [S, pv, fPk, Z] = peakStat(popP(k, :), popPs(:, :, k), inBand, inRef, f);   % statistic and permutation p
    mu = mean(popPs(:, :, k), 1);                                   % surrogate-mean spectrum
    popZ(k, :) = Z; popPsurr(k, :) = mu;                            % store spectra
    interior = fPk > opts.band(1) && fPk < opts.band(2);            % maximum strictly inside the band
    pkDb = 10 * log10(popP(k, f == fPk) / mu(f == fPk));            % observed / jitter power at the peak (dB)
    pop = [pop; table(name, animal, realIns, periods(k), nU, sum(nSpkU), size(W{k}, 1), ...
        fPk, pkDb, S, pv, interior, pv < 0.05 && interior, ...
        'VariableNames', {'name', 'animal', 'realIns', 'period', 'nUnits', 'nSpikes', 'nWin', ...
        'peakHz', 'peakDb', 'S', 'p', 'interior', 'sig'})]; %#ok<AGROW>
end

%% Unit statistics
units = table();                                                    % one row per unit x period
unitZ = nan(nU, nf, 2);                                             % whitened unit spectra
if opts.unitLevel
    durS = [sum(diff(segs{1}, 1, 2)), sum(diff(segs{2}, 1, 2))] / 1000;   % period durations (s)
    for k = 1:2
        Su = nan(nU, 1); pu = nan(nU, 1); fu = nan(nU, 1);          % per-unit results
        for u = 1:nU
            if uN(u, k) < opts.minSpikes, continue; end             % too few spikes: NaN (counted in the report)
            [Su(u), pu(u), fu(u), unitZ(u, :, k)] = peakStat(uP(u, :, k), squeeze(uPs(u, :, k, :))', inBand, inRef, f);
        end
        interior = fu > opts.band(1) & fu < opts.band(2);           % maximum strictly inside the band
        units = [units; table(repmat(name, nU, 1), repmat(animal, nU, 1), repmat(realIns, nU, 1), ...
            repmat(periods(k), nU, 1), (1:nU)', phyID, uN(:, k), uN(:, k) / durS(k), fu, Su, pu, ...
            interior, pu < 0.05 & interior, ...
            'VariableNames', {'name', 'animal', 'realIns', 'period', 'unitIdx', 'phyID', 'nSpikes', ...
            'rateHz', 'peakHz', 'S', 'p', 'interior', 'sig'})]; %#ok<AGROW>
    end
end

%% Output
out = struct('pop', pop, 'units', units, 'f', f, 'popZ', popZ, 'popP', popP, 'popPsurr', popPsurr, ...
    'acgLag', acgLag, 'acg', acgObs, 'unitZ', unitZ, 'blockRateHz', blockRateHz, ...
    'on', on, 'off', off, 'name', name, 'animal', animal, 'realIns', realIns, 'opts', opts);
out.periods = periods;                                              % row / page order of the outputs
end

%% ========================================================================
function W = windowIndex(sg, tA, binMs, nb)
% Bin indices (nWin x nb) of every Welch window (50% overlap) that fits inside one segment.
starts = cell(size(sg, 1), 1);                                      % window start bins per segment
for j = 1:size(sg, 1)
    b0 = ceil((sg(j, 1) - tA) / binMs) + 1;                         % first bin fully inside the segment
    b1 = floor((sg(j, 2) - tA) / binMs);                            % last bin fully inside the segment
    starts{j} = (b0:nb/2:(b1 - nb + 1))';                           % starts of windows that end by b1
end
st = vertcat(starts{:});                                            % all window starts
W = st + (0:nb-1);                                                  % nWin x nb bin indices
end

function [S, p, fPk, Z] = peakStat(P, Ps, inBand, inRef, f)
% Peak statistic of one spectrum against its jitter surrogates (Ps: nSurr x nf).
% Z(f) = (P - mean) / sd over surrogates; S = max_band Z - max(0, median_ref Z). Each surrogate's
% S is computed against the other surrogates (leave-one-out); p = (1 + #{S_s >= S}) / (1 + nSurr).
nS = size(Ps, 1);                                                   % surrogates
assert(nS >= 20, 'rhythmicityCheck:nSurr', 'Too few surrogates (%d).', nS);
mu = mean(Ps, 1); sd = std(Ps, 0, 1);                               % surrogate mean and SD per frequency
sd(sd == 0) = Inf;                                                  % frequency without variance contributes Z = 0
Z = (P - mu) ./ sd;                                                 % observed whitened spectrum
zb = Z(inBand); fb = f(inBand);                                     % band values and frequencies
[mx, iPk] = max(zb);                                                % band maximum
S = mx - max(0, median(Z(inRef)));                                  % observed statistic (only a positive broadband excess is removed:
                                                                    % post-burst suppression makes the reference negative, which must not inflate S)
fPk = fb(iPk);                                                      % peak frequency (Hz)
Ss = zeros(nS, 1);                                                  % surrogate statistics
sumP = sum(Ps, 1); sumP2 = sum(Ps.^2, 1);                           % running sums for leave-one-out moments
for k = 1:nS
    m = (sumP - Ps(k, :)) / (nS - 1);                               % mean of the other surrogates
    v = (sumP2 - Ps(k, :).^2 - (nS - 1) * m.^2) / (nS - 2);         % their variance (unbiased)
    sdk = sqrt(max(v, 0)); sdk(sdk == 0) = Inf;                     % SD (guard rounding and zero variance)
    Zk = (Ps(k, :) - m) ./ sdk;                                     % surrogate's whitened spectrum
    Ss(k) = max(Zk(inBand)) - max(0, median(Zk(inRef)));            % surrogate statistic (same clipping as the observed one)
end
p = (1 + sum(Ss >= S)) / (1 + nS);                                  % permutation p (right-tailed)
end
