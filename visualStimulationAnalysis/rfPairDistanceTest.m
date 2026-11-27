function res = rfPairDistanceTest(P, posSets, params)
% rfPairDistanceTest  Are units that are close in the brain also close on the screen? (within recordings)
%
%   res = rfPairDistanceTest(P, posSets)
%
%   For every pair of units of one recording: brain distance (Euclidean, um, from the position columns of a
%   posSet) and RF distance (between the two RF centres, grid cells). Statistic: Spearman rho of the two
%   distances per recording, averaged over recordings with >= minUnits units. Orientation-free: a map that runs
%   in a different screen direction in each recording still gives rho > 0. Pairs on the same Kilosort channel
%   are left out (possible duplicate units). All units of a recording share one eye position, so eye position
%   cannot create the effect.
%   p    : positions shuffled among the units of each recording (exact permutation test; one-tailed for rho > 0,
%          two-tailed around the null centre).
%   CI   : bootstrap of recordings within animals (animal -> recording), main run only.
%   LOAO : the same statistic and p without each animal.
%   Calibration: datasets with positions shuffled once must give p < 0.05 about 5% of the time.
%
%   P        table, one row per unit: exp, animal, chKS (0-based Kilosort channel), rfX, rfY, + position columns
%   posSets  struct array: name (e.g. "atlas"), cols (position column names, e.g. ["atlasX_um" "atlasY_um" "atlasZ_um"])
%   res      struct: tests (table), perRecording (table), recs (struct array of pairs), bins (binned curve of the
%            first posSet), calibration (count of 200 shuffled datasets with p < 0.05, first posSet)

arguments
    P table                                                        % units with RF centres and positions
    posSets struct                                                 % distance definitions (first = main)
    params.minUnits (1,1) double = 4                               % recordings need at least this many units
    params.nPerm (1,1) double = 2000                               % shuffles per test
    params.nBoot (1,1) double = 10000                              % bootstrap resamples (CI)
    params.edges (1,:) double = [0 100 250 500 Inf]                % brain-distance bins of the curve (um)
    params.seed (1,1) double = 27                                  % RNG seed (reproducible)
end

rng(params.seed);                                                  % reproducible shuffles and bootstrap
need = ["exp", "animal", "chKS", "rfX", "rfY", [posSets.cols]];    % required columns
assert(all(ismember(need, string(P.Properties.VariableNames))), 'rfPairDistanceTest: P lacks %s.', ...
    strjoin(setdiff(need, string(P.Properties.VariableNames)), ', '));   % fail loudly
assert(~any(isnan(P.rfX) | isnan(P.rfY)), 'rfPairDistanceTest: RF centres must be defined (drop NaN centres first).');
for s = 1:numel(posSets)                                           % positions must be complete
    assert(~any(isnan(P{:, posSets(s).cols}), 'all'), 'rfPairDistanceTest: NaN positions in %s.', posSets(s).name);
end

% ---- pairs of each recording ----
recs = unique(P.exp); recs = recs(arrayfun(@(e) sum(P.exp == e) >= params.minUnits, recs));   % large enough recordings
nR = numel(recs); R = struct('exp', {}, 'animal', {}, 'nU', {}, 'I', {}, 'J', {}, 'rfD', {}, 'pos', {});
for r = 1:nR
    ii = find(P.exp == recs(r)); n = numel(ii);                    % units of the recording
    [I, J] = find(triu(true(n), 1));                               % every unordered pair once
    keep = P.chKS(ii(I)) ~= P.chKS(ii(J)); I = I(keep); J = J(keep);   % different channels only
    rf = [P.rfX(ii), P.rfY(ii)];                                   % RF centres (grid cells)
    R(r).exp = recs(r); R(r).animal = string(P.animal(ii(1))); R(r).nU = n; R(r).I = I; R(r).J = J;
    R(r).rfD = vecnorm(rf(I, :) - rf(J, :), 2, 2);                 % RF distance per pair (fixed under the shuffle)
    R(r).pos = arrayfun(@(s) P{ii, s.cols}, posSets, 'UniformOutput', false);   % positions per posSet
end
anR = string({R.animal})';                                         % animal of each recording
pairRho = @(rr, pos) corr(vecnorm(pos(rr.I, :) - pos(rr.J, :), 2, 2), rr.rfD, 'Type', 'Spearman');   % rho of one recording

% ---- tests per posSet: all animals (with CI) and leave one animal out ----
tests = table(); perRec = table(); uA = unique(anR)';
for s = 1:numel(posSets)
    obs = arrayfun(@(rr) pairRho(rr, rr.pos{s}), R);               % observed rho per recording (1 x nR)
    nul = nan(params.nPerm, nR);                                   % null rho per shuffle and recording
    for b = 1:params.nPerm
        for r = 1:nR, pp = R(r).pos{s}; nul(b, r) = pairRho(R(r), pp(randperm(R(r).nU), :)); end   % shuffled positions
    end
    ok = ~isnan(obs);                                              % recordings with a defined rho
    assert(isequal(ok, ~all(isnan(nul), 1)), 'rfPairDistanceTest: rho undefined in the data but not in the null (or vice versa).');
    runs = [{true(1, nR)}, arrayfun(@(z) anR' ~= z, uA, 'UniformOutput', false)];   % all, then without each animal
    labels = ["all animals", "without " + uA];
    for k = 1:numel(runs)
        m = runs{k} & ok;                                          % recordings in this run
        if ~any(m)                                                 % nothing left (e.g. the only animal dropped)
            warning('rfPairDistanceTest:emptyRun', '%s, %s: no recording left; row reported as NaN.', posSets(s).name, labels(k));
            stat = NaN; nullS = NaN; pOne = NaN; pTwo = NaN;
        else
            stat = mean(obs(m)); nullS = mean(nul(:, m), 2);       % mean rho over recordings: observed, null
            pOne = (1 + sum(nullS >= stat)) / (params.nPerm + 1);  % one-tailed: a map predicts rho > 0
            pTwo = (1 + sum(abs(nullS - median(nullS)) >= abs(stat - median(nullS)))) / (params.nPerm + 1);   % two-tailed
        end
        ciLo = NaN; ciHi = NaN;
        if k == 1 && any(m)                                        % CI for the main run only
            an = anR(m); rh = obs(m)'; ua = unique(an); bt = nan(params.nBoot, 1);
            for b = 1:params.nBoot                                 % animals, then recordings within animal
                pick = ua(randi(numel(ua), numel(ua), 1)); vals = [];
                for z = pick', rz = rh(an == z); vals = [vals; rz(randi(numel(rz), numel(rz), 1))]; end   %#ok<AGROW>
                bt(b) = mean(vals);
            end
            ciLo = prctile(bt, 2.5); ciHi = prctile(bt, 97.5);
        end
        tests = [tests; table(posSets(s).name, labels(k), sum(m), numel(unique(anR(m))), sum([R(m).nU]), sum(arrayfun(@(rr) numel(rr.I), R(m))), ...
            stat, ciLo, ciHi, median(nullS), pOne, pTwo, 'VariableNames', {'distance','run','nRec','nAnimals','nUnits','nPairs', ...
            'meanRho','ciLo','ciHi','nullMedian','pOneTailed','pTwoTailed'})];   %#ok<AGROW>
    end
    perRec = [perRec; table(repmat(posSets(s).name, nR, 1), [R.exp]', anR, [R.nU]', obs(:), ...
        'VariableNames', {'distance','exp','animal','nUnits','rho'})];   %#ok<AGROW>
    if s == 1, obs1 = obs; nul1 = nul; ok1 = ok; end               % main posSet: curve and calibration
end

% ---- binned curve of the main posSet: mean RF distance per brain-distance bin, with the shuffle range ----
e = params.edges; nB = numel(e) - 1;
binMean = @(dd, rr) arrayfun(@(k) mean(rr(dd >= e(k) & dd < e(k + 1))), 1:nB);   % mean RF distance per bin
allD = []; allRF = [];
for r = 1:nR, p = R(r).pos{1}; allD = [allD; vecnorm(p(R(r).I, :) - p(R(r).J, :), 2, 2)]; allRF = [allRF; R(r).rfD]; end   %#ok<AGROW>
nullBin = nan(500, nB);
for b = 1:500                                                      % 500 shuffles for the band
    dd = [];
    for r = 1:nR, p = R(r).pos{1}(randperm(R(r).nU), :); dd = [dd; vecnorm(p(R(r).I, :) - p(R(r).J, :), 2, 2)]; end   %#ok<AGROW>
    nullBin(b, :) = binMean(dd, allRF);
end
bins = struct('edges', e, 'obs', binMean(allD, allRF), 'n', arrayfun(@(k) sum(allD >= e(k) & allD < e(k + 1)), 1:nB), ...
    'nullLo', prctile(nullBin, 2.5), 'nullMed', median(nullBin), 'nullHi', prctile(nullBin, 97.5));

% ---- calibration: shuffled datasets against the same null ----
cal = nan(200, 1);
for c = 1:200
    st = mean(arrayfun(@(rr) pairRho(rr, rr.pos{1}(randperm(rr.nU), :)), R(ok1)));   % statistic of a shuffled dataset
    cal(c) = (1 + sum(mean(nul1(:, ok1), 2) >= st)) / (params.nPerm + 1);   % its one-tailed p
end
res = struct('tests', tests, 'perRecording', perRec, 'recs', R, 'obs', obs1, 'bins', bins, ...
    'calibration', sum(cal < 0.05), 'nPerm', params.nPerm);
fprintf('rfPairDistanceTest: calibration %d/200 shuffled datasets with p < 0.05.\n', res.calibration);
end
