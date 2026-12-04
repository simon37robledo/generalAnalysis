function out = SFig6_RFCrossRecording()
% SFig6_RFCrossRecording  POST HOC (user request 2026-12-03): coarse RF map ACROSS recordings of one animal?
%
%   out = SFig6_RFCrossRecording()
%
%   Within one recording there is no retinotopic map (rfPairDistanceTest, Fig6_RFPosition section (d)), but
%   units of one recording share an RF region (48% of the MB RF-centre variance lies between recordings).
%   Question: does the distance between two recordings' RF regions grow with their 3D atlas distance?
%   POST HOC: designed after the within-recording and between-recording results were known.
%
%   Units: the Fig6_RFPosition section (d) set (Figure 2 MB units of the atlas recordings: responsive, present
%   in both MB and SB blocks, no calibrated stripe RF, RF centre defined, atlas position defined; MB, white).
%   Recordings with >= 4 such units; an animal enters with >= 3 such recordings.
%   Unit of inference = recording pairs within an animal (unit pairs are not independent).
%   Statistic: per recording pair, distance between the recordings' median RF centres (grid cells) vs 3D distance
%   between the recordings' median atlas positions (um); Spearman rho per animal over its pairs; mean over animals.
%   p    : atlas positions permuted among each animal's recordings (10,000, seeded), one-tailed (a map predicts rho > 0).
%   CI   : hierarchical bootstrap, animals then recordings within animal, rho recomputed on the pairs of the
%          resampled recordings (hierBootMatchFreq only averages observations, so it cannot recompute a rank
%          correlation; the same two-level scheme is coded here). Copies of one recording are never paired.
%   PV140 recordings 79/82 and 80/83 sit at identical atlas positions (possibly the same neurons twice): these two
%   pairs are left out of every test and reported descriptively.
%   Sensitivity: leave-one-animal-out; unit-level version (all cross-recording unit pairs; the null swaps the
%   recordings' median positions and keeps each unit's offset from its own recording median).
%   Calibration: 200 datasets with positions shuffled once among each animal's recordings, against the null.
%   Outputs (never overwrites other files): Paper_figs\sfig6_rf_crossrec_pairdist.jpg,
%   Paper_figs\Stats summary tables\SFig6_RF_crossrec_pairdist.csv (+ _pairs.csv with every recording pair).
%   Written as a function so that it never touches the base workspace (shared MATLAB session).

d = figureDesign();                                               % shared design (paths, atlas recordings)
nPerm = 10000; nBoot = 10000; nCal = 200;                         % permutations, bootstrap resamples, calibration runs
minUnits = 4; minRec = 3;                                         % recording and animal inclusion (task design)
dupPairs = [79 82; 80 83];                                        % PV140 recordings at identical atlas positions
seed = 1203;                                                      % RNG seed of this analysis (fixed, reproducible)
outCsvDir = fullfile(d.paperFigs, 'Stats summary tables');        % supplementary tables folder
assert(isfolder(outCsvDir), 'SFig6_RFCrossRecording: %s missing.', outCsvDir);   % fail loudly
figF = fullfile(d.paperFigs, 'sfig6_rf_crossrec_pairdist.jpg');   % figure file
csvF = fullfile(outCsvDir, 'SFig6_RF_crossrec_pairdist.csv');     % summary table
pairF = fullfile(outCsvDir, 'SFig6_RF_crossrec_pairdist_pairs.csv');   % per-pair table

%% Unit set: the same rule as Fig6_RFPosition (MB part of U, then section (d)'s atlas-position filter)
L = load(fullfile(d.paperFigs, 'Fig6_atlas_units.mat'), 'M');     % unit x stimulus measures with atlas position
C = load(fullfile(d.paperFigs, 'Fig6_rf_centres.mat'), 'R', 'exps');   % RF-centre cache written by Fig6_RFPosition
assert(isequal(C.exps, d.expsAtlas), 'SFig6_RFCrossRecording: RF-centre cache has another recording list.');   % stale cache guard
L2 = load('W:\Large_scale_mapping_NP\lizards\Combined_lizard_analysis\Ex_40-97_SpatialTuningIndex_linearlyMovingBall-rectGrid_RF_prefDir_allResp_splitHalf_presence.mat', 'tbl', 'stripeMBRatioThr');   % Figure 2 table (as Fig6_RFPosition)
assert(isfield(L2, 'stripeMBRatioThr') && abs(L2.stripeMBRatioThr - d.stripeMBRatioThr) < 1e-12, ...
    'SFig6_RFCrossRecording: Figure 2 cache without the calibrated MB stripe threshold.');   % 2026-11-29 calibration only
t2 = L2.tbl(L2.tbl.onOff == 1 & L2.tbl.sizeIdx == 1 & L2.tbl.lumValue == 255 & L2.tbl.stimulus ~= "rectGrid", :);   % MB, white, ON, size 1
t2.exp = str2double(string(t2.experimentNum));                    % numeric recording ID (categorical -> value)
s2 = t2(ismember(t2.exp, d.expsAtlas), {'exp','phyID','isStripe'});   % Figure 2 MB units of the atlas recordings
a = L.M(L.M.stim == "MB", {'exp','phyID','animal','atlasX_um','atlasY_um','atlasZ_um','responsive','present'});   % MB atlas rows
a = innerjoin(s2, a, 'Keys', {'exp','phyID'});                    % pair by key, never by row
assert(height(a) == height(s2), 'SFig6_RFCrossRecording: %d Figure 2 MB units have no atlas row.', height(s2) - height(a));   % no silent drop
assert(all(a.responsive & a.present), 'SFig6_RFCrossRecording: Figure 2 MB units not responsive/present in Fig6_atlas_units.');   % same criterion
a = innerjoin(a, C.R(C.R.stim == "MB", {'exp','phyID','rfX','rfY'}), 'Keys', {'exp','phyID'});   % RF centres by key
assert(height(a) == height(s2), 'SFig6_RFCrossRecording: %d Figure 2 MB units have no RF-centre row.', height(s2) - height(a));   % no silent drop
a = a(~a.isStripe & ~isnan(a.rfX) & ~isnan(a.rfY), :);            % no stripe RF, centre defined (Fig6_RFPosition U)
noPos = any(isnan(a{:, {'atlasX_um','atlasY_um','atlasZ_um'}}), 2);   % units outside the scan mask (section (d))
if any(noPos), warning('SFig6RFX:noAtlasPos', '%d MB units without an atlas position are left out.', sum(noPos)); end   % explicit
a = a(~noPos, :);                                                 % the section (d) unit set
a.animal = string(a.animal);                                      % animal as string
fprintf('Unit set: %d MB units, %d recordings, %d animals (section (d) had 248 units, 20 recordings).\n', ...
    height(a), numel(unique(a.exp)), numel(unique(a.animal)));    % cross-check against Fig6_rf_pairdist.csv

%% Recordings: medians of RF centre and atlas position
[g, ex] = findgroups(a.exp);                                      % one group per recording
rec = table(ex, splitapply(@(s) s(1), a.animal, g), splitapply(@numel, a.rfX, g), ...
    splitapply(@median, a.rfX, g), splitapply(@median, a.rfY, g), splitapply(@median, a.atlasX_um, g), ...
    splitapply(@median, a.atlasY_um, g), splitapply(@median, a.atlasZ_um, g), ...
    'VariableNames', {'exp','animal','nUnits','rfX','rfY','posX','posY','posZ'});   % recording medians
assert(all(splitapply(@(s) numel(unique(s)), a.animal, g) == 1), 'SFig6_RFCrossRecording: a recording spans two animals.');   % invariant
rec = rec(rec.nUnits >= minUnits, :);                             % recordings with >= 4 RF units
anList = unique(rec.animal);                                      % candidate animals
nRecA = arrayfun(@(z) sum(rec.animal == z), anList);              % recordings per animal
fprintf('Recordings with >= %d units per animal: %s\n', minUnits, strjoin(anList + "=" + string(nRecA), ', '));
anIn = anList(nRecA >= minRec);                                   % animals with >= 3 recordings
rec = rec(ismember(rec.animal, anIn), :);                         % analysed recordings
a = a(ismember(a.exp, rec.exp), :);                               % analysed units (for the unit-level version)
nA = numel(anIn);                                                 % analysed animals
assert(nA >= 2, 'SFig6_RFCrossRecording: fewer than 2 animals qualify.');   % nothing to pool

%% Recording pairs of each animal
A = struct('animal', {}, 'idx', {}, 'I', {}, 'J', {}, 'isDup', {}, 'rfD', {}, 'pos', {});   % per-animal pair sets
for z = 1:nA
    idx = find(rec.animal == anIn(z));                            % rows of this animal's recordings
    [I, J] = find(triu(true(numel(idx)), 1));                     % every unordered recording pair once
    e1 = rec.exp(idx(I)); e2 = rec.exp(idx(J));                   % recording numbers of each pair
    isDup = ismember(sort([e1 e2], 2), sort(dupPairs, 2), 'rows'); % identical-position pairs (PV140)
    A(z).animal = anIn(z); A(z).idx = idx; A(z).I = I; A(z).J = J; A(z).isDup = isDup;   % store
    A(z).rfD = vecnorm([rec.rfX(idx(I)) - rec.rfX(idx(J)), rec.rfY(idx(I)) - rec.rfY(idx(J))], 2, 2);   % RF-centre distance (cells)
    A(z).pos = rec{idx, {'posX','posY','posZ'}};                  % recording median positions (um)
end
dupFound = sum(arrayfun(@(s) sum(s.isDup), A));                   % identical-position pairs present
if dupFound ~= size(dupPairs, 1)                                  % a listed pair dropped out by the inclusion rule
    warning('SFig6RFX:dupMissing', 'Only %d of %d PV140 identical-position pairs are among the analysed recordings.', dupFound, size(dupPairs, 1));
end
% pair table (every pair, with the main-test flag)
P = table();
for z = 1:nA
    pd = vecnorm(A(z).pos(A(z).I, :) - A(z).pos(A(z).J, :), 2, 2);   % atlas distance of each pair (um)
    P = [P; table(repmat(anIn(z), numel(A(z).I), 1), rec.exp(A(z).idx(A(z).I)), rec.exp(A(z).idx(A(z).J)), ...
        rec.nUnits(A(z).idx(A(z).I)), rec.nUnits(A(z).idx(A(z).J)), pd, A(z).rfD, A(z).isDup, ...
        'VariableNames', {'animal','expA','expB','nUnitsA','nUnitsB','atlasDistUm','rfDistCells','identicalPosition'})];   %#ok<AGROW>
end
assert(all(P.atlasDistUm(P.identicalPosition) < 1), 'SFig6_RFCrossRecording: a listed identical-position pair is not at identical positions.');   % verify the claim
near = ~P.identicalPosition & P.atlasDistUm < 50;                 % other suspiciously close pairs
if any(near), warning('SFig6RFX:closePairs', '%d other recording pairs are < 50 um apart in the atlas (possible duplicates): %s', ...
        sum(near), strjoin(compose('%d-%d', P.expA(near), P.expB(near)), ', ')); end   % explicit, not excluded (not in the design)

%% Main test: mean over animals of the per-animal Spearman rho over recording pairs
rng(seed);                                                        % seeded permutations, calibration and bootstrap
obsA = arrayfun(@(s) pairRho(s, s.pos), A);                       % observed rho per animal
nulA = nan(nPerm, nA);                                            % null rho per permutation and animal
for b = 1:nPerm
    for z = 1:nA, nulA(b, z) = pairRho(A(z), A(z).pos(randperm(size(A(z).pos, 1)), :)); end   % positions permuted among recordings
end
assert(~any(isnan(obsA)), 'SFig6_RFCrossRecording: rho undefined for an animal (ties only?).');   % fail loudly
nDistinct = arrayfun(@(s) factorial(size(s.pos, 1)), A);          % distinct permutations per animal
runs = [{true(1, nA)}, arrayfun(@(z) anIn' ~= anIn(z), 1:nA, 'UniformOutput', false)];   % all animals, then LOAO
runLab = ["all animals", "without " + anIn'];                     % run labels
T = table();
for k = 1:numel(runs)
    m = runs{k};                                                  % animals in this run
    st = mean(obsA(m)); nu = mean(nulA(:, m), 2);                 % observed and null mean rho
    pOne = (1 + sum(nu >= st)) / (nPerm + 1);                     % one-tailed permutation p
    T = [T; table("recording", runLab(k), sum(m), sum(arrayfun(@(s) numel(s.idx), A(m))), ...
        sum(arrayfun(@(s) sum(~s.isDup), A(m))), st, NaN, NaN, median(nu), pOne, 'VariableNames', ...
        {'level','run','nAnimals','nRec','nPairs','meanRho','ciLo','ciHi','nullMedian','pOneTailed'})];   %#ok<AGROW>
end
% hierarchical bootstrap CI (animals, then recordings within animal), main run only
bt = nan(nBoot, 1);
for b = 1:nBoot
    pick = randi(nA, nA, 1); rr = nan(nA, 1);                     % resampled animals
    for q = 1:nA
        s = A(pick(q)); n = numel(s.idx); r = randi(n, n, 1);     % resampled recordings of that animal
        rr(q) = bootRho(s, r);                                    % rho over pairs of distinct resampled recordings
    end
    bt(b) = mean(rr, 'omitnan');                                  % mean over animals (NaN = resample without a usable pair)
end
T.ciLo(1) = prctile(bt, 2.5); T.ciHi(1) = prctile(bt, 97.5);      % 95% percentile CI
fprintf('Bootstrap: %d/%d resamples had an animal without usable pairs (omitted from that mean).\n', sum(isnan(bt)), nBoot);

%% Calibration: datasets with positions shuffled once, tested against the same null (expect ~5% at 0.05)
calP = nan(nCal, 1);
nuAll = mean(nulA, 2);                                            % null of the main run
for c = 1:nCal
    st = mean(arrayfun(@(s) pairRho(s, s.pos(randperm(size(s.pos, 1)), :)), A));   % statistic of a shuffled dataset
    calP(c) = (1 + sum(nuAll >= st)) / (nPerm + 1);               % its one-tailed p
end
fpr = mean(calP < 0.05);                                          % false-positive rate
minP = (1 + sum(nuAll >= max(nuAll))) / (nPerm + 1);              % smallest p the null allows (discreteness)
fprintf('Calibration: %d/%d shuffled datasets with p < 0.05 (FPR %.3f); smallest attainable p %.4g.\n', sum(calP < 0.05), nCal, fpr, minP);

%% Unit-level sensitivity: all cross-recording unit pairs, same recording-level null
U = struct('I', {}, 'J', {}, 'rfD', {}, 'rU', {}, 'off', {});     % per-animal unit-pair sets
for z = 1:nA
    ii = find(a.animal == anIn(z));                               % this animal's analysed units
    [~, rU] = ismember(a.exp(ii), rec.exp(A(z).idx));             % recording (index within the animal) of each unit
    assert(all(rU > 0), 'SFig6_RFCrossRecording: unit of an unanalysed recording.');   % invariant
    [I, J] = find(triu(true(numel(ii)), 1));                      % unit pairs
    e = sort([rec.exp(A(z).idx(rU(I))) rec.exp(A(z).idx(rU(J)))], 2);   % recording numbers of each unit pair
    keep = rU(I) ~= rU(J) & ~ismember(e, sort(dupPairs, 2), 'rows');   % cross-recording, not an identical-position pair
    U(z).I = I(keep); U(z).J = J(keep); U(z).rU = rU;             % store
    U(z).rfD = vecnorm([a.rfX(ii(I(keep))) - a.rfX(ii(J(keep))), a.rfY(ii(I(keep))) - a.rfY(ii(J(keep)))], 2, 2);   % unit RF distance
    U(z).off = a{ii, {'atlasX_um','atlasY_um','atlasZ_um'}} - A(z).pos(rU, :);   % unit offset from its recording median
end
uRho = @(u, recPos) corr(vecnorm((recPos(u.rU(u.I), :) + u.off(u.I, :)) - (recPos(u.rU(u.J), :) + u.off(u.J, :)), 2, 2), u.rfD, 'Type', 'Spearman');   % unit-pair rho for given recording positions
obsU = arrayfun(@(z) uRho(U(z), A(z).pos), 1:nA);                 % observed unit-level rho per animal
nulU = nan(nPerm, nA);                                            % recording-level null
for b = 1:nPerm
    for z = 1:nA, nulU(b, z) = uRho(U(z), A(z).pos(randperm(size(A(z).pos, 1)), :)); end   % swap recording medians
end
for k = 1:numel(runs)
    m = runs{k}; st = mean(obsU(m)); nu = mean(nulU(:, m), 2);    % observed and null mean rho
    T = [T; table("unit", runLab(k), sum(m), sum(arrayfun(@(s) numel(s.idx), A(m))), sum(arrayfun(@(u) numel(u.I), U(m))), ...
        st, NaN, NaN, median(nu), (1 + sum(nu >= st)) / (nPerm + 1), 'VariableNames', T.Properties.VariableNames)];   %#ok<AGROW>
end

%% Per-animal rows, calibration row, identical-position check -> one CSV
pA = arrayfun(@(z) (1 + sum(nulA(:, z) >= obsA(z))) / (nPerm + 1), 1:nA);   % per-animal one-tailed p (descriptive)
Pa = table(repmat("recording", nA, 1), "animal " + anIn, ones(nA, 1), arrayfun(@(s) numel(s.idx), A)', ...
    arrayfun(@(s) sum(~s.isDup), A)', obsA(:), nan(nA, 1), nan(nA, 1), median(nulA)', pA(:), 'VariableNames', T.Properties.VariableNames);   % per animal
Pu = table(repmat("unit", nA, 1), "animal " + anIn, ones(nA, 1), arrayfun(@(s) numel(s.idx), A)', ...
    arrayfun(@(u) numel(u.I), U)', obsU(:), nan(nA, 1), nan(nA, 1), median(nulU)', ...
    arrayfun(@(z) (1 + sum(nulU(:, z) >= obsU(z))) / (nPerm + 1), 1:nA)', 'VariableNames', T.Properties.VariableNames);   % per animal, unit level
S = [T; Pa; Pu];                                                  % all test rows
S.nDistinctPerm = nan(height(S), 1);                              % distinct permutations (per-animal rows)
S.nDistinctPerm(startsWith(S.run, "animal ")) = [nDistinct(:); nDistinct(:)];   % same order as Pa, Pu
S.calibrationFPR = nan(height(S), 1); S.calibrationFPR(1) = fpr;  % calibration on the main run
S.minAttainableP = nan(height(S), 1); S.minAttainableP(1) = minP; % discreteness of the main null
S.note = repmat("POST HOC (2026-12-03); one-tailed (map predicts rho > 0); PV140 79/82, 80/83 excluded", height(S), 1);   % flag in the table
% identical-position pairs: RF distance vs the animal's other pairs (descriptive)
Dp = P(P.identicalPosition, :);
for k = 1:height(Dp)
    oth = P.rfDistCells(P.animal == Dp.animal(k) & ~P.identicalPosition);   % the animal's other pair distances
    fprintf('Identical position %d-%d (%s): RF distance %.2f cells; percentile among %d other pairs %.0f%% (median %.2f, range %.2f-%.2f).\n', ...
        Dp.expA(k), Dp.expB(k), Dp.animal(k), Dp.rfDistCells(k), numel(oth), 100 * mean(oth <= Dp.rfDistCells(k)), median(oth), min(oth), max(oth));
    S = [S; table("identical-position pair", sprintf("%d-%d", Dp.expA(k), Dp.expB(k)), 1, 2, 1, NaN, NaN, NaN, median(oth), NaN, NaN, NaN, NaN, ...
        sprintf("RF distance %.3f cells; %.0f%% of the animal's %d other pairs <= it", Dp.rfDistCells(k), 100 * mean(oth <= Dp.rfDistCells(k)), numel(oth)), ...
        'VariableNames', S.Properties.VariableNames)];            %#ok<AGROW> nullMedian column = median RF distance of the other pairs
end
disp(S);
assert(~isfile(csvF) && ~isfile(pairF), 'SFig6_RFCrossRecording: output CSV exists; move it before rerunning (never overwrite).');   % no silent overwrite
writetable(S, csvF); writetable(P, pairF);                        % supplementary tables

%% Figure: RF distance vs atlas distance per recording pair | per-animal rho with the permutation range
cmap = animalColours(anIn);                                       % fixed animal colours
fig = figure('Position', [100 100 1100 440], 'Visible', 'on');    % own handle (shared session)
tl = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact');            % two panels
ax1 = nexttile(tl); hold(ax1, 'on');
for z = 1:nA
    k = P.animal == anIn(z) & ~P.identicalPosition;               % this animal's tested pairs
    scatter(ax1, P.atlasDistUm(k) / 1000, P.rfDistCells(k), 40, cmap(z, :), 'filled', 'MarkerFaceAlpha', 0.8, ...
        'DisplayName', sprintf('%s (%d rec, %d pairs)', anIn(z), numel(A(z).idx), sum(k)));   % tested pairs
end
k = P.identicalPosition;                                          % PV140 identical-position pairs
if any(k), scatter(ax1, P.atlasDistUm(k) / 1000, P.rfDistCells(k), 70, 'k', 'x', 'LineWidth', 1.5, ...
        'DisplayName', 'identical atlas position (not tested)'); end   % marked, excluded
xlabel(ax1, 'Distance between the two recordings (atlas, mm)'); ylabel(ax1, 'Distance between median RF centres (grid cells)');
legend(ax1, 'Location', 'northwest', 'FontSize', 7, 'Box', 'off');  % animal legend
title(ax1, 'One dot per recording pair (moving ball)', 'FontWeight', 'normal');
ax2 = nexttile(tl); hold(ax2, 'on');
for z = 1:nA
    plot(ax2, [z z], prctile(nulA(:, z), [2.5 97.5]), '-', 'Color', [0.7 0.7 0.7], 'LineWidth', 6);   % 95% permutation range
    scatter(ax2, z, obsA(z), 60, cmap(z, :), 'filled', 'MarkerEdgeColor', 'k');   % observed rho
end
errorbar(ax2, nA + 1, T.meanRho(1), T.meanRho(1) - T.ciLo(1), T.ciHi(1) - T.meanRho(1), 'ks', 'MarkerFaceColor', 'k');   % mean [95% CI]
yline(ax2, 0, 'k:');                                              % no map
set(ax2, 'XTick', 1:nA + 1, 'XTickLabel', [anIn; "mean"]); xlim(ax2, [0.5 nA + 1.5]); ylim(ax2, [-1 1]);
ylabel(ax2, 'Spearman \rho over recording pairs');
title(ax2, sprintf('mean \\rho = %.2f [%.2f, %.2f], one-tailed p = %.3g', T.meanRho(1), T.ciLo(1), T.ciHi(1), T.pOneTailed(1)), 'FontWeight', 'normal');
subtitle(ax2, sprintf('grey = 95%% permutation range; calibration FPR %.1f%%', 100 * fpr), 'FontSize', 7);
title(tl, 'POST HOC: are recordings that are far apart in the brain also far apart on the screen?');
assert(~isfile(figF), 'SFig6_RFCrossRecording: %s exists; move it before rerunning (never overwrite).', figF);   % no silent overwrite
exportgraphics(fig, figF, 'Resolution', 300);                     % Fig 6 panel convention (300 dpi jpg)
close(fig);                                                       % close only this figure

out = struct('summary', S, 'pairs', P, 'recordings', rec, 'obsRho', obsA, 'bootstrap', bt, 'calibrationP', calP);   % returned results
end

function r = pairRho(s, pos)
% Spearman rho over the tested recording pairs of one animal (identical-position pairs left out).
k = ~s.isDup;                                                     % tested pairs
r = corr(vecnorm(pos(s.I(k), :) - pos(s.J(k), :), 2, 2), s.rfD(k), 'Type', 'Spearman');   % atlas vs RF distance
end

function r = bootRho(s, pick)
% Rho over pairs of a bootstrap resample of one animal's recordings: pairs of two different original recordings
% only (a recording paired with its own copy would add a 0-0 pair), identical-position pairs left out.
n = numel(pick); [I, J] = find(triu(true(n), 1));                 % pairs of resampled slots
a = pick(I); b = pick(J);                                         % original recording indices
k = a ~= b;                                                       % never a recording with its own copy
lo = min(a(k), b(k)); hi = max(a(k), b(k));                       % original pair, ordered
[tf, loc] = ismember([lo hi], [s.I s.J], 'rows');                 % position in the animal's pair list (I < J)
assert(all(tf), 'bootRho: pair not found.');                      % invariant
loc = loc(~s.isDup(loc));                                         % drop identical-position pairs
if numel(unique(loc)) < 3, r = NaN; return; end                   % fewer than 3 distinct pairs: no usable rank correlation
r = corr(vecnorm(s.pos(s.I(loc), :) - s.pos(s.J(loc), :), 2, 2), s.rfD(loc), 'Type', 'Spearman');   % rho on the resampled pairs
end
