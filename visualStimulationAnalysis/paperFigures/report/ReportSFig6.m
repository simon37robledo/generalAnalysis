%% REPORT SUPPLEMENTARY FIGURE 6 - ball parameters: luminance, speed, size (v8, 2026-12-03)
% Committee-report redraw into panels_v8 from cached tables only: SFig1_BallParam_units.csv (one row per unit x comparison x level, written by
% SFig1_BallParameters.m from the cacheTag caches) is paired, tested and drawn with the same local functions and seeds as that script (pairLevels,
% bootTest, plotGroupSwarm, 1e5 / 1e4 replicates, seed 0); every mean, CI and p is asserted equal to SFig1_BallParam_tests.csv, every count to
% SFig1_BallParam_preferredSize.csv / _fractionPerInsertion.csv. Nothing is recomputed from spikes.
% Skill report-figure-panels: each paper figure (1250 x 380 px, 4 tiles) is cut into one PNG per axes group with reportSplitFigure; no titles
% (the p / n that were titles are short in-panel annotations); no fraction-difference panel (the per-recording fraction comparison stays, with its p).
% Letters in reading order (4 panels per comparison: z per level, z difference, delta-rate difference, fraction responsive per recording):
%   A-D black vs white moving ball (2 animals) | E-H black vs white static ball | I-L fast (500 px/s) vs slow (125 px/s) moving ball, one animal |
%   M-P ball diameter (60/120/240 px): z per size, z change per size doubling, delta-rate change per doubling, preferred size (descriptive).
% Run in the MATLAB desktop session: part = "BW" | "SPEED" | "SIZE" | "all".

d = figureDesign();                                               % shared design (paper folder)
cleanup = onCleanup(@() reportStyle('off'));                      % always restore the paper defaults, even after an error
r = reportStyle();                                                % report constants + icon switch (set AFTER the cleanup object)
if ~exist("part", "var"), part = "all"; end                       % which part
fs = figStyle();                                                  % shared font sizes
P = d.paperFigs;                                                  % Paper_figs (read only)
dpiS = get(0, 'ScreenPixelsPerInch'); pxCm = @(w, h) [w h] / dpiS * 2.54;   % pixel size of a paper script's figure -> cm
nBoot = 1e5; bootSeed = 0; alpha = 0.05;                          % as SFig1_BallParameters.m
mbcSizes = [60 120 240];                                          % MBc ball sizes (px)
U = readtable(fullfile(P, 'SFig1_BallParam_units.csv'), 'TextType', 'string');   % per-unit table of the paper script
U.present = logical(U.present);                                   % stored as 0/1
Tref = readtable(fullfile(P, 'SFig1_BallParam_tests.csv'), 'TextType', 'string');   % published tests
Fref = readtable(fullfile(P, 'SFig1_BallParam_fractionPerInsertion.csv'), 'TextType', 'string');   % published per-recording fractions
minus = char(8722);                                               % true minus sign for axis labels

labW = {'z-score', {'z-score difference', ['(white ' minus ' black)']}, {'\Delta firing rate difference', ['(white ' minus ' black, spikes/s)']}};   % two-line y labels
labS = {'z-score', {'z-score difference', ['(500 ' minus ' 125 px/s)']}, {'\Delta firing rate difference', ['(500 ' minus ' 125 px/s, spikes/s)']}};   % two-line y labels
if part == "BW" || part == "all"
%% A-D black vs white moving ball; E-H black vs white static ball
drawLevelFigure(U, Tref, Fref, "BW_MB", "white", "black", "MB", ["A" "B" "C" "D"], "BW_MB", ...
    labW, nBoot, bootSeed, alpha, pxCm, dpiS);
drawLevelFigure(U, Tref, Fref, "BW_SB", "white", "black", "SB", ["E" "F" "G" "H"], "BW_SB", ...
    labW, nBoot, bootSeed, alpha, pxCm, dpiS);
end

if part == "SPEED" || part == "all"
%% I-L fast (500 px/s) vs slow (125 px/s), moving ball 9x9, PV97 only
drawLevelFigure(U, Tref, Fref, "Speed_MB9x9", "fast", "slow", "MB", ["I" "J" "K" "L"], "speed_MB", ...
    labS, nBoot, bootSeed, alpha, pxCm, dpiS);
end

if part == "SIZE" || part == "all"
%% M-P ball diameter (central path, 500 px/s, white): z per size, slope of z and of delta rate per doubling, preferred size
S3 = U(U.comparison == "Size_MBc", :);                            % size rows
W3 = unstack(S3(:, {'exp','animal','phyID','level','z','dRate','p','present'}), {'z','dRate','p','present'}, 'level', ...
    'GroupingVariables', {'exp','animal','phyID'}, 'VariableNamingRule', 'modify');   % one row per unit, one column per size
zC = "z_" + mbcSizes; dC = "dRate_" + mbcSizes; pC = "p_" + mbcSizes; prC = "present_" + mbcSizes;   % column names per size
W3.Properties.VariableNames = regexprep(W3.Properties.VariableNames, '^(\w+)_x(\d+)$', '$1_$2');   % 'z_x60' -> 'z_60'
assert(all(ismember([zC dC pC prC], W3.Properties.VariableNames)), 'ReportSFig6: size columns missing after unstack.');   % every size present
assert(height(W3) * numel(mbcSizes) == height(S3), 'ReportSFig6: size rows do not pair one per unit and size.');   % key pairing
keep = all(W3{:, prC} == 1, 2) & any(W3{:, pC} < alpha, 2);      % present at every size, responsive to any size
W3 = W3(keep, :);                                                 % analysed units
x = log2(mbcSizes); xc = (x - mean(x)) / sum((x - mean(x)).^2);   % OLS slope weights against log2(size)
W3.slopeZ = W3{:, zC} * xc'; W3.slopeD = W3{:, dC} * xc';         % change per doubling (z; spikes/s)
[~, iPref] = max(W3{:, zC}, [], 2); W3.prefSize = mbcSizes(iPref)';   % preferred size (argmax z, descriptive)
anAll = unique(W3.animal);                                        % animals (colour order)
fig = figure('Position', [80 80 1250 380], 'Color', 'w');   % 4 equal slots (own axes, filled by fitSlots)
L = table(reshape(W3{:, zC}, [], 1), repelem(string(mbcSizes'), height(W3)), repmat(W3.animal, numel(mbcSizes), 1), repmat(W3.exp, numel(mbcSizes), 1), ...
    'VariableNames', {'value','lvl','animal','insertion'});       % z per unit and size
L.group = categorical(L.lvl, string(mbcSizes));                   % x order = size
ax = slotAxes(fig, 1); axM = ax; plotGroupSwarm(ax, L, anAll = anAll, nBoot = 1e4, seed = bootSeed, minAnimals = 1, minRec = 2, ylabel = 'z-score', clipPct = 99, shortLabels = true);   % M
set(ax, 'XTickLabel', string(mbcSizes), 'TickLabelInterpreter', 'none'); xlabel(ax, 'Ball diameter (px)', 'FontSize', fs.label);   % plain size labels
annotateN(ax, sprintf('n = %d units', height(W3)), fs);           % number of units (was in the title)
measS = {"slopeZ", W3.slopeZ, {'z change', 'per size doubling'}; "slopeDeltaRate", W3.slopeD, {'\Delta firing rate change', 'per doubling (spikes/s)'}};   % N, O
for m = 1:2
    rr = bootTest(measS{m, 2}, W3.animal, W3.exp, anAll, nBoot, bootSeed);   % mean slope, CI, p
    D = table(measS{m, 2}, categorical(repmat("slope", height(W3), 1)), W3.animal, W3.exp, 'VariableNames', {'value','group','animal','insertion'});
    ax = slotAxes(fig, 1 + m);
    st = plotGroupSwarm(ax, D, anAll = anAll, nBoot = nBoot, seed = bootSeed, minAnimals = 1, minRec = 2, ylabel = '', clipPct = 99, shortLabels = true); ylabel(ax, measS{m, 3}, 'FontSize', fs.label);   % two-line label
    assert(abs(st.ciLo - rr.ciLo) < 1e-12 && abs(st.ciHi - rr.ciHi) < 1e-12, 'ReportSFig6: panel CI differs from the reported CI.');   % same bootstrap
    ref = Tref(Tref.comparison == "Size_MBc" & Tref.measure == measS{m, 1}, :);   % published row
    pPub = assertTest(rr, ref, "Size " + measS{m, 1});            % numbers unchanged; published p
    yline(ax, 0, 'k:'); set(ax, 'XTickLabel', {''});              % no size dependence; no group label
    [pt, op] = formatPValue(pPub, 2 / nBoot); annotateP(ax, sprintf('p %s %s', op, pt), fs);   % p in the panel (was the title)
    fprintf('SIZE %s: n %d, %.3f [%.3f, %.3f] p %s %s\n', measS{m, 1}, rr.nUnits, rr.mean, rr.ciLo, rr.ciHi, op, pt);   % log
end
ax = slotAxes(fig, 4); hold(ax, 'on');                                % preferred-size distribution per animal (descriptive)
Pref = readtable(fullfile(P, 'SFig1_BallParam_preferredSize.csv'), 'TextType', 'string');   % published counts
cnt = zeros(numel(anAll), 3);                                     % units preferring each size
for a = 1:numel(anAll), cnt(a, :) = arrayfun(@(z) sum(W3.prefSize(W3.animal == anAll(a)) == z), mbcSizes); end   % counts
for a = 1:numel(anAll)                                            % compare with the published table
    q = Pref(Pref.animal == anAll(a), :); assert(height(q) == 1 && isequal([q.pref60 q.pref120 q.pref240], cnt(a, :)), 'ReportSFig6: preferred-size counts of %s differ from the csv.', anAll(a));   % numbers unchanged
end
hb = bar(ax, 1:numel(anAll), cnt ./ sum(cnt, 2), 'stacked');  % fraction preferring each size
colS = [0.80 0.80 0.80; 0.55 0.55 0.55; 0.25 0.25 0.25];          % light = small, dark = large
for j = 1:3, hb(j).FaceColor = colS(j, :); hb(j).DisplayName = sprintf('%d px', mbcSizes(j)); end   % legend text
yline(ax, [1 2] / 3, 'r:', 'HandleVisibility', 'off');            % equal thirds (no preference)
ylabel(ax, {'Fraction of units', '(preferred size = max z)'}, 'FontSize', fs.label); set(ax, 'FontSize', fs.axes, 'Box', 'off');   % labels at the shared size
xlim(ax, [0.4 numel(anAll) + 1.6]); set(ax, 'XTick', 1:numel(anAll), 'XTickLabel', anAll); yticks(ax, 0:0.25:1); legend(ax, 'Location', 'northeast', 'Box', 'off', 'FontSize', fs.legend);   % size legend inside the axes, above the bars (y ticks stop at 1)
drawnow;
fitSlots(fig, 0.14); assert(all(abs(fig.Position(3:4) - [1250 380]) < 1), 'ReportSFig6: size figure is not 1250 x 380 px.');   % axes fill their slots; paper size
xlM = xlim(axM); ylM = ylim(axM); xlim(axM, xlM); ylim(axM, ylM); stimIcon(axM, xlM(1) + 0.17 * diff(xlM), ylM(2), "MB", sizeCm = 0.7, dyCm = -0.5);   % which stimulus (moving ball), top left inside the axes
reportSplitFigure(fig, ["sfig6_M_size_z_per_size" "sfig6_N_size_z_slope" "sfig6_O_size_deltarate_slope" "sfig6_P_size_preferred"]);   % one PNG per axes group
close(fig);                                                       % done
end

%% Local functions
function drawLevelFigure(U, Tref, Fref, cmp, la, lb, stim, letters, tag, labs, nBoot, bootSeed, alpha, pxCm, dpiS)
% One comparison of two levels: 4 tiles (z per level, z difference, delta-rate difference, per-recording fraction) cut into 4 PNGs.
fs = figStyle();                                                  % shared font sizes
[J, frac] = pairLevels(U, cmp, la, lb, alpha);                    % paired units responsive to either level; per-recording fractions
anAll = unique(J.animal);                                         % animals (colour order)
fig = figure('Position', [80 80 1250 380], 'Color', 'w');   % 4 equal slots (own axes, filled by fitSlots)
% z per level
L = [table(J.zA, repmat(la, height(J), 1), J.animal, J.exp, 'VariableNames', {'value','lvl','animal','insertion'}); ...
     table(J.zB, repmat(lb, height(J), 1), J.animal, J.exp, 'VariableNames', {'value','lvl','animal','insertion'})];
L.group = categorical(L.lvl, [la lb]);                            % x order = A, B
ax1 = slotAxes(fig, 1);
plotGroupSwarm(ax1, L, anAll = anAll, nBoot = 1e4, seed = bootSeed, minAnimals = 1, minRec = 2, ylabel = labs{1}, clipPct = 99, shortLabels = true);
annotateN(ax1, sprintf('n = %d units', height(J)), fs);           % number of units (was in the title)
labelLevels(ax1, cmp, la, lb, fs);                        % level labels (words / speeds), icons later
% differences
meas = {"z", J.zA - J.zB, labs{2}; "deltaRate", J.dA - J.dB, labs{3}};   % A - B per unit
axD = gobjects(1, 2);                                             % difference axes
for m = 1:2
    rr = bootTest(meas{m, 2}, J.animal, J.exp, anAll, nBoot, bootSeed);   % mean, CI, p
    D = table(meas{m, 2}, categorical(repmat(la + "-" + lb, height(J), 1)), J.animal, J.exp, 'VariableNames', {'value','group','animal','insertion'});
    ax = slotAxes(fig, 1 + m); axD(m) = ax;
    st = plotGroupSwarm(ax, D, anAll = anAll, nBoot = nBoot, seed = bootSeed, minAnimals = 1, minRec = 2, ylabel = '', clipPct = 99, shortLabels = true); ylabel(ax, meas{m, 3}, 'FontSize', fs.label);   % two-line label (fits the axes height)
    assert(abs(st.ciLo - rr.ciLo) < 1e-12 && abs(st.ciHi - rr.ciHi) < 1e-12, 'ReportSFig6: panel CI differs from the reported CI.');   % same bootstrap
    pPub = assertTest(rr, Tref(Tref.comparison == cmp & Tref.measure == meas{m, 1}, :), cmp + " " + meas{m, 1});   % numbers unchanged; published p
    yline(ax, 0, 'k:'); set(ax, 'XTickLabel', {''});              % no difference; no group label
    [pt, op] = formatPValue(pPub, 2 / nBoot); annotateP(ax, sprintf('p %s %s', op, pt), fs);   % p in the panel (was the title)
    fprintf('%s %s: n %d, %.3f [%.3f, %.3f] p %s %s\n', cmp, meas{m, 1}, rr.nUnits, rr.mean, rr.ciLo, rr.ciHi, op, pt);   % log
end
% fraction responsive per recording (paired lines); the paired difference is NOT drawn as its own panel
Fl = [table(frac.fracA, repmat(la, height(frac), 1), frac.animal, frac.exp, frac.nPresent, 'VariableNames', {'value','lvl','animal','insertion','n'}); ...
      table(frac.fracB, repmat(lb, height(frac), 1), frac.animal, frac.exp, frac.nPresent, 'VariableNames', {'value','lvl','animal','insertion','n'})];
Fl.group = categorical(Fl.lvl, [la lb]);                          % x order = A, B
ax4 = slotAxes(fig, 4);
plotGroupSwarm(ax4, Fl, level = "insertion", anAll = anAll, nBoot = 1e4, seed = bootSeed, minAnimals = 1, minRec = 2, connect = true, ylabel = 'Fraction responsive (per recording)', shortLabels = true);
rr = bootTest(frac.fracA - frac.fracB, frac.animal, frac.exp, anAll, nBoot, bootSeed);   % insertion-level difference (the test behind the panel)
pPub = assertTest(rr, Tref(Tref.comparison == cmp & Tref.measure == "fractionResponsive", :), cmp + " fraction");   % numbers unchanged; published p
chk = Fref(Fref.comparison == cmp, :); assert(height(chk) == height(frac) && max(abs(sort(chk.fracA) - sort(frac.fracA))) < 1e-9 && max(abs(sort(chk.fracB) - sort(frac.fracB))) < 1e-9, 'ReportSFig6: %s per-recording fractions differ from the csv.', cmp);   % numbers unchanged
[pt, op] = formatPValue(pPub, 2 / nBoot); annotateP(ax4, sprintf('p %s %s', op, pt), fs);   % p of the paired comparison
labelLevels(ax4, cmp, la, lb, fs);                                % level labels
fprintf('%s fraction: n %d rec, %.4f [%.4f, %.4f] p %s %s\n', cmp, rr.nUnits, rr.mean, rr.ciLo, rr.ciHi, op, pt);   % log
drawnow;
assert(all(abs(fig.Position(3:4) - [1250 380]) < 1), 'ReportSFig6: figure is not 1250 x 380 px.');   % paper size
fitSlots(fig, 0.14); addLevelIcons([ax1 ax4], cmp, la, lb, stim);                      % ball icons under the level labels, stimulus icon in the first panel
nm = ["z_per_level" "z_diff" "deltarate_diff" "fraction"];        % panel names
reportSplitFigure(fig, "sfig6_" + letters + "_" + tag + "_" + nm);   % one PNG per axes group
close(fig);                                                       % done
end

function labelLevels(ax, cmp, la, lb, fs)
% Replace the tick text of a two-level axes: speeds in px/s; luminance levels are drawn as balls by addLevelIcons (a blank line keeps the room).
if startsWith(cmp, "Speed")
    set(ax, 'XTickLabel', {'500', '125'}, 'TickLabelInterpreter', 'none'); xlabel(ax, 'Ball speed (px/s)', 'FontSize', fs.label);   % fast, slow
else
    set(ax, 'XTickLabel', {' ', ' '}); xlabel(ax, ' ', 'FontSize', fs.label);   % blank labels reserve the room under the axes for the ball icons
end
end

function addLevelIcons(axs, cmp, la, lb, stim)
% White / black ball icons under the two columns (luminance comparisons) and the stimulus icon in the upper left of the first axes.
if ~startsWith(cmp, "Speed")
    for ax = axs
        yl = ylim(ax); ylim(ax, yl); xlim(ax, xlim(ax));          % freeze limits
        lum = [1 0];                                              % white column first
        for k = 1:2, ballIcon(ax, k, yl(1) - 0.10 * diff(yl), lum(k)); end   % balls below the axis line
    end
end
xl1 = xlim(axs(1)); yl1 = ylim(axs(1)); xlim(axs(1), xl1); ylim(axs(1), yl1); stimIcon(axs(1), xl1(1) + 0.17 * diff(xl1), yl1(2), stim, sizeCm = 0.7, dyCm = -0.5);   % which stimulus (moving / static ball), top left inside the axes
end

function annotateN(ax, txt, fs)
% Short in-panel count (top left).
text(ax, 0.03, 0.86, txt, 'Units', 'normalized', 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontSize', fs.annot);   % below the stimulus icon
end

function annotateP(ax, txt, fs)
% Short in-panel p-value (top left).
text(ax, 0.03, 0.98, txt, 'Units', 'normalized', 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontSize', fs.annot);   % top left
end

function pPub = assertTest(rr, ref, what)
% The recomputed test must equal the published row (fail loudly); returns the published p, which the panel prints.
% The unit csv holds 15 significant digits (1/3 is not exact), so a replicate mean that is exactly 0 in the original run can differ by 1e-16
% and move p by up to ~0.005 (BW_SB delta rate 0.4783 vs 0.4809); n and mean are exact, the CI and p must agree within 1 % of the CI width / 0.01.
assert(height(ref) == 1, 'ReportSFig6: no unique published row for %s.', what);   % one row
assert(rr.nUnits == ref.nUnits && rr.nRec == ref.nRec && rr.nAnimals == ref.nAnimals && abs(rr.mean - ref.mean) < 1e-9, 'ReportSFig6: %s n or mean differs from SFig1_BallParam_tests.csv.', what);   % exact
tolCI = 0.01 * (abs(ref.ciHi - ref.ciLo) + 1e-3);                 % CI tolerance (1 % of its width)
assert(abs(rr.ciLo - ref.ciLo) < tolCI && abs(rr.ciHi - ref.ciHi) < tolCI && abs(rr.p - ref.p) < 0.01, 'ReportSFig6: %s differs from SFig1_BallParam_tests.csv (CI [%.4f, %.4f] vs [%.4f, %.4f], p %.5f vs %.5f).', what, rr.ciLo, rr.ciHi, ref.ciLo, ref.ciHi, rr.p, ref.p);   % numbers unchanged
if abs(rr.p - ref.p) > 1e-9, warning('ReportSFig6:csvPrecision', '%s: p %.5f recomputed vs %.5f published (csv precision); the published value is printed.', what, rr.p, ref.p); end   % explicit
pPub = ref.p;                                                     % published p
end

function ballIcon(ax, x, y, lum)
% Ball of luminance lum (0 black, 1 white) on a grey square (the grey visual field), unclipped (as SFig1_BallParameters.m).
hold(ax, 'on'); axis(ax, 'manual');                               % freeze the limits
plot(ax, x, y, 's', 'MarkerSize', 22, 'MarkerFaceColor', [0.5 0.5 0.5], 'MarkerEdgeColor', 'none', 'Clipping', 'off', 'HandleVisibility', 'off');   % grey screen
plot(ax, x, y, 'o', 'MarkerSize', 13, 'MarkerFaceColor', lum * [1 1 1], 'MarkerEdgeColor', lum * [1 1 1], 'Clipping', 'off', 'HandleVisibility', 'off');   % the ball
end

function [J, frac] = pairLevels(U, cmp, la, lb, alpha)
% Pair two levels per unit by key (exp, phyID); keep units present at both and responsive to either (copied from SFig1_BallParameters.m).
Ua = U(U.comparison == cmp & U.level == la, {'exp','animal','phyID','p','z','dRate','present'});   % level A
Ub = U(U.comparison == cmp & U.level == lb, {'exp','phyID','p','z','dRate','present'});            % level B
assert(height(Ua) == height(Ub) && height(Ua) > 0, 'ReportSFig6: %s levels have %d vs %d units.', cmp, height(Ua), height(Ub));
Ua = renamevars(Ua, {'p','z','dRate','present'}, {'pA','zA','dA','presA'});   % level-A names
Ub = renamevars(Ub, {'p','z','dRate','present'}, {'pB','zB','dB','presB'});   % level-B names
J = innerjoin(Ua, Ub, 'Keys', {'exp','phyID'});                   % pair by key, never by row position
assert(height(J) == height(Ua), 'ReportSFig6: %s pairing lost units.', cmp);   % every unit paired
pres = J.presA & J.presB;                                         % present during the block at both levels
[g, ex, an] = findgroups(J.exp(pres), J.animal(pres));            % insertions with present units
frac = table(ex, an, splitapply(@numel, J.pA(pres), g), splitapply(@(p) mean(p < alpha), J.pA(pres), g), ...
    splitapply(@(p) mean(p < alpha), J.pB(pres), g), 'VariableNames', {'exp','animal','nPresent','fracA','fracB'});   % 0-denominator insertions never appear
J = J(pres & (J.pA < alpha | J.pB < alpha), :);                   % responsive to either level
assert(~any(isnan([J.zA; J.zB; J.dA; J.dB])), 'ReportSFig6: %s has NaN z or delta rate in analysed units.', cmp);   % fail loudly
end

function r = bootTest(v, animal, exp, anAll, nBoot, seed)
% Hierarchical bootstrap of the mean (animal -> insertion -> observation): mean, 95% CI, two-tailed p (copied from SFig1_BallParameters.m).
v = v(:); assert(~any(isnan(v)), 'ReportSFig6: NaN values in a bootstrap.');   % never drop silently
[ok, ai] = ismember(string(animal), anAll); assert(all(ok), 'ReportSFig6: animal outside anAll.');   % animal index
rng(seed);                                                        % reproducible replicates
b = hierBootMatchFreq(v, nBoot, ai, double(exp));                 % (data, nrep, ANIMAL, INSERTION)
ci = prctile(b, [2.5 97.5]);                                      % 95% percentile CI
p = min(1, 2 * min(mean(b <= 0), mean(b >= 0)));                  % two-tailed p
r = table(numel(v), numel(unique(exp)), numel(unique(ai)), mean(v), ci(1), ci(2), p, ...
    'VariableNames', {'nUnits','nRec','nAnimals','mean','ciLo','ciHi','p'});
end

function ax = slotAxes(fig, k)
% Axes of slot k (1-4) of the four-slot figure; fitSlots sets the final box once the labels exist.
ax = axes(fig, 'Position', [(k - 1) / 4 + 0.07, 0.2, 0.15, 0.7], 'Tag', "slot" + k);   % provisional box in slot k
end

function fitSlots(fig, bottom)
% Let every axes fill its quarter of the figure (tick labels and axis label included) and share one baseline, as the other report drivers do.
drawnow; axs = findobj(fig, 'Type', 'axes', '-regexp', 'Tag', '^slot');   % the four panel axes
for ax = axs'
    k = sscanf(ax.Tag, 'slot%d'); ti = ax.TightInset;             % slot number, space needed by labels
    ax.Position = [(k - 1) / 4 + ti(1) + 0.005, bottom, 1 / 4 - ti(1) - ti(3) - 0.025, 1 - bottom - 0.02];   % fills the slot, leaves room below for the icons
end
drawnow;
end
