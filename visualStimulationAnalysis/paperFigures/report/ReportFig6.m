%% REPORT FIGURE 6 - direction tuning, Pogona, panels A-E (v7, 2026-12-03)
% Committee-report redraw into panels_v7 from the cached Figure 5 per-unit table (Fig5_directionTuning_units.mat, built by
% reportFig6Cache / Fig5_DirectionTuning.m). Panel calls follow Fig5_DirectionTuning.m and SFig5_Orientation.m. Nothing is written
% to Paper_figs. v7 rule (skill report-figure-panels): nothing is resized after drawing; every figure keeps the size of its paper
% script (pixels at the screen dpi), B and D share one size, one y-axis definition and one set of y limits.
% Run in the MATLAB desktop session: part = "check" | "A" | "B" | "CDE" | "all".

d = figureDesign();                                               % shared design
cleanup = onCleanup(@() reportStyle('off'));                      % always restore the paper defaults, even after an error
r = reportStyle();                                                % report constants + icon switch (set AFTER the cleanup object)
if ~exist("part", "var"), part = "all"; end                       % which part to run
fs = figStyle();                                                  % shared font sizes
dpiS = get(0, 'ScreenPixelsPerInch'); pxCm = @(w, h) [w h] / dpiS * 2.54;   % pixel size of a paper script's figure -> cm
stims = ["MB", "SDGm", "MBR"]; icn = ["MB", "MG", "MBR"];         % stimuli and their icon names (SDGm is drawn as MG)
nBoot = 10000;                                                    % bootstrap replicates (as the paper)
load(fullfile(d.paperFigs, 'Fig5_directionTuning_units.mat'), 'U');   % per-unit cache
assert(all(ismember({'DSIvsThr', 'OSIvsThr', 'nullDSI95'}, U.Properties.VariableNames)), 'ReportFig6: cache lacks DSIvsThr: run reportFig6Cache first.');   % new columns present
assert(~any(U.stim == "SDGm" & ~ismember(U.exp, d.expsSDG)), 'ReportFig6: SDGm units from recordings 1 / 8 in the cache.');   % gratings exclusion
A = U(U.responsive & U.present & ~isnan(U.DSI), :);               % analysable units, as Figure 5
tblDir = d.paperFigs;                                             % paper csv folder (read only)
anAll = unique(A.animal); cmap = animalColours(anAll);            % fixed colour per animal
vsAll = [A.DSIvsThr(ismember(A.stim, stims)); A.OSIvsThr(ismember(A.stim, stims))]; vsAll = vsAll(isfinite(vsAll));   % every plotted DSI / OSI value
yLimVs = [min(vsAll) max(vsAll)] + 0.05 * range(vsAll) * [-1 1];  % common y limits of B and D (data range + 5 %)

if part == "check" || part == "all"
%% Check: DSIvsThr > 0 against pDSI < 0.05 (and OSI)
for s = stims
    a = A(A.stim == s, :);                                        % this stimulus
    for idx = ["DSI", "OSI"]
        sel = a.("p" + idx) < 0.05; ab = a.(idx + "vsThr") > 0;   % permutation criterion vs threshold criterion
        dis = sel ~= ab;                                          % disagreeing units
        fprintf('%s %s: n=%d, p<0.05 %d, vsThr>0 %d, disagree %d (p-only %d, thr-only %d)\n', s, idx, height(a), sum(sel), sum(ab), sum(dis), sum(sel & ~ab), sum(~sel & ab));   % log
        if any(dis), disp(table(a.exp(dis), a.phyID(dis), a.("p" + idx)(dis), a.(idx + "vsThr")(dis), 'VariableNames', {'exp','phy','p','vsThr'})); end   % list ties
    end
end
end

if part == "A" || part == "all"
%% A: example unit (recording 74, phy 808): mean delta rate +- SEM per direction
ex1 = A(A.stim == "MB" & A.exp == 74 & A.phyID == 808, :);        % the unit (key match)
assert(height(ex1) == 1, 'ReportFig6: rec 74 phy 808 is not one analysable MB unit.');   % exactly one row
assert(abs(ex1.DSI - 0.83) < 0.005 && abs(ex1.prefTested) < 1e-6, 'ReportFig6: unit DSI %.3f / preferred tested direction %.2f rad differ from 0.83 / up.', ex1.DSI, ex1.prefTested);   % as the brief
vsEx = linearlyMovingBallAnalysis(loadNPclassFromTable(ex1.exp)); % 9x9 MB session
StEx = vsEx.StatisticsPerNeuron;                                  % cached grid statistics (errors if stale)
g = StEx.(sprintf('Speed%d', ex1.speed));                         % grid results at the unit's speed
ps = vsEx.dataObj.convertPhySorting2tIc(vsEx.spikeSortingFolder); % spike sorting
gid = ps.phy_ID(string(ps.label') == 'good');                     % good-unit phy IDs
assert(gid(ex1.unitIdx) == ex1.phyID, 'ReportFig6: unit ordering differs from the cache.');   % alignment
x = g.ObsDiff(:, ex1.cell, ex1.unitIdx) * 1000;                   % per-trial delta rate at the RF cell (spikes/s)
dr = g.trialDirections(:);                                        % trial directions (MB phi)
uD = unique(dr(~isnan(x)));                                       % directions crossing the cell
mR = nan(numel(uD), 1); sR = mR; nR = mR;                         % mean, SEM, n
for k = 1:numel(uD)
    xk = x(dr == uD(k) & ~isnan(x));                              % this direction's crossings
    mR(k) = mean(xk); sR(k) = std(xk) / sqrt(numel(xk)); nR(k) = numel(xk);   % mean, SEM, n
end
[okD, ia] = ismembertol(uD, ex1.dirs{1}, 1e-4);                   % cached column of each direction
assert(all(okD) && max(abs(mR - ex1.R{1}(ia)'), [], 'all') < 1e-6 && isequal(nR, ex1.nPerDir{1}(ia)'), 'ReportFig6: tuning curve differs from the cache.');   % same data as DSI
dNames = ["up" "up-left" "left" "down-left" "down" "down-right" "right" "up-right"];   % labels
di = mod(round(uD / (pi/4)), 8) + 1;                              % 45-degree label index
lab = cell(1, numel(uD)); for k = 1:numel(uD), lab{k} = char(dNames(di(k))); end   % tick label: direction word
fig = figure('Position', [100 100 410 380], 'Color', 'w'); ax = axes(fig); hold(ax, 'on');   % linear tile of the paper example figure (820 x 380 px, two tiles)
bar(ax, 1:numel(uD), mR, 0.6, 'FaceColor', [0.7 0.7 0.7], 'EdgeColor', 'none');   % mean delta rate
errorbar(ax, 1:numel(uD), mR, sR, 'k.', 'LineWidth', 1.2, 'CapSize', 6);   % SEM
yline(ax, 0, 'k:');                                               % baseline level
set(ax, 'XTick', 1:numel(uD), 'XTickLabel', lab, 'FontSize', fs.axes, 'Box', 'off'); xlim(ax, [0.4 numel(uD) + 0.6]);   % directions on the x axis
ylabel(ax, '\Delta rate (spikes/s)', 'FontSize', fs.label);       % measured quantity and unit
reportSavePanel(fig, "fig6_A_example_tuning", ExpectCm=pxCm(410, 380));   % export as drawn, size asserted (tile share of the paper example figure)
fprintf('A: DSI %.2f, n per direction %s, mean %s\n', ex1.DSI, mat2str(nR'), mat2str(round(mR', 1)));   % log
close(fig);                                                       % done
end

if part == "B" || part == "all"
%% B: DSI minus the unit's own shuffle 95th percentile (figure size of the paper DSI swarm, 570 x 380 px)
fig = figure('Position', [100 100 570 380], 'Color', 'w'); ax = axes(fig); hold(ax, 'on');   % paper DSI-swarm size
rsJ = RandStream('twister', 'Seed', 1);                           % private jitter stream (as the paper)
for k = 1:numel(stims)
    a = A(A.stim == stims(k), :); [~, ai] = ismember(a.animal, anAll);   % units, animal index
    sel = a.pDSI < 0.05;                                          % direction-selective units
    xj = k + 0.5 * (rand(rsJ, height(a), 1) - 0.5);               % one jitter per unit
    scatter(ax, xj(~sel), a.DSIvsThr(~sel), 14, cmap(ai(~sel), :), 'filled', 'MarkerFaceAlpha', 0.35, 'MarkerEdgeColor', 'none');   % not selective: faint
    scatter(ax, xj(sel), a.DSIvsThr(sel), 18, cmap(ai(sel), :), 'filled', 'MarkerEdgeColor', 'k');   % selective: filled, black edge
    fprintf('B %s: n=%d, selective (pDSI<0.05) %d, DSIvsThr>0 %d\n', stims(k), height(a), sum(sel), sum(a.DSIvsThr > 0));   % selective counts
end
yline(ax, 0, 'k--', 'LineWidth', 1);                              % own 95th percentile = p 0.05 threshold
anLeg = anAll(ismember(anAll, A.animal(ismember(A.stim, stims) & isfinite(A.DSIvsThr))));   % animals with a plotted point
hAn = gobjects(numel(anLeg), 1);                                  % animal legend
for k = 1:numel(anLeg), hAn(k) = plot(ax, NaN, NaN, 'o', 'MarkerFaceColor', animalColours(anLeg(k)), 'MarkerEdgeColor', 'none', 'DisplayName', anLeg(k)); end   % registry colours
set(ax, 'XTick', 1:3, 'XTickLabel', cellstr(icn), 'FontSize', fs.axes, 'Box', 'off'); xlim(ax, [0.5 3.9]); ylim(ax, yLimVs);   % icon names (replaced by icons), common y limits
text(ax, 3.88, 0.02, {'p = 0.05', 'threshold'}, 'FontSize', fs.annot, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom');   % line label
ylabel(ax, {'DSI relative to own', 'shuffle threshold'}, 'FontSize', fs.label);   % what the axis measures
lg = legend(ax, hAn, 'FontSize', fs.legend, 'Box', 'off', 'Location', 'eastoutside');   % animal colours
reportAnyIconTicks(ax, [2.4 1.3 2.3 0.3]);                        % icons, room right for the legend
lg.Units = 'centimeters'; lg.Position(1) = ax.Position(1) + ax.Position(3) + 0.1;   % legend just right of the axes
reportSavePanel(fig, "fig6_B_DSI_vs_threshold", ExpectCm=pxCm(570, 380));   % export as drawn
close(fig);                                                       % done
end

if part == "CDE" || part == "all"
%% C: fraction direction- and orientation-selective per insertion, bars from the SFig5 table (numbers unchanged; paper size 460 x 360 px)
fr = readtable(fullfile(tblDir, 'SFig5_fraction_orientation_selective.csv'), 'TextType', 'string');   % cached bootstrap results
assert(isequal(fr.nSel(fr.index == "DSI"), [225; 14; 7]) && isequal(fr.nUnits(fr.index == "DSI"), [470; 92; 67]), 'ReportFig6: DSI counts differ from 225/470, 14/92, 7/67.');   % numbers unchanged
for s = 1:3   % counts of the table against the cache
    assert(fr.nSel(fr.index == "DSI" & fr.stim == stims(s)) == sum(A.pDSI(A.stim == stims(s)) < 0.05) && fr.nSel(fr.index == "OSI" & fr.stim == stims(s)) == sum(A.pOSI(A.stim == stims(s)) < 0.05), 'ReportFig6: table counts differ from the cache.');   % hard check
end
fig = figure('Position', [100 100 460 360], 'Color', 'w'); ax = axes(fig); hold(ax, 'on');   % paper fraction-panel size
xo = [-0.19 0.19]; col = [0.45 0.45 0.45; 0.8 0.8 0.8]; nm = ["DSI", "OSI"]; ln = ["direction", "orientation"];   % bar offsets, colours, legend text
for j = 1:2
    q = fr(fr.index == nm(j), :); assert(isequal(q.stim, stims(:)), 'ReportFig6: stimulus order changed.');   % bars line up with the icons
    bar(ax, (1:3) + xo(j), q.frac, 0.34, 'FaceColor', col(j, :), 'EdgeColor', 'none', 'DisplayName', ln(j));   % fraction of selective units
    errorbar(ax, (1:3) + xo(j), q.frac, q.frac - q.ciLo, q.ciHi - q.frac, 'k.', 'LineWidth', 1, 'CapSize', 4, 'HandleVisibility', 'off');   % 95% CI
end
yline(ax, 0.05, 'r--', 'LineWidth', 1, 'DisplayName', '5% chance');   % 5% chance, named in the legend
set(ax, 'XTick', 1:3, 'XTickLabel', cellstr(icn), 'FontSize', fs.axes, 'Box', 'off'); xlim(ax, [0.4 3.6]); ylim(ax, [0 0.8]);   % axes
ylabel(ax, {'Fraction selective', '(per insertion)'}, 'FontSize', fs.label);   % unit of the fraction
legend(ax, 'FontSize', fs.legend, 'Box', 'off', 'Location', 'northeast');   % bar meaning
reportAnyIconTicks(ax, [2.4 1.3 0.2 0.3]);                        % icons
reportSavePanel(fig, "fig6_C_fraction_selective", ExpectCm=pxCm(460, 360));   % export as drawn
close(fig);                                                       % done

%% D: OSI relative to the unit's own shuffle 95th percentile (same definition, y limits, line label and size as B)
rng(0);                                                           % paper seed for the bootstrap check below
fig = figure('Position', [100 100 570 380], 'Color', 'w'); ax = axes(fig); hold(ax, 'on');   % same size as B (570 x 380 px)
rsJ = RandStream('twister', 'Seed', 1);                           % private jitter stream (as B)
sw = readtable(fullfile(tblDir, 'SFig5_OSIcorr_mean.csv'), 'TextType', 'string');   % reference numbers of the paper OSI panel
for k = 1:3
    a = A(A.stim == stims(k), :); [~, ai] = ismember(a.animal, anAll);   % units, animal index
    sel = a.pOSI < 0.05; xj = k + 0.5 * (rand(rsJ, height(a), 1) - 0.5);   % orientation-selective units, jitter
    scatter(ax, xj(~sel), a.OSIvsThr(~sel), 14, cmap(ai(~sel), :), 'filled', 'MarkerFaceAlpha', 0.35, 'MarkerEdgeColor', 'none');   % not selective: faint
    scatter(ax, xj(sel), a.OSIvsThr(sel), 18, cmap(ai(sel), :), 'filled', 'MarkerEdgeColor', 'k');   % selective (pOSI < 0.05): filled, black edge
    b = hierBootMatchFreq(a.OSIcorr, nBoot, double(categorical(a.animal)), a.exp);   % animal, then insertion (check only: not drawn)
    assert(abs(mean(a.OSIcorr) - sw.meanOSIcorr(k)) < 1e-9 && abs(prctile(b, 2.5) - sw.ciLo(k)) < 5e-4 && abs(prctile(b, 97.5) - sw.ciHi(k)) < 5e-4, 'ReportFig6: OSI mean / CI of %s differ from SFig5_OSIcorr_mean.csv.', stims(k));   % numbers unchanged
    fprintf('D %s: n=%d, selective (pOSI<0.05) %d, OSIvsThr>0 %d\n', stims(k), height(a), sum(sel), sum(a.OSIvsThr > 0));   % selective counts
end
yline(ax, 0, 'k--', 'LineWidth', 1);                              % own 95th percentile = p 0.05 threshold (as B)
anLegD = anAll(ismember(anAll, A.animal(ismember(A.stim, stims) & isfinite(A.OSIvsThr))));   % animals with a plotted point
hAn = gobjects(numel(anLegD), 1);                                 % animal legend
for k = 1:numel(anLegD), hAn(k) = plot(ax, NaN, NaN, 'o', 'MarkerFaceColor', animalColours(anLegD(k)), 'MarkerEdgeColor', 'none', 'DisplayName', anLegD(k)); end   % registry colours
set(ax, 'XTick', 1:3, 'XTickLabel', cellstr(icn), 'FontSize', fs.axes, 'Box', 'off'); xlim(ax, [0.5 3.9]); ylim(ax, yLimVs);   % same limits as B
text(ax, 3.88, 0.02, {'p = 0.05', 'threshold'}, 'FontSize', fs.annot, 'HorizontalAlignment', 'right', 'VerticalAlignment', 'bottom');   % line label as in B
ylabel(ax, {'OSI relative to own', 'shuffle threshold'}, 'FontSize', fs.label);   % same wording as B
lg = legend(ax, hAn, 'FontSize', fs.legend, 'Box', 'off', 'Location', 'eastoutside');   % animal colours
reportAnyIconTicks(ax, [2.4 1.3 2.3 0.3]);                        % icons, same margins as B
lg.Units = 'centimeters'; lg.Position(1) = ax.Position(1) + ax.Position(3) + 0.1;   % legend just right of the axes
reportSavePanel(fig, "fig6_D_OSI_vs_threshold", ExpectCm=pxCm(570, 380));   % export as drawn (same size as B)
close(fig);                                                       % done

%% E: selectivity class per stimulus (fractions of units; paper size 520 x 360 px)
C = readtable(fullfile(tblDir, 'SFig5_DS_OS_classes.csv'), 'TextType', 'string');   % class counts
assert(isequal(C.dirOnly, [170; 9; 7]) && isequal(C.axisOnly(2), 37) && isequal(C.nUnits, [470; 92; 67]), 'ReportFig6: class counts differ from the paper table.');   % numbers unchanged
for s = 1:3   % table against the cache
    a = A(A.stim == stims(s), :); ds = a.pDSI < 0.05; os = a.pOSI < 0.05;   % selectivity flags
    assert(isequal([sum(ds & ~os) sum(ds & os) sum(~ds & os) sum(~ds & ~os)], C{s, 3:6}), 'ReportFig6: class counts of %s differ from the cache.', stims(s));   % hard check
end
cls = ["direction only", "direction and axis", "axis only", "neither"];   % class names
fig = figure('Position', [100 100 520 360], 'Color', 'w'); ax = axes(fig); hold(ax, 'on');   % paper class-panel size
hb = bar(ax, C{:, 3:6} ./ C.nUnits, 0.6, 'stacked'); colB = [0.20 0.35 0.65; 0.55 0.65 0.85; 0.85 0.55 0.25; 0.88 0.88 0.88];   % fractions per class
for j = 1:4, hb(j).FaceColor = colB(j, :); hb(j).DisplayName = cls(j); end   % class colours
set(ax, 'XTick', 1:3, 'XTickLabel', cellstr(icn), 'FontSize', fs.axes, 'Box', 'off'); xlim(ax, [0.4 3.6]); ylim(ax, [0 1]);   % axes
ylabel(ax, 'Fraction of units', 'FontSize', fs.label);            % unit of the bars
lg = legend(ax, 'FontSize', fs.legend, 'Box', 'off', 'Location', 'eastoutside');   % class legend right of the axes (as the paper)
reportAnyIconTicks(ax, [2.4 1.3 4.9 0.3]);                        % icons; room right for the legend (longest label: direction and axis)
lg.Units = 'centimeters'; lg.Position(1) = ax.Position(1) + ax.Position(3) + 0.1;   % legend just right of the axes
reportSavePanel(fig, "fig6_E_selectivity_classes", ExpectCm=pxCm(520, 360));   % export as drawn
close(fig);                                                       % done
end
