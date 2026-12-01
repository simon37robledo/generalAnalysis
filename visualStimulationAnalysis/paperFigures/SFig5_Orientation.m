%% SUPPLEMENTARY FIGURE 5 — Orientation selectivity (OSI): moving ball (MB), drifting grating (SDGm), moving bar (MBR)
% Reads the Figure 5 per-unit cache (Fig5_DirectionTuning.m builds it with directionTuningUnits):
% same units (responsive AND present, per stimulus), same windows and tuning curves as Figure 5.
% OSI = |sum R e^{2i theta}| / sum R (Ringach et al. 2002; Mazurek et al. 2014), negatives clamped to 0;
% pOSI = direction-label permutation test (same statistic in the null); OSIcorr = OSI minus its
% shuffled-label mean (0 = chance). Cross-animal statistics: hierBootMatchFreq (data, nrep, ANIMAL,
% INSERTION) on per-insertion fractions, one-tailed against the 5% chance level, and leave-one-animal-out.
% Reading (flagged on the slides): with the 4 tested directions, "orientation" is the AXIS of motion
% (vertical vs horizontal; the ball has no shape orientation), and a unit that responds to ONE direction
% only also reaches OSI = 1. Only "orientation-selective without direction selectivity" (pOSI < 0.05,
% pDSI >= 0.05) shows a preference for an axis regardless of its direction.

d = figureDesign();                                               % shared design
fs = figStyle();                                                  % shared font sizes (2026-11-30 talk feedback: text too small)
paperFigPrefix('sfig5');                                          % saved panels are named sfig5_<panel>
stims   = ["MB", "SDGm", "MBR"];                                  % compared stimuli (Figure 5 order)
stimLab = replace(stims, "SDGm", "MG");                           % names shown on the panels
cacheF  = fullfile(d.paperFigs, 'Fig5_directionTuning_units.mat'); % Figure 5 per-unit table
nBoot   = 10000;                                                  % bootstrap replicates (as Figure 5)

load(cacheF, 'U');                                                % per-unit table
assert(all(ismember({'OSIcorr', 'pOSI', 'pDSI'}, U.Properties.VariableNames)), ...
    'SFig5: the Figure 5 cache has no OSIcorr: rebuild it (Fig5_DirectionTuning.m, first section).');   % stale cache
assert(~any(U.stim == "SDGm" & ~ismember(U.exp, d.expsSDG)), 'SFig5: SDGm units from recordings outside d.expsSDG.');   % as Figure 5
A = U(U.responsive & U.present & ~isnan(U.DSI), :);               % analysable units (identical to Figure 5)

%% Fraction selective per insertion vs 5% chance (OSI; DSI recomputed with the same code as a check)
rng(0);                                                           % Figure 5 seed for this section
fr = table();                                                     % one row per stimulus x index
for idx = ["DSI", "OSI"]                                          % DSI first: same random stream as Figure 5, so its rows must match Fig5 exactly
    for s = stims
        a = A(A.stim == s, :);                                    % this stimulus
        [g, ex, an] = findgroups(a.exp, a.animal);                % insertions
        pcol = a.("p" + idx);                                     % per-unit permutation p
        f = splitapply(@(p) mean(p < 0.05), pcol, g);             % fraction selective per insertion
        b = hierBootMatchFreq(f, nBoot, double(categorical(an)), ex);   % animal, then insertion
        fr = [fr; table(s, idx, height(a), sum(pcol < 0.05), numel(unique(an)), mean(b), prctile(b, 2.5), prctile(b, 97.5), ...
            mean(b <= 0.05), 'VariableNames', {'stim','index','nUnits','nSel','nAnimals','frac','ciLo','ciHi','pVsChance'})];   %#ok<AGROW>
    end
end
disp(fr);
f5 = readtable(fullfile(d.paperFigs, 'Fig5_fraction_direction_selective.csv'), 'TextType', 'string');   % Figure 5 numbers
rD = fr(fr.index == "DSI", :);                                    % recomputed DSI rows
assert(isequal(rD.nSel, f5.nDS) && max(abs(rD.frac - f5.fracDS)) < 1e-12, ...
    'SFig5: DSI fractions differ from Figure 5: the shared code path or the cache changed.');   % hard check of the shared path
writetable(fr, fullfile(d.paperFigs, 'SFig5_fraction_orientation_selective.csv'));   % OSI rows + DSI rows (check vs Figure 5)

fig = figure('Position', [100 100 460 360]); hold on;
xo = [-0.17 0.17]; col = [0.45 0.45 0.45; 0.8 0.8 0.8];            % DSI bar left (dark), OSI bar right (light)
idxNames = ["DSI", "OSI"]; legNames = ["direction (DSI)", "orientation (OSI)"];   % index and legend label per bar set
for j = 1:2
    r = fr(fr.index == idxNames(j), :);                           % rows of this index, stimulus order
    assert(isequal(r.stim, stims(:)), 'SFig5: stimulus order changed.');   % bars must line up with the tick labels
    bar((1:numel(stims)) + xo(j), r.frac, 0.32, 'FaceColor', col(j, :), 'DisplayName', legNames(j));
    errorbar((1:numel(stims)) + xo(j), r.frac, r.frac - r.ciLo, r.ciHi - r.frac, 'k.', 'LineWidth', 1.2, 'HandleVisibility', 'off');
end
yline(0.05, 'r--', 'chance', 'FontSize', fs.annot, 'HandleVisibility', 'off');          % expected under H0
set(gca, 'XTick', 1:numel(stims), 'XTickLabel', stimLab, 'FontSize', fs.axes); ylabel('Fraction selective (per insertion)', 'FontSize', fs.label);   % shared axes / label sizes
if fs.stimIcons                                                   % stimulus icons instead of the MB / MG / MBR tick text (switch off by default)
    axI = gca; drawnow; axI.Position([2 4]) = [0.2 0.72]; drawnow;   % settle the layout, then leave a bottom margin for the icons
    stimIconTicks(axI, stims, ticks=1:numel(stims));              % icons under the three columns (SDGm is drawn as MG)
end
legend('Location', 'northeast', 'Box', 'off', 'FontSize', fs.legend);   % shared legend size; panel title removed (2026-11-30 talk feedback: the slide caption carries the message)
exportgraphics(fig, fullfile(d.paperFigs, [paperFigPrefix() 'Selective_fraction_DSI_OSI.jpg']), 'Resolution', 300);

%% OSI above chance per unit (animal-coloured), bootstrap mean and 95% CI (as the Figure 5 DSI swarm)
rng(0);
fig = figure('Position', [100 100 570 380]); hold on;
anAll = unique(A.animal); cmap = animalColours(anAll);            % fixed colour per animal
sw = table();                                                     % numbers behind the panel
rsJ = RandStream('twister', 'Seed', 1);                           % private jitter stream: the global RNG (bootstraps below) is left untouched
for k = 1:numel(stims)
    a = A(A.stim == stims(k), :);
    [~, ai] = ismember(a.animal, anAll);
    sel = a.pOSI < 0.05;                                          % orientation-selective units
    xj = k + 0.5 * (rand(rsJ, height(a), 1) - 0.5);               % ONE x jitter per unit (width 0.5), shared by selective and non-selective units so they intermix
    scatter(xj(~sel), a.OSIcorr(~sel), 14, cmap(ai(~sel), :), 'filled', 'MarkerFaceAlpha', 0.35, 'MarkerEdgeColor', 'none');   % not selective: faint, no edge
    scatter(xj(sel), a.OSIcorr(sel), 18, cmap(ai(sel), :), 'filled', 'MarkerEdgeColor', 'k');       % selective: filled with a black edge
    b = hierBootMatchFreq(a.OSIcorr, nBoot, double(categorical(a.animal)), a.exp);   % animal, then insertion
    errorbar(k, mean(b), mean(b) - prctile(b, 2.5), prctile(b, 97.5) - mean(b), 'k', 'LineWidth', 1.5, 'CapSize', 8);
    sw = [sw; table(stims(k), height(a), mean(a.OSIcorr), prctile(b, 2.5), prctile(b, 97.5), 2 * min(mean(b <= 0), mean(b >= 0)), ...
        'VariableNames', {'stim','nUnits','meanOSIcorr','ciLo','ciHi','pTwoTailed'})];   %#ok<AGROW>
end
yline(0, 'k:');                                                   % chance level
anLeg = anAll(ismember(anAll, A.animal(ismember(A.stim, stims) & isfinite(A.OSIcorr))));   % legend: only animals with a plotted point in this panel
hAn = gobjects(numel(anLeg), 1);                                  % animal legend
for k = 1:numel(anLeg), hAn(k) = plot(NaN, NaN, 'o', 'MarkerFaceColor', animalColours(anLeg(k)), 'MarkerEdgeColor', 'none', 'DisplayName', anLeg(k)); end   % registry colour per animal present
legend(hAn, 'Location', 'eastoutside', 'FontSize', fs.legend, 'Box', 'off');   % shared legend size
set(gca, 'XTick', 1:numel(stims), 'XTickLabel', stimLab, 'FontSize', fs.axes); ylabel('OSI - chance OSI', 'FontSize', fs.label);   % shared axes / label sizes
if fs.stimIcons                                                   % stimulus icons instead of the MB / MG / MBR tick text (switch off by default)
    axI = gca; drawnow; axI.Position([2 4]) = [0.2 0.72]; drawnow;   % settle the layout, then leave a bottom margin for the icons
    stimIconTicks(axI, stims, ticks=1:numel(stims));              % icons under the three columns (SDGm is drawn as MG)
end
% Panel title removed (2026-11-30 talk feedback: the slide caption carries the message and the black-outline rule).
exportgraphics(fig, fullfile(d.paperFigs, [paperFigPrefix() 'OSI_swarm.jpg']), 'Resolution', 300);
disp(sw); writetable(sw, fullfile(d.paperFigs, 'SFig5_OSIcorr_mean.csv'));

%% Direction- vs orientation-selective classes per stimulus (descriptive)
cls = ["direction only", "direction and axis", "axis only", "neither"];   % class names (axis = orientation)
C = table();
for s = stims
    a = A(A.stim == s, :);
    ds = a.pDSI < 0.05; os = a.pOSI < 0.05;                       % per-unit selectivity
    n = [sum(ds & ~os), sum(ds & os), sum(~ds & os), sum(~ds & ~os)];   % class counts
    assert(sum(n) == height(a), 'SFig5: classes do not cover every unit.');   % hard check
    C = [C; table(s, height(a), n(1), n(2), n(3), n(4), 'VariableNames', {'stim','nUnits','dirOnly','dirAndAxis','axisOnly','neither'})];   %#ok<AGROW>
end
disp(C); writetable(C, fullfile(d.paperFigs, 'SFig5_DS_OS_classes.csv'));
fig = figure('Position', [100 100 520 360]);
F = C{:, 3:6} ./ C.nUnits;                                        % fractions per class
hb = bar(F, 0.6, 'stacked'); colB = [0.20 0.35 0.65; 0.55 0.65 0.85; 0.85 0.55 0.25; 0.88 0.88 0.88];
for j = 1:4, hb(j).FaceColor = colB(j, :); hb(j).DisplayName = cls(j); end
% (class counts inside the bars removed 2026-11-30: they are in SFig5_DS_OS_classes.csv)
set(gca, 'XTick', 1:numel(stims), 'XTickLabel', stimLab, 'FontSize', fs.axes);   % tick labels without the n second line (2026-11-30 talk feedback; counts are printed in the table)
ylabel('Fraction of units', 'FontSize', fs.label); ylim([0 1]);   % shared label size
legend('Location', 'eastoutside', 'Box', 'off', 'FontSize', fs.legend);   % shared legend size; panel title removed (2026-11-30 talk feedback: the caption carries it)
if fs.stimIcons                                                   % stimulus icons instead of the MB / MG / MBR tick text (switch off by default)
    axI = gca; drawnow; axI.Position([2 4]) = [0.2 0.72]; drawnow;   % settle the layout, then leave a bottom margin for the icons
    stimIconTicks(axI, stims, ticks=1:numel(stims));              % icons under the three columns (SDGm is drawn as MG)
end
exportgraphics(fig, fullfile(d.paperFigs, [paperFigPrefix() 'DS_OS_classes.jpg']), 'Resolution', 300);

%% Leave-one-animal-out: fraction orientation-selective
rng(0);
lo = table();
for s = stims
    a = A(A.stim == s, :); anS = unique(a.animal);
    for k = 1:numel(anS)
        b0 = a(a.animal ~= anS(k), :);                            % drop one animal
        if numel(unique(b0.animal)) < 2, continue, end
        [g, ex, an] = findgroups(b0.exp, b0.animal);
        f = splitapply(@(p) mean(p < 0.05), b0.pOSI, g);
        b = hierBootMatchFreq(f, nBoot, double(categorical(an)), ex);
        lo = [lo; table(s, anS(k), mean(b), prctile(b, 2.5), prctile(b, 97.5), mean(b <= 0.05), ...
            'VariableNames', {'stim','dropped','fracOS','ciLo','ciHi','pVsChance'})];   %#ok<AGROW>
    end
end
disp(lo); writetable(lo, fullfile(d.paperFigs, 'SFig5_LeaveOneAnimalOut_fractionOS.csv'));
