%% FIGURE 6 — Does a unit's depth (Z) relate to its responses?
% Atlas version (2026-11-19): the four animals with a brain-clearing atlas alignment
% (PV97, PV132, PV140, PV233; d.expsAtlas). Depth = um below the brain-entry surface along
% the unit's shank (getUnitAtlasPositions, atlas channel tables), replacing the manipulator
% coor_Z depth of the 8-animal version (OldVersions/Fig6_Depth_coorZ.m, supplementary sfig6_).
% Units outside the brain-scan mask have no depth (NaN): omitted from the depth panels and
% tests, counted in the panel subtitle. The animal subset follows from atlas availability, not
% from any response criterion. The tests rank depth within each recording (the "insertion"
% of depthCorrTest): pooling the recordings of one penetration would let state or time
% differences between recordings pose as depth effects.
% Test (depthCorrTest): within-insertion rank correlation between depth and a
% measure; p from depths permuted within insertions; 95% CI from a hierarchical
% bootstrap (animal -> insertion -> unit). Benjamini-Hochberg across all tests;
% leave-one-animal-out for tests that survive.

d = figureDesign();                                               % shared design
paperFigPrefix('fig6');                                           % saved panels are named fig6_<panel>
depthSource = "atlas";                                            % brain-clearing atlas depth (coor_Z version: OldVersions/Fig6_Depth_coorZ.m)
stims = ["MB", "RG", "SDGm", "SDGs", "MBR"];                      % stimuli in the paper
plotLab = @(s) replace(replace(replace(s, "RG", "SB"), "SDGm", "MG"), "SDGs", "SG");   % names shown on the panels (as in the other figures)
cacheF = fullfile(d.paperFigs, 'Fig6_atlas_units.mat');           % per-unit table (cache)

%% Depths and per-unit measures (slow: cached)
D = getUnitAtlasPositions(d.expsAtlas, tableDir=d.atlasDir);      % atlas depth, region and position per good unit
D.depthUm = D.depthAtlasUm;                                       % name used by the tests and panels below
D.depthValid = ~isnan(D.depthUm);                                 % false for units outside the brain-scan mask
M = table();
for ex = d.expsAtlas
    fprintf('Fig6: loading recording %d (%s)\n', ex, datestr(now, 'HH:MM:SS'));   % progress (the loop is slow)
    NP = loadNPclassFromTable(ex);                                % recording
    for s = stims
        if ismember(s, ["SDGm", "SDGs"]) && ~ismember(ex, d.expsSDG), continue, end   % recordings 1, 8: grating protocol excluded
        m = unitStimMeasures(NP, s);                              % empty if the stimulus was not recorded
        if isempty(m), continue, end
        m.exp = repmat(ex, height(m), 1);                         % recording / insertion ID
        M = [M; m];                                               %#ok<AGROW>
    end
end
nM = height(M);                                                   % rows before pairing with depths
M = innerjoin(M, D(:, {'exp','phyID','animal','depthUm','depthValid','penID','region','regionId','regionKnown', ...
    'atlasX_um','atlasY_um','atlasZ_um'}), 'Keys', {'exp','phyID'});   % pair by key, never by row
assert(height(M) == nM, 'Fig6: %d units have no atlas row (join dropped them).', nM - height(M));   % innerjoin drops unmatched rows silently
nNoDepth = height(unique(M(~M.depthValid, {'exp','phyID'})));     % units (not unit x stimulus rows) without an atlas depth
if nNoDepth > 0                                                   % explicit warning
    warning('Fig6:noDepth', '%d units have no atlas depth (outside the scan mask): omitted from depth tests and panels.', nNoDepth);
end
save(cacheF, 'M', 'D', 'depthSource');

%% Tests
load(cacheF, 'M', 'D', 'depthSource');
nOld = height(M);                                                 % rows in the cache
M = M(~(ismember(M.stim, ["SDGm", "SDGs"]) & ~ismember(M.exp, d.expsSDG)), :);   % gratings only from d.expsSDG (cache may predate it)
fprintf('Fig6: %d grating rows of recordings 1, 8 dropped.\n', nOld - height(M));   % report what was removed
rng(1);                                                          % reproducible permutation p-values and bootstrap CIs
tests = table();                                                  % one row per test
for s = stims
    a = M(M.stim == s & M.present, :);                            % units present during this stimulus
    tests = runTest(tests, plotLab(s) + ": responsive (yes/no)", a, double(a.responsive));   % test names use the paper labels (SB, MG, SG), not the internal codes
    r = a(a.responsive, :);                                       % responsive units
    tests = runTest(tests, plotLab(s) + ": z", r, r.z);
    tests = runTest(tests, plotLab(s) + ": delta rate", r, r.dRate);
end
% MB vs SB preference: units present in both blocks, responsive to either (as Figure 1)
mb = M(M.stim == "MB", {'exp','phyID','animal','depthUm','depthValid','z','responsive','present'});
rg = M(M.stim == "RG", {'exp','phyID','z','responsive','present'});
rg.Properties.VariableNames(3:5) = {'zRG','respRG','presRG'};     % explicit names (no join suffixes)
J = innerjoin(mb, rg, 'Keys', {'exp','phyID'});
J = J(J.present & J.presRG & (J.responsive | J.respRG), :);       % OR-set, present in both
tests = runTest(tests, "MB - SB z (OR-set)", J, J.z - J.zRG);
% Direction selectivity (Figure 5 per-unit table)
L5 = load(fullfile(d.paperFigs, 'Fig5_directionTuning_units.mat'), 'U');
u5 = L5.U(L5.U.stim == "MB" & L5.U.responsive & L5.U.present & ~isnan(L5.U.DSIcorr), {'exp','phyID','DSIcorr','pDSI'});
u5 = innerjoin(u5, D(:, {'exp','phyID','animal','depthUm'}), 'Keys', {'exp','phyID'});   % keeps only the atlas animals (the Fig 5 table has all animals)
tests = runTest(tests, "MB: DSI above chance", u5, u5.DSIcorr);
tests = runTest(tests, "MB: direction-selective (yes/no)", u5, double(u5.pDSI < 0.05));
% Spatial tuning index and stripe RFs (Figure 2 table)
L2 = load('W:\Large_scale_mapping_NP\lizards\Combined_lizard_analysis\Ex_40-97_SpatialTuningIndex_linearlyMovingBall-rectGrid_RF_prefDir_allResp_splitHalf_presence.mat', 'tbl', 'stripeMBRatioThr');   % Figure 2 table and its MB stripe calibration
assert(isfield(L2, 'stripeMBRatioThr') && abs(L2.stripeMBRatioThr - figureDesign().stripeMBRatioThr) < 1e-12, ...
    'Figure 2 cache has MB stripes without the empirical threshold (before 2026-11-29): rerun Fig2_SpatialTuning first.');   % calibrated MB stripes only (fail loudly)
t2 = L2.tbl(L2.tbl.onOff == 1 & L2.tbl.sizeIdx == 1 & L2.tbl.lumValue == 255, :);   % white only (errors on a pre-fix cache)
t2.exp = str2double(string(t2.experimentNum));                   % numeric recording ID (categorical -> value)
for st = ["linearlyMovingBall", "rectGrid"]
    a = innerjoin(t2(t2.stimulus == st, {'exp','phyID','L_amplitude_diff','isStripe'}), ...
        D(:, {'exp','phyID','animal','depthUm'}), 'Keys', {'exp','phyID'});   % keeps only the atlas animals (the Fig 2 table has all animals)
    lab = "MB"; if st == "rectGrid", lab = "SB"; end
    tests = runTest(tests, lab + ": spatial tuning index", a, a.L_amplitude_diff);
    tests = runTest(tests, lab + ": stripe RF (yes/no)", a, double(a.isStripe));
end
% Benjamini-Hochberg across the family of depth tests
ok = ~isnan(tests.p);
q = nan(height(tests), 1); q(ok) = bhAdjust(tests.p(ok));
tests.qBH = q;
disp(tests);
writetable(tests, fullfile(d.paperFigs, 'Fig6_depth_tests.csv'));

%% Leave-one-animal-out for tests surviving BH (q < 0.05)
% (rerun by hand for the surviving rows: drop each animal and call depthCorrTest)

%% Shared plotting settings
% Depth panels show units with an atlas depth (depthValid); units outside the brain-scan mask are
% omitted and counted in the subtitle. The tests above also use only units with a depth.
anAll = unique(M.animal);                                         % animals, fixed order for every panel
cmap = animalColours(anAll);                                      % fixed colour per animal, as in every other figure
nMiss = height(unique(M(~M.depthValid, {'exp','phyID'})));        % units without atlas depth
exclNote = "";                                                    % subtitle note on omitted units
if nMiss > 0, exclNote = sprintf('%d units without atlas depth not shown', nMiss); end
binW = 500;                                                       % depth bin (um): atlas depth is per shank; 500 um keeps >= 10 units in most bins (n printed on the bars)
depthLim = [min(0, floor(min(M.depthUm(M.depthValid)) / binW) * binW), ...
    ceil(max(M.depthUm(M.depthValid)) / binW) * binW];            % common depth axis for every panel (um); atlas depth can be < 0 (above the entry surface)

%% Panels: z vs depth per stimulus (responsive units), animal-colored
fig = figure('Position', [100 100 1300 340]); tl = tiledlayout(1, numel(stims), 'TileSpacing', 'compact');
for s = stims
    nexttile(tl); hold on;
    r = M(M.stim == s & M.present & M.responsive & M.depthValid, :); [~, ai] = ismember(r.animal, anAll);   % plotted units
    scatter(r.z, r.depthUm, 12, cmap(ai, :), 'filled', 'MarkerFaceAlpha', 0.6);
    set(gca, 'YDir', 'reverse'); ylim(depthLim); xlabel('z-score'); ylabel('Atlas depth below surface (\mum)');
    row = tests(tests.name == plotLab(s) + ": z", :);             % test on all units (ranks within insertion)
    stimTitle(gca, plotLab(s));                                   % stimulus name or icon (stats below, so tiles do not overlap)
    if ~isempty(row) && ~isnan(row.rho)
        subtitle(sprintf('\\rho_w = %.2f [%.2f, %.2f]\np = %.3g', row.rho, row.ciLo, row.ciHi, row.p), 'FontSize', figStyle().small);
    else
        subtitle('too few units', 'FontSize', figStyle().small);
    end
end
subtitle(tl, exclNote);                                           % note on excluded animals
animalLegend(nexttile(tl, numel(stims)), anAll, cmap);            % legend in the last tile
placeStimIcons(fig);                                              % stimulus icons above the panels (layout is final)
exportgraphics(fig, fullfile(d.paperFigs, [paperFigPrefix() 'z_vs_depth.jpg']), 'Resolution', 300);

%% Panels: per-insertion rank correlation of z with depth (MB, SB) — what the test pools
% One dot per insertion (Spearman rho of depth vs z, responsive units, >= 3 units), size ~ n.
% Line and band: pooled rho_w and its 95% CI. Valid for every insertion (no surface reference).
fig = figure('Position', [100 100 800 420]); tl = tiledlayout(1, 2, 'TileSpacing', 'compact');
for s = ["MB", "RG"]
    nexttile(tl); hold on;
    r = M(M.stim == s & M.present & M.responsive, :);             % responsive units, all insertions
    [g, ins, an] = findgroups(r.exp, r.animal);                   % insertion groups
    nI = accumarray(g, 1);                                        % units per insertion
    rhoI = splitapply(@(dd, zz) corr(dd, zz, 'Type', 'Spearman'), r.depthUm, r.z, g);   % per-insertion rank correlation
    keep = nI >= 3 & ~isnan(rhoI);                                % insertions the test uses
    [~, o] = sortrows([double(categorical(an(keep), anAll)), ins(keep)]);   % order by animal, then insertion
    rk = rhoI(keep); nk = nI(keep); ak = an(keep); ik = ins(keep);
    rk = rk(o); nk = nk(o); ak = ak(o); ik = ik(o);               % sorted
    [~, ai] = ismember(ak, anAll);                                % animal colours
    row = tests(tests.name == plotLab(s) + ": z", :);             % pooled test
    if ~isempty(row) && ~isnan(row.rho)
        patch([row.ciLo row.ciHi row.ciHi row.ciLo], [0.5 0.5 numel(rk)+0.5 numel(rk)+0.5], [0.85 0.85 0.85], ...
            'EdgeColor', 'none', 'HandleVisibility', 'off');      % 95% CI of rho_w
        xline(row.rho, 'k-', 'LineWidth', 1.5, 'HandleVisibility', 'off');   % pooled rho_w
    end
    xline(0, 'k:', 'HandleVisibility', 'off');                    % no association
    scatter(rk, 1:numel(rk), 12 + 6 * nk, cmap(ai, :), 'filled', 'MarkerFaceAlpha', 0.8, 'HandleVisibility', 'off');
    yticks(1:numel(rk)); yticklabels(compose('exp %d (n=%d)', ik, nk)); set(gca, 'YDir', 'reverse', 'FontSize', 7);
    xlim([-1 1]); ylim([0.5 numel(rk) + 0.5]); xlabel('Spearman \rho (depth vs z)');
    lab = s; if s == "RG", lab = "SB"; end                        % paper label
    if ~isempty(row) && ~isnan(row.rho)
        title(sprintf('%s: \\rho_w = %.2f [%.2f, %.2f], p = %.3g', lab, row.rho, row.ciLo, row.ciHi, row.p));
    else
        title(lab + ": too few units");
    end
end
animalLegend(nexttile(tl, 2), anAll, cmap);                       % legend
exportgraphics(fig, fullfile(d.paperFigs, [paperFigPrefix() 'z_depth_rho_per_insertion.jpg']), 'Resolution', 300);

%% Panel: MB - SB z vs depth (units present in both, responsive to either)
fig = figure('Position', [100 100 460 420]); hold on;
Jv = J(J.depthValid, :); [~, ai] = ismember(Jv.animal, anAll);    % plotted units (valid depth axis)
xline(0, 'k:', 'HandleVisibility', 'off');                        % no preference
scatter(Jv.z - Jv.zRG, Jv.depthUm, 14, cmap(ai, :), 'filled', 'MarkerFaceAlpha', 0.6, 'HandleVisibility', 'off');
set(gca, 'YDir', 'reverse'); ylim(depthLim); xlabel('z_{MB} - z_{SB}'); ylabel('Atlas depth below surface (\mum)');
row = tests(tests.name == "MB - SB z (OR-set)", :);               % test on all units
if ~isempty(row) && ~isnan(row.rho)
    title(sprintf('MB - SB: \\rho_w = %.2f [%.2f, %.2f], p = %.3g', row.rho, row.ciLo, row.ciHi, row.p));
end
subtitle({sprintf('%d units plotted (test: %d)', height(Jv), row.n), char(exclNote)}, 'FontSize', figStyle().small);   % counts and exclusions, two lines
animalLegend(gca, anAll, cmap);                                   % legend
exportgraphics(fig, fullfile(d.paperFigs, [paperFigPrefix() 'MBminusSB_z_vs_depth.jpg']), 'Resolution', 300);

%% Panels: fraction responsive by depth (500 um bins), one dot per recording x bin
% Each dot = the fraction responsive of one recording in one depth bin (>= 5 units); thin lines join the bins of one
% recording, so a recording's own trend is visible. Bar = mean over recording-bin dots, grey band = 95% hierarchical
% bootstrap CI (animal -> recording), drawn only for bins with >= 2 animals and >= 3 recordings (plotGroupSwarm).
% The old pooled bars mixed recordings: the deepest MB bin was 21 units of ONE recording.
fig = figure('Position', [100 100 1500 380]); tl = tiledlayout(1, numel(stims), 'TileSpacing', 'compact');
v = M(M.depthValid, :);                                           % units with a valid depth axis
edges = floor(min(v.depthUm)/binW)*binW : binW : ceil(max(v.depthUm)/binW)*binW;   % common depth bins
binLab = compose('%g-%g', edges(1:end-1)' / 1000, edges(2:end)' / 1000);   % bin names in mm (short labels fit under 8 bins), also the x order
fracStats = table();                                              % numbers behind the panels
for s = stims
    ax = nexttile(tl);
    a = v(v.stim == s & v.present, :); a.bin = discretize(a.depthUm, edges);   % present units and their bin
    [g, ex, bn, an] = findgroups(a.exp, a.bin, a.animal);         % recording x bin groups
    nU = accumarray(g, 1); fr = accumarray(g, double(a.responsive), [], @mean);   % units and fraction responsive per recording x bin
    keep = nU >= 5;                                               % >= 5 units per dot (0-denominator and tiny cells dropped before the bootstrap)
    fprintf('Fig6 depth fractions %s: %d of %d recording x bin cells have < 5 units and are not drawn.\n', plotLab(s), sum(~keep), numel(keep));
    T = table(fr(keep), categorical(binLab(bn(keep)), binLab, 'Ordinal', true), an(keep), ex(keep), nU(keep), ...
        'VariableNames', {'value', 'group', 'animal', 'insertion', 'n'});   % input of plotGroupSwarm
    T.group = removecats(T.group);                                % drop depth bins with no dot (empty columns, user 2026-11-25)
    st = plotGroupSwarm(ax, T, level="insertion", anAll=anAll, connect=false, ylabel='Fraction responsive (per recording)', nBoot=10000, shortLabels=true);   % no lines joining a recording's bins (cluttered; user 2026-11-25)
    ylim(ax, [-0.02 1.02]); xlabel(ax, 'Atlas depth (mm)', 'FontSize', figStyle().label); stimTitle(ax, plotLab(s));   % panel name or icon
    binCentreTicks(ax, T.group);                                  % bin-centre tick labels, no n row (n stays in the CSV)
    row = tests(tests.name == plotLab(s) + ": responsive (yes/no)", :);   % within-recording test
    if ~isempty(row) && ~isnan(row.rho)
        subtitle(ax, sprintf('within recordings: \\rho_w = %.2f [%.2f, %.2f]\np = %.3g, q = %.2f', row.rho, row.ciLo, row.ciHi, row.p, row.qBH), 'FontSize', figStyle().small);   % two lines so neighbouring tiles do not overlap
    end
    st.stim = repmat(plotLab(s), height(st), 1); fracStats = [fracStats; st];   %#ok<AGROW>
end
subtitle(tl, exclNote);                                           % note on omitted units
animalLegend(nexttile(tl, numel(stims)), anAll, cmap);            % legend in the last tile
placeStimIcons(fig);                                              % stimulus icons above the panels (layout is final)
exportgraphics(fig, fullfile(d.paperFigs, [paperFigPrefix() 'responsive_vs_depth.jpg']), 'Resolution', 300);
writetable(fracStats, fullfile(d.paperFigs, 'Fig6_depth_fraction_stats.csv'));   % bar and CI values behind the panel

%% Panels: z-score by depth (same bins and layout as the fraction panel), one dot per responsive unit
% Same 500 um bins; dots = responsive units present in the block (animal colours), bar = mean, grey band = 95%
% hierarchical bootstrap CI (animal -> recording -> unit; >= 2 animals and >= 3 recordings). The y axis stops at
% the 98th percentile of each stimulus (z reaches ~40), the units above it are counted on the panel. Titles quote
% the existing within-recording test of the same units (": z" rows of the depth-test table; no new test).
fig = figure('Position', [100 100 1500 380]); tl = tiledlayout(1, numel(stims), 'TileSpacing', 'compact');
zStats = table();                                                 % numbers behind the panels
for s = stims
    ax = nexttile(tl);
    r = v(v.stim == s & v.present & v.responsive, :);             % responsive units with a valid depth
    r.bin = discretize(r.depthUm, edges);                         % depth bin per unit (same edges as the fraction panel)
    assert(~any(isnan(r.z)) && ~any(isnan(r.bin)), 'Fig6: responsive unit without z or depth bin (%s).', plotLab(s));   % no silent drop
    if height(r) < 3                                              % e.g. SG: 2 responsive units with a depth
        axis(ax, 'off'); title(ax, plotLab(s), 'Visible', 'on'); subtitle(ax, sprintf('%d responsive units: not shown', height(r)), 'FontSize', figStyle().small, 'Visible', 'on');   % empty tile, name kept
        continue
    end
    T = table(r.z, removecats(categorical(binLab(r.bin), binLab, 'Ordinal', true)), r.animal, r.exp, ...
        'VariableNames', {'value', 'group', 'animal', 'insertion'});   % one row per unit
    st = plotGroupSwarm(ax, T, level="unit", anAll=anAll, ylabel='z-score (responsive units)', nBoot=10000, shortLabels=true, clipPct=98);
    xlabel(ax, 'Atlas depth (mm)', 'FontSize', figStyle().label); stimTitle(ax, plotLab(s));   % panel name or icon
    binCentreTicks(ax, T.group);                                  % bin-centre tick labels, no n row (n stays in the CSV)
    row = tests(tests.name == plotLab(s) + ": z", :);             % within-recording test on these units
    if ~isempty(row) && ~isnan(row.rho)
        subtitle(ax, sprintf('within recordings: \\rho_w = %.2f [%.2f, %.2f]\np = %.3g, q = %.2f', row.rho, row.ciLo, row.ciHi, row.p, row.qBH), 'FontSize', figStyle().small);
    else
        subtitle(ax, 'too few units for the test', 'FontSize', figStyle().small);
    end
    st.stim = repmat(plotLab(s), height(st), 1); zStats = [zStats; st];   %#ok<AGROW>
end
subtitle(tl, exclNote);                                           % note on omitted units
animalLegend(nexttile(tl, numel(stims)), anAll, cmap);            % legend in the last tile
placeStimIcons(fig);                                              % stimulus icons above the panels (layout is final)
exportgraphics(fig, fullfile(d.paperFigs, [paperFigPrefix() 'z_by_depth_bin.jpg']), 'Resolution', 300);
writetable(zStats, fullfile(d.paperFigs, 'Fig6_depth_z_stats.csv'));   % bar and CI values behind the panel

%% Panel: forest of every depth test (all stimuli x measures)
% Within-recording rank correlation rho_w with its 95% hierarchical-bootstrap CI, exact p and BH q; untested rows are greyed.
grpName = extractBefore(tests.name + ":", ":");                   % stimulus / measure group (text before the colon)
isPair = ~contains(tests.name, ":");                              % rows without a colon ("MB - SB z (OR-set)")
grpName(isPair) = "MB - SB";                                      % header for the paired row
lbl = tests.name; hasC = contains(tests.name, ":"); lbl(hasC) = strtrim(extractAfter(tests.name(hasC), ":"));   % row label = measure
lbl(isPair) = "z (OR-set)";
[~, ~, gOrd] = unique(grpName, 'stable'); [~, o] = sort(gOrd);   % stable sort: rows of one stimulus together
txt = compose('p = %.3g, q = %.2f (n=%d, %d rec, %d an)', tests.p, tests.qBH, tests.n, tests.nIns, tests.nAnimals);
note = repmat("too few units / recordings", height(tests), 1);    % reason for NaN rows
F = table(lbl(o), tests.rho(o), tests.ciLo(o), tests.ciHi(o), string(txt(o)), grpName(o), note(o), ...
    'VariableNames', {'label', 'est', 'lo', 'hi', 'txt', 'group', 'note'});   % input of plotTestForest
fig = figure('Position', [100 100 820 700]); ax = axes(fig);
plotTestForest(ax, F, xlim=[-1 1], xlabel='\rho_w: within-recording rank correlation with atlas depth [95% CI]');
title(ax, 'Depth gradients, all stimuli (BH over all rows)');
exportgraphics(fig, fullfile(d.paperFigs, [paperFigPrefix() 'depth_rho_forest.jpg']), 'Resolution', 300);

%% Local functions
function tests = runTest(tests, name, tbl, y)
% One depth test (depthCorrTest) appended as a row; NaN row if too few insertions.
row = struct('name', string(name), 'rho', NaN, 'ciLo', NaN, 'ciHi', NaN, 'p', NaN, 'n', height(tbl), 'nIns', NaN, 'nAnimals', NaN);
try
    R = depthCorrTest(tbl.depthUm, y, tbl.exp, tbl.animal);      % within-insertion rank correlation
    row.rho = R.rho; row.ciLo = R.ciLo; row.ciHi = R.ciHi; row.p = R.p; row.n = R.n; row.nIns = R.nIns; row.nAnimals = R.nAnimals;
catch ME
    if ~contains(ME.message, 'fewer than 2 usable insertions'), rethrow(ME); end   % only "too few data" is tolerated
    warning('Fig6:tooFew', '%s: too few units per insertion to test.', name);      % explicit
end
tests = [tests; struct2table(row)];
end

function animalLegend(ax, anAll, cmap)
% Animal colour legend on axes ax (dummy markers, so data handles need no names).
hold(ax, 'on');
h = gobjects(numel(anAll), 1);                                    % one handle per animal
for k = 1:numel(anAll)
    h(k) = plot(ax, NaN, NaN, 'o', 'MarkerFaceColor', cmap(k, :), 'MarkerEdgeColor', 'none', ...
        'DisplayName', anAll(k));                                 % invisible marker carrying the colour
end
legend(ax, h, 'Location', 'eastoutside', 'FontSize', figStyle().legend, 'Box', 'off');   % legend outside the data, shared legend size
end

function q = bhAdjust(p)
% Benjamini-Hochberg adjusted p-values.
[ps, o] = sort(p(:)); m = numel(ps);
qs = min(1, cummin(ps .* m ./ (1:m)', 'reverse'));               % step-up adjustment
q = zeros(m, 1); q(o) = qs;
end

function stimTitle(ax, name)
% Panel title: the stimulus name, or (figStyle().stimIcons) a blank placeholder whose icon is drawn later by placeStimIcons.
if ~figStyle().stimIcons || ~ismember(string(name), ["MB" "SB" "MG" "SG" "MBR" "FFF"])   % icons only exist for these stimuli
    title(ax, name);                                              % plain text title
    return
end
title(ax, ' ', 'FontSize', 22);                                   % blank placeholder keeps the room the title used
ax.UserData = struct('iconName', string(name));                   % remembered for placeStimIcons (called once the layout is final)
end

function placeStimIcons(fig)
% Draw the 0.8 cm stimulus icon above every panel marked by stimTitle, after subtitles and the tile layout are final.
drawnow;                                                          % settle the tiled layout (subtitles are in place)
for ax = findobj(fig, 'Type', 'axes')'                            % every axes of the figure
    if isstruct(ax.UserData) && isfield(ax.UserData, 'iconName')  % panels marked by stimTitle
        xl = xlim(ax); yl = ylim(ax); xlim(ax, xl); ylim(ax, yl); % freeze limits: the icon is placed from them
        stimIcon(ax, mean(xl), yl(2), ax.UserData.iconName, sizeCm=0.8, dyCm=1.45);   % centred above the two-line stats subtitle
    end
end
end

function binCentreTicks(ax, grp)
% Replace the crowded range labels ('0-0.5', '0.5-1', with an n row) by the bin centre in mm ('0.25', '0.75'); n stays in the CSV.
cats = categories(grp);                                           % remaining bin names, in x order
cen = strings(numel(cats), 1);                                    % centre label per bin
for k = 1:numel(cats)
    ab = sscanf(cats{k}, '%f-%f');                                % lower and upper edge in mm
    assert(numel(ab) == 2, 'Fig6_Depth: bin label %s is not lo-hi.', cats{k});   % loud if the label format changes
    cen(k) = string(mean(ab));                                    % centre of the bin
end
assert(numel(ax.XTick) == numel(cen), 'Fig6_Depth: %d ticks but %d bins.', numel(ax.XTick), numel(cen));   % one label per tick
set(ax, 'XTickLabel', cellstr(cen), 'XTickLabelRotation', 0);     % centre labels, horizontal
end
