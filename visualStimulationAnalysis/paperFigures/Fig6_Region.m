%% FIGURE 6 (region panels) — Do responses differ between brain regions? (atlas animals: PV97, PV132, PV140, PV233)
% Uses the per-unit cache written by Fig6_Depth.m (Fig6_atlas_units.mat: measures + atlas region per unit).
% Regions come from the brain-clearing atlas (getUnitAtlasPositions). About 40% of units sit in
% "Unlabeled atlas" (ID 0): shown as a grey category, never part of a region test.
% Test (regionContrastTest): within-recording contrast of one region against the other LABELLED
% regions (recordings with >= 3 units on each side), p from region labels shuffled within each
% recording, 95% CI from a hierarchical bootstrap (animal -> recording -> unit). Tested regions
% need >= 3 usable recordings in >= 2 animals (aDVR, striatum, claustrum); the other regions are
% shown descriptively. Benjamini-Hochberg across all region tests (separate from the depth family).
% Only 4 animals: no region claim is made from one animal; PV233 has no aDVR units and PV97 few
% (see Fig6_region_counts.csv). The animal subset follows from atlas availability, not from responses.

d = figureDesign();                                               % shared design
paperFigPrefix('fig6');                                           % saved panels are named fig6_<panel>
plotLab = @(s) replace(replace(replace(s, "RG", "SB"), "SDGm", "MG"), "SDGs", "SG");   % names shown on the panels
cacheF = fullfile(d.paperFigs, 'Fig6_atlas_units.mat');           % per-unit table written by Fig6_Depth.m
L = load(cacheF, 'M', 'D');                                       % unit x stimulus measures and unit table
longNames  = ["anterior dorsal ventricular ridge", "striatum", "claustrum", "basal forebrain", "anterior dorsal cortex", "posterior dorsal cortex"];   % atlas names
shortNames = ["aDVR", "Striatum", "Claustrum", "Basal forebr.", "Ant. dors. ctx", "Post. dors. ctx"];   % panel names
regAll = [shortNames, "Unlabelled"];                              % x-axis order (grey category last)
testRegs = ["aDVR", "Striatum", "Claustrum"];                     % regions with enough animals for a test
M = labelRegions(L.M, longNames, shortNames);                     % add M.reg (short name or "Unlabelled")
D = labelRegions(L.D, longNames, shortNames);                     % same for the unit table
anAll = unique(M.animal);                                         % animals, fixed order for every panel
cmap = animalColours(anAll);                                      % fixed colour per animal
stims = ["MB", "RG", "MBR"];                                      % stimuli with enough units per region (gratings: too few responsive units)
rng(1);                                                          % reproducible permutations and bootstrap
tests = table();                                                  % one row per region test

%% Unit counts per animal x region x stimulus (what the tests can rely on)
cnt = table();                                                    % long table of counts
for s = ["MB", "RG", "MBR", "SDGm", "SDGs"]                      % all five stimuli (the count heat map shows why gratings cannot be tested by region)
    a = M(M.stim == s & M.present, :);                            % units present during this stimulus
    G = groupsummary(a, {'animal', 'reg'}, 'sum', 'responsive');  % units and responsive units per animal x region
    G.stim = repmat(plotLab(s), height(G), 1);                    % stimulus label (paper names: SB, MG, SG)
    cnt = [cnt; G(:, {'stim', 'animal', 'reg', 'GroupCount', 'sum_responsive'})];   %#ok<AGROW>
end
cnt.Properties.VariableNames = {'stim', 'animal', 'region', 'nUnits', 'nResponsive'};   % clear names
writetable(cnt, fullfile(d.paperFigs, 'Fig6_region_counts.csv'));  % counts table (supplement)

%% Measures: fraction responsive, z and delta rate of responsive units (MB, SB, MBR)
meas = struct('prefix', {}, 'T', {}, 'y', {}, 'binary', {});      % list of measures to test and plot
for s = stims
    a = M(M.stim == s & M.present, :);                            % present units
    meas(end+1) = struct('prefix', plotLab(s) + ": responsive", 'T', a, 'y', double(a.responsive), 'binary', true);   %#ok<SAGROW> paper label (SB), not the internal code
    r = a(a.responsive, :);                                       % responsive units
    meas(end+1) = struct('prefix', plotLab(s) + ": z", 'T', r, 'y', r.z, 'binary', false);          %#ok<SAGROW>
    meas(end+1) = struct('prefix', plotLab(s) + ": delta rate", 'T', r, 'y', r.dRate, 'binary', false);   %#ok<SAGROW>
end
% MB - SB z: units present in both blocks and responsive to either (as Figure 1)
mb = M(M.stim == "MB", {'exp','phyID','animal','reg','z','responsive','present','dRate'});   % dRate: split-half delta rate (within-region test below)
rg = M(M.stim == "RG", {'exp','phyID','z','responsive','present','dRate'});
rg.Properties.VariableNames(3:6) = {'zRG', 'respRG', 'presRG', 'dRateRG'};   % explicit names (no join suffixes)
J = innerjoin(mb, rg, 'Keys', {'exp','phyID'});                   % pair by key, never by row
J = J(J.present & J.presRG & (J.responsive | J.respRG), :);       % OR-set, present in both
meas(end+1) = struct('prefix', "MB - SB z", 'T', J, 'y', J.z - J.zRG, 'binary', false);
% Spatial tuning index / stripe RF (Figure 2 table) and direction selectivity (Figure 5 table)
L2 = load('W:\Large_scale_mapping_NP\lizards\Combined_lizard_analysis\Ex_40-97_SpatialTuningIndex_linearlyMovingBall-rectGrid_RF_prefDir_allResp_splitHalf_presence.mat', 'tbl', 'stripeMBRatioThr');   % Figure 2 table and its MB stripe calibration
assert(isfield(L2, 'stripeMBRatioThr') && abs(L2.stripeMBRatioThr - figureDesign().stripeMBRatioThr) < 1e-12, ...
    'Figure 2 cache has MB stripes without the empirical threshold (before 2026-11-29): rerun Fig2_SpatialTuning first.');   % calibrated MB stripes only (fail loudly)
t2 = L2.tbl(L2.tbl.onOff == 1 & L2.tbl.sizeIdx == 1 & L2.tbl.lumValue == 255, :);   % white only
t2.exp = str2double(string(t2.experimentNum));                    % numeric recording ID (categorical -> value)
for st = ["linearlyMovingBall", "rectGrid"]
    lab = "MB"; if st == "rectGrid", lab = "SB"; end              % paper label
    a = innerjoin(t2(t2.stimulus == st, {'exp','phyID','L_amplitude_diff','isStripe'}), ...
        D(:, {'exp','phyID','animal','reg'}), 'Keys', {'exp','phyID'});   % keeps only the atlas animals (the Fig 2 table has all animals)
    a = a(~isnan(a.L_amplitude_diff), :);                         % tuning index defined
    meas(end+1) = struct('prefix', lab + ": spatial tuning index", 'T', a, 'y', a.L_amplitude_diff, 'binary', false);   %#ok<SAGROW>
    meas(end+1) = struct('prefix', lab + ": stripe RF", 'T', a, 'y', double(a.isStripe), 'binary', true);               %#ok<SAGROW>
end
L5 = load(fullfile(d.paperFigs, 'Fig5_directionTuning_units.mat'), 'U');
u5 = L5.U(L5.U.stim == "MB" & L5.U.responsive & L5.U.present & ~isnan(L5.U.DSIcorr), {'exp','phyID','DSIcorr','pDSI'});
u5 = innerjoin(u5, D(:, {'exp','phyID','animal','reg'}), 'Keys', {'exp','phyID'});   % keeps only the atlas animals
meas(end+1) = struct('prefix', "MB: DSI", 'T', u5, 'y', u5.DSIcorr, 'binary', false);
meas(end+1) = struct('prefix', "MB: direction-selective", 'T', u5, 'y', double(u5.pDSI < 0.05), 'binary', true);

%% Region tests (labelled units only)
for k = 1:numel(meas)
    T = meas(k).T; y = meas(k).y;                                 % this measure
    assert(numel(y) == height(T), 'Fig6_Region: %s: y and table differ in length.', meas(k).prefix);   % alignment invariant
    keep = T.reg ~= "Unlabelled";                                 % labelled units only
    for r = testRegs
        R = regionContrastTest(y(keep), T.reg(keep) == r, T.exp(keep), T.animal(keep));   % within-recording contrast
        row = struct('name', meas(k).prefix + " | " + r, 'measure', meas(k).prefix, 'region', r, 'diff', R.diff, ...
            'ciLo', R.ciLo, 'ciHi', R.ciHi, 'p', R.p, 'pBoot', R.pBoot, 'nIn', R.nIn, 'nOut', R.nOut, 'nRec', R.nRec, ...
            'nAnimals', R.nAnimals, 'note', string(R.note));      % one table row
        tests = [tests; struct2table(row)];                       %#ok<AGROW>
    end
end
ok = ~isnan(tests.p);                                             % tests that could be run
q = nan(height(tests), 1); q(ok) = bhAdjust(tests.p(ok));         % Benjamini-Hochberg over the region family
tests.qBH = q;
disp(tests(:, {'name','diff','ciLo','ciHi','p','pBoot','qBH','nIn','nOut','nRec','nAnimals','note'}));
writetable(tests, fullfile(d.paperFigs, 'Fig6_region_tests.csv'));

%% Leave-one-animal-out for tests surviving BH (q < 0.05): drop each animal, rerun the permutation test
loao = table();                                                   % one row per surviving test x dropped animal
for i = find(tests.qBH < 0.05)'
    k = find([meas.prefix] == tests.measure(i));                  % measure of this test
    T = meas(k).T; y = meas(k).y; keep = T.reg ~= "Unlabelled";   % labelled units
    for a = anAll'
        kk = keep & T.animal ~= a;                                % drop this animal
        R = regionContrastTest(y(kk), T.reg(kk) == tests.region(i), T.exp(kk), T.animal(kk), nBoot=0);   % permutation test without the animal
        loao = [loao; table(tests.name(i), a, R.diff, R.p, R.nAnimals, string(R.note), ...
            'VariableNames', {'name','dropped','diff','p','nAnimals','note'})];   %#ok<AGROW>
    end
end
disp(loao);
writetable(loao, fullfile(d.paperFigs, 'Fig6_region_LOAO.csv'));

%% Depth within aDVR only (region and depth are collinear: does depth matter inside one region?)
dtests = table();                                                 % depth-within-region tests
for s = ["MB", "RG", "MBR"]                                       % stimuli with aDVR units in >= 2 animals
    a = M(M.stim == s & M.present & M.reg == "aDVR" & M.depthValid, :);   % aDVR units with a depth
    r = a(a.responsive, :);                                       % responsive aDVR units
    dtests = runDepthTest(dtests, plotLab(s) + ": responsive vs depth (aDVR only)", a, double(a.responsive));   % paper label (SB)
    dtests = runDepthTest(dtests, plotLab(s) + ": z vs depth (aDVR only)", r, r.z);
end
disp(dtests);
writetable(dtests, fullfile(d.paperFigs, 'Fig6_region_depth_within_aDVR.csv'));

%% Calibration: shuffling the region label within each recording must reject ~5% of the time
nCal = 200; rej = 0;                                              % repetitions, rejections
a = meas(1).T; y = meas(1).y; keep = a.reg ~= "Unlabelled";      % MB responsive measure
a = a(keep, :); y = y(keep);                                      % labelled units
for k = 1:nCal
    lab = a.reg == "aDVR";                                        % true target labels
    [g, ~] = findgroups(a.exp);                                   % recordings
    for m = 1:max(g), idx = find(g == m); lab(idx) = lab(idx(randperm(numel(idx)))); end   % shuffle within recording
    Rk = regionContrastTest(y, lab, a.exp, a.animal, nPerm=300, nBoot=0);   % test on shuffled labels
    rej = rej + (Rk.p < 0.05);
end
fprintf('Fig6_Region calibration: %d/%d shuffled datasets rejected at 0.05 (expect ~%d).\n', rej, nCal, round(0.05 * nCal));

%% Panels: swarm (dots + mean + hierarchical-bootstrap CI) next to the within-recording contrast, per measure
% Left of each pair: one dot per unit (z, delta rate, indices) or per recording (fractions, >= 5 units), thick bar = observed
% mean, grey band = 95% CI of the hierarchical bootstrap (animal -> recording), drawn only for regions with >= 2 animals and
% >= 3 recordings (plotGroupSwarm; same inference as the Figure 1 swarm panels). Right: the quantity the region test uses,
% the within-recording difference (region minus other labelled regions) with its 95% CI, permutation p and bootstrap pB.
swarmStats = table();                                             % numbers behind every swarm panel
for what = ["responsive", "z", "delta rate"]                      % fraction responsive, z, delta rate: one row per stimulus
    fig = figure('Position', [100 100 1300 330 * numel(stims)]); tl = tiledlayout(numel(stims), 3, 'TileSpacing', 'compact');
    for s = stims
        k = find([meas.prefix] == plotLab(s) + ": " + what);      % measure index
        assert(isscalar(k), 'Fig6_Region: measure %s not found.', plotLab(s) + ": " + what);   % exactly one measure
        clipP = 98; if what == "responsive", clipP = NaN; end     % z and delta rate: outliers would flatten the axis
        swarmStats = [swarmStats; drawMeasure(tl, meas(k), tests, anAll, regAll, ylabFor(what), char(plotLab(s)), clipP)];   %#ok<AGROW>
    end
    animalLegend(nexttile(tl, 3 * numel(stims)), anAll, cmap);    % legend in the last tile
    exportgraphics(fig, fullfile(d.paperFigs, [paperFigPrefix() 'region_' char(replace(what, " ", "")) '.jpg']), 'Resolution', 300);
end

% MB - SB z by region (units present in both blocks, responsive to either)
fig = figure('Position', [100 100 1500 330]); tl = tiledlayout(1, 4, 'TileSpacing', 'compact');   % 4 tiles: swarm (2) + forest + a legend tile of its own, so the legend no longer covers the forest text (2026-11-30 layout fix)
k = find([meas.prefix] == "MB - SB z");                           % measure index
swarmStats = [swarmStats; drawMeasure(tl, meas(k), tests, anAll, regAll, 'z_{MB} - z_{SB}', 'MB - SB', 98)];
axLeg = nexttile(tl, 4); animalLegend(axLeg, anAll, cmap); axis(axLeg, 'off');   % legend in the fourth tile; its empty axes hidden
exportgraphics(fig, fullfile(d.paperFigs, [paperFigPrefix() 'region_MBminusSB_z.jpg']), 'Resolution', 300);

% Localized-motion selectivity (spatial tuning index, stripe RFs) and direction selectivity (DSI)
% Two figures with one measure (swarm + contrast) per row, like the panels above: tuning index and stripe RFs; direction selectivity.
figNames = {["MB: spatial tuning index", "SB: spatial tuning index", "MB: stripe RF", "SB: stripe RF"], ["MB: DSI", "MB: direction-selective"]};
figYlab = {{'Spatial tuning index', 'Spatial tuning index', 'Fraction stripe RFs (per recording)', 'Fraction stripe RFs (per recording)'}, ...
    {'DSI (corrected)', 'Fraction direction-selective (per recording)'}};
figFile = ["region_tuning", "region_direction"];                  % output names (slide 53 keeps region_tuning)
for f = 1:numel(figNames)
    names = figNames{f};                                          % measures of this figure
    fig = figure('Position', [100 100 1300 330 * numel(names)]); tl = tiledlayout(numel(names), 3, 'TileSpacing', 'compact');
    for i = 1:numel(names)
        k = find([meas.prefix] == names(i));                      % measure index
        assert(isscalar(k), 'Fig6_Region: measure %s not found.', names(i));   % exactly one measure
        swarmStats = [swarmStats; drawMeasure(tl, meas(k), tests, anAll, regAll, figYlab{f}{i}, char(names(i)), NaN)];   %#ok<AGROW>
    end
    animalLegend(nexttile(tl, 3 * numel(names)), anAll, cmap);    % legend in the last tile
    exportgraphics(fig, fullfile(d.paperFigs, [paperFigPrefix() char(figFile(f)) '.jpg']), 'Resolution', 300);
end
writetable(swarmStats, fullfile(d.paperFigs, 'Fig6_region_swarm_stats.csv'));   % means, CIs and counts behind the swarm panels

%% Panel: depth of each region (one dot per recording = median depth of its units in the region)
% Regions differ in depth (dorsal cortex shallow, striatum deep), so region and depth are partly collinear.
Dv = D(D.depthValid, :);                                          % units with an atlas depth
[g, ex, rg, an] = findgroups(Dv.exp, Dv.reg, Dv.animal);          % recording x region groups
nU = accumarray(g, 1); medD = accumarray(g, Dv.depthUm, [], @median);   % units and median depth per group
keep = nU >= 5;                                                   % >= 5 units per dot
fprintf('Fig6_Region depth by region: %d of %d recording x region cells have < 5 units and are not drawn.\n', sum(~keep), numel(keep));
tb = table(medD(keep), categorical(rg(keep), regAll, 'Ordinal', true), an(keep), ex(keep), nU(keep), ...
    'VariableNames', {'value', 'group', 'animal', 'insertion', 'n'});   % input of plotGroupSwarm
fig = figure('Position', [100 100 760 440]); ax = axes(fig);
stDepth = plotGroupSwarm(ax, tb, level="insertion", anAll=anAll, ylabel='Median atlas depth per recording (\mum)', shortLabels=true);   % short tick labels: name + n only (2026-11-30 layout fix)
set(ax, 'YDir', 'reverse', 'XTickLabelRotation', 30); title(ax, 'Depth of each region (dots: recordings)');   % tilted region names: horizontal ones overlapped (2026-11-30 layout fix)
animalLegend(ax, anAll, cmap);                                    % legend
exportgraphics(fig, fullfile(d.paperFigs, [paperFigPrefix() 'region_depth.jpg']), 'Resolution', 300);
writetable(stDepth, fullfile(d.paperFigs, 'Fig6_region_depth_stats.csv'));

%% Panel: units (and responsive units) per animal x region x stimulus (which tests are possible)
stimsC = unique(cnt.stim, 'stable');                              % MB, SB, MBR, MG, SG
fig = figure('Position', [100 100 1700 330]); tl = tiledlayout(1, numel(stimsC), 'TileSpacing', 'compact');
for s = stimsC'
    nexttile(tl);
    A = zeros(numel(anAll), numel(regAll)); R = A;                % units and responsive units
    for i = 1:numel(anAll)
        for j = 1:numel(regAll)
            r = cnt.stim == s & cnt.animal == anAll(i) & cnt.region == regAll(j);   % count row of this cell
            if any(r), A(i, j) = cnt.nUnits(r); R(i, j) = cnt.nResponsive(r); end
        end
    end
    imagesc(log10(A + 1)); colormap(flipud(gray)); clim([0 3]);   % shade = log10(units + 1)
    for i = 1:numel(anAll), for j = 1:numel(regAll)
            text(j, i, sprintf('%d\n(%d)', A(i, j), R(i, j)), 'HorizontalAlignment', 'center', 'FontSize', 6, 'Color', 'k');   % units (responsive)
    end, end
    set(gca, 'XTick', 1:numel(regAll), 'XTickLabel', regAll, 'XTickLabelRotation', 45, 'YTick', 1:numel(anAll), 'YTickLabel', anAll, 'FontSize', 7);
    title(char(s));
end
title(tl, 'Units (responsive units) per animal and region');
exportgraphics(fig, fullfile(d.paperFigs, [paperFigPrefix() 'region_counts_heatmap.jpg']), 'Resolution', 300);

%% Panel: per-animal contrasts of the tests surviving BH (does one animal carry the result?)
sv = find(tests.qBH < 0.05)';                                     % surviving tests
if isempty(sv)
    fprintf('Fig6_Region: no region test survives BH; per-animal panel skipped.\n');
else
    rows = table();                                               % one row per survivor x animal
    for i = sv
        k = find([meas.prefix] == tests.measure(i));              % measure of this test
        T = meas(k).T; y = meas(k).y; kp = T.reg ~= "Unlabelled"; % labelled units
        for a = 1:numel(anAll)
            kk = kp & T.animal == anAll(a);                       % this animal's labelled units
            R = regionContrastTest(y(kk), T.reg(kk) == tests.region(i), T.exp(kk), T.animal(kk), minRec=1, minAnimals=1, nBoot=2000);   % one-animal contrast
            rows = [rows; table(tests.name(i), anAll(a), R.diff, R.ciLo, R.ciHi, R.p, R.nIn, R.nOut, R.nRec, string(R.note), ...
                'VariableNames', {'test', 'animal', 'diff', 'ciLo', 'ciHi', 'p', 'nIn', 'nOut', 'nRec', 'note'})];   %#ok<AGROW>
        end
    end
    writetable(rows, fullfile(d.paperFigs, 'Fig6_region_survivors_per_animal.csv'));
    [~, ia] = ismember(rows.animal, anAll);                       % colours
    F = table(rows.animal, rows.diff, rows.ciLo, rows.ciHi, ...
        compose('p = %.3g (%d in, %d out, %d rec)', rows.p, rows.nIn, rows.nOut, rows.nRec), rows.test, rows.note, cmap(ia, :), ...
        'VariableNames', {'label', 'est', 'lo', 'hi', 'txt', 'group', 'note', 'color'});   % input of plotTestForest
    F.txt = string(F.txt);
    lim = max(abs([F.est; F.lo; F.hi]), [], 'omitnan') * 1.1;     % symmetric x range
    fig = figure('Position', [100 100 900 420]); ax = axes(fig);
    plotTestForest(ax, F, xlim=[-lim lim], xlabel='striatum minus other labelled regions, within one animal [95% CI]');
    title(ax, 'Surviving region tests, per animal (exploratory)');
    exportgraphics(fig, fullfile(d.paperFigs, [paperFigPrefix() 'region_survivors_per_animal.jpg']), 'Resolution', 300);
end

%% Panel: depth within the aDVR (rho_w of every depth test restricted to the aDVR)
F = table(extractAfter(dtests.name, ":"), dtests.rho, dtests.ciLo, dtests.ciHi, ...
    string(compose('p = %.3g (n=%d, %d rec, %d an)', dtests.p, dtests.n, dtests.nIns, dtests.nAnimals)), extractBefore(dtests.name, ":"), ...
    repmat("too few units / recordings", height(dtests), 1), 'VariableNames', {'label', 'est', 'lo', 'hi', 'txt', 'group', 'note'});
fig = figure('Position', [100 100 820 330]); ax = axes(fig);
plotTestForest(ax, F, xlim=[-1 1], xlabel='\rho_w: within-recording rank correlation with atlas depth, aDVR units only [95% CI]');
title(ax, 'Depth inside the aDVR');
exportgraphics(fig, fullfile(d.paperFigs, [paperFigPrefix() 'region_depth_within_aDVR.jpg']), 'Resolution', 300);

%% MB > SB WITHIN each region (2026-11-26, user: does the Figure 1 result hold inside the aDVR and other regions?)
% Units of J (present in both blocks, responsive to either, as Figure 1). Per unit: MB minus SB, for z and the
% split-half delta rate. One-sample hierarchical bootstrap of the mean difference (hierBootMatchFreq: data, nrep,
% ANIMAL, INSERTION), two-tailed p = 2 x smaller tail, as Figure 1 (bootstrapPairDifference). A region is tested
% if it has >= 2 animals and >= 3 recordings; "All atlas units" is the reference (Figure 1 on the atlas animals).
% BH over the regions x 2 measures (reference row excluded). Leave-one-animal-out: rerun without each animal.
% Placed last with its own seed, so every earlier panel and table keeps its random draws.
rng(26);                                                          % own seed for this block
nBootW = 1e5;                                                     % bootstrap replicates (as the Figure 1 panels)
regW = ["All atlas units", regAll];                               % reference row, then every region (Unlabelled included as a group)
measW = ["z", "delta rate"];                                      % the two Figure 1 measures
assert(height(J) == height(unique(J(:, {'exp','phyID'}))), 'Fig6_Region: duplicate (exp, phyID) rows in the MB/SB join.');   % one row per unit
wt = table();                                                     % one row per region x measure
loaoRows = table();                                               % one row per region x measure x dropped animal
for r = regW
    if r == "All atlas units", sel = true(height(J), 1); else, sel = J.reg == r; end   % units of this group
    for m = measW
        if m == "z", y = J.z - J.zRG; else, y = J.dRate - J.dRateRG; end   % per-unit MB minus SB
        ok = sel & ~isnan(y);                                     % units with both values
        an = J.animal(ok); ex = J.exp(ok); v = y(ok);             % data of this test
        nAn = numel(unique(an)); nRec = numel(unique(ex));        % animals and recordings
        row = struct('region', r, 'measure', m, 'n', sum(ok), 'nRec', nRec, 'nAnimals', nAn, 'mean', mean(v), ...
            'ciLo', NaN, 'ciHi', NaN, 'p', NaN, 'loaoSame', NaN, 'loaoN', NaN, 'note', "");   % defaults (untested)
        if nAn >= 2 && nRec >= 3                                  % testable group
            [~, ~, ai] = unique(an);                              % animal index (level 1)
            b = hierBootMatchFreq(v, nBootW, ai, ex);             % bootstrap means: data, nrep, ANIMAL, INSERTION (exp is globally unique)
            row.ciLo = prctile(b, 2.5); row.ciHi = prctile(b, 97.5);   % 95% CI
            row.p = min(1, 2 * min(mean(b <= 0), mean(b >= 0)));  % two-tailed p (smaller tail doubled)
            sgn = 0; same = 0; anU = unique(an);                  % leave-one-animal-out counters
            for a = anU'
                kk = an ~= a;                                     % drop this animal
                if numel(unique(an(kk))) < 2, continue; end        % one animal left: not a hierarchical test
                [~, ~, ak] = unique(an(kk));                      % animal index without it
                bk = hierBootMatchFreq(v(kk), 1e4, ak, ex(kk));   % 10k replicates per LOAO run
                pk = min(1, 2 * min(mean(bk <= 0), mean(bk >= 0)));   % p without this animal
                sgn = sgn + 1; same = same + (pk < 0.05 && sign(mean(bk)) == sign(row.mean));   % runs that stay significant in the same direction
                loaoRows = [loaoRows; table(r, m, string(a), mean(v(kk)), prctile(bk, 2.5), prctile(bk, 97.5), pk, ...
                    'VariableNames', {'region','measure','dropped','mean','ciLo','ciHi','p'})];   %#ok<AGROW> per-run values (LOAO forest, 2026-11-27)
            end
            row.loaoSame = same; row.loaoN = sgn;                 % e.g. 3/3
        else
            row.note = sprintf('%d animals, %d recordings', nAn, nRec);   % reason (plotTestForest prefixes "not tested:")
            warning('Fig6Region:withinUntested', 'MB vs SB within %s (%s): %s.', r, m, row.note);   % explicit
        end
        wt = [wt; struct2table(row)];                             %#ok<AGROW>
    end
end
okW = ~isnan(wt.p) & wt.region ~= "All atlas units";              % BH family: tested regions only
wt.qBH = nan(height(wt), 1); wt.qBH(okW) = bhAdjust(wt.p(okW));   % Benjamini-Hochberg over regions x measures
disp(wt);
writetable(wt, fullfile(d.paperFigs, 'Fig6_region_MBvsSB_within.csv'));   % supplementary table
writetable(loaoRows, fullfile(d.paperFigs, 'Fig6_region_MBvsSB_within_LOAO.csv'));   % per leave-one-animal-out run (forest panel)
% Panel: forest of the mean MB - SB per region, one tile per measure (only tested groups drawn with a CI)
fig = figure('Position', [100 100 800 640]); tl = tiledlayout(2, 1, 'TileSpacing', 'compact');   % measures stacked (readable on a slide)
for m = measW
    w = wt(wt.measure == m & wt.region ~= "All atlas units", :);   % rows of this measure; the pooled reference row stays in the CSV but is not drawn (2026-11-30 talk feedback)
    txt = strings(height(w), 1);                                  % annotation per row
    for i = 1:height(w)
        if isnan(w.p(i)), continue; end                           % untested: plotTestForest prints the note
        q = ""; if ~isnan(w.qBH(i)), q = sprintf(', q = %.2g', w.qBH(i)); end   % reference row has no q
        txt(i) = sprintf('%.2f [%.2f, %.2f], p = %s%s, LOAO %d/%d, %d an', w.mean(i), w.ciLo(i), w.ciHi(i), ...
            formatPValue(w.p(i)), q, w.loaoSame(i), w.loaoN(i), w.nAnimals(i));   % numbers shown on the panel (unit and recording counts in the CSV)
    end
    est = w.mean; est(isnan(w.p)) = NaN;                          % untested rows: no point estimate drawn
    F = table(w.region, est, w.ciLo, w.ciHi, txt, w.note, 'VariableNames', {'label', 'est', 'lo', 'hi', 'txt', 'note'});   % input of plotTestForest
    lim = max(abs([F.est; F.lo; F.hi]), [], 'omitnan') * 1.15;    % symmetric x range
    ax = nexttile(tl);
    xl = 'z_{MB} - z_{SB} [95% CI]'; if m == "delta rate", xl = '\Delta rate MB - SB (spk/s) [95% CI]'; end   % axis label with units
    plotTestForest(ax, F, xlim=[-lim lim], xlabel=xl, textWidth=1.6, fontSize=figStyle().annot);   % shared annotation size (forest rows; smaller figure so the text reads at slide scale, 2026-11-30)
    xticks(ax, 'auto'); tk = xticks(ax);                          % automatic ticks (only 0 was labelled otherwise)
    xticks(ax, tk(tk >= -lim & tk <= lim));                       % ticks only under the data range, not under the text column
    title(ax, "MB minus SB within each region: " + m, 'FontSize', figStyle().title);   % shared title size
end
exportgraphics(fig, fullfile(d.paperFigs, [paperFigPrefix() 'region_MBvsSB_within.jpg']), 'Resolution', 300);

%% Local functions
function T = labelRegions(T, longNames, shortNames)
% Add T.reg: short region name, or "Unlabelled" for atlas ID 0 / -1. Any other labelled region is an error.
T.reg = repmat("Unlabelled", height(T), 1);                       % default: unlabelled
[tf, loc] = ismember(string(T.region), longNames);                % atlas names known to the figure
T.reg(tf) = shortNames(loc(tf));                                  % short names
assert(all(tf == T.regionKnown), 'Fig6_Region: %d units sit in a labelled region that is not in the name list.', sum(tf ~= T.regionKnown));   % no silent mislabel
end

function st = drawMeasure(tl, m, tests, anAll, regAll, ylab, ttl, clipP)
% One measure: swarm over the region groups (tile pair, left) and the within-recording contrast forest (right).
% Fractions (binary measures) get one dot per recording x region (>= 5 units); other measures one dot per unit.
level = "unit"; if m.binary, level = "insertion"; end             % dot granularity
T = m.T; y = m.y(:);                                              % units and values of this measure
if level == "unit"
    tb = table(y, categorical(T.reg, regAll, 'Ordinal', true), T.animal, T.exp, 'VariableNames', {'value', 'group', 'animal', 'insertion'});
else
    [g, ex, rg, an] = findgroups(T.exp, T.reg, T.animal);         % recording x region groups
    n = accumarray(g, 1); v = accumarray(g, y, [], @mean);        % units and fraction per group
    keep = n >= 5;                                                % tiny cells are not drawn (and 0-denominator cells never exist)
    fprintf('Fig6_Region %s: %d of %d recording x region cells have < 5 units and are not drawn.\n', m.prefix, sum(~keep), numel(keep));
    tb = table(v(keep), categorical(rg(keep), regAll, 'Ordinal', true), an(keep), ex(keep), n(keep), ...
        'VariableNames', {'value', 'group', 'animal', 'insertion', 'n'});
end
ax1 = nexttile(tl, [1 2]);                                        % swarm tile (two tiles wide)
st = plotGroupSwarm(ax1, tb, level=level, anAll=anAll, ylabel=ylab, clipPct=clipP, shortLabels=true);   % tick labels = region name + n only, horizontal (rec / animal counts stay in the CSV; 2026-11-30 layout fix)
ax1.XTickLabelRotation = 30;                                      % tilt the region names so 'Ant. dors. ctx' and 'Post. dors. ctx' no longer touch (2026-11-30 layout fix)
title(ax1, ttl, 'Interpreter', 'none');
if figStyle().stimIcons, iconTitle(ax1, ttl); end                 % icon at the left of the title instead of the stimulus abbreviation (switch off by default)
st.measure = repmat(m.prefix, height(st), 1);                     % label of the numbers

rows = tests(tests.measure == m.prefix, :);                       % region tests of this measure
F = table(rows.region, rows.diff, rows.ciLo, rows.ciHi, ...
    string(compose('p = %.3g, pB = %.3g, q = %.2f (%d rec, %d an)', rows.p, rows.pBoot, rows.qBH, rows.nRec, rows.nAnimals)), rows.note, ...
    'VariableNames', {'label', 'est', 'lo', 'hi', 'txt', 'note'});   % input of plotTestForest
lim = max(abs([F.est; F.lo; F.hi]), [], 'omitnan') * 1.1;         % symmetric x range of the contrasts
if isempty(lim) || isnan(lim) || lim == 0, lim = 1; end           % nothing testable: dummy range
ax2 = nexttile(tl);                                               % forest tile
plotTestForest(ax2, F, xlim=[-lim lim], xlabel='region - other regions', textWidth=2.2, fontSize=figStyle().small);   % shared small-text size (was 6)
title(ax2, 'Within-recording contrast', 'FontSize', figStyle().title, 'FontWeight', 'normal');   % shared title size (was 8)
end

function iconTitle(ax, ttl)
% Replace a swarm panel title that names a stimulus ('MB z', 'SB: spatial tuning index', 'MB - SB') by the stimulus icon at
% the left of the title plus the measure word (2026-11-30 talk feedback). Titles without a stimulus name stay as they are.
known = ["MB" "SB" "MG" "SG" "MBR" "FFF"];                        % names that have an icon
tok = strsplit(strtrim(char(ttl)), ' ');                          % words of the title
first = string(strrep(tok{1}, ':', ''));                          % first word without a trailing colon
if ~ismember(first, known), return; end                           % no stimulus in the title: keep the text
isPair = numel(tok) == 3 && strcmp(tok{2}, '-') && ismember(string(tok{3}), known);   % 'MB - SB' difference title
rest = strjoin(tok(2:end), ' ');                                  % measure word(s) after the stimulus name
xlim(ax, xlim(ax)); ylim(ax, ylim(ax));                           % freeze the limits (icons are placed from them)
yl = ylim(ax); xl = xlim(ax);                                     % top-left corner of the axes in data units
title(ax, ' ', 'FontSize', 22);                                   % blank placeholder: room above the panel for the 0.8 cm icon (as Fig6_RegionExploratory)
drawnow;                                                          % settle the tiled layout before icons are placed
oldU = ax.Units; ax.Units = 'centimeters'; pCm = ax.Position; ax.Units = oldU;   % axes size in cm
dy = 0.55;                                                        % icon centre above the axes top (cm), as Fig6_RegionExploratory
stimIcon(ax, xl(1), yl(2), first, sizeCm=0.8, dxCm=0.45, dyCm=dy);   % 0.8 cm icon at the left of the title (was 0.6, too small)
if isPair
    text(ax, 1.05 / pCm(3), 1 + dy / pCm(4), char(8722), 'Units', 'normalized', 'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'middle', 'FontSize', 14, 'Clipping', 'off');   % minus sign between the two icons
    stimIcon(ax, xl(1), yl(2), string(tok{3}), sizeCm=0.8, dxCm=1.65, dyCm=dy);   % second icon (0.8 cm, right of the minus sign)
else
    text(ax, 1.0 / pCm(3), 1 + dy / pCm(4), rest, 'Units', 'normalized', 'HorizontalAlignment', 'left', ...
        'VerticalAlignment', 'middle', 'FontSize', figStyle().title, 'Interpreter', 'none', 'Clipping', 'off');   % measure word right of the icon
end
end

function s = ylabFor(what)
% y label of a measure.
switch what
    case "responsive", s = 'Fraction responsive (per recording)';
    case "z", s = 'z-score (responsive units)';
    otherwise, s = '\Delta rate (spk/s, responsive units)';
end
end

function dtests = runDepthTest(dtests, name, tbl, y)
% Depth test within a subset (depthCorrTest); NaN row if too few units/recordings.
row = struct('name', string(name), 'rho', NaN, 'ciLo', NaN, 'ciHi', NaN, 'p', NaN, 'n', height(tbl), 'nIns', NaN, 'nAnimals', NaN);
try
    R = depthCorrTest(tbl.depthUm, y, tbl.exp, tbl.animal);       % within-recording rank correlation
    row.rho = R.rho; row.ciLo = R.ciLo; row.ciHi = R.ciHi; row.p = R.p; row.n = R.n; row.nIns = R.nIns; row.nAnimals = R.nAnimals;
catch ME
    if ~contains(ME.message, 'fewer than 2 usable insertions'), rethrow(ME); end   % only "too few data" is tolerated
    warning('Fig6Region:tooFew', '%s: too few units per recording to test.', name);   % explicit
end
dtests = [dtests; struct2table(row)];
end

function animalLegend(ax, anAll, cmap)
% Animal colour legend on axes ax (dummy markers).
hold(ax, 'on');
h = gobjects(numel(anAll), 1);                                    % one handle per animal
for k = 1:numel(anAll)
    h(k) = plot(ax, NaN, NaN, 'o', 'MarkerFaceColor', cmap(k, :), 'MarkerEdgeColor', 'none', 'DisplayName', anAll(k));
end
legend(ax, h, 'Location', 'eastoutside', 'FontSize', 7, 'Box', 'off');
end

function q = bhAdjust(p)
% Benjamini-Hochberg adjusted p-values.
[ps, o] = sort(p(:)); m = numel(ps);
qs = min(1, cummin(ps .* m ./ (1:m)', 'reverse'));               % step-up adjustment
q = zeros(m, 1); q(o) = qs;
end
