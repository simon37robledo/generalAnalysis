%% SUPPLEMENTARY to Figure 1 - single units vs multi-units, every comparison in one forest (2026-12-01)
% Reads results already computed (no new statistics):
%   single units : the main analysis structs in Paper_figs (written by Fig1, Fig3, Fig4, Fig7_SA)
%   multi-units  : the structs in Paper_figs\Sensitivity_mua (written by SFig1_MultiUnit)
% Each comparison has four rows: single units (responsive), single units (all present), multi-units
% (responsive), multi-units (all present). Estimate, 95% CI and p come from the struct (the panel run,
% 100k replicates); the leave-one-animal-out count (runs with p < 0.05 and the same sign / runs) comes
% from the LOAO table of the same struct, whose n and mean are asserted equal to the struct's.
% Multi-units are NOT independent of the single units (same channels, often the same neurons): a
% robustness check of the sorting step, not new evidence. Null calibration at multi-unit rates (20-100 Hz,
% 240 simulated units per cell): grid MB 3-6%, SB 3-7.5%, gratings 4-9% (SDGm at 100 Hz 8.8%), MBR 5-7.5%.
% Panels: sfig1_MUA_forest_Pogona_<measure>.jpg, sfig1_MUA_forest_Laudakia_<measure>.jpg; table
% Stats summary tables\SFig1_MUA_forest.csv.

d = figureDesign();                                               % shared design (main, single-unit paths)
P = d.paperFigs;                                                  % Paper_figs
assert(~contains(P, 'Sensitivity'), 'SFig1_MultiUnitForest: run with analysisVariant('''') (main paths).');   % never inside the variant
M = fullfile(P, 'Sensitivity_mua');                               % multi-unit outputs (SFig1_MultiUnit)
expsSA = [28:32 44 45 47 48 56 98]; expsSASDG = [28:32 56];       % Laudakia recordings (as Fig7_SA / SFig1_MultiUnit)
% {species, label, recordings, stimuli, single-unit LOAO stem, multi-unit LOAO stem}
jobs = { ...
    "Pogona",   "MB - SB",  d.exps,    {'MB', 'RG'},     "LeaveOneAnimalOut",          "LeaveOneAnimalOut_MUA_Fig1_MB-RG"; ...
    "Pogona",   "MG - SG",  d.expsSDG, {'SDGm', 'SDGs'}, "LeaveOneAnimalOut_SDGm-SDGs", "LeaveOneAnimalOut_MUA_SDGm-SDGs"; ...
    "Pogona",   "MB - MG",  d.expsSDG, {'MB', 'SDGm'},   "LeaveOneAnimalOut_MB-SDGm",  "LeaveOneAnimalOut_MUA_MB-SDGm"; ...
    "Pogona",   "MB - MBR", d.exps,    {'MB', 'MBR'},    "LeaveOneAnimalOut_MB-MBR",   "LeaveOneAnimalOut_MUA_MB-MBR"; ...
    "Pogona",   "SB - SG",  d.expsSDG, {'RG', 'SDGs'},   "LeaveOneAnimalOut_RG-SDGs",  "LeaveOneAnimalOut_MUA_RG-SDGs"; ...
    "Laudakia", "MB - SB",  expsSA,    {'MB', 'RG'},     "LeaveOneAnimalOut_SA_MB-RG", "LeaveOneAnimalOut_MUA_SA_MB-RG"; ...
    "Laudakia", "MG - SG",  expsSASDG, {'SDGm', 'SDGs'}, "LeaveOneAnimalOut_SA_SDGm-SDGs", "LeaveOneAnimalOut_MUA_SA_SDGm-SDGs"};
variants = {"single units", "", ""; "single units, all present", "_allPresent", ""; ...
            "multi-units", "", "mua"; "multi-units, all present", "_allPresent", "mua"};   % {row label, struct/LOAO suffix, folder}
metrics = ["Zscore", "DeltaRate"];                                % struct field names
loaoMetric = containers.Map({'Zscore', 'DeltaRate'}, {'Z-score', 'DeltaRate'});   % LOAO table names of the same measures

%% Collect the rows
R = table();                                                      % one row per comparison x variant x measure
for j = 1:size(jobs, 1)
    base = d.structPath(jobs{j, 3}, jobs{j, 4});                  % single-unit struct of this comparison
    [~, fn, ext] = fileparts(base);                               % its file name (same name in Sensitivity_mua)
    for v = 1:size(variants, 1)
        sfx = variants{v, 2};                                     % '' or '_allPresent'
        folder = P; stem = jobs{j, 5}; if variants{v, 3} == "mua", folder = M; stem = jobs{j, 6}; end   % single or multi-units
        sf = fullfile(folder, replace(string(fn) + ext,'_analysisStruct.mat', sfx + "_analysisStruct.mat"));   % struct path
        if stem == "LeaveOneAnimalOut" && sfx ~= "", stem = "LeaveOneAnimalOut_MB-RG"; end   % Fig 1 all-present table is named by its pair (Fig1_MBvsRG.m line 29)
        lf = fullfile(folder, stem + sfx + ".csv");               % its LOAO table
        assert(isfile(sf), 'SFig1_MultiUnitForest: missing struct %s.', sf);   % fail loudly
        assert(isfile(lf), 'SFig1_MultiUnitForest: missing LOAO table %s.', lf);
        S = load(sf, 'summaryStats', 'params');                   % pooled results (the panel run)
        L = readCsv(lf);                                          % leave-one-animal-out runs
        for m = metrics
            D = S.summaryStats.(m).diffs;                         % pairwise difference table
            assert(height(D) == 1, 'SFig1_MultiUnitForest: %s holds %d %s pairs, expected 1.', sf, height(D), m);   % one pair per struct
            t = L(L.Metric == loaoMetric(char(m)), :);            % this measure's LOAO rows
            a = t(t.droppedAnimal == "none", :);                  % all-animal row of the table
            assert(height(a) == 1 && a.n == D.n && abs(a.diffMean - D.mean) < 1e-9, ...
                'SFig1_MultiUnitForest: %s (n %d, mean %.4f) and %s differ: stale table.', sf, D.n, D.mean, lf);   % same units
            o = t(t.droppedAnimal ~= "none", :);                  % one row per left-out animal
            nAgree = sum(o.pValue < 0.05 & sign(o.diffMean) == sign(D.mean));   % runs that keep the result
            [pt, op] = formatPValue(D.p, 2 / S.params.nBootPval); % p as printed on the panels
            R = [R; table(jobs{j, 1}, jobs{j, 2}, string(variants{v, 1}), m, D.n, D.nAnimals, D.mean, D.ciLo, D.ciHi, D.p, ...
                string(op) + " " + string(pt), nAgree, height(o), 'VariableNames', ...
                {'species', 'comparison', 'units', 'measure', 'n', 'nAnimals', 'est', 'lo', 'hi', 'p', 'pText', 'loaoAgree', 'loaoRuns'})];   %#ok<AGROW>
        end
    end
end
writetable(R, fullfile(P, 'Stats summary tables', 'SFig1_MUA_forest.csv'));   % supplementary table
disp(R(:, {'species', 'comparison', 'units', 'measure', 'n', 'est', 'lo', 'hi', 'pText', 'loaoAgree', 'loaoRuns'}));   % console

%% Forest panels: one per species x measure, grouped by comparison
paperFigPrefix('sfig1_MUA');                                      % panels named sfig1_MUA_<panel>
xl = containers.Map({'Zscore', 'DeltaRate'}, {'z-score difference', '\Delta firing rate difference (spikes/s)'});   % x labels
for sp = ["Pogona", "Laudakia"]
    for m = metrics
        F = R(R.species == sp & R.measure == m, :);               % rows of this panel
        F.label = F.units; F.group = F.comparison;                % row label, bold group header
        F.txt = compose("p %s, n = %d, LOAO %d/%d", F.pText, F.n, F.loaoAgree, F.loaoRuns);   % exact p, units, LOAO
        F.color = repmat([0 0 0], height(F), 1);                  % single units black
        F.color(startsWith(F.units, "multi"), :) = repmat([0.20 0.45 0.70], sum(startsWith(F.units, "multi")), 1);   % multi-units blue
        v = [F.est; F.lo; F.hi; 0]; pad = 0.08 * (max(v) - min(v));   % data range with zero
        fig = figure('Color', 'w', 'Position', [100 100 640, 90 + 24 * (height(F) + numel(unique(F.group)))]);   % 24 px per row + room for the x label
        ax = axes(fig);                                           % forest axes
        plotTestForest(ax, F(:, {'label', 'est', 'lo', 'hi', 'txt', 'group', 'color'}), xlim=[min(v) - pad, max(v) + pad], ...
            xlabel=xl(char(m)), fontSize=figStyle().small);       % shared forest style
        hdr = findobj(ax, 'Type', 'text', 'FontWeight', 'bold');  % comparison headers (drawn at the left data edge)
        for h = hdr', h.Position(1) = ax.XLim(1) - 0.015 * diff(ax.XLim); h.HorizontalAlignment = 'right'; end   % into the label column, clear of the zero line and the y axis
        out = sprintf('forest_%s_%s', sp, m);                     % panel name
        printFig(fig, out, P);                                    % -> Paper_figs\sfig1_MUA_forest_<species>_<measure>.jpg
        close(fig);
    end
end

%% Talk panel (2026-12-01): z only, responsive single units vs multi-units, larger text (the full forest is unreadable on a slide)
for sp = ["Pogona", "Laudakia"]
    F = R(R.species == sp & R.measure == "Zscore" & ismember(R.units, ["single units", "multi-units"]), :);   % two rows per comparison
    F.label = F.units; F.group = F.comparison;                    % row label, bold group header
    F.txt = compose("p %s, n = %d, LOAO %d/%d", F.pText, F.n, F.loaoAgree, F.loaoRuns);   % exact p, units, LOAO
    F.color = repmat([0 0 0], height(F), 1);                      % single units black
    F.color(F.units == "multi-units", :) = repmat([0.20 0.45 0.70], sum(F.units == "multi-units"), 1);   % multi-units blue
    v = [F.est; F.lo; F.hi; 0]; pad = 0.08 * (max(v) - min(v));   % data range with zero
    fig = figure('Color', 'w', 'Position', [100 100 900, 110 + 34 * (height(F) + numel(unique(F.group)))]);   % 34 px per row
    ax = axes(fig);                                               % forest axes
    plotTestForest(ax, F(:, {'label', 'est', 'lo', 'hi', 'txt', 'group', 'color'}), xlim=[min(v) - pad, max(v) + pad], ...
        xlabel='z-score difference', fontSize=12);                % slide-size text
    hdr = findobj(ax, 'Type', 'text', 'FontWeight', 'bold');      % comparison headers
    for h = hdr', h.Position(1) = ax.XLim(1) - 0.015 * diff(ax.XLim); h.HorizontalAlignment = 'right'; end   % into the label column
    printFig(fig, sprintf('forest_%s_Zscore_talk', sp), P);       % -> sfig1_MUA_forest_<species>_Zscore_talk.jpg
    close(fig);
end

%% Talk panel with both measures (2026-12-01, user: where z is not significant, show the firing rate too)
% Left: z-score difference (row labels, p); right: delta firing rate difference (p only), same rows.
for sp = ["Pogona", "Laudakia"]
    nRow = sum(R.species == sp & R.measure == "Zscore" & ismember(R.units, ["single units", "multi-units"]));   % rows per measure
    figH = 150 + 34 * (nRow + numel(unique(R.comparison(R.species == sp))));   % figure height (px): rows + x-label margin
    fig = figure('Color', 'w', 'Position', [100 100 1500, figH]);  % one wide figure
    xls = {'z-score difference', '\Delta firing rate difference (spikes/s)'};   % x labels
    b = 110 / figH; hgt = 1 - b - 0.03;                            % fixed 110 px below the axes for ticks and x label
    pos = {[0.11 b 0.34 hgt], [0.50 b 0.34 hgt]};                  % axes boxes: z (with labels) | delta rate, no empty gap
    for k = 1:2
        F = R(R.species == sp & R.measure == metrics(k) & ismember(R.units, ["single units", "multi-units"]), :);   % this measure's rows
        F.label = F.units; F.group = F.comparison;                % row label, bold group header
        F.txt = compose("p %s", F.pText);                         % exact p only (n and LOAO are in the z-only panel and the CSV)
        F.color = repmat([0 0 0], height(F), 1);                  % single units black
        F.color(F.units == "multi-units", :) = repmat([0.20 0.45 0.70], sum(F.units == "multi-units"), 1);   % multi-units blue
        v = [F.est; F.lo; F.hi; 0]; pad = 0.08 * (max(v) - min(v));   % data range with zero
        ax = axes(fig, 'Position', pos{k});                       % this measure's axes
        plotTestForest(ax, F(:, {'label', 'est', 'lo', 'hi', 'txt', 'group', 'color'}), xlim=[min(v) - pad, max(v) + pad], ...
            xlabel=xls{k}, fontSize=12, textWidth=0.6);           % slide-size text, short p column
        hdr = findobj(ax, 'Type', 'text', 'FontWeight', 'bold');  % comparison headers
        if k == 1
            for h = hdr', h.Position(1) = ax.XLim(1) - 0.015 * diff(ax.XLim); h.HorizontalAlignment = 'right'; end   % into the label column
        else
            delete(hdr); ax.YTickLabel = [];                      % right panel: rows already labelled on the left
        end
    end
    printFig(fig, sprintf('forest_%s_ZandRate_talk', sp), P);     % -> sfig1_MUA_forest_<species>_ZandRate_talk.jpg
    close(fig);
end

%% Local functions
function T = readCsv(f)
% CSV with the header on line 1 (LOAO tables hold long quoted text fields that confuse readtable's detection).
o = detectImportOptions(f, 'TextType', 'string', 'Delimiter', ','); o.VariableNamesLine = 1; o.DataLines = [2 Inf];
T = readtable(f, o);
end

function printFig(fig, name, folder)
% Save a panel as <prefix>_<name>.jpg (paperFigPrefix) at 300 dpi.
pre = paperFigPrefix();                                           % current panel prefix, with its trailing '_'
exportgraphics(fig, fullfile(folder, sprintf('%s%s.jpg', pre, name)), 'Resolution', 300);   % panel file
fprintf('saved %s%s.jpg\n', pre, name);                           % console
end
