%% REPORT SUPPLEMENTARY FIGURE 7 - single units vs multi-units, every comparison in one forest (v8, 2026-12-03)
% Committee-report redraw into panels_v8 from cached results only. The table of SFig1_MultiUnitForest.m is rebuilt here from the stored analysis
% structs (Paper_figs and Paper_figs\Sensitivity_mua) and their leave-one-animal-out (LOAO) tables with the same logic, and asserted equal to
% Stats summary tables\SFig1_MUA_forest.csv (n, estimate, 95% CI, p, LOAO agree / runs for all 56 rows). Nothing is recomputed.
% Forests are drawn as that script does (plotTestForest, 640 px wide, rows 24 px, figStyle small text), without titles; the comparison headers are
% stimulus icons joined by a minus sign. Rows per comparison: single units (responsive), single units (all present), multi-units (responsive),
% multi-units (all present); multi-units are blue. Text right of each row: exact p, n units, LOAO runs that keep the result.
% Letters in reading order:
%   A  Pogona, z-score difference | B  Pogona, delta firing rate difference | C  Laudakia, z-score difference | D  Laudakia, delta firing rate difference
% Run in the MATLAB desktop session (one part).

d = figureDesign();                                               % shared design (main, single-unit paths)
cleanup = onCleanup(@() reportStyle('off'));                      % always restore the paper defaults, even after an error
r = reportStyle();                                                % report constants + icon switch (set AFTER the cleanup object)
fs = figStyle();                                                  % shared font sizes
P = d.paperFigs;                                                  % Paper_figs
assert(~contains(P, 'Sensitivity'), 'ReportSFig7: run with analysisVariant('''') (main paths).');   % never inside the variant
M = fullfile(P, 'Sensitivity_mua');                               % multi-unit outputs
dpiS = get(0, 'ScreenPixelsPerInch'); pxCm = @(w, h) [w h] / dpiS * 2.54;   % pixel size of a paper script's figure -> cm
expsSA = [28:32 44 45 47 48 56 98]; expsSASDG = [28:32 56];       % Laudakia recordings (as SFig1_MultiUnitForest.m)
jobs = { ...                                                      % {species, label, recordings, stimuli, single-unit LOAO stem, multi-unit LOAO stem}
    "Pogona",   "MB - SB",  d.exps,    {'MB', 'RG'},     "LeaveOneAnimalOut",          "LeaveOneAnimalOut_MUA_Fig1_MB-RG"; ...
    "Pogona",   "MG - SG",  d.expsSDG, {'SDGm', 'SDGs'}, "LeaveOneAnimalOut_SDGm-SDGs", "LeaveOneAnimalOut_MUA_SDGm-SDGs"; ...
    "Pogona",   "MB - MG",  d.expsSDG, {'MB', 'SDGm'},   "LeaveOneAnimalOut_MB-SDGm",  "LeaveOneAnimalOut_MUA_MB-SDGm"; ...
    "Pogona",   "MB - MBR", d.exps,    {'MB', 'MBR'},    "LeaveOneAnimalOut_MB-MBR",   "LeaveOneAnimalOut_MUA_MB-MBR"; ...
    "Pogona",   "SB - SG",  d.expsSDG, {'RG', 'SDGs'},   "LeaveOneAnimalOut_RG-SDGs",  "LeaveOneAnimalOut_MUA_RG-SDGs"; ...
    "Laudakia", "MB - SB",  expsSA,    {'MB', 'RG'},     "LeaveOneAnimalOut_SA_MB-RG", "LeaveOneAnimalOut_MUA_SA_MB-RG"; ...
    "Laudakia", "MG - SG",  expsSASDG, {'SDGm', 'SDGs'}, "LeaveOneAnimalOut_SA_SDGm-SDGs", "LeaveOneAnimalOut_MUA_SA_SDGm-SDGs"};
variants = {"single units", "", ""; "single units, all present", "_allPresent", ""; ...
            "multi-units", "", "mua"; "multi-units, all present", "_allPresent", "mua"};   % {row label, struct/LOAO suffix, folder}
metrics = ["Zscore", "DeltaRate"]; loaoMetric = containers.Map({'Zscore', 'DeltaRate'}, {'Z-score', 'DeltaRate'});   % struct fields; LOAO table names

%% Rebuild the table from the structs (as SFig1_MultiUnitForest.m) and compare with the published csv
R = table();                                                      % one row per comparison x variant x measure
for j = 1:size(jobs, 1)
    base = d.structPath(jobs{j, 3}, jobs{j, 4}); [~, fn, ext] = fileparts(base);   % single-unit struct and its file name
    for v = 1:size(variants, 1)
        sfx = variants{v, 2}; folder = P; stem = jobs{j, 5};      % suffix, folder, LOAO stem
        if variants{v, 3} == "mua", folder = M; stem = jobs{j, 6}; end   % multi-units
        sf = fullfile(folder, replace(string(fn) + ext, '_analysisStruct.mat', sfx + "_analysisStruct.mat"));   % struct path
        if stem == "LeaveOneAnimalOut" && sfx ~= "", stem = "LeaveOneAnimalOut_MB-RG"; end   % Fig 1 all-present table is named by its pair
        lf = fullfile(folder, stem + sfx + ".csv");               % its LOAO table
        assert(isfile(sf) && isfile(lf), 'ReportSFig7: missing %s or %s.', sf, lf);   % fail loudly
        S = load(sf, 'summaryStats', 'params'); L = readCsvH(lf); % panel-run results; LOAO runs
        for m = metrics
            D = S.summaryStats.(m).diffs;                         % pairwise difference table
            assert(height(D) == 1, 'ReportSFig7: %s holds %d %s pairs.', sf, height(D), m);   % one pair per struct
            t = L(L.Metric == loaoMetric(char(m)), :); a = t(t.droppedAnimal == "none", :);   % this measure's LOAO rows; all-animal row
            assert(height(a) == 1 && a.n == D.n && abs(a.diffMean - D.mean) < 1e-9, 'ReportSFig7: %s and %s differ (stale table).', sf, lf);   % same units
            o = t(t.droppedAnimal ~= "none", :); nAgree = sum(o.pValue < 0.05 & sign(o.diffMean) == sign(D.mean));   % runs that keep the result
            [pt, op] = formatPValue(D.p, 2 / S.params.nBootPval);   % p as printed on the panels
            R = [R; table(jobs{j, 1}, jobs{j, 2}, string(variants{v, 1}), m, D.n, D.nAnimals, D.mean, D.ciLo, D.ciHi, D.p, ...
                string(op) + " " + string(pt), nAgree, height(o), 'VariableNames', ...
                {'species', 'comparison', 'units', 'measure', 'n', 'nAnimals', 'est', 'lo', 'hi', 'p', 'pText', 'loaoAgree', 'loaoRuns'})];   %#ok<AGROW>
        end
    end
end
Rc = readtable(fullfile(P, 'Stats summary tables', 'SFig1_MUA_forest.csv'), 'TextType', 'string');   % published table
assert(height(Rc) == height(R) && height(R) == 56, 'ReportSFig7: %d rebuilt rows vs %d in the csv (expected 56).', height(R), height(Rc));   % 7 comparisons x 4 x 2
assert(isequal(string(Rc.species), string(R.species)) && isequal(string(Rc.comparison), string(R.comparison)) && isequal(string(Rc.units), string(R.units)) && isequal(string(Rc.measure), string(R.measure)), 'ReportSFig7: row order differs from the csv.');   % same rows
assert(isequal(Rc.n, R.n) && isequal(Rc.loaoAgree, R.loaoAgree) && isequal(Rc.loaoRuns, R.loaoRuns) && max(abs([Rc.est - R.est; Rc.lo - R.lo; Rc.hi - R.hi; Rc.p - R.p])) < 1e-9 && isequal(string(Rc.pText), string(R.pText)), 'ReportSFig7: rebuilt numbers differ from SFig1_MUA_forest.csv.');   % numbers unchanged
% recorded numbers (CLAUDE.md, 2026-12-01): Pogona z, multi-units responsive, all p <= 0.0078; Laudakia MB-SB 943 p 0.566, MG-SG 500 p 0.039
q = R(R.species == "Pogona" & R.measure == "Zscore" & R.units == "multi-units", :);   % Pogona z, multi-units
assert(all(q.p <= 0.0078) && q.n(q.comparison == "MB - SB") == 5083 && abs(q.est(q.comparison == "MB - SB") - 1.17) < 0.005 && q.n(q.comparison == "MG - SG") == 1654, 'ReportSFig7: Pogona multi-unit z differs from the recorded numbers.');   % recorded numbers
qa = R(R.species == "Laudakia" & R.measure == "Zscore" & R.units == "multi-units", :);   % Laudakia z, multi-units
assert(qa.n(qa.comparison == "MB - SB") == 943 && abs(qa.p(qa.comparison == "MB - SB") - 0.566) < 0.0005 && qa.n(qa.comparison == "MG - SG") == 500 && abs(qa.p(qa.comparison == "MG - SG") - 0.039) < 0.0005, 'ReportSFig7: Laudakia multi-unit z differs from the recorded numbers.');   % recorded numbers
fprintf('ReportSFig7: 56 rows rebuilt from the structs equal the csv.\n');   % log

%% Panels
xl = containers.Map({'Zscore', 'DeltaRate'}, {'z-score difference', '\Delta firing rate difference (spikes/s)'});   % x labels
letters = ["A" "B"; "C" "D"]; nm = ["zscore" "deltarate"]; sps = ["Pogona" "Laudakia"]; spTag = ["pogona" "laudakia"];   % letters per species x measure
for si = 1:2
    for mi = 1:2
        m = metrics(mi); F = R(R.species == sps(si) & R.measure == m, :);   % rows of this panel
        F.label = F.units; F.group = F.comparison;                % row label, bold group header (replaced by icons below)
        F.txt = compose("p %s, n = %d, LOAO %d/%d", F.pText, F.n, F.loaoAgree, F.loaoRuns);   % exact p, units, LOAO
        F.color = repmat([0 0 0], height(F), 1);                  % single units black
        F.color(startsWith(F.units, "multi"), :) = repmat([0.20 0.45 0.70], sum(startsWith(F.units, "multi")), 1);   % multi-units blue
        v = [F.est; F.lo; F.hi; 0]; pad = 0.08 * (max(v) - min(v));   % data range with zero
        nRows = height(F) + numel(unique(F.group)); hPx = 90 + 24 * nRows;   % rows incl. headers; paper script height
        fig = figure('Color', 'w', 'Position', [100 100 640 hPx]); ax = axes(fig);   % forest axes
        plotTestForest(ax, F(:, {'label', 'est', 'lo', 'hi', 'txt', 'group', 'color'}), xlim = [min(v) - pad, max(v) + pad], xlabel = xl(char(m)), fontSize = fs.small);   % shared forest style
        hdr = findobj(ax, 'Type', 'text', 'FontWeight', 'bold');  % comparison headers (bold text)
        yh = arrayfun(@(h) h.Position(2), hdr); labh = string(arrayfun(@(h) h.String, hdr, 'UniformOutput', false)); delete(hdr);   % remember their rows, then remove the text
        drawnow; ti = ax.TightInset; ax.Position = [ti(1) + 0.01, ti(2) + 0.01, 1 - ti(1) - ti(3) - 0.02, 1 - ti(2) - ti(4) - 0.02];   % axes fill the figure (figure size unchanged)
        xlim(ax, xlim(ax)); ylim(ax, ylim(ax));                   % freeze limits (icons are placed from them)
        for k = 1:numel(yh)                                       % header = icon - icon in the label column
            parts = strtrim(split(labh(k), " - "));               % the two stimuli of the comparison
            x0 = ax.XLim(1);                                      % left edge of the data range
            ax.Units = 'centimeters'; cmPerData = diff(ax.XLim) / ax.Position(3); ax.Units = 'normalized';   % data units per cm of the axes width
            stimIcon(ax, x0, yh(k), parts(2), sizeCm = 0.5, dxCm = -0.4);   % second stimulus, just left of the axis
            text(ax, x0 - 0.85 * cmPerData, yh(k), char(8722), 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', 'FontSize', fs.axes, 'Clipping', 'off');   % minus sign between the icons
            stimIcon(ax, x0, yh(k), parts(1), sizeCm = 0.5, dxCm = -1.3);   % first stimulus
        end
        sz = fig.Position(3:4); fig.Units = 'centimeters';
        assert(all(abs(fig.Position(3:4) - [640 hPx] / dpiS * 2.54) < 1e-3), 'ReportSFig7: forest is not the paper script size.');   % size as the paper script draws it
        reportSavePanel(fig, "sfig7_" + letters(si, mi) + "_" + spTag(si) + "_" + nm(mi), ExpectCm = pxCm(640, hPx));   % export as drawn
        close(fig);                                               % done
    end
end

%% Local functions
function T = readCsvH(f)
% CSV with the header on line 1 (LOAO tables hold long quoted text fields that confuse readtable's detection).
o = detectImportOptions(f, 'TextType', 'string', 'Delimiter', ','); o.VariableNamesLine = 1; o.DataLines = [2 Inf];
T = readtable(f, o);
end
