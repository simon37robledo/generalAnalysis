%% Leave-one-animal-out forests for the main figures (2026-11-27, user: summary claims must come from shown panels)
% One forest per figure x measure, read from the LOAO tables the figure scripts already write (no new statistics):
%   Fig 1  LeaveOneAnimalOut.csv                  MB - SB: z, delta rate, fraction responsive
%   Fig 2  LeaveOneAnimalOut_Fig2_SpatialTuning.csv  MB - SB spatial tuning index, unpaired (means only, one-tailed p)
%   Fig 3  LeaveOneAnimalOut_SDGm-SDGs.csv        SDGm - SDGs: z, delta rate, fraction
%   Fig 4  LeaveOneAnimalOut_MB-MBR.csv, LeaveOneAnimalOut_MB-SDGm.csv: z, delta rate, fraction
%   Fig 5  Fig5_LeaveOneAnimalOut_fractionDS.csv   fraction direction-selective vs 5% chance (MB, MG, MBR)
%   Fig 6  Fig6_region_MBvsSB_within.csv + _LOAO.csv  MB - SB inside the aDVR: z, delta rate
%   Fig 2  LeaveOneAnimalOut_Fig2_paired.csv      MB - SB spatial tuning index, paired units (2026-11-29)
% Rows: "all animals" (as the LOAO tables, 10k replicates; the figure panels use 100k, so the p may differ in the
% last digit) and "without <animal>". Figure 1 (2026-11-29): its "all animals" row is taken from the Figure 1
% struct (the panel run, 100k replicates), so the forest prints the same p and CI as the main panels.
% Panels: figN_LOAO_<measure>.jpg in Paper_figs.

d = figureDesign();                                               % output folder
P = d.paperFigs;
mLab = containers.Map({'Z-score', 'DeltaRate', 'FracResponsive'}, {'z-score difference', '\Delta firing rate difference (spikes/s)', 'fraction responsive difference'});
mFile = containers.Map({'Z-score', 'DeltaRate', 'FracResponsive'}, {'zscore', 'deltaRate', 'fraction'});

%% Figures 1, 3, 4: AllExpAnalysis LOAO tables
jobs = {'fig1', 'LeaveOneAnimalOut.csv', 'MB - SB'; 'fig3', 'LeaveOneAnimalOut_SDGm-SDGs.csv', 'MG - SG'; ...
        'fig4', 'LeaveOneAnimalOut_MB-MBR.csv', 'MB - MBR'; 'fig4', 'LeaveOneAnimalOut_MB-SDGm.csv', 'MB - MG'};
for j = 1:size(jobs, 1)
    L = readCsv(fullfile(P, jobs{j, 2}));
    for m = ["Z-score", "DeltaRate", "FracResponsive"]
        t = L(L.Metric == m, :);
        assert(height(t) >= 2 && any(t.droppedAnimal == "none"), 'LOAOForests: %s has no %s rows.', jobs{j, 2}, m);   % table layout
        t = [t(t.droppedAnimal == "none", :); t(t.droppedAnimal ~= "none", :)];   % all animals first
        lab = "without " + t.droppedAnimal; lab(1) = "all animals";
        F = table(lab, t.diffMean, t.diffCIlo, t.diffCIhi, compose("p = %s, n = %d", string(t.pFormatted), t.n), ...
            'VariableNames', {'label', 'est', 'lo', 'hi', 'txt'});
        F.txt = replace(replace(F.txt, "p = p=", "p = "), "p = p<", "p < ");   % pFormatted carries its own "p=" / "p<"
        if jobs{j, 1} == "fig1"                                   % Figure 1: the "all animals" row as in the main panels
            F(1, :) = fig1PanelRow(F(1, :), m, t.n(1), t.diffMean(1));   % 100k-replicate p and CI from the Figure 1 struct
        end
        drawForest(F, mLab(char(m)), sprintf('%s: %s', jobs{j, 3}, m), ...
            fullfile(P, sprintf('%s_LOAO_%s_%s.jpg', jobs{j, 1}, strrep(jobs{j, 3}, ' - ', ''), mFile(char(m)))), 0);
    end
end

%% Figure 2: unpaired spatial tuning index (the LOAO table has the group means and the one-tailed p)
L = readCsv(fullfile(P, 'LeaveOneAnimalOut_Fig2_SpatialTuning.csv'));
L = [L(L.leftOut == "none", :); L(L.leftOut ~= "none", :)];       % all animals first
lab = "without " + L.leftOut; lab(1) = "all animals";
F = table(lab, L.meanMB - L.meanSB, nan(height(L), 1), nan(height(L), 1), ...
    compose("p = %.3g (one-tailed), MB %d / SB %d units", L.pOneTailed, L.nMB, L.nSB), 'VariableNames', {'label', 'est', 'lo', 'hi', 'txt'});
drawForest(F, 'MB - SB mean spatial tuning index', 'MB - SB spatial tuning index (unpaired)', fullfile(P, 'fig2_LOAO_tuningIndex.jpg'), 0, 720);   % single panel, long text column

%% Figure 2: paired spatial tuning index (units responsive to both balls; written by Fig2_SpatialTuning)
L = readCsv(fullfile(P, 'LeaveOneAnimalOut_Fig2_paired.csv'));
L = [L(L.leftOut == "none", :); L(L.leftOut ~= "none", :)];       % all animals first
lab = "without " + L.leftOut; lab(1) = "all animals";             % row labels
F = table(lab, L.meanDiff, L.ciLo95, L.ciHi95, compose("p = %#.3g (one-tailed), n = %d", L.pOneTailed, L.nUnits), ...   % '#': keep trailing zeros (0.0400, not 0.04)
    'VariableNames', {'label', 'est', 'lo', 'hi', 'txt'});        % paired mean difference with its bootstrap CI
drawForest(F, 'MB - SB spatial tuning index (paired)', 'MB - SB spatial tuning index (paired)', fullfile(P, 'fig2_LOAO_tuningIndexPaired.jpg'), 0, 620);   % single panel

%% Figure 5: fraction direction-selective vs 5% chance
L = readCsv(fullfile(P, 'Fig5_LeaveOneAnimalOut_fractionDS.csv'));
A = readCsv(fullfile(P, 'Fig5_fraction_direction_selective.csv'));   % all-animal rows
F = table();
for s = ["MB", "SDGm", "MBR"]
    a = A(A.stim == s, :); t = L(L.stim == s, :);
    sl = replace(s, "SDGm", "MG");                                % paper label
    F = [F; table([sl + ": all animals"; sl + ": without " + t.dropped], [a.fracDS; t.fracDS], [a.ciLo; t.ciLo], [a.ciHi; t.ciHi], ...
        compose("p = %.3g", [a.pVsChance; t.pVsChance]), 'VariableNames', {'label', 'est', 'lo', 'hi', 'txt'})];   %#ok<AGROW>
end
F.txt(F.txt == "p = 0") = "p < 0.0001";                           % no permutation reached the observed value
drawForest(F, 'fraction direction-selective (per insertion)', 'Direction selectivity vs 5% chance', fullfile(P, 'fig5_LOAO_fractionDS.jpg'), 0.05, 620);   % single panel

%% Figure 6: MB - SB inside the aDVR (within-region test)
W = readCsv(fullfile(P, 'Fig6_region_MBvsSB_within.csv'));
L = readCsv(fullfile(P, 'Fig6_region_MBvsSB_within_LOAO.csv'));
for m = ["z", "delta rate"]
    w = W(W.region == "aDVR" & W.measure == m, :); t = L(L.region == "aDVR" & L.measure == m, :);
    assert(height(w) == 1 && height(t) >= 2, 'LOAOForests: aDVR %s rows missing.', m);
    F = table(["all animals"; "without " + t.dropped], [w.mean; t.mean], [w.ciLo; t.ciLo], [w.ciHi; t.ciHi], ...
        compose("p = %.3g", [w.p; t.p]), 'VariableNames', {'label', 'est', 'lo', 'hi', 'txt'});
    F.txt(F.txt == "p = 0") = "p < 0.0001";
    drawForest(F, sprintf('MB - SB %s inside the aDVR', m), sprintf('aDVR: MB - SB %s', m), ...
        fullfile(P, sprintf('fig6_LOAO_aDVR_%s.jpg', strrep(m, ' ', ''))), 0);
end

%% Local functions
function row = fig1PanelRow(row, metric, nLoao, meanLoao)
% Figure 1 "all animals" row from the Figure 1 struct (the source of the main panels and the summary table).
d = figureDesign();                                               % shared design (struct path)
S = load(d.structPath(d.exps, {'MB', 'RG'}), 'summaryStats', 'params');   % Figure 1 struct
D = S.summaryStats.(replace(char(metric), '-', '')).diffs(1, :);  % 'Z-score' -> 'Zscore'; the single MB - SB row
assert(D.n == nLoao && abs(D.mean - meanLoao) < 1e-9, ...
    'LOAOForests: Figure 1 struct (n %d, mean %.4f) and LOAO table (n %d, mean %.4f) differ: stale table.', D.n, D.mean, nLoao, meanLoao);   % same units
[pt, op] = formatPValue(D.p, 2 / S.params.nBootPval);             % p as printed on the panels
row.est = D.mean; row.lo = D.ciLo; row.hi = D.ciHi;               % panel mean and 95% CI
row.txt = sprintf("p %s %s, n = %d", op, pt, D.n);                % panel p
end

function T = readCsv(f)
% CSV with the header on line 1 (the LOAO tables hold long quoted text fields that confuse readtable's detection).
o = detectImportOptions(f, 'TextType', 'string', 'Delimiter', ','); o.VariableNamesLine = 1; o.DataLines = [2 Inf];
T = readtable(f, o);
end

function drawForest(F, xlab, ttl, outF, ref, wid)
% One forest panel: estimate and 95% CI per run, exact p at the right, reference line at ref.
% wid: figure width in pixels; narrow panels (three per slide) keep their text readable when scaled into the slide.
if nargin < 6, wid = 500; end                                    % default: narrow panel for the three-panel slides
fig = figure('Position', [100 100 wid 70 + 30 * height(F)]); ax = axes(fig);   % 30 px per run row
v = [F.est; F.lo; F.hi]; v = v(~isnan(v));                       % data range
lo = min([v; ref]); hi = max([v; ref]); pad = 0.08 * (hi - lo + eps);
plotTestForest(ax, F, xlim=[lo - pad, hi + pad], xlabel=xlab, fontSize=10);   % 10 pt: readable at about 4 inches wide on a slide
xline(ax, ref, 'k:');                                             % no effect (or chance level)
fprintf('%s -> %s\n', ttl, outF);                                % panel name (the slide carries the title as editable text)
exportgraphics(fig, outF, 'Resolution', 300); close(fig);
end
