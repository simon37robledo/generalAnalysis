%% REPORT SUPPLEMENTARY FIGURE 2 - per-animal results and leave-one-animal-out (LOAO) (v8, 2026-12-03)
% Committee-report redraw into panels_v8 from cached tables only (LeaveOneAnimalOut*.csv, Fig5 LOAO csv, the Figure 1 analysis struct);
% the only computation is perAnimalForest's seeded bootstrap (seed 0, 10,000 replicates), asserted equal to fig1_PerAnimal_MB-SB_Zscore.csv.
% Forests are drawn as LOAOForests.m does (same rows, same figure size 500 px x (70 + 30 rows), plotTestForest) with the axes filling the figure.
% Skill report-figure-panels: each forest is its own panel at its paper size, no titles. Letters in reading order:
%   A  moving - static ball z-score per animal, within-animal bootstrap interval (perAnimalForest)
%   B-D  leave-one-animal-out, moving - static ball: z-score, delta firing rate, fraction responsive
%   E-G  leave-one-animal-out, moving ball - moving bar: z-score, delta firing rate, fraction responsive
%   H  leave-one-animal-out, moving-ball direction selectivity (fraction direction-selective vs 5% chance, per insertion)
% Run in the MATLAB desktop session: part = "A" | "BD" | "EH" | "all".

d = figureDesign();                                               % shared design
cleanup = onCleanup(@() reportStyle('off'));                      % always restore the paper defaults, even after an error
r = reportStyle();                                                % report constants + icon switch (set AFTER the cleanup object)
if ~exist("part", "var"), part = "all"; end                       % which part
fs = figStyle();                                                  % shared font sizes
P = d.paperFigs;                                                  % Paper_figs (read only)
dpiS = get(0, 'ScreenPixelsPerInch'); pxCm = @(w, h) [w h] / dpiS * 2.54;   % pixel size of a paper script's figure -> cm

if part == "A" || part == "all"
%% A: per-animal MB - SB z-score (perAnimalForest default size), numbers asserted against the paper csv
sP = string(d.structPath(d.exps, {'MB', 'RG'}));                  % Figure 1 comparison struct
T = perAnimalForest(sP, "Pogona", {'MB', 'RG'}, 'Z-score', nBoot=10000, seed=0);   % as Fig7_SA.m / ReportFig8.m (no output file)
fig = gcf;                                                        % the forest figure just drawn
fig.Units = 'centimeters'; sz0 = fig.Position(3:4);               % size as drawn
assert(all(abs(sz0 - [9, 1.2 + 0.55 * (height(T) + 1)]) < 1e-6), 'ReportSFig2: per-animal forest is not at its default size.');   % the function's own size formula
ref = readtable(fullfile(P, 'fig1_PerAnimal_MB-SB_Zscore.csv'), 'TextType', 'string');   % paper numbers
assert(height(ref) == height(T) && isequal(string(ref.animal), string(T.animal)) && isequal(ref.nUnits, T.nUnits) && ...
    max(abs([ref.meanDiff - T.meanDiff; ref.ciLo - T.ciLo; ref.ciHi - T.ciHi])) < 1e-9, 'ReportSFig2: per-animal z differs from fig1_PerAnimal_MB-SB_Zscore.csv.');   % numbers unchanged
ax = findobj(fig, 'Type', 'axes'); xlabel(ax, {'z-score difference', '(moving - static ball)'}, 'FontSize', fs.label);   % words instead of "MB - SB"
xr = [min(T.ciLo) max(T.ciHi)]; xr = xr + 0.06 * diff(xr) * [-1 1]; xlim(ax, xr);   % x range from the plotted intervals
for hT = findobj(ax, 'Type', 'text')', if hT.FontWeight == "bold", delete(hT); end, end   % single group: the "Pogona" header is not needed
drawnow; ti = ax.TightInset; ax.Position = [ti(1) + 0.01, ti(2) + 0.01, 1 - ti(1) - ti(3) - 0.02, 1 - ti(2) - ti(4) - 0.02];   % axes fill the figure (figure size unchanged)
fprintf('A: %d animals, n %s, means %s\n', height(T), mat2str(T.nUnits'), mat2str(round(T.meanDiff', 3)));   % log
reportSavePanel(fig, "sfig2_A_per_animal_zscore", ExpectCm=sz0);  % export as drawn
close(fig);                                                       % done
end

if part == "BD" || part == "all"
%% B, C, D: LOAO moving - static ball (z-score, delta rate, fraction responsive); Figure 1 "all animals" row from the Figure 1 struct
mets = ["Z-score" "DeltaRate" "FracResponsive"]; nm = ["B_loao_zscore_MB_SB" "C_loao_deltarate_MB_SB" "D_loao_fraction_MB_SB"];   % metrics and files
want = [409 1.70 0.38 2.61 0.0031; 409 2.09 0.72 3.94 0.0031; 44 0.144 0.082 0.220 0.0001];   % recorded main-table numbers: n, mean, CI, p (fraction: 44 insertions, p < 0.0001)
labs = {'z-score difference', '\Delta firing rate difference (spikes/s)', 'fraction responsive difference'};   % x labels (as LOAOForests.m)
for k = 1:3
    [F, pv] = loaoRows(fullfile(P, 'LeaveOneAnimalOut.csv'), mets(k), d, true);   % rows of the forest + numeric LOAO p
    w = want(k, :);                                               % recorded numbers
    assert(abs(F.est(1) - w(2)) < 0.0055 && abs(F.lo(1) - w(3)) < 0.0055 && abs(F.hi(1) - w(4)) < 0.0055, 'ReportSFig2: %s all-animals row %.3f [%.3f, %.3f] differs from %.3f [%.3f, %.3f].', mets(k), F.est(1), F.lo(1), F.hi(1), w(2), w(3), w(4));   % numbers unchanged
    assert(contains(F.txt(1), sprintf('n = %d', w(1))), 'ReportSFig2: %s n differs from %d.', mets(k), w(1));   % unit count
    if k == 1, assert(min(pv(2:end)) > 0.0007 && max(pv(2:end)) < 0.0175, 'ReportSFig2: z LOAO p range %.4f-%.4f differs from 0.0008-0.017.', min(pv(2:end)), max(pv(2:end))); end   % 8 runs (CLAUDE.md / brief)
    drawForestPanel(F, labs{k}, "sfig2_" + nm(k), 500);           % panel
end
end

if part == "EH" || part == "all"
%% E, F, G: LOAO moving ball - moving bar; H: direction selectivity
mets = ["Z-score" "DeltaRate" "FracResponsive"]; nm = ["E_loao_zscore_MB_MBR" "F_loao_deltarate_MB_MBR" "G_loao_fraction_MB_MBR"];   % metrics and files
labs = {'z-score difference', '\Delta firing rate difference (spikes/s)', 'fraction responsive difference'};   % x labels (as LOAOForests.m)
for k = 1:3
    [F, ~] = loaoRows(fullfile(P, 'LeaveOneAnimalOut_MB-MBR.csv'), mets(k), d, false);   % rows of the forest
    nWant = [234 234 22]; assert(contains(F.txt(1), sprintf('n = %d', nWant(k))), 'ReportSFig2: MB - bar %s n is not %d (234 units; fraction 22 insertions).', mets(k), nWant(k));   % 234 units (CLAUDE.md), 22 insertions for the per-insertion fraction
    if k == 1, assert(abs(F.est(1) - 3.70) < 0.005 && abs(F.lo(1) - 0.59) < 0.006 && abs(F.hi(1) - 5.54) < 0.006, 'ReportSFig2: MB - bar z all-animals row differs from 3.70 [0.59, 5.54].'); end   % numbers unchanged
    if k == 2, assert(abs(F.est(1) - 4.25) < 0.005, 'ReportSFig2: MB - bar delta rate differs from +4.25.'); end   % numbers unchanged
    if k == 3, assert(abs(F.est(1) - 0.30) < 0.005, 'ReportSFig2: MB - bar fraction differs from +0.30.'); end   % numbers unchanged
    drawForestPanel(F, labs{k}, "sfig2_" + nm(k), 500);           % panel
end
% H: direction selectivity (moving ball rows of the Figure 5 LOAO table)
L = readCsvH(fullfile(P, 'Fig5_LeaveOneAnimalOut_fractionDS.csv')); A = readCsvH(fullfile(P, 'Fig5_fraction_direction_selective.csv'));   % LOAO rows, all-animal rows
a = A(A.stim == "MB", :); t = L(L.stim == "MB", :);               % moving ball only
assert(height(a) == 1 && height(t) >= 2, 'ReportSFig2: Fig5 DS rows missing.');   % table layout
assert(a.nUnits == 470 && a.nDS == 225 && a.nAnimals == 8 && abs(a.fracDS - 0.3645) < 5e-4 && abs(a.ciLo - 0.229) < 5e-4 && abs(a.ciHi - 0.506) < 5e-4, 'ReportSFig2: MB direction selectivity differs from 225/470, 0.365 [0.229, 0.506].');   % numbers unchanged
F = table(["all animals"; "without " + t.dropped], [a.fracDS; t.fracDS], [a.ciLo; t.ciLo], [a.ciHi; t.ciHi], compose("p = %.3g", [a.pVsChance; t.pVsChance]), ...
    'VariableNames', {'label', 'est', 'lo', 'hi', 'txt'});        % forest rows
F.txt(F.txt == "p = 0") = "p < 0.0001";                           % no permutation reached the observed value
assert(all(t.fracDS > 0.05 & t.ciLo > 0.05), 'ReportSFig2: a leave-one-out run of the MB direction selectivity is not above chance.');   % 8/8 runs above chance
drawForestPanel(F, 'fraction direction-selective (per insertion)', "sfig2_H_loao_direction_selectivity_MB", 620, 0.05);   % panel (the paper forest holds MB, MG and MBR; this one keeps its MB rows, 30 px per row)
end

%% Local functions
function [F, pv] = loaoRows(csv, metric, d, fig1)
% Forest rows of one LOAO table and metric (as LOAOForests.m): all animals first, then "without <animal>"; pv = numeric p of each row.
L = readCsvH(csv);                                                % LOAO table (header on line 1)
t = L(L.Metric == metric, :);                                     % this metric
assert(height(t) >= 2 && any(t.droppedAnimal == "none"), 'ReportSFig2: %s has no %s rows.', csv, metric);   % table layout
t = [t(t.droppedAnimal == "none", :); t(t.droppedAnimal ~= "none", :)];   % all animals first
lab = "without " + t.droppedAnimal; lab(1) = "all animals";       % row labels
F = table(lab, t.diffMean, t.diffCIlo, t.diffCIhi, compose("p = %s, n = %d", string(t.pFormatted), t.n), 'VariableNames', {'label', 'est', 'lo', 'hi', 'txt'});   % rows
F.txt = replace(replace(F.txt, "p = p=", "p = "), "p = p<", "p < ");   % pFormatted carries its own "p=" / "p<"
pv = t.pValue;                                                    % numeric p per row
if fig1                                                           % Figure 1: the "all animals" row as in the main panels (100k replicates, struct)
    S = load(d.structPath(d.exps, {'MB', 'RG'}), 'summaryStats', 'params');   % Figure 1 struct
    D = S.summaryStats.(replace(char(metric), '-', '')).diffs(1, :);   % 'Z-score' -> 'Zscore'; the single MB - SB row
    assert(D.n == t.n(1) && abs(D.mean - t.diffMean(1)) < 1e-9, 'ReportSFig2: Figure 1 struct (n %d) and the LOAO table (n %d) differ: stale table.', D.n, t.n(1));   % same units
    [pt, op] = formatPValue(D.p, 2 / S.params.nBootPval);         % p as printed on the main panels
    F.est(1) = D.mean; F.lo(1) = D.ciLo; F.hi(1) = D.ciHi; F.txt(1) = sprintf("p %s %s, n = %d", op, pt, D.n);   % panel row
end
end

function T = readCsvH(f)
% CSV with the header on line 1 (the LOAO tables hold long quoted text fields that confuse readtable's detection).
o = detectImportOptions(f, 'TextType', 'string', 'Delimiter', ','); o.VariableNamesLine = 1; o.DataLines = [2 Inf];
T = readtable(f, o);
end

function drawForestPanel(F, xlab, name, wid, ref)
% One forest panel as LOAOForests.m drawForest (figure 'wid' x (70 + 30 rows) px), axes filling the figure, exported as drawn.
if nargin < 5, ref = 0; end                                       % reference line (no effect; chance level for direction selectivity)
assert(height(F) >= 4, 'ReportSFig2: %s has %d rows, expected one per run plus all animals.', name, height(F));   % >= 3 animals + all
fig = figure('Position', [100 100 wid 70 + 30 * height(F)], 'Color', 'w'); ax = axes(fig);   % 30 px per run row
v = [F.est; F.lo; F.hi]; v = v(~isnan(v));                        % data range
lo = min([v; ref]); hi = max([v; ref]); pad = 0.08 * (hi - lo + eps);   % padded range
plotTestForest(ax, F, xlim=[lo - pad, hi + pad], xlabel=xlab);    % forest at the shared (figStyle) text size
xline(ax, ref, 'k:');                                             % no effect (or chance level)
drawnow; ti = ax.TightInset; ax.Position = [ti(1) + 0.01, ti(2) + 0.01, 1 - ti(1) - ti(3) - 0.02, 1 - ti(2) - ti(4) - 0.02];   % axes fill the figure (figure size unchanged)
fig.Units = 'centimeters'; sz = fig.Position(3:4); dpiS = get(0, 'ScreenPixelsPerInch');   % drawn size (cm)
assert(all(abs(sz - [wid 70 + 30 * height(F)] / dpiS * 2.54) < 1e-3), 'ReportSFig2: %s is not the paper script size.', name);   % size as the paper script draws it
reportSavePanel(fig, name, ExpectCm=sz);                          % export as drawn
close(fig);                                                       % done
end
