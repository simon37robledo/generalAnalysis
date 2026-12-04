%% REPORT FIGURE 8 - Laudakia vulgaris, panels A-G (v7, 2026-12-03)
% Committee-report redraw into panels_v7 from cached results only (overwrite=false, overwriteStats=false: no statistic
% is recomputed). Calls copied from paperFigures\Fig7_SA.m and SFig1_MultiUnitForest.m. v7 rule (skill report-figure-panels): nothing
% is resized after drawing (no FigSizeCm): the population rasters are the paper figure (12 x 10 cm, aspect 1.2) cut into one PNG per
% tile (A, B), every other panel keeps the size its plotting function gives. Figures are caught by reportCapture
% (VStimAnalysis.printFig hook), so nothing is written to Paper_figs. Run in the MATLAB desktop session (rasters need it):
% part = "AB" | "C" | "DE" | "F" | "G" | "all" (the MATLAB tool stops a call after ~2 min).

d = figureDesign();                                               % shared design
cleanup = onCleanup(@() cleanupReport());                         % always restore the paper defaults, even after an error
r = reportStyle();                                                % report constants + icon switch (set AFTER the cleanup object)
reportCapture('on');                                              % catch figures instead of printing them
paperFigPrefix('fig8r');                                          % prefix only used in caught names (nothing is written)
if ~exist("part", "var"), part = "all"; end                       % which part to run
expsMBSB = [28:32 44 45 47 48 56 98];                             % Laudakia MB vs SB recordings (as Fig7_SA.m)
expsSDG  = [28:32 56];                                            % Laudakia recordings with usable gratings (as Fig7_SA.m)
fs = figStyle();                                                  % shared font sizes
dpiS = get(0, 'ScreenPixelsPerInch'); pxCm = @(w, h) [w h] / dpiS * 2.54;   % pixel size of a paper script's figure -> cm
xl = "Time from onset (ms)";                                      % x label of the PSTHs (no stimulus words)

if part == "AB" || part == "all"
%% A, B: population rasters, moving ball (A) and static ball (B), split-half trials, one z scale, no titles; the paper figure cut into its two tiles
plotRaster_MultiExp(expsMBSB, d.rasterArgs{:}, overwrite=false, stimTypes=["MB","RG"], unionUnits=true, ...
    postStimPer=struct('MB', 2300, 'RG', 500), offsetSegMs=500, ...   % as Fig7_SA.m, cached rasters, default figure size (12 x 10 cm)
    XLabelText="Time from onset | offset (s)", GroupIcons=true, GroupLabelFit=true);   % short x label; group labels = stimulus icon + n
figAB = reportCapture('get', 'Raster-');                          % caught population raster (both tiles + colourbar)
assertPaperSize(figAB, "fig7_Raster-MB-RG-all_union_cv_mbOnset_onOff.jpg");   % still the paper size (1418 x 1182 px, aspect 1.2)
reportSplitFigure(figAB, ["fig8_A_raster_MB" "fig8_B_raster_SB"], PadCm=0.3);   % one PNG per tile (original sub-sizes); B keeps the colourbar
checkNotBlank(r.outDir, "fig8_A_raster_MB"); checkNotBlank(r.outDir, "fig8_B_raster_SB");   % rasters must not be blank
end

if part == "C" || part == "all"
reportCapture('clear');                                           % forget earlier catches
%% C: population PSTH, moving ball vs static ball (onset | offset), paper size
psthMB = d.setArg(d.psthArgs, 'postStim', 2300);                  % MB onset segment (ms), as Fig7_SA.m
plotPSTH_MultiExp(expsMBSB, psthMB{:}, overwrite=false, stimTypes={"MB","RG"}, unionResponsive=true, requireAllStims=true, ...
    splitPanels=true, capMs=struct('RG', 500), offsetSegMs=500, XLabelText=xl);   % cached PSTHs, default size, short label
reportSavePanel(reportCapture('get', 'PSTH-'), "fig8_C_population_PSTH", PaperJpg="fig7_PSTH-MB-RG_allStims_cv_mbOnset_onOff.jpg");   % export as drawn, size asserted
end

if part == "DE" || part == "all"
%% D, E: per-animal MB - SB difference, Pogona and Laudakia on one axis (z-score; delta rate), perAnimalForest default size
reportCapture('clear');                                           % forget earlier catches
specs = {'Z-score', 'fig8_D_per_animal_zscore', {'z-score difference', '(moving - static ball)'}; ...
         'DeltaRate', 'fig8_E_per_animal_deltarate', {'\Delta rate difference', 'moving - static (spk/s)'}};   % metric, file, x label
sPaths = [string(d.structPath(d.exps, {'MB','RG'})), string(d.structPath(expsMBSB, {'MB','RG'}))];   % Pogona and Laudakia comparison structs
for k = 1:size(specs, 1)
    T = perAnimalForest(sPaths, ["Pogona" "L. vulgaris"], {'MB','RG'}, specs{k, 1}, nBoot=10000, seed=0);   % as Fig7_SA.m (no output file)
    fig = gcf;                                                    % the forest figure just drawn (its default size is kept)
    fig.Units = 'centimeters'; sz0 = fig.Position(3:4);           % size before any label change
    assert(all(abs(sz0 - [9, 1.2 + 0.55 * (height(T) + numel(sPaths))]) < 1e-6), 'ReportFig8: forest %s is not at its default size.', specs{k, 2});   % the function's own size formula
    ax = findobj(fig, 'Type', 'axes'); xlabel(ax, specs{k, 3}, 'FontSize', fs.label);   % short two-line x label
    xr = [min(T.ciLo) max(T.ciHi)]; xr = xr + 0.06 * diff(xr) * [-1 1]; xlim(ax, xr);   % x range from the plotted CIs (the auto range clipped the widest CI)
    for hT = findobj(ax, 'Type', 'text')', if hT.FontWeight == "bold", hT.Position(1) = xr(2); end, end   % species headers at the new right edge
    drawnow; ti = ax.TightInset; ax.Position = [ti(1) + 0.01, ti(2) + 0.01, 1 - ti(1) - ti(3) - 0.02, 1 - ti(2) - ti(4) - 0.02];   % axes fill the figure (figure size unchanged)
    reportSavePanel(fig, specs{k, 2}, ExpectCm=sz0);              % export as drawn
    close(fig);                                                   % done
    fprintf('%s: %d animal rows\n', specs{k, 2}, height(T));      % log
end
end

if part == "F" || part == "all"
%% F: z-score differences for L. vulgaris, single units vs multi-units (cached table of SFig1_MultiUnitForest.m; figure size of its talk panel, 900 x 314 px)
tblDir = fullfile(npDataRoot(), 'Paper_figs', 'Stats summary tables');   % cached tables
R = readtable(fullfile(tblDir, 'SFig1_MUA_forest.csv'), 'TextType', 'string');   % forest rows
R = R(R.species == "Laudakia" & R.measure == "Zscore" & ismember(R.units, ["single units", "multi-units"]), :);   % z, responsive single / multi-units
assert(height(R) == 4, 'ReportFig8: expected 4 Laudakia z rows, found %d.', height(R));   % alignment invariant
chk = [70 0.268; 943 0.566; 35 0.0024; 500 0.039];                % brief numbers: n and p
ord = [find(R.comparison == "MB - SB" & R.units == "single units"); find(R.comparison == "MB - SB" & R.units == "multi-units"); ...
       find(R.comparison == "MG - SG" & R.units == "single units"); find(R.comparison == "MG - SG" & R.units == "multi-units")];   % display order
R = R(ord, :);                                                    % reorder
assert(isequal(R.n, chk(:, 1)) && all(abs(R.p - chk(:, 2)) < [5e-4; 5e-4; 5e-5; 5e-4]), 'ReportFig8: n / p of the panel differ from 70 / 943 / 35 / 500 and 0.268 / 0.566 / 0.0024 / 0.039.');   % numbers unchanged
fprintf('F rows: n %s, p %s\n', mat2str(R.n'), mat2str(round(R.p', 5)));   % log
fig = figure('Position', [100 100 900 314], 'Color', 'w'); ax = axes(fig); hold(ax, 'on');   % talk-panel size of SFig1_MultiUnitForest.m
ypos = [1.9 2.9 5.0 6.0];                                         % rows: small gap between the two comparisons
colU = [0 0 0; 0.20 0.45 0.70; 0 0 0; 0.20 0.45 0.70];            % single units black, multi-units blue (as SFig1_MultiUnitForest.m)
xline(ax, 0, 'k-', 'HandleVisibility', 'off');                    % no difference
for k = 1:4
    plot(ax, [R.lo(k) R.hi(k)], ypos(k) * [1 1], '-', 'Color', colU(k, :), 'LineWidth', 1.5);   % 95% CI
    plot(ax, R.est(k), ypos(k), 'o', 'MarkerFaceColor', colU(k, :), 'MarkerEdgeColor', colU(k, :), 'MarkerSize', 5);   % estimate
    text(ax, 5.0, ypos(k), sprintf('p = %s', formatPValue(R.p(k))), 'FontSize', fs.annot, 'VerticalAlignment', 'middle');   % exact p right of the CIs
end
lab = compose("%s (n = %d)", replace(R.units, ["single units" "multi-units"], ["Single units" "Multi-units"]), R.n);   % row labels with n
set(ax, 'YDir', 'reverse', 'YTick', ypos, 'YTickLabel', cellstr(lab), 'FontSize', fs.axes, 'Box', 'off', 'TickDir', 'out');   % rows
ylim(ax, [0.3 6.6]); xlim(ax, [-1.5 7.2]); xticks(ax, 0:2:6);     % tight limits
xlabel(ax, 'z-score difference', 'FontSize', fs.label);           % measure
text(ax, 6.9, 0.9, 'L. vulgaris', 'FontSize', fs.label, 'FontAngle', 'italic', 'HorizontalAlignment', 'right', 'VerticalAlignment', 'middle');   % species
text(ax, -1.4, 0.9, 'moving - static ball', 'FontSize', fs.annot, 'VerticalAlignment', 'middle', 'BackgroundColor', 'w', 'Margin', 0.5, 'FontWeight', 'bold');   % comparison headers
text(ax, -1.4, 4.0, 'drifting - static grating', 'FontSize', fs.annot, 'VerticalAlignment', 'middle', 'BackgroundColor', 'w', 'Margin', 0.5, 'FontWeight', 'bold');
drawnow; ti = ax.TightInset; ax.Position = [ti(1) + 0.01, ti(2) + 0.01, 1 - ti(1) - ti(3) - 0.02, 1 - ti(2) - ti(4) - 0.02];   % axes fill the figure (figure size unchanged)
reportSavePanel(fig, "fig8_F_zscore_SU_MUA", ExpectCm=pxCm(900, 314));   % export as drawn
close(fig);                                                       % done
end

if part == "G" || part == "all"
reportCapture('clear');                                           % forget earlier catches
%% G: one population trace over the trial: static grating (orange) then drifting grating (blue), 2 animals; plotPSTH_MultiExp joinTrace default size
plotPSTH_MultiExp(expsSDG, d.psthArgsSDG{:}, overwrite=false, stimTypes={"SDGm","SDGs"}, unionResponsive=true, ...
    joinTrace=true, XLabelText="Time from trial onset (ms)");     % cached PSTHs (split-half trials); the static icon sits left of the drifting one (plotPSTH_MultiExp)
reportSavePanel(reportCapture('get', 'PSTH-'), "fig8_G_population_PSTH_gratings");   % export as drawn (joinTrace has its own default size, no paper original)
end

function checkNotBlank(outDir, name)
% Error if an exported raster PNG has no dark pixels.
im = imread(fullfile(outDir, name + ".png"));                     % exported panel
assert(mean(im(:) < 80) > 0.005, 'ReportFig8: %s looks blank.', name);   % some dark pixels
end

function assertPaperSize(fig, jpgName)
% Fail loudly if the drawn figure is not the paper panel's size (jpg pixels / 300 inch), tolerance 2 %.
fig.Units = 'centimeters'; sz = fig.Position(3:4);                % drawn size (cm)
info = imfinfo(fullfile('W:\Large_scale_mapping_NP\Paper_figs', jpgName));   % paper panel
want = [info.Width info.Height] / 300 * 2.54;                     % paper size (cm)
fprintf('%s: drawn %.2f x %.2f cm (aspect %.3f), paper %.2f x %.2f cm (aspect %.3f)\n', jpgName, sz, sz(1) / sz(2), want, want(1) / want(2));   % log aspect
assert(all(abs(sz ./ want - 1) * 100 <= 2), 'ReportFig8:size', '%s: drawn %.2f x %.2f cm, paper %.2f x %.2f cm.', jpgName, sz(1), sz(2), want(1), want(2));   % stretched figure fails
end

function cleanupReport()
% Restore the paper defaults (printFig prints again, icons off).
reportCapture('off'); reportStyle('off');
end
