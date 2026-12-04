%% REPORT FIGURE 3 - gratings, Pogona (recordings 1 and 8 excluded: figureDesign d.expsSDG), panels A-G (v7, 2026-12-03)
% Committee-report redraw into panels_v7 from cached results only (overwrite=false, overwriteStats=false: no statistic
% is recomputed). Calls copied from paperFigures\Fig3_MovingVsStatic.m. v7 rule (skill report-figure-panels): nothing is
% resized after drawing; every panel keeps the size its plotting function gives, and figures with several axes groups are
% cut into one PNG per group (reportSplitFigure, each axes at its original size). Figures are caught by reportCapture
% (VStimAnalysis.printFig hook), so nothing is written to Paper_figs. Run in the MATLAB desktop session.

d = figureDesign();                                               % shared design
cleanup = onCleanup(@() cleanupReport());                         % always restore the paper defaults, even after an error
r = reportStyle();                                                % report constants + icon switch (set AFTER the cleanup object, whose old copy would switch it off again)
reportCapture('on');                                              % catch figures instead of printing them
paperFigPrefix('fig3r');                                          % prefix only used in caught names (nothing is written)
sdgW = d.statsArgs{find(strcmp(d.statsArgs, 'sdgWindows')) + 1};  % [static drifting] test windows (ms): 1000, 1923

%% A: one population trace over the trial: static grating (orange) then drifting grating from motion onset (blue), default PSTH size
plotPSTH_MultiExp(d.expsSDG, d.psthArgsSDG{:}, overwrite=false, stimTypes={"SDGm","SDGs"}, unionResponsive=true, ...
    joinTrace=true, XLabelText="Time from trial onset (ms)");     % cached PSTHs (split-half trials); no FigSizeCm: the function's own size; icons: static left of drifting
figA = reportCapture('get', 'PSTH-');                             % caught PSTH figure
reportSavePanel(figA, "fig3_A_population_PSTH");                  % export as drawn (no paper original for the joined trace)

%% B, C: z-score swarm (left: both stimuli) with the paired drifting - static difference (right); cached statistics, nothing recomputed
stims = {'SDGm', 'SDGs'};                                         % compared stimuli (drifting first, as the paper panel)
sArgs = d.setArg(d.setArg(d.statsArgs, 'overwrite', false), 'overwriteStats', false);   % cache only
args  = [sArgs, {'ComparePairs', stims, 'Lock', d.lock(stims)}];  % as Fig3_MovingVsStatic.m
[~, sumG] = AllExpAnalysis(d.expsSDG, args{:});                   % loads the cached comparison, redraws the swarms and the fraction panel (caught, not printed)
dz = sumG.Zscore.diffs;                                           % z-score pair difference
assert(dz.n(1) == 98 && abs(dz.mean(1) - 1.07) < 0.005 && abs(dz.ciLo(1) - 0.34) < 0.005 && abs(dz.p(1) - 0.0094) < 5e-4, ...
    'ReportFig3: z difference (n %d, %.3f [%.3f, %.3f], p %.4f) differs from 98 units, 1.07 [0.34, 1.37], p = 0.0094.', dz.n(1), dz.mean(1), dz.ciLo(1), dz.ciHi(1), dz.p(1));   % numbers unchanged
fprintf('Fig 3 z: n=%d %.3f [%.3f, %.3f] p=%.4f\n', dz.n(1), dz.mean(1), dz.ciLo(1), dz.ciHi(1), dz.p(1));   % log
figBC = reportCapture('get', 'Zscore-Swarm');                     % caught z-score swarm
assertPaperSize(figBC, "fig3_Zscore-Swarm-Ex_40-97_Combined_SDGm-SDGs.jpg");   % still the paper size (10 x 6 cm)
reportSplitFigure(figBC, ["fig3_B_zscore_swarm" "fig3_C_zscore_diff"]);   % one PNG per axes group, each at its original size

%% D: fraction responsive per recording (paper panel)
figD = reportCapture('get', 'ResponsiveUnits');                   % caught fraction panel
reportSavePanel(figD, "fig3_D_fraction_responsive", PaperJpg="fig3_ResponsiveUnits-Ex_40-97_Combined_SDGm-SDGs.jpg");   % export as drawn, size asserted
df = sumG.FracResponsive.diffs;                                   % paired difference of the fractions (per insertion)
fprintf('Fig 3 fraction: n=%d %.4f [%.4f, %.4f] p=%.5f\n', df.n(1), df.mean(1), df.ciLo(1), df.ciHi(1), df.p(1));   % exact values for the report
assert(abs(df.mean(1) - 0.23) < 0.005 && abs(df.ciLo(1) - 0.06) < 0.005 && abs(df.ciHi(1) - 0.40) < 0.005 && abs(df.p(1) - 0.011) < 5e-4, 'ReportFig3: fraction difference differs from 0.23 [0.06, 0.40], p = 0.011.');   % numbers unchanged
% (v8: the fraction-difference panel fig3_E was removed on request; the fraction panel D and its difference assert stay)

%% F, G: population rasters, static then drifting grating, split-half trials, one z scale [-1, 3], no titles (default size, then cut)
plotRaster_MultiExp(d.expsSDG, d.rasterArgs{:}, overwrite=false, stimTypes=["SDGs","SDGm"], unionUnits=true, ...
    postStimPer=struct('SDGs', sdgW(1), 'SDGm', sdgW(2)), ...     % each panel over its test window, as Fig3_MovingVsStatic.m
    XLabelText="Time from onset (s)", GroupIcons=true, GroupLabelFit=true, CompactXTicks=true);   % default figure size (12 x 10 cm); short x label; icons in the group labels; horizontal 0 / 0.5 ticks on the narrow static tile
figFG = reportCapture('get', 'Raster-');                          % caught population raster
assertPaperSize(figFG, "fig3_Raster-SDGs-SDGm-all_union_cv.jpg"); % still the paper size
reportSplitFigure(figFG, ["fig3_F_raster_static" "fig3_G_raster_drifting"], PadCm=0.3);   % one PNG per tile; G keeps the colourbar
for nm = ["fig3_F_raster_static" "fig3_G_raster_drifting"]        % rasters must not be blank
    im = imread(fullfile(r.outDir, nm + ".png"));                 % exported panel
    assert(mean(im(:) < 80) > 0.005, 'ReportFig3: %s looks blank.', nm);   % blank raster
end

function cleanupReport()
% Restore the paper defaults (printFig prints again, icons off).
reportCapture('off'); reportStyle('off');
end

function assertPaperSize(fig, jpgName)
% Fail loudly if the drawn figure is not the paper panel's size (jpg pixels / 300 inch), tolerance 2 %.
fig.Units = 'centimeters'; sz = fig.Position(3:4);                % drawn size (cm)
info = imfinfo(fullfile('W:\Large_scale_mapping_NP\Paper_figs', jpgName));   % paper panel
want = [info.Width info.Height] / 300 * 2.54;                     % paper size (cm)
assert(all(abs(sz ./ want - 1) * 100 <= 2), 'ReportFig3:size', '%s: drawn %.2f x %.2f cm, paper %.2f x %.2f cm.', jpgName, sz(1), sz(2), want(1), want(2));   % stretched figure fails
end
