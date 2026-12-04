%% REPORT FIGURE 4 - localized motion, Pogona, panels A-I (v7, 2026-12-03)
% Committee-report redraw into panels_v7 from cached results only (overwrite=false, overwriteStats=false: no statistic
% is recomputed). Calls copied from paperFigures\Fig4_Locality.m. v7 rule (skill report-figure-panels): nothing is resized
% after drawing. Every PSTH keeps its paper size (XMaxMs only cuts the DATA shown, not the figure) and every swarm figure is cut
% into one PNG per axes group (reportSplitFigure, original sub-sizes). Figures are caught by reportCapture (VStimAnalysis.printFig
% hook), so nothing is written to Paper_figs. Run in the MATLAB desktop session.

d = figureDesign();                                               % shared design
cleanup = onCleanup(@() cleanupReport());                         % always restore the paper defaults, even after an error
r = reportStyle();                                                % report constants + icon switch (set AFTER the cleanup object)
reportCapture('on');                                              % catch figures instead of printing them
paperFigPrefix('fig4r');                                          % prefix only used in caught names (nothing is written)
if ~exist("part", "var"), part = "all"; end                       % "AB", "CD", "EF" or "all" (the MATLAB tool stops a call after 2 min)
sdgW = d.statsArgs{find(strcmp(d.statsArgs, 'sdgWindows')) + 1};  % [static drifting] test windows (ms)
sArgs = d.setArg(d.setArg(d.statsArgs, 'overwrite', false), 'overwriteStats', false);   % cache only
xl = "Time from onset (ms)";                                      % x label for every PSTH (no stimulus words)

if part == "all" || part == "AB"
%% A: population PSTH, moving ball vs drifting grating (x axis to 2000 ms)
psthMG = d.setArg(d.setArg(d.psthArgsSDG, 'postStim', 2400), 'capMs', struct('SDGs', sdgW(1), 'SDGm', sdgW(2)));   % as Fig4_Locality.m (cached 2.4 s file)
plotPSTH_MultiExp(d.expsSDG, psthMG{:}, overwrite=false, stimTypes={"MB","SDGm"}, unionResponsive=true, requireAllStims=true, ...
    XLabelText=xl, XMaxMs=2000);                                  % paper size (no FigSizeCm), short label, x axis cut to 2 s (data only)
reportSavePanel(reportCapture('get', 'PSTH-'), "fig4_A_PSTH_MB_vs_MG", PaperJpg="fig4_PSTH-MB-SDGm_allStims_cv_mbOnset.jpg");   % export as drawn, size asserted

%% B, C: z-score swarm (both stimuli) and the paired MB - drifting grating difference, cut from the paper swarm
stims = {'MB', 'SDGm'};                                           % compared stimuli
aS = [sArgs, {'ComparePairs', stims, 'Lock', d.lock(stims)}];     % arguments
[~, sumB] = AllExpAnalysis(d.expsSDG, aS{:});                     % cached comparison; swarms caught
dz = sumB.Zscore.diffs;                                           % z-score pair difference
fprintf('B/C: n=%d %.3f [%.3f, %.3f] p=%.5f\n', dz.n(1), dz.mean(1), dz.ciLo(1), dz.ciHi(1), dz.p(1));   % log
assert(dz.n(1) == 118 && abs(dz.mean(1) - 0.87) < 0.005 && abs(dz.ciLo(1) - 0.30) < 0.005 && abs(dz.ciHi(1) - 1.40) < 0.005 && abs(dz.p(1) - 0.0021) < 5e-5, 'ReportFig4: B/C differ from 118 units, 0.87 [0.30, 1.40], p = 0.0021.');   % numbers unchanged
figZ = reportCapture('get', 'Zscore-Swarm'); assertPaperSize(figZ, "fig4_Zscore-Swarm-Ex_40-97_Combined_MB-SDGm.jpg");   % still the paper size
reportSplitFigure(figZ, ["fig4_B_zscore_MB_vs_MG" "fig4_C_zscore_diff_MB_vs_MG"]);   % one PNG per axes group, original sub-sizes
end

if part == "all" || part == "CD"
reportCapture('clear');                                           % forget earlier catches
%% D: population PSTH, moving ball vs moving bar
psthSweep = d.setArg(d.psthArgs, 'postStim', 2400);               % as Fig4_Locality.m (cached)
plotPSTH_MultiExp(d.exps, psthSweep{:}, overwrite=false, stimTypes={"MB","MBR"}, unionResponsive=true, requireAllStims=true, ...
    XLabelText=xl, XMaxMs=2000);                                  % paper size, short label, x axis cut to 2 s (data only)
reportSavePanel(reportCapture('get', 'PSTH-'), "fig4_D_PSTH_MB_vs_MBR", PaperJpg="fig4_PSTH-MB-MBR_allStims_cv_mbOnset.jpg");   % export as drawn, size asserted

%% E, F: z-score swarm and the paired MB - bar difference, cut from the paper swarm
stims = {'MB', 'MBR'};                                            % compared stimuli
aS = [sArgs, {'ComparePairs', stims, 'Lock', d.lock(stims)}];     % arguments
[~, sumD] = AllExpAnalysis(d.exps, aS{:});                        % cached comparison
dz = sumD.Zscore.diffs;                                           % z-score pair difference
fprintf('E/F: n=%d %.3f [%.3f, %.3f] p=%.5f\n', dz.n(1), dz.mean(1), dz.ciLo(1), dz.ciHi(1), dz.p(1));   % log
assert(dz.n(1) == 234 && abs(dz.mean(1) - 3.70) < 0.005 && abs(dz.ciLo(1) - 0.59) < 0.005 && abs(dz.ciHi(1) - 5.54) < 0.005 && abs(dz.p(1) - 0.00018) < 5e-6, 'ReportFig4: E/F differ from 234 units, 3.70 [0.59, 5.54], p = 0.00018.');   % numbers unchanged
figZ = reportCapture('get', 'Zscore-Swarm'); assertPaperSize(figZ, "fig4_Zscore-Swarm-Ex_1-97_Combined_MB-MBR.jpg");   % still the paper size
reportSplitFigure(figZ, ["fig4_E_zscore_MB_vs_MBR" "fig4_F_zscore_diff_MB_vs_MBR"]);   % one PNG per axes group
end

if part == "all" || part == "EF"
reportCapture('clear');                                           % forget earlier catches
%% G: population PSTH, static ball vs static grating (0-1 s)
plotPSTH_MultiExp(d.expsSDG, d.psthArgsStatic{:}, overwrite=false, stimTypes={"RG","SDGs"}, unionResponsive=true, requireAllStims=true, ...
    XLabelText=xl);                                               % as Fig4_Locality.m, paper size
reportSavePanel(reportCapture('get', 'PSTH-'), "fig4_G_PSTH_SB_vs_SG", PaperJpg="fig4_PSTH-RG-SDGs_allStims_cv.jpg");   % export as drawn, size asserted

%% H, I: delta-rate swarm and the paired SB - static grating difference, cut from the paper swarm
stims = {'RG', 'SDGs'};                                           % compared stimuli
aS = [sArgs, {'ComparePairs', stims, 'Lock', d.lock(stims)}];     % arguments
[~, sumF] = AllExpAnalysis(d.expsSDG, aS{:});                     % cached comparison
dd = sumF.DeltaRate.diffs;                                        % delta-rate pair difference
fprintf('H/I: n=%d %.3f [%.3f, %.3f] p=%.5f\n', dd.n(1), dd.mean(1), dd.ciLo(1), dd.ciHi(1), dd.p(1));   % log
assert(dd.n(1) == 30 && abs(dd.mean(1) - 2.43) < 0.005 && abs(dd.ciLo(1) - 0.62) < 0.005 && abs(dd.ciHi(1) - 3.66) < 0.005 && abs(dd.p(1) - 0.015) < 5e-4, 'ReportFig4: H/I differ from 30 units, 2.43 [0.62, 3.66], p = 0.015.');   % numbers unchanged
figZ = reportCapture('get', 'DeltaRate-Swarm'); assertPaperSize(figZ, "fig4_DeltaRate-Swarm-Ex_40-97_Combined_RG-SDGs.jpg");   % still the paper size
reportSplitFigure(figZ, ["fig4_H_deltarate_SB_vs_SG" "fig4_I_deltarate_diff_SB_vs_SG"]);   % one PNG per axes group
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
assert(all(abs(sz ./ want - 1) * 100 <= 2), 'ReportFig4:size', '%s: drawn %.2f x %.2f cm, paper %.2f x %.2f cm.', jpgName, sz(1), sz(2), want(1), want(2));   % stretched figure fails
end
