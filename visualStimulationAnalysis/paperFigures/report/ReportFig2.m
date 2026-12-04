%% REPORT FIGURE 2 - moving vs static ball (Pogona), panels A-K and the onset-window supplement S4 (v7, 2026-12-03)
% Committee-report redraw into panels_v7 from cached results only (overwrite=false, overwriteStats=false: no
% statistic is recomputed). Plotting calls copied from paperFigures\Fig1_MBvsRG.m and SFig1_OnsetCrossing.m.
% v7 rule (skill report-figure-panels): NOTHING is resized after drawing. Every panel keeps the size its plotting function
% gives (= the paper panel: jpg pixels / 300 inch); panels that hold several axes groups are cut into one PNG per group
% (reportSplitFigure) with every axes at its original size. Figures are caught by reportCapture (VStimAnalysis.printFig hook),
% so nothing is written to Paper_figs. Run in the MATLAB desktop session (rasters render blank under matlab -batch).
% Set part before running to split the run: "ab" (A, B), "pop" (C, D, E), "stat" (F-I), "misc" (J, K), "supp" (S4).

d = figureDesign();                                               % shared design
cleanup = onCleanup(@() cleanupReport());                         % always restore the paper defaults, even after an error
r = reportStyle();                                                % report constants + icon switch (set AFTER the cleanup object, whose old copy would switch it off again)
reportCapture('on');                                              % catch figures instead of printing them
if ~exist("part", "var"), part = "all"; end                       % default: every panel
stims = {'MB', 'RG'};                                             % compared stimuli
sArgs = d.setArg(d.setArg(d.statsArgs, 'overwrite', false), 'overwriteStats', false);   % cache only
paperFigPrefix('fig2r');                                          % prefix only used in caught names (nothing is written)
jpgRaster = "fig1_Raster-MB-RG-all_union_cv_mbOnset_onOff.jpg";   % paper panel of the population rasters (12.0 x 10.0 cm)
jpgZ      = "fig1_Zscore-Swarm-Ex_1-97_Combined_MB-RG.jpg";       % paper panel of the z swarm (10.0 x 6.0 cm)

if any(part == ["all" "ab"])
%% A: example unit, moving-ball raster + PSTH (recording 97, phy 357, PV233) at the paper size (9 x 12 cm), no title / raw trace
NP = loadNPclassFromTable(97);                                    % recording 97
vs = linearlyMovingBallAnalysis(NP);                              % MB object (default: the 9x9 session)
vs.plotRaster('exNeuronsPhyID', 357, 'MergeNtrials', 1, 'PaperFig', true, OneLuminosity='white', OneDirection='up', bin=20, ...
    OffsetInsets=true, ReportLayout=true, YLabelX=-0.115, ShowRawTrace=true);       % raw-trace panel kept (user 2026-12-03), title dropped; as Fig1_MBvsRG.m; YLabelX moves the PSTH y label left so it does not touch the tick 10; ReportLayout only drops the title and raw trace, the figure keeps its default size
figA = reportCapture('get', 'MovBall-SelectedTrials');            % the caught raster figure
reportSavePanel(figA, "fig2_A_example_MB_raster", PaperJpg="fig1_PV233_Experiment_25_09_25_6-Speed1-MovBall-SelectedTrials-eNeuron-1.jpg");   % export as drawn, size asserted
checkNotBlank(r.outDir, "fig2_A_example_MB_raster");              % rasters must not be blank

%% B: the same unit, static-ball raster at the 81 grid positions (Lum 255) at the paper size (6 x 6 cm), no title
vsSB = rectGridAnalysis(NP);                                      % static ball object
vsSB.plotRaster(MergeNtrials=1, AllResponsiveNeurons=false, exNeuronsPhyID=357, exNeurons=[], selectedLum=255, oneTrial=true, ...
    PaperFig=true, ReportLayout=true);                            % as Fig1_MBvsRG.m, default figure size
figB = reportCapture('get', 'rect-GRid-raster-eNeuron');          % the caught raster (not the raw-data figure)
reportSavePanel(figB, "fig2_B_example_SB_raster", PaperJpg="fig1_PV233_Experiment_25_09_25_6-rect-GRid-raster-eNeuron-1-Lum-255.jpg");   % export as drawn, size asserted
checkNotBlank(r.outDir, "fig2_B_example_SB_raster");              % not blank
end

if any(part == ["all" "pop"])
%% C, D: population rasters, moving ball and static ball, split-half trials, one z scale [-1, 3] + colourbar, no titles
plotRaster_MultiExp(d.exps, d.rasterArgs{:}, overwrite=false, stimTypes=["MB","RG"], unionUnits=true, ...
    postStimPer=struct('MB', 2300, 'RG', 500), offsetSegMs=500, ...   % as Fig1_MBvsRG.m, cached rasters, default figure size (12 x 10 cm)
    XLabelText="Time from onset | offset (s)", GroupIcons=true, GroupLabelFit=true);   % short x label; group labels = stimulus icon + n
figCD = reportCapture('get', 'Raster-');                          % caught population raster (both tiles + colourbar)
assertPaperSize(figCD, jpgRaster);                                % the figure is still the paper size
reportSplitFigure(figCD, ["fig2_C_raster_MB" "fig2_D_raster_SB"], PadCm=0.3);   % one PNG per tile; D keeps the colourbar; C gets a 0.3 cm blank margin on the right (tiles nearly touch)
checkNotBlank(r.outDir, "fig2_C_raster_MB"); checkNotBlank(r.outDir, "fig2_D_raster_SB");   % rasters must not be blank

%% E: population z-scored PSTH, moving ball (blue) and static ball (orange), onset | offset, paper size (12.8 x 7 cm; the file holds MB and SB only)
psthMB = d.setArg(d.psthArgs, 'postStim', 2300);                  % onset segment (ms), within every MB sweep (as Fig1_MBvsRG.m)
plotPSTH_MultiExp(d.exps, psthMB{:}, overwrite=false, stimTypes={"MB","RG"}, ...
    unionResponsive=true, requireAllStims=true, splitPanels=true, capMs=struct('RG', 500), offsetSegMs=500, ...
    XLabelText="Time from onset (ms)");                           % cached PSTHs, default size, short x label
figE = reportCapture('get', 'PSTH-');                             % caught PSTH figure
reportSavePanel(figE, "fig2_E_population_PSTH", PaperJpg="fig1_PSTH-MB-RG_allStims_cv_mbOnset_onOff.jpg");   % export as drawn, size asserted
end

if any(part == ["all" "stat"])
%% F, G: z-score swarm (left: both stimuli) and its paired moving - static difference (right); cached statistics, nothing recomputed
markU = { 1, 'MB', 'PV233', 6 ; 1, 'RG', 'PV233', 6 };            % the example unit of panels A and B (rec 97, phy 357) in both columns
args  = [sArgs, {'ComparePairs', stims, 'Lock', d.lock(stims), 'markUnits', markU}];   % as Fig1_MBvsRG.m
[~, sumMB] = AllExpAnalysis(d.exps, args{:});                     % loads the cached comparison, redraws the swarms and the fraction panel (caught, not printed)
figZ = reportCapture('get', 'Zscore-Swarm');                      % caught z-score swarm (left: both stimuli, right: difference)
assertPaperSize(figZ, jpgZ);                                      % still the paper size (10 x 6 cm)
reportSplitFigure(figZ, ["fig2_F_zscore_swarm" "fig2_G_zscore_diff"]);   % one PNG per axes group, each at its original size
dz = sumMB.Zscore.diffs; assert(abs(dz.mean(1) - 1.7012) < 5e-4 && abs(dz.ciLo(1) - 0.3789) < 5e-4 && abs(dz.ciHi(1) - 2.6129) < 5e-4 && abs(dz.p(1) - 0.00306) < 5e-5, 'ReportFig2: z difference differs from 1.70 [0.38, 2.61], p = 0.0031.');   % numbers unchanged

%% H: fraction responsive per recording and stimulus (paper panel, 7 x 7 cm)
figH = reportCapture('get', 'ResponsiveUnits');                   % caught fraction panel
reportSavePanel(figH, "fig2_H_fraction_responsive", PaperJpg="fig1_ResponsiveUnits-Ex_1-97_Combined_MB-RG.jpg");   % export as drawn, size asserted
df = sumMB.FracResponsive.diffs;                                  % paired difference of the fractions (per insertion)
assert(abs(df.mean(1) - 0.144) < 5e-4 && abs(df.ciLo(1) - 0.082) < 5e-4 && abs(df.ciHi(1) - 0.220) < 5e-4 && df.p(1) < 1e-4, 'ReportFig2: fraction difference differs from 0.144 [0.082, 0.220], p < 0.0001.');   % numbers unchanged

% (v8: the fraction-difference panel fig2_I was removed on request; the fraction panel H and its difference assert stay)
end

if any(part == ["all" "misc"])
%% J: responsive moving-ball units responding at the crossing only / both / onset only, per animal (cached CSV, as SFig1_OnsetCrossing.m), paper size
tblDir = fullfile(npDataRoot(), 'Paper_figs', 'Stats summary tables');   % cached tables
U = readtable(fullfile(tblDir, 'SFig1_onset_vs_crossing_units.csv'), 'TextType', 'string');   % per unit: animal, class flags
U.class = repmat("neither", height(U), 1);                        % class per unit, as in the script
U.class(U.onsetResp & ~U.crossResp) = "onset only";               % onset window only
U.class(~U.onsetResp & U.crossResp) = "crossing only";            % grid (crossing) test only
U.class(U.onsetResp & U.crossResp)  = "both";                     % both
nCls = [sum(U.class == "crossing only") sum(U.class == "both") sum(U.class == "onset only")];   % counts that must match the text
assert(isequal(nCls, [241 229 22]), 'ReportFig2: class counts %s differ from 241 / 229 / 22.', mat2str(nCls));   % numbers unchanged
cls = ["onset only", "both", "crossing only"];                    % plotted classes (neither omitted)
animalsF = unique(U.animal);                                      % animals
Fr = zeros(numel(animalsF), numel(cls));                          % fraction of responsive units per class
for a = 1:numel(animalsF)
    ua = U(U.animal == animalsF(a) & U.class ~= "neither", :);    % responsive units of this animal
    for c = 1:numel(cls), Fr(a, c) = mean(ua.class == cls(c)); end   % class fractions
end
s = figStyle();                                                   % shared font sizes
figJ = figure('Color', 'w', 'Position', [100 100 520 340]);       % the paper script's figure (520 x 340 px = 13.76 x 9 cm), unchanged
axJ = axes(figJ); bJ = bar(axJ, categorical(animalsF), Fr, 'stacked', 'EdgeColor', 'none');   % stacked fractions per animal
bJ(1).FaceColor = [0.85 0.55 0.25]; bJ(2).FaceColor = [0.55 0.55 0.75]; bJ(3).FaceColor = [0.20 0.35 0.65];   % class colours as the script
ylabel(axJ, 'Fraction of responsive units', 'FontSize', s.label); ylim(axJ, [0 1]);   % y axis
legend(axJ, cls, 'Location', 'eastoutside', 'FontSize', s.legend, 'Box', 'off');   % classes, as the script
set(axJ, 'FontSize', s.axes, 'Box', 'off');                       % shared tick size
reportSavePanel(figJ, "fig2_J_onset_vs_crossing", PaperJpg="sfig1_onset_MB_onset_vs_crossing_classes.jpg");   % export as drawn, size asserted
close(figJ);

%% K: moving - static ball delta rate, all trials vs the stillest trials (eye check; results cached by SFig1_EyeMovement.m)
R = load(fullfile(npDataRoot(), 'Paper_figs', 'sfig1_EyeMovement_results.mat'), 'P', 'St');   % per-unit split-half responses and statistics
P = R.P; St = R.St;                                               % names as in the script
animalsG = unique(P.animal); cmapG = animalColours(animalsG);     % fixed animal colours
f0 = figure('Position', [100 100 1500 840], 'Visible', 'off'); f0.Units = 'centimeters';   % the paper figure (tiledlayout 2 x 3) ...
shareCm = [f0.Position(3) / 3, f0.Position(4) / 2]; close(f0);    % ... its tile is one third of the width and half of the height (original share of this panel)
figG = figure('Color', 'w', 'Units', 'centimeters', 'Position', [5 5 shareCm]);   % the panel at the size of its tile in the paper figure
axG = axes(figG); hold(axG, 'on');                                % scatter axes
for a = 1:numel(animalsG)
    k = P.animal == animalsG(a);                                  % this animal's units
    scatter(axG, P.diffAll(k), P.diffStill(k), 12, cmapG(a, :), 'filled', 'MarkerFaceAlpha', 0.5);   % one point per unit
end
lim = prctile([P.diffAll; P.diffStill], [1 99]);                  % robust axis range, as the script
plot(axG, lim, lim, 'k:'); xline(axG, 0, 'k:'); yline(axG, 0, 'k:'); axis(axG, [lim lim]); axis(axG, 'square');   % identity line, zero lines, square axes as in the paper tile
xlabel(axG, 'All trials (spikes/s)', 'FontSize', s.label); ylabel(axG, 'Still trials (spikes/s)', 'FontSize', s.label);   % words, no abbreviations
set(axG, 'FontSize', s.axes, 'Box', 'off');                       % shared tick size
sA = St(St.test == "MB - SB split-half response, all trials [spk/s]", :);   % its tests
sS = St(St.test == "MB - SB split-half response, still trials [spk/s]", :);
assert(height(sA) == 1 && height(sS) == 1, 'ReportFig2: still-trial statistics rows not found.');   % fail loudly
assert(abs(sA.mean - 3.10) < 0.005 && abs(sS.mean - 2.85) < 0.005, 'ReportFig2: eye-check means %.2f / %.2f differ from 3.10 / 2.85.', sA.mean, sS.mean);   % numbers unchanged
text(axG, 0.03, 0.97, sprintf('Moving - static\nall %.2f [%.2f, %.2f]\nstill %.2f [%.2f, %.2f]', sA.mean, sA.ciLow, sA.ciHigh, sS.mean, sS.ciLow, sS.ciHigh), ...
    'Units', 'normalized', 'VerticalAlignment', 'top', 'FontSize', s.annot);   % numbers inside the axes (spikes/s)
reportSavePanel(figG, "fig2_K_eye_still_trials", ExpectCm=shareCm);   % export as drawn (size = the paper tile's share)
close(figG);
end

if any(part == ["all" "supp"])
%% Supplement S4: onset window (first 300 ms of each stimulus), cached statistics tagged onset300; each swarm figure is cut into its two axes groups
tag = "onset300";                                                 % as SFig1_OnsetCrossing.m
aOn = sArgs;                                                      % cache-only arguments
aOn{find(strcmp(aOn, 'SpatialGridMode')) + 1} = false;            % fixed window from onset (not the grid test)
aOn{find(strcmp(aOn, 'offWindowStims')) + 1}  = {};               % SB: ON window only, as MB
aOn = [aOn, {'ComparePairs', stims, 'Lock', d.lock(stims), 'BaseRespWindow', 300, 'statsTag', tag}];   % 300 ms, tagged
reportCapture('clear');                                           % forget earlier catches
[~, sumOn] = AllExpAnalysis(d.exps, aOn{:});                      % responsive units, onset window
figS1 = reportCapture('get', 'Zscore-Swarm'); assertPaperSize(figS1, "sfig1_onset_Zscore-Swarm-Ex_1-97_Combined_MB-RG_onset300.jpg");   % z swarm, paper size
reportSplitFigure(figS1, ["sfig4_A_zscore_onset" "sfig4_B_zscore_onset_diff"]);   % per-stimulus + difference
figS2 = reportCapture('get', 'DeltaRate-Swarm'); assertPaperSize(figS2, "sfig1_onset_DeltaRate-Swarm-Ex_1-97_Combined_MB-RG_onset300.jpg");   % delta-rate swarm, paper size
reportSplitFigure(figS2, ["sfig4_C_deltarate_onset" "sfig4_D_deltarate_onset_diff"]);   % per-stimulus + difference
assert(abs(sumOn.Zscore.diffs.p(1) - 0.158) < 5e-4 && abs(sumOn.DeltaRate.diffs.p(1) - 0.701) < 5e-4 && sumOn.Zscore.diffs.n(1) == 213, 'ReportFig2: onset-window numbers differ from 213 units, z p 0.158, delta p 0.701.');   % numbers unchanged
fprintf('onset window: n=%d z p = %.3f, delta p = %.3f\n', sumOn.Zscore.diffs.n(1), sumOn.Zscore.diffs.p(1), sumOn.DeltaRate.diffs.p(1));   % log
reportCapture('clear');                                           % forget earlier catches
[~, sumOnAll] = AllExpAnalysis(d.exps, aOn{:}, allPresentUnits=true);   % every unit present in both blocks, no responsiveness filter
figS3 = reportCapture('get', 'Zscore-Swarm'); assertPaperSize(figS3, "sfig1_onset_Zscore-Swarm-Ex_1-97_Combined_MB-RG_allPresent_onset300.jpg");   % all-present z swarm, paper size
reportSplitFigure(figS3, ["sfig4_E_zscore_allpresent" "sfig4_F_zscore_allpresent_diff"]);   % per-stimulus + difference
assert(abs(sumOnAll.Zscore.diffs.p(1) - 0.156) < 5e-4, 'ReportFig2: all-present onset z p differs from 0.156.');   % numbers unchanged
fprintf('onset window all present: n=%d z p = %.4f\n', sumOnAll.Zscore.diffs.n(1), sumOnAll.Zscore.diffs.p(1));   % log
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
assert(all(abs(sz ./ want - 1) * 100 <= 2), 'ReportFig2:size', '%s: drawn %.2f x %.2f cm, paper %.2f x %.2f cm.', jpgName, sz(1), sz(2), want(1), want(2));   % stretched figure fails
end

function checkNotBlank(dirName, name)
% Fail loudly if an exported raster is blank (rasters render blank in non-interactive sessions).
im = imread(fullfile(dirName, name + ".png"));                    % exported panel
frac = mean(im(:) < 80);                                          % fraction of dark pixel values
fprintf('%s: dark-pixel fraction %.4f\n', name, frac);            % log
assert(frac > 0.005, 'ReportFig2: %s looks blank (dark fraction %.4f).', name, frac);   % blank raster
end
