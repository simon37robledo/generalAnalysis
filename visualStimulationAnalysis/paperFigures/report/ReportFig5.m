%% REPORT FIGURE 5 - receptive fields, Pogona, panels A-L (v7, 2026-12-03)
% Committee-report redraw into panels_v7 from cached results only (no statistic of the paper is changed). Calls copied from
% paperFigures\Fig2_SpatialTuning.m, SFig2_TuningIndexThreshold.m, SFig6_RFPairDistance.m and SFig1_EyeMovement.m.
% v7 rule (skill report-figure-panels): nothing is resized after drawing; each panel keeps the size its plotting function gives,
% axes groups are cut into one PNG each (reportSplitFigure), and the pair-distance panel uses a broken y axis (YBreak).
% Figures are caught by reportCapture (VStimAnalysis.printFig hook) or returned by the plotting function, so nothing is written
% to Paper_figs. Run in the MATLAB desktop session, one part per call (the MATLAB tool stops a call after 2 min):
%   part = "AB" raster + RF of the example unit | "CD" index top 5% (C, D) | "EF" index top 30% (E, F) | "G" stripe score |
%          "HI" RF maps | "J" pair distance | "KL" eye.

d = figureDesign();                                               % shared design
cleanup = onCleanup(@() cleanupReport());                         % always restore the paper defaults, even after an error
r = reportStyle();                                                % report size rule + icon switch (set AFTER the cleanup object)
reportCapture('on');                                              % catch figures instead of printing them
paperFigPrefix('fig5r');                                          % prefix only used in caught names (nothing is written)
if ~exist("part", "var"), part = "AB"; end                        % which part to run
exps = intersect(d.exps, [40:43, 49:54, 64:66, 68:85, 87:97]);    % MB with 9 parallel trajectories, as Fig2_SpatialTuning.m
tuneArgs = {'indexType', "L_amplitude_diff", 'topPercent', 5, 'useRF', true, 'prefDir', true, ...
    'onOff', 1, 'sizeIdx', 1, 'lumValue', 255, 'unionResponsive', false, 'allResponsive', true, ...
    'splitHalf', true, 'stripeMBRatioThr', d.stripeMBRatioThr};   % as Fig2_SpatialTuning.m
pairedArgs = tuneArgs; pairedArgs{find(strcmp(pairedArgs(1:2:end), 'allResponsive')) * 2} = false;   % intersection mode (units responsive to both)
tblDir = fullfile(npDataRoot(), 'Paper_figs', 'Stats summary tables');   % cached tables

if part == "AB"
%% A: example unit (recording 90, phy 745), moving-ball raster + PSTH, no title, preferred direction
NP = loadNPclassFromTable(90);                                    % recording 90
vs = linearlyMovingBallAnalysis(NP);                              % MB object (default: the 9x9 session)
vs.plotRaster('exNeuronsPhyID', 745, 'MergeNtrials', 2, 'PaperFig', true, OneLuminosity='white', OneDirection='down', bin=20, ...
    OffsetInsets=true, ReportLayout=true, YLabelX=-0.115, ShowRawTrace=true);       % raw-trace panel kept (user 2026-12-03), title dropped; as Fig2_SpatialTuning.m; YLabelX moves the PSTH y label left of the tick 10; ReportLayout drops the title only, the figure keeps its paper size
reportSavePanel(reportCapture('get', 'MovBall-SelectedTrials'), "fig5_A_example_MB_raster", PaperJpg="fig1_PV233_Experiment_25_09_25_6-Speed1-MovBall-SelectedTrials-eNeuron-1.jpg");   % export as drawn, size asserted (same default size as Figure 2 A of the report)
checkNotBlank(r.outDir, "fig5_A_example_MB_raster");              % rasters must not be blank

%% B: its receptive field (9x9 grid, spikes/s), same direction and luminance, paper size
rfPanel(vs, 745, 13, 'down', "fig5_B_example_RF");                % good-unit position 13 (asserted inside)
end

if part == "CD"
%% C, D: spatial tuning index (top 5% of the cells), units responsive to both stimuli: per stimulus (C) and paired MB - SB difference (D), cut from the paper figure (cached paired table)
res = SpatialTuningIndex(exps, pairedArgs{:}, overwrite=false, PaperFig=false, plotRFs=false, plotRFunion=false, ...
    detectStripe=true, testStripeDetection=false);                % loads the paired cache (as Fig2_SpatialTuning.m, which also reads it back with overwrite=false)
chkCache(exps, true, 5);                                          % the cache must hold the 5% index
fprintf('C: paired one-tailed p = %.4f\n', res.ps);               % log
R = readtable(fullfile(tblDir, 'Fig2_tuning_index_by_threshold.csv')); R = R(R.topPercent == 5, :);   % reference row (5%)
assert(abs(res.ps - R.pPaired_MBgtSB) < 5e-4 && R.nPaired == 91, 'ReportFig5: C paired p %.4f differs from %.4f (n %d).', res.ps, R.pPaired_MBgtSB, R.nPaired);   % numbers unchanged
assertPaperSize(res.fig, "fig2_SpatialTuningIndex-L_amplitude_diff-linearlyMovingBall-rectGrid-RF1-prefDir1-allResp0-tp-5.jpg");   % still the paper size (10 x 5.5 cm)
reportSplitFigure(res.fig, ["fig5_C_tuning_index_top5" "fig5_D_tuning_index_diff_top5"]);   % one PNG per axes group, original sub-sizes
end

if part == "EF"
%% E, F: the same index with the top 30% of the cells (recomputed from cached RF maps; Figure 2's cache is backed up and restored)
a30 = pairedArgs; a30{find(strcmp(a30(1:2:end), 'topPercent')) * 2} = 30;   % 30% of the cells
res = runTop30(exps, a30, chkCacheFile(exps, true));              % compute with a backup / restore of the paired cache
fprintf('D: paired one-tailed p = %.4f\n', res.ps);               % log
R = readtable(fullfile(tblDir, 'Fig2_tuning_index_by_threshold.csv')); R = R(R.topPercent == 30, :);   % reference row (30%)
assert(abs(res.ps - R.pPaired_MBgtSB) < 5e-4 && abs(res.ps - 0.0046) < 5e-4, 'ReportFig5: E/F paired p %.4f differs from %.4f (report value 0.0046).', res.ps, R.pPaired_MBgtSB);   % numbers unchanged
assertPaperSize(res.fig, "fig2_SpatialTuningIndex-L_amplitude_diff-linearlyMovingBall-rectGrid-RF1-prefDir1-allResp0-tp-5.jpg");   % same figure size as the 5% panel (10 x 5.5 cm)
reportSplitFigure(res.fig, ["fig5_E_tuning_index_top30" "fig5_F_tuning_index_diff_top30"]);   % one PNG per axes group, original sub-sizes
chkCache(exps, true, 5);                                          % Figure 2's cache is back to the 5% version
end

if part == "G"
%% G: stripe score / own shuffle threshold, responsive vs non-responsive units (threshold-free, as Fig2_SpatialTuning.m)
resResp = SpatialTuningIndex(exps, tuneArgs{:}, overwrite=false, plot=false, plotRFs=false, plotRFunion=false, ...
    detectStripe=true, testStripeDetection=false);                % responsive cache
resBase = SpatialTuningIndex(exps, tuneArgs{:}, unitSet="nonResponsive", overwrite=false, plot=false, plotRFs=false, ...
    plotRFunion=false, detectStripe=true, testStripeDetection=false);   % baseline cache (not recomputed)
stimLong = ["linearlyMovingBall", "rectGrid"]; stimShort = ["MB", "SB"];   % stimulus labels
setTbl = {resResp.tbl, resBase.tbl}; setName = ["responsive", "nonResponsive"];   % unit sets
nBootS = 10000;                                                   % bootstrap replicates (as the paper)
s = figStyle();                                                   % shared font sizes
fig = figure('Units', 'centimeters', 'Position', [5 5 12 7.5], 'Color', 'w'); ax = axes(fig); hold(ax, 'on');   % the paper panel's figure (12 x 7.5 cm, Fig2_SpatialTuning.m)
rsJ = RandStream('twister', 'Seed', 1);                           % private jitter stream (as the paper)
sst = table(); yTopAll = 0;                                       % statistics rows; highest point
yTops = zeros(1, 2); pTxts = strings(1, 2);                                            % p texts
for si = 1:2
    G = cell(1, 2);                                               % responsive, non-responsive units of this stimulus
    for k = 1:2
        t = setTbl{k}; t = t(t.stimulus == stimLong(si) & t.onOff == 1 & t.sizeIdx == 1 & t.lumValue == 255, :);   % same condition as the paper
        assert(all(t.stripeNullThr > 0), 'ReportFig5: %s %s units lack a stripe null threshold.', setName(k), stimShort(si));   % fail loudly
        G{k} = table(string(t.animal), string(t.experimentNum), repmat(setName(k), height(t), 1), t.stripeBestScore ./ t.stripeNullThr, ...
            'VariableNames', {'animal', 'insertion', 'stimulus', 'ratio'});   % one row per unit
        x0 = 2 * (si - 1) + k;                                    % column
        scatter(ax, x0 + 0.5 * (rand(rsJ, height(t), 1) - 0.5), G{k}.ratio, 10, animalColours(G{k}.animal), 'filled', 'MarkerFaceAlpha', 0.5, 'MarkerEdgeColor', 'none');   % every unit alike
        plot(ax, x0 + [-0.32 0.32], median(G{k}.ratio) * [1 1], 'k-', 'LineWidth', 2);   % group median
    end
    T2 = [G{1}; G{2}];                                            % both groups
    rng(1, 'twister');                                            % seeded, as the paper
    [pS, bd] = bootstrapTwoSampleDifference(T2, cellstr(setName), nBootS, 'ratio');   % unpaired hierarchical bootstrap
    ci = prctile(bd, [2.5 97.5]); dObs = mean(G{1}.ratio) - mean(G{2}.ratio);   % interval, difference
    [pt, op] = formatPValue(pS, 2 / nBootS);                      % p as printed on paper panels
    sst = [sst; table(stimShort(si), dObs, ci(1), ci(2), pS, 'VariableNames', {'stim', 'diff', 'ciLo', 'ciHi', 'p'})];   %#ok<AGROW>
    yTop = max(T2.ratio); yTopAll = max(yTopAll, yTop); yTops(si) = yTop;           % bracket height
    plot(ax, 2 * (si - 1) + [1 1 2 2], yTop * [1.03 1.06 1.06 1.03], 'k-');   % comparison bracket
    pTxts(si) = sprintf('p %s %s', op, pt);                       % p text, drawn below once the y limits are set
end
fprintf('E: MB %.3f [%.3f, %.3f] p=%.4f | SB %.3f [%.3f, %.3f] p=%.4f\n', sst.diff(1), sst.ciLo(1), sst.ciHi(1), sst.p(1), sst.diff(2), sst.ciLo(2), sst.ciHi(2), sst.p(2));   % log
C0 = readtable(fullfile(tblDir, 'Fig2_stripe_score_resp_vs_nonresp.csv'));   % paper numbers
assert(max(abs(sst.diff - C0.diff)) < 1e-9 && max(abs(sst.ciLo - C0.ciLo)) < 1e-9 && max(abs(sst.ciHi - C0.ciHi)) < 1e-9 && max(abs(sst.p - C0.p)) < 1e-9, 'ReportFig5: E statistics differ from Fig2_stripe_score_resp_vs_nonresp.csv.');   % numbers unchanged
set(ax, 'XTick', 1:4, 'XLim', [0.4 4.6], 'FontSize', s.axes, 'TickDir', 'out', 'Box', 'off');   % axes
ylim(ax, [min(ylim(ax)), yTopAll * 1.22]);                        % room for the p texts above the brackets
for si = 1:2, text(ax, 2 * (si - 1) + 1.5, yTops(si) * 1.08, pTxts(si), 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', s.annot); end   % p texts
ylabel(ax, 'Stripe score / threshold', 'FontSize', s.label);      % axis label
ax.Units = 'centimeters'; ax.Position = [1.7 2.4 9.9 4.8]; drawnow;   % axes box (cm) exactly as the paper panel: room below for icons and the unit-set words
stimIconTicks(ax, ["MB" "MB" "SB" "SB"], ticks=1:4);              % icons under the four columns (removes the tick text)
xlI = xlim(ax); setTxt = ["resp." "non-resp." "resp." "non-resp."];   % unit-set word under each icon
for g = 1:4
    text(ax, (g - xlI(1)) / diff(xlI), -(0.15 + 0.75 + 0.12) / 4.8, setTxt(g), 'Units', 'normalized', ...
        'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', 'FontSize', s.axes, 'Clipping', 'off');   % word under the icon
end
reportSavePanel(fig, "fig5_G_stripe_score", ExpectCm=[12 7.5]);   % export as drawn (paper figure size, one axes group)
end

if part == "HI"
%% H: RF map of the median-score unit (recording 83, phy 50; strongest direction "right"); I: stripe example (recording 81, phy 256, up)
vsF = linearlyMovingBallAnalysis(loadNPclassFromTable(83));       % recording 83
rfPanel(vsF, 50, [], 'right', "fig5_H_RF_median_score");          % position looked up from the good units
vsG = linearlyMovingBallAnalysis(loadNPclassFromTable(81));       % recording 81
rfPanel(vsG, 256, 14, 'up', "fig5_I_RF_stripe");                  % good-unit position 14 (asserted inside)
end

if part == "J"
%% J: RF-centre distance vs probe distance (unit pairs within a recording), left panel only, Pogona
posSets = struct('name', "probe", 'cols', ["probeX" "probeY"]);   % probe-geometry distance (as SFig6_RFPairDistance.m)
L2 = load('W:\Large_scale_mapping_NP\lizards\Combined_lizard_analysis\Ex_40-97_SpatialTuningIndex_linearlyMovingBall-rectGrid_RF_prefDir_allResp_splitHalf_presence.mat', 'tbl', 'stripeMBRatioThr');   % Figure 2 table
assert(isfield(L2, 'stripeMBRatioThr') && abs(L2.stripeMBRatioThr - d.stripeMBRatioThr) < 1e-12, 'ReportFig5: Figure 2 cache has another MB stripe threshold.');   % fail loudly
t2 = L2.tbl(L2.tbl.onOff == 1 & L2.tbl.sizeIdx == 1 & L2.tbl.lumValue == 255 & L2.tbl.stimulus == "linearlyMovingBall", :);   % white, ON, size 1, MB
t2.exp = str2double(string(t2.experimentNum));                    % numeric recording ID (categorical -> value)
t2 = t2(ismember(t2.exp, exps), {'exp', 'phyID', 'isStripe'});    % Figure 2 MB units
P = rfUnits(t2, exps, fullfile(d.paperFigs, 'SFig6_rf_centres_all.mat'));   % RF centres + probe positions (cached centres)
res = rfPairDistanceTest(P, posSets);                             % within-recording pair test
r1 = res.tests(res.tests.run == "all animals", :); r1 = r1(1, :); % all-animal row
fprintf('H: %d units, %d recordings, rho %.3f [%.3f, %.3f], p one-tailed %.4f, two-tailed %.4f\n', height(P), r1.nRec, r1.meanRho, r1.ciLo, r1.ciHi, r1.pOneTailed, min(1, 2 * r1.pOneTailed));   % log
nUsed = sum([res.recs.nU]); fprintf('H: %d units enter the pair test (of %d in the table)\n', nUsed, height(P));   % units with pairs
assert(nUsed == 276 && r1.nRec == 25 && abs(r1.meanRho + 0.01) < 0.006 && abs(r1.ciLo + 0.20) < 0.006 && abs(r1.ciHi - 0.14) < 0.006, 'ReportFig5: H numbers differ from 276 units, 25 recordings, rho -0.01 [-0.20, 0.14].');   % numbers unchanged
anP = unique(string({res.recs.animal}));                          % animals
fig0 = plotRFPairDistance(res, anP, animalColours(anP), 'Distance on the probe (\mum)', '', LeftOnly=true, YBreak=[]);   % reference: the UNBROKEN left panel at its original sub-size (half of the 1100 x 420 px figure; y from 0)
fig0.Units = 'centimeters'; ax0 = findall(fig0, 'Type', 'axes'); ax0.Units = 'centimeters'; sz0 = fig0.Position(3:4); h0 = ax0.InnerPosition(4); w0 = ax0.InnerPosition(3); top0 = ax0.YLim(2);   % reference size, axes box, y top
fprintf('J reference (unbroken): figure %.2f x %.2f cm, axes %.2f x %.2f cm, y 0-%.3f -> %.4f cm per unit\n', sz0, w0, h0, top0, h0 / top0);   % log
if ~exist('yBreak', 'var'), yBreak = [0.4 1.8]; end               % break: keep 0-0.4, skip 0.4-1.8 (no data below the band), show 1.8-top
fig = plotRFPairDistance(res, anP, animalColours(anP), 'Distance on the probe (\mum)', '', LeftOnly=true, YBreak=yBreak);   % same panel with the broken y axis, default sizes
fig.Units = 'centimeters'; axs = findall(fig, 'Type', 'axes'); set(axs, 'Units', 'centimeters'); [~, io] = sort(arrayfun(@(a) a.Position(2), axs)); axs = axs(io);   % stub axes first, data axes second
sc = [axs(1).Position(4) / diff(axs(1).YLim), axs(2).Position(4) / diff(axs(2).YLim)];   % cm per unit after the break
fprintf('J broken: figure %.2f x %.2f cm (was %.2f x %.2f); cm per unit stub %.4f, data band %.4f (before %.4f)\n', fig.Position(3:4), sz0, sc, h0 / top0);   % log
assert(all(abs(sc / (h0 / top0) - 1) < 1e-3), 'ReportFig5: y scale changed by the break.');   % same cm per unit before and after
assert(abs(fig.Position(3) / sz0(1) - 1) < 0.005 && abs(axs(1).Position(3) / w0 - 1) < 0.005, 'ReportFig5: width or axes width changed.');   % width unchanged
close(fig0);                                                      % reference no longer needed
reportSavePanel(fig, "fig5_J_RF_distance_vs_probe");              % export as drawn (height shorter by the skipped range, nothing stretched)
end

if part == "KL"
%% K, L: eye displacement per recording (before / 0-300 ms / whole trial) and per trial in 0-300 ms (cached by SFig1_EyeMovement.m)
Rz = load(fullfile(d.paperFigs, 'sfig1_EyeMovement_results.mat'), 'U', 'Trials');   % per-recording table and per-trial table
U = Rz.U; Trials = Rz.Trials;                                     % names as in the script
halfCellDeg = 4.85;                                               % half of the 9.7 deg grid cell, as the script
f0 = figure('Position', [100 100 1500 840], 'Visible', 'off'); f0.Units = 'centimeters'; shareCm = [f0.Position(3) / 3, f0.Position(4) / 2]; close(f0);   % the paper figure (1500 x 840 px, 2 x 3 tiles): one tile is its share
s = figStyle(); animals = unique(U.animal); cmap = animalColours(animals);   % shared fonts, fixed animal colours
%--- K: per recording, before / 0-300 / trial, static ball then moving ball
figI = figure('Units', 'centimeters', 'Position', [5 5 shareCm], 'Color', 'w'); axI = axes(figI); hold(axI, 'on');   % the panel at the size of its tile in the paper figure (2 x 3 tiles of 1500 x 840 px); the axes box is set below to leave room for the icon row
cols = {'SB','medBaseDeg'; 'SB','medPostDeg'; 'SB','medStimDeg'; 'MB','medBaseDeg'; 'MB','medPostDeg'; 'MB','medStimDeg'};   % x positions
allMed = [];                                                      % medians of the 0-300 ms window (for the range check)
for e = unique(U.experimentNum)'
    yv = nan(1, size(cols, 1));                                   % this recording's values
    for c = 1:size(cols, 1)
        rr = U(U.experimentNum == e & U.stim == cols{c, 1}, :);   % its row for the stimulus
        if height(rr) == 1, yv(c) = rr.(cols{c, 2}); end
    end
    allMed = [allMed, yv([1 2 4 5])]; %#ok<AGROW>
    col = cmap(animals == U.animal(find(U.experimentNum == e, 1)), :);   % animal colour
    plot(axI, 1:3, yv(1:3), '-', 'Color', [col 0.4]); plot(axI, 4:6, yv(4:6), '-', 'Color', [col 0.4]);   % same recording joined
    scatter(axI, 1:6, yv, 12, col, 'filled', 'MarkerFaceAlpha', 0.8);   % points (no jitter: reproducible)
end
fprintf('I: before / 0-300 ms medians range %.3f - %.3f deg (n recordings %d)\n', min(allMed), max(allMed), numel(unique(U.experimentNum)));   % log
yline(axI, halfCellDeg, 'k--');                                   % half grid cell (value named in the report legend)
set(axI, 'YScale', 'log', 'XTick', 1:6, 'XTickLabel', {}, 'XLim', [0.4 6.6], 'FontSize', s.axes, 'Box', 'off', 'TickDir', 'out');   % axes
ylabel(axI, 'Eye displacement (deg)', 'FontSize', s.label);   % axis label
axI.Units = 'centimeters'; axI.Position = [2.0 3.0 figI.Position(3) - 2.4 figI.Position(4) - 3.4]; drawnow;   % axes box (cm) inside the unchanged figure: room below for the icon row and the window words
stimIconTicks(axI, ["SB" "SB" "SB" "MB" "MB" "MB"], ticks=1:6, sizeCm=0.5);   % icons under the six columns
xlA = xlim(axI); winTxt = ["before" "0-300" "trial" "before" "0-300" "trial"];   % analysis window of each column
for i = 1:6
    text(axI, (i - xlA(1)) / diff(xlA), -(0.15 + 0.5 + 0.1) / axI.Position(4), winTxt(i), 'Units', 'normalized', 'Rotation', 90, ...
        'HorizontalAlignment', 'right', 'VerticalAlignment', 'middle', 'FontSize', s.small, 'Clipping', 'off');   % window word, rotated to fit the column
end
reportSavePanel(figI, "fig5_K_eye_per_recording", ExpectCm=shareCm);   % export as drawn (paper tile size)
%--- L: per-trial displacement in the 300 ms after onset, cumulative per recording
figJ = figure('Units', 'centimeters', 'Position', [5 5 shareCm], 'Color', 'w'); tlJ = tiledlayout(figJ, 1, 1, 'TileSpacing', 'loose', 'Padding', 'compact'); axJ = nexttile(tlJ); hold(axJ, 'on');   % same tile size
for e = unique(U.experimentNum)'
    col = cmap(animals == U.animal(find(U.experimentNum == e, 1)), :);   % animal colour
    for stim = ["MB" "SB"]
        x = Trials.post_dispDeg(Trials.experimentNum == e & Trials.stim == stim & Trials.post_kept);   % kept trials
        x = x(isfinite(x)); if isempty(x), continue, end          % no degrees without an eye-corner calibration
        [fy, fx] = ecdf(x); plot(axJ, fx, fy, 'Color', col, 'LineStyle', ternary(stim == "MB", '-', '--'));   % MB solid, SB dashed
    end
end
xline(axJ, halfCellDeg, 'k--'); xline(axJ, 1, 'k:');              % references (as the script)
set(axJ, 'XScale', 'log', 'XLim', [1e-3 10], 'XTick', [1e-3 1e-1 1e1], 'FontSize', s.axes, 'Box', 'off', 'TickDir', 'out');   % axes
xlabel(axJ, 'Eye displacement (deg)', 'FontSize', s.label); ylabel(axJ, 'Fraction of trials', 'FontSize', s.label);   % axis labels
reportSavePanel(figJ, "fig5_L_eye_per_trial", ExpectCm=shareCm);   % export as drawn (paper tile size)
end

function assertPaperSize(fig, jpgName)
% Fail loudly if the drawn figure is not the paper panel's size (jpg pixels / 300 inch), tolerance 2 %.
fig.Units = 'centimeters'; sz = fig.Position(3:4);                % drawn size (cm)
info = imfinfo(fullfile('W:\Large_scale_mapping_NP\Paper_figs', jpgName));   % paper panel
want = [info.Width info.Height] / 300 * 2.54;                     % paper size (cm)
assert(all(abs(sz ./ want - 1) * 100 <= 2), 'ReportFig5:size', '%s: drawn %.2f x %.2f cm, paper %.2f x %.2f cm.', jpgName, sz(1), sz(2), want(1), want(2));   % stretched figure fails
end

function cleanupReport()
% Restore the paper defaults (printFig prints again, icons off).
reportCapture('off'); reportStyle('off');
end

function out = ternary(c, a, b)
% Pick a or b by the condition c (as in SFig1_EyeMovement.m).
if c, out = a; else, out = b; end
end

function checkNotBlank(dirName, name)
% Fail loudly if an exported raster is blank (rasters render blank in non-interactive sessions).
im = imread(fullfile(dirName, name + ".png"));                    % exported panel
frac = mean(im(:) < 80);                                          % fraction of dark pixel values
fprintf('%s: dark-pixel fraction %.4f\n', name, frac);            % log
assert(frac > 0.005, 'ReportFig5: %s looks blank (dark fraction %.4f).', name, frac);   % blank raster
end

function rfPanel(vs, phyID, expectedPos, dirName, name)
% Moving-ball RF map (spikes/s, 9x9 grid, colourbar) of one unit, white ball, one direction; exported at the paper size (asserted).
S = vs.CalculateReceptiveFields('speed', 1);                      % cached RF maps (fixed speed index as the paper example calls)
NPx = vs.dataObj; ps = NPx.convertPhySorting2tIc(vs.spikeSortingFolder);   % phy table of the recording
good = ps.phy_ID(string(ps.label') == 'good');                    % good units in analysis order
pos = find(good == phyID);                                        % position of the unit among the good units
assert(isscalar(pos), 'ReportFig5: phy unit %d is not a unique good unit.', phyID);   % fail loudly
if ~isempty(expectedPos), assert(pos == expectedPos, 'ReportFig5: phy %d is at good-unit position %d, expected %d.', phyID, pos, expectedPos); end   % matches the paper example call
assert(size(S.RFuSTDirSizeLum, 6) == numel(good), 'ReportFig5: RF unit count differs from the good units.');   % alignment
reportCapture('clear');                                           % forget earlier catches
vs.PlotReceptiveFields('exNeurons', pos, 'overwrite', true, 'OneDirection', dirName, 'OneLuminosity', 'white', 'PaperFig', true, ...
    'ReportLayout', true);   % as Fig2_SpatialTuning.m; ReportLayout drops the title only, the figure keeps its paper size
reportSavePanel(reportCapture('get', 'MovBall-RF-sep'), name, PaperJpg="fig2_PV140_Experiment_4_6_25_3-Speed1-MovBall-RF-sep-Dir-0-Size-120-Lum-255-eNeuron-137.jpg");   % export as drawn, size asserted
end

function f = chkCacheFile(exps, paired)
% Path of the Figure 2 SpatialTuningIndex per-unit cache (paired: units responsive to both; else all responsive).
sfx = ["_allResp", ""]; sfx = sfx(1 + paired);                    % file-name label of the unit rule
f = string(fullfile(extractBefore(figureDesign().paperFigs, 'Paper_figs'), 'lizards', 'Combined_lizard_analysis', ...
    sprintf('Ex_%d-%d_SpatialTuningIndex_linearlyMovingBall-rectGrid_RF_prefDir%s_splitHalf_presence.mat', exps(1), exps(end), sfx)));   % as SFig2_TuningIndexThreshold.m
end

function chkCache(exps, paired, tp)
% Assert that the cache holds the index of the given top-percent (the cache name does not encode it).
f = chkCacheFile(exps, paired); assert(isfile(f), 'ReportFig5: cache %s not found.', f);   % must exist
S = load(f, 'params'); assert(S.params.topPercent == tp, 'ReportFig5: cache %s holds topPercent %d, expected %d.', f, S.params.topPercent, tp);   % fail loudly
end

function res = runTop30(exps, a30, cacheF)
% Compute the paired 30% index with SpatialTuningIndex (overwrite=true replaces the per-unit cache), then restore the cache
% byte-identical, as SFig2_TuningIndexThreshold.m does. Nothing else is written (PaperFig=false: no panel, no stats struct).
bak = [tempname() '.mat']; copyfile(cacheF, bak);                 % backup of the 5% cache
restore = onCleanup(@() copyfile(bak, cacheF, 'f'));              % restored even after an error
res = SpatialTuningIndex(exps, a30{:}, overwrite=true, PaperFig=false, plotRFs=false, plotRFunion=false, detectStripe=false);   % 30% index
clear restore;                                                    % restore now
b1 = fileread(cacheF); b0 = fileread(bak); assert(isequal(b1, b0), 'ReportFig5: Figure 2 cache was not restored byte-identical.');   % fail loudly
delete(bak);                                                      % remove the backup
end

function P = rfUnits(units, exps, cacheF)
% RF centres (moving ball) of the given units plus their probe position (copied from SFig6_RFPairDistance.m). units: exp, phyID, isStripe.
if isfile(cacheF)                                                 % RF centres are slow: cached per recording list
    C = load(cacheF, 'R', 'exps'); assert(isequal(C.exps, exps), 'ReportFig5: centre cache %s has another recording list.', cacheF);   % fail loudly
    R = C.R;                                                      % cached centres
else
    error('ReportFig5:noCentreCache', 'RF-centre cache %s missing: run SFig6_RFPairDistance.m first.', cacheF);   % never recompute here
end
R = R(R.stim == "MB", {'exp','phyID','animal','rfX','rfY'});      % moving-ball centres
n0 = height(units);                                               % units before the join
P = innerjoin(units, R, 'Keys', {'exp','phyID'});                 % pair by key, never by row
assert(height(P) == n0, 'ReportFig5: %d units have no RF-centre row.', n0 - height(P));   % no silent drop
P = P(~P.isStripe & ~isnan(P.rfX) & ~isnan(P.rfY), :);            % no stripe RF (no point centre), defined centre
P.chKS = nan(height(P), 1); P.probeX = nan(height(P), 1); P.probeY = nan(height(P), 1);   % probe columns
for ex = unique(P.exp)'                                           % Kilosort channel and its probe position
    o = linearlyMovingBallAnalysis(loadNPclassFromTable(ex));     % MB object (sorting folder)
    ci = readtable(fullfile(o.spikeSortingFolder, 'cluster_info.tsv'), 'FileType', 'delimitedtext');   % phy cluster table
    pos = readNPY(fullfile(o.spikeSortingFolder, 'channel_positions.npy'));   % [nChannels x 2] (um)
    ii = find(P.exp == ex); [ok, row] = ismember(P.phyID(ii), ci.cluster_id);   % rows of this recording's units
    assert(all(ok), 'ReportFig5: exp %d: %d units missing from cluster_info.tsv.', ex, sum(~ok));   % alignment
    ch = ci.ch(row); assert(all(ch >= 0 & ch < size(pos, 1)), 'ReportFig5: exp %d channel outside channel_positions.', ex);   % valid channels
    P.chKS(ii) = ch; P.probeX(ii) = pos(ch + 1, 1); P.probeY(ii) = pos(ch + 1, 2);   % ch is 0-based
end
end
