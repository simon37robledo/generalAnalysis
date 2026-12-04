%% REPORT SUPPLEMENTARY FIGURE 3 - results without selecting responsive units (v8, 2026-12-03)
% Committee-report redraw into panels_v8 from cached results only (AllExpAnalysis allPresentUnits=true, overwrite=false,
% overwriteStats=false: no statistic is recomputed). Every unit present in both blocks, no responsiveness filter. Calls copied from
% Fig1_MBvsRG.m / Fig3_MovingVsStatic.m / Fig4_Locality.m (selection-free cells). Skill report-figure-panels: nothing is resized; each
% swarm figure (10 x 6 cm paper size) is cut into per-stimulus swarm + paired difference with reportSplitFigure.
% Letters in reading order, two panels per swarm figure (z-score, then delta rate, of each comparison):
%   A-D moving ball vs static ball (z: A, B; delta: C, D) | E-H drifting vs static grating | I-L moving ball vs drifting grating |
%   M-P moving ball vs moving bar | Q-T static ball vs static grating.
% Run in the MATLAB desktop session: part = "MBSB" | "MGSG" | "MBMG" | "MBMBR" | "SBSG" | "all".

d = figureDesign();                                               % shared design
cleanup = onCleanup(@() cleanupReport());                         % always restore the paper defaults, even after an error
r = reportStyle();                                                % report constants + icon switch (set AFTER the cleanup object)
reportCapture('on');                                              % catch figures instead of printing them
paperFigPrefix('sfig3r');                                         % prefix only used in caught names (nothing is written)
if ~exist("part", "var"), part = "all"; end                       % which comparison(s)
sArgs = d.setArg(d.setArg(d.statsArgs, 'overwrite', false), 'overwriteStats', false);   % cache only

% one row per comparison: part key, recordings, stimuli, first letter, paper jpg tag, short file tag, expected numbers (CLAUDE.md; NaN = check the struct only)
%   expected = [n z mean zLo zHi zP | n delta mean dLo dHi dP]
J = struct('key', {"MBSB", "MGSG", "MBMG", "MBMBR", "SBSG"}, ...
    'exps', {d.exps, d.expsSDG, d.expsSDG, d.exps, d.expsSDG}, ...
    'stims', {{'MB', 'RG'}, {'SDGm', 'SDGs'}, {'MB', 'SDGm'}, {'MB', 'MBR'}, {'RG', 'SDGs'}}, ...
    'letter', {'A', 'E', 'I', 'M', 'Q'}, ...
    'jpg', {"fig1_%s-Swarm-Ex_1-97_Combined_MB-RG_allPresent.jpg", "fig3_%s-Swarm-Ex_40-97_Combined_SDGm-SDGs_allPresent.jpg", ...
            "fig4_%s-Swarm-Ex_40-97_Combined_MB-SDGm_allPresent.jpg", "fig4_%s-Swarm-Ex_1-97_Combined_MB-MBR_allPresent.jpg", ...
            "fig4_%s-Swarm-Ex_40-97_Combined_RG-SDGs_allPresent.jpg"}, ...
    'tag', {"MB_SB", "MG_SG", "MB_MG", "MB_MBR", "SB_SG"}, ...
    'expect', {[1082 0.85 0.26 1.35 0.00058, 1082 0.86 0.32 1.38 0.0020], [393 0.32 0.03 0.63 0.022, 393 0.53 0.06 1.03 0.021], ...
               nan(1, 10), nan(1, 10), nan(1, 10)});              % CLAUDE.md selection-free numbers (Figs 1 and 3); the others are checked against the struct file
for j = 1:numel(J)
    if part ~= "all" && part ~= J(j).key, continue, end           % only the requested comparison
    reportCapture('clear');                                       % forget earlier catches
    stims = J(j).stims;                                           % compared stimuli
    aS = [sArgs, {'ComparePairs', stims, 'Lock', d.lock(stims)}]; % arguments as the paper scripts
    [~, sm] = AllExpAnalysis(J(j).exps, aS{:}, allPresentUnits=true);   % cached selection-free comparison; swarms caught
    stF = strrep(d.structPath(J(j).exps, stims), '_analysisStruct.mat', '_allPresent_analysisStruct.mat');   % its stored struct
    assert(isfile(stF), 'ReportSFig3: struct %s missing.', stF);  % fail loudly
    S = load(stF, 'summaryStats');                                % stored statistics (the source of the printed numbers)
    mets = ["Zscore", "DeltaRate"]; mTag = ["z", "delta"]; mLab = ["Zscore", "DeltaRate"];   % metrics, file tags, caught-name tags
    for m = 1:2
        dn = sm.(mets(m)).diffs; ds = S.summaryStats.(mets(m)).diffs;   % returned vs stored paired difference
        assert(dn.n(1) == ds.n(1) && abs(dn.mean(1) - ds.mean(1)) < 1e-9 && abs(dn.p(1) - ds.p(1)) < 1e-9 && abs(dn.ciLo(1) - ds.ciLo(1)) < 1e-9 && abs(dn.ciHi(1) - ds.ciHi(1)) < 1e-9, ...
            'ReportSFig3: %s %s differs from the stored struct.', J(j).key, mets(m));   % numbers unchanged
        ex = J(j).expect((m - 1) * 5 + (1:5));                    % CLAUDE.md numbers for this metric
        if ~isnan(ex(1))                                          % known: assert them
            assert(ds.n(1) == ex(1) && abs(ds.mean(1) - ex(2)) < 0.005 && abs(ds.ciLo(1) - ex(3)) < 0.005 && abs(ds.ciHi(1) - ex(4)) < 0.005 && abs(ds.p(1) - ex(5)) < max(5e-5, 0.03 * ex(5)), ...
                'ReportSFig3: %s %s = n %d %.3f [%.3f, %.3f] p %.5f differs from the recorded numbers.', J(j).key, mets(m), ds.n(1), ds.mean(1), ds.ciLo(1), ds.ciHi(1), ds.p(1));   % recorded numbers (CLAUDE.md)
        end
        fprintf('SFig3 %s %s: n=%d %.3f [%.3f, %.3f] p=%.5f\n', J(j).key, mets(m), ds.n(1), ds.mean(1), ds.ciLo(1), ds.ciHi(1), ds.p(1));   % log
        fig = reportCapture('get', sprintf('%s-Swarm-Ex_', mLab(m)));   % the caught swarm figure
        assertPaperSize(fig, sprintf(J(j).jpg, mLab(m)));         % still the paper size
        l1 = char(double(J(j).letter) + 2 * (m - 1)); l2 = char(double(J(j).letter) + 2 * (m - 1) + 1);   % letters in reading order
        reportSplitFigure(fig, ["sfig3_" + l1 + "_" + mTag(m) + "_" + J(j).tag, "sfig3_" + l2 + "_" + mTag(m) + "_diff_" + J(j).tag]);   % swarm | paired difference
    end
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
assert(all(abs(sz ./ want - 1) * 100 <= 2), 'ReportSFig3:size', '%s: drawn %.2f x %.2f cm, paper %.2f x %.2f cm.', jpgName, sz(1), sz(2), want(1), want(2));   % stretched figure fails
end
