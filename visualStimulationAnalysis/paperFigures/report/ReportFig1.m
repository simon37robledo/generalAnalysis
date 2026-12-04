%% REPORT FIGURE 1 (panels C, D) - fraction of responsive units per recording, Pogona and Laudakia (2026-12-02)
% Committee-report redraw into panels_v7 (panels A, B, E are made elsewhere). Reads only cached results; the
% numbers are those of DatasetSummary_ResponsiveUnion.m (688 / 1853 Pogona testable units respond to >= 1 stimulus).
% Run in the MATLAB desktop session.

d = figureDesign();                                               % shared recording list
cleanup = onCleanup(@() reportStyle('off'));                      % always remove the figStyle override at the end
r = reportStyle();                                                % report size rule + icon switch (set AFTER the cleanup object, whose old copy would switch it off again)

%% C: Pogona, fraction of responsive units per recording (dots by animal, mean bar, CI band)
[~, S] = AllExpResponsiveUnion(d.exps, ...
    Stimuli        = {'MB','RG','MBR','SDGm','SDGs','FFF'}, ...  % families in the paper
    excludeStim    = struct('SDGm', setdiff(d.exps, d.expsSDG), 'SDGs', setdiff(d.exps, d.expsSDG)), ...   % gratings of recs 1, 8 not analysed
    threshold      = 0.05, useTtest = false, ...                  % as DatasetSummary_ResponsiveUnion.m
    computeMissing = false, ...                                   % cache-only
    overwrite      = false, plotFig = true, PaperFig = false, ...  % pooled cache reused; nothing written to the paper folders
    ShowFooter     = false);                                      % no 'Recorded=... Testable=...' footer
assert(S.totalUnion == 688 && S.totalTestable == 1853, 'ReportFig1: Pogona counts changed (%d / %d).', S.totalUnion, S.totalTestable);   % numbers unchanged
figC = S.fig; ax = findobj(figC, 'Type', 'axes');                  % the swarm figure
assert(isscalar(ax), 'ReportFig1: expected one axes in the Pogona fraction panel.');   % one panel
figC.Units = 'centimeters';                                   % keep the size AllExpResponsiveUnion gives (8 x 7 cm, as the paper panel); never resized (v7)
reportAnyIconTicks(ax);                                           % icons + 'Any'
reportSavePanel(figC, "fig1_C_fraction_Pogona", PaperJpg="summary_ResponsiveUnion-Ex_1-97_ResponsiveUnion_MB-RG-MBR-SDGm-SDGs-FFF.jpg");   % export as drawn, size asserted against the paper panel
close(figC);

%% D: Laudakia (Fig 7 recordings, SA11 included)
expsSA    = [28:32 44 45 47 48 56 98];                            % as Fig7_SA.m: SA5, SA8, SA9, SA11
expsSAsdg = [28:32 56];                                           % recordings with usable gratings
[~, SA] = AllExpResponsiveUnion(expsSA, ...
    Stimuli        = {'MB','RG','SDGm','SDGs'}, ...               % families tested in Figure 7
    excludeStim    = struct('SDGm', setdiff(expsSA, expsSAsdg), 'SDGs', setdiff(expsSA, expsSAsdg)), ...
    threshold      = 0.05, useTtest = false, computeMissing = false, ...
    overwrite      = false, plotFig = true, PaperFig = false, ShowFooter = false);
fprintf('Laudakia: %d / %d testable units respond to >= 1 stimulus (CLAUDE.md: 136/345)\n', SA.totalUnion, SA.totalTestable);
figD = SA.fig; ax = findobj(figD, 'Type', 'axes');                 % the swarm figure
assert(isscalar(ax), 'ReportFig1: expected one axes in the Laudakia fraction panel.');   % one panel
figD.Units = 'centimeters';                                   % keep the size AllExpResponsiveUnion gives (8 x 7 cm, as the paper panel); never resized (v7)
reportAnyIconTicks(ax);                                           % icons + 'Any'
reportSavePanel(figD, "fig1_D_fraction_Laudakia", PaperJpg="summary_ResponsiveUnion-Ex_28-98_ResponsiveUnion_MB-RG-SDGm-SDGs.jpg");   % export as drawn, size asserted against the paper panel
close(figD);
