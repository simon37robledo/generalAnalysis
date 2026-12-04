%% REPORT SUPPLEMENTARY FIGURE 1 - null calibration of the responsiveness tests (v8, 2026-12-03)
% Committee-report redraw into panels_v8 from the cached calibration table (Stats summary tables\Null_calibration_false_positive_rate.csv,
% written by makeStatsSummaryTables / checkMovingWindowNullFPR); nothing is simulated again. Drawing as NullCalibrationTalkPanel.m
% (13 x 8 cm, linear percent axis, Clopper-Pearson 95% CI bars, 5% line, discarded best-window test kept), without a title.
%   A  false-positive rate of the moving-ball test, the static-ball test and the discarded best-window test against the simulated rate.
% Run in the MATLAB desktop session (one part).

d = figureDesign();                                               % shared design (paper folder)
cleanup = onCleanup(@() reportStyle('off'));                      % always restore the paper defaults, even after an error
r = reportStyle();                                                % report constants + icon switch (set AFTER the cleanup object)
fs = figStyle();                                                  % shared font sizes
csv = fullfile(d.paperFigs, 'Stats summary tables', 'Null_calibration_false_positive_rate.csv');   % titled table
o = detectImportOptions(csv, 'TextType', 'string', 'Delimiter', ',');   % two title lines and a blank line above the header
o.VariableNamesLine = 4; o.DataLines = [5 Inf]; o.VariableNamingRule = 'modify';   % header on line 4
T = readtable(csv, o);                                            % one row per test x firing rate (footnotes read as rows)
T = T(~ismissing(T.FiringRate_Hz_), :);                           % keep data rows only (footnotes have no rate)
tests = ["MB spatial grid (300 ms window per crossing) — used", ...   % moving-ball test used in every figure
         "SB ON + OFF windows (300 ms each) — used", ...              % static-ball test used in every figure
         "MB sliding window (best 250 ms window per trial vs one baseline window) — not used"];   % discarded test
labels = ["Moving-ball test (used)", "Static-ball test (used)", "Discarded test (best window per trial)"];   % legend text
cols = [0.85 0.33 0.10; 0.49 0.18 0.56; 0.35 0.35 0.35];          % orange, purple, grey (as the talk panel)
fig = figure('Units', 'centimeters', 'Position', [5 5 13 8], 'Color', 'w'); ax = axes(fig); hold(ax, 'on');   % talk-panel size
h = gobjects(1, numel(tests));                                    % legend proxies
for k = 1:numel(tests)
    t = T(T.Test == tests(k), :);                                 % rows of this test
    assert(height(t) == 6, 'ReportSFig1: %d rows for "%s" (expected 6 firing rates).', height(t), tests(k));   % table layout
    assert(all(double(t.SimulatedNeurons) == 240), 'ReportSFig1: not 240 simulated neurons per rate for "%s".', tests(k));   % 240 units per rate
    ci = double(split(erase(t.x95_CI_Clopper_Pearson_, ["[", "]"]), ", "));   % CI as [lo hi] per row
    x = double(t.FiringRate_Hz_); y = 100 * double(t.False_positiveRate);      % firing rate, FPR in percent
    assert(max(abs(double(t.FalsePositives) ./ double(t.SimulatedNeurons) - double(t.False_positiveRate))) < 6e-4, 'ReportSFig1: FPR column differs from positives / neurons (%s).', tests(k));   % printed rate = counts
    assert(isequal(x(:)', [0.5 1 2 5 10 20]), 'ReportSFig1: firing rates are not 0.5-20 Hz.');   % rate grid
    errorbar(ax, x, y, y - 100 * ci(:, 1), 100 * ci(:, 2) - y, 'o-', 'Color', cols(k, :), ...
        'MarkerFaceColor', cols(k, :), 'LineWidth', 1.5, 'CapSize', 4);   % FPR with its 95% CI
    h(k) = plot(ax, NaN, NaN, 'o-', 'Color', cols(k, :), 'MarkerFaceColor', cols(k, :), 'LineWidth', 1.5);   % legend proxy
    fprintf('SFig1 %s: FPR %s %%\n', labels(k), mat2str(round(y', 1)));   % log
end
yline(ax, 5, 'k--');                                              % the 5% a valid test should give
set(ax, 'XScale', 'log', 'XTick', [0.5 1 2 5 10 20], 'XLim', [0.4 25], 'YLim', [0 105], 'FontSize', fs.axes, 'TickDir', 'out', 'Box', 'off');   % rates on a log axis, percent on a linear one
xlabel(ax, 'Simulated firing rate (spikes/s)', 'FontSize', fs.label); ylabel(ax, 'Neurons called responsive (%)', 'FontSize', fs.label);   % axes with units
legend(ax, h, labels, 'Location', 'east', 'Box', 'off', 'FontSize', fs.legend);   % between the two groups of lines
drawnow; ti = ax.TightInset; ax.Position = [ti(1) + 0.01, ti(2) + 0.01, 1 - ti(1) - ti(3) - 0.02, 1 - ti(2) - ti(4) - 0.02];   % axes fill the figure (figure size unchanged)
reportSavePanel(fig, "sfig1_A_null_calibration", ExpectCm=[13 8]);   % export as drawn, talk-panel size asserted
close(fig);                                                       % done
