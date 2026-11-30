%% Talk panel: would a neuron with no response pass our tests? (2026-11-29, supervisor did not follow the
% Supp. Fig 1 null-calibration figure: three dense panels on a log axis)
% Reads the null-calibration table that makeStatsSummaryTables writes (checkMovingWindowNullFPR; no new
% simulation) and plots, on a LINEAR percent axis, the false-positive rate of the two tests used for the
% moving and static ball and of the discarded sliding-window test, against the simulated firing rate.
% Error bars: the table's Clopper-Pearson 95% CI. Output: sfig1_NullCalibration_talk.jpg in Paper_figs.

d   = figureDesign();                                             % shared design (output folder)
csv = fullfile(d.paperFigs, 'Stats summary tables', 'Null_calibration_false_positive_rate.csv');   % titled table
o = detectImportOptions(csv, 'TextType', 'string', 'Delimiter', ',');   % two title lines and a blank line above the header
o.VariableNamesLine = 4; o.DataLines = [5 Inf]; o.VariableNamingRule = 'modify';   % header on line 4
T = readtable(csv, o);                                            % one row per test x firing rate (footnotes read as rows)
T = T(~ismissing(T.FiringRate_Hz_), :);                           % keep data rows only (footnotes have no rate)
tests = ["MB spatial grid (300 ms window per crossing) — used", ...   % moving-ball test used in every figure
         "SB ON + OFF windows (300 ms each) — used", ...              % static-ball test used in every figure
         "MB sliding window (best 250 ms window per trial vs one baseline window) — not used"];   % discarded test
labels = ["Moving-ball test (used)", "Static-ball test (used)", "Discarded test (best window per trial)"];   % legend
cols   = [0.85 0.33 0.10; 0.49 0.18 0.56; 0.35 0.35 0.35];        % orange, purple, grey (as the Supp. Fig 1 lines)
fig = figure('Units', 'centimeters', 'Position', [5 5 13 8], 'Color', 'w'); ax = axes(fig); hold(ax, 'on');
h = gobjects(1, numel(tests));                                    % line handles for the legend
for k = 1:numel(tests)
    t = T(T.Test == tests(k), :);                                 % rows of this test
    assert(height(t) == 6, 'NullCalibrationTalkPanel: %d rows for "%s" (expected 6 firing rates).', height(t), tests(k));   % table layout
    ci = double(split(erase(t.x95_CI_Clopper_Pearson_, ["[", "]"]), ", "));   % CI as [lo hi] per row
    x = double(t.FiringRate_Hz_); y = 100 * double(t.False_positiveRate);      % firing rate, FPR in percent
    errorbar(ax, x, y, y - 100 * ci(:, 1), 100 * ci(:, 2) - y, 'o-', 'Color', cols(k, :), ...
        'MarkerFaceColor', cols(k, :), 'LineWidth', 1.5, 'CapSize', 4);   % FPR with its 95% CI
    h(k) = plot(ax, NaN, NaN, 'o-', 'Color', cols(k, :), 'MarkerFaceColor', cols(k, :), 'LineWidth', 1.5);   % legend proxy
end
yline(ax, 5, 'k--');                                              % the 5% a valid test should give
set(ax, 'XScale', 'log', 'XTick', [0.5 1 2 5 10 20], 'XLim', [0.4 25], 'YLim', [0 105], 'FontSize', 11, ...
    'TickDir', 'out', 'Box', 'off');                              % rates on a log axis, percent on a linear one
xlabel(ax, 'Simulated firing rate (spikes/s)'); ylabel(ax, 'Neurons called responsive (%)');   % axes with units
legend(ax, h, labels, 'Location', 'east', 'Box', 'off', 'FontSize', 10);   % between the two groups of lines
exportgraphics(fig, fullfile(d.paperFigs, 'sfig1_NullCalibration_talk.jpg'), 'Resolution', 300);   % talk panel
close(fig);
