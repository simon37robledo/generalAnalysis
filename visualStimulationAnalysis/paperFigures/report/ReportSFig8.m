%% REPORT SUPPLEMENTARY FIGURE 8 - stripe receptive fields: calibration and detection (v8, 2026-12-03)
% Committee-report redraw into panels_v8 from cached results only (no simulation, no statistic recomputed):
%   A, B  from Stats summary tables\SFig2_stripe_null_check.csv (SFig2_StripeNullCheck.m; 15 conditions x 200 simulated units), drawn as that script
%         does (760 x 330 px, 1 x 2 tiles) and cut with reportSplitFigure;
%   C-E   plotStripeDetectionSteps on the saved maps of recording 81, phy 256 (stripeExample_81_256.mat; same call and MB calibration as
%         Fig2_SpatialTuning.m), captured with reportCapture (the paper jpgs are untouched);
%   F     Fig2_stripe_fraction_vs_baseline.csv (the table behind fig2_StripeFraction_vs_baseline.jpg), drawn as Fig2_SpatialTuning.m (8 x 8.5 cm).
% No titles. The old "previous version" raster / RF / score panels (E-G) duplicate main Fig 5 and are dropped. Letters in reading order:
%   A  simulated units with a SPOT receptive field called stripe (false positives), pixel test vs calibrated test, two latencies
%   B  simulated units with a diagonal BAND receptive field detected (power), pixel test vs calibrated test
%   C  stripe detection step 1: shuffle-subtracted map of the best direction with the detected stripe orientation (rec 81, phy 256)
%   D  step 2: variance of the line sums (Radon projections) by angle
%   E  step 3: stripe score of the shuffled maps, the 95th percentile, the calibrated MB threshold and the observed score
%   F  fraction of units with a stripe receptive field, responsive vs non-responsive units, moving ball and static ball
% Run in the MATLAB desktop session: part = "A" | "CE" | "F" | "all".

d = figureDesign();                                               % shared design (stripeMBRatioThr, paperFigs)
cleanup = onCleanup(@() cleanupReport());                         % always restore the paper defaults, even after an error
r = reportStyle();                                                % report constants + icon switch (set AFTER the cleanup object)
reportCapture('on');                                              % catch figures instead of printing them
if ~exist("part", "var"), part = "all"; end                       % which part
fs = figStyle();                                                  % shared font sizes
P = d.paperFigs; tblDir = fullfile(P, 'Stats summary tables');    % Paper_figs (read only), csv folder
dpiS = get(0, 'ScreenPixelsPerInch'); pxCm = @(w, h) [w h] / dpiS * 2.54;   % pixel size of a paper script's figure -> cm

if part == "A" || part == "all"
%% A, B: simulation check of the calibrated stripe threshold (as SFig2_StripeNullCheck.m)
Tg = readtable(fullfile(tblDir, 'SFig2_stripe_null_check.csv'), 'TextType', 'string');   % summary per condition (written by SFig2_StripeNullCheck.m)
assert(height(Tg) == 15 && all(Tg.n == 200), 'ReportSFig8: %d conditions / n %s, expected 15 x 200 simulated units.', height(Tg), mat2str(unique(Tg.n)'));   % 3 null + 8 spot + 4 band conditions
assert(isequal(sort(unique(Tg.model))', ["band" "null" "spot"]), 'ReportSFig8: unexpected simulation models.');   % model names
assert(all(abs(Tg.calRate .* Tg.n - round(Tg.calRate .* Tg.n)) < 1e-9 & abs(Tg.rawRate .* Tg.n - round(Tg.rawRate .* Tg.n)) < 1e-9), 'ReportSFig8: rates are not counts / 200.');   % rates are k / n
% recorded results (CLAUDE.md 2026-12-01): spot RFs called stripe <= 3% with the calibration (CI to 6.4%); bands 45% at 5 spikes/s and 100% from 10; null 0% raw in simulation
sp = Tg(Tg.model == "spot", :); bd = Tg(Tg.model == "band", :); nl = Tg(Tg.model == "null", :);   % subsets
assert(max(sp.calRate) <= 0.03 + 1e-9 && max(sp.calHi) <= 0.064 + 5e-4, 'ReportSFig8: spot false-positive rate %.3f (CI to %.3f) differs from <= 3 %% (CI to 6.4 %%).', max(sp.calRate), max(sp.calHi));   % recorded numbers
assert(abs(bd.calRate(bd.gain == 5) - 0.45) < 1e-9 && all(bd.calRate(bd.gain >= 10) == 1) && all(nl.rawRate == 0), 'ReportSFig8: band power or null rate differs from the recorded numbers.');   % recorded numbers
fprintf('A: spot calibrated max %.3f (CI to %.3f); band at 5 spk/s %.2f; null raw max %.3f\n', max(sp.calRate), max(sp.calHi), bd.calRate(bd.gain == 5), max(nl.rawRate));   % log
fig = figure('Color', 'w', 'Position', [100 100 760 330]); tl = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact');   % paper figure, two tiles
ax = nexttile(tl); hold(ax, 'on');                                % A: false positives of spot RFs
mk = {'spot', 250, '-o'; 'spot', 100, '--s'};                     % spot RFs at two latencies
for i = 1:2
    rr = Tg(Tg.model == mk{i, 1} & Tg.latMs == mk{i, 2}, :);     % this latency
    errorbar(ax, rr.gain, rr.rawRate, rr.rawRate - rr.rawLo, rr.rawHi - rr.rawRate, mk{i, 3}, 'Color', [0.6 0.6 0.6], 'DisplayName', sprintf('pixel test, %d ms', mk{i, 2}));   % raw pixel test
    errorbar(ax, rr.gain, rr.calRate, rr.calRate - rr.calLo, rr.calHi - rr.calRate, mk{i, 3}, 'Color', 'k', 'DisplayName', sprintf('calibrated, %d ms', mk{i, 2}));   % with the calibration
end
yline(ax, 0.05, 'r--', 'HandleVisibility', 'off');               % nominal 5%
xlabel(ax, 'Peak response of a spot RF (spikes/s)', 'FontSize', fs.label); ylabel(ax, 'Fraction called stripe', 'FontSize', fs.label);   % axes with units
legend(ax, 'Location', 'northwest', 'FontSize', fs.legend, 'Box', 'off');   % legend
ax.FontSize = fs.axes; ax.XScale = 'log'; ax.XTick = [5 10 20 40]; ylim(ax, [0 0.15]);   % log response axis; headroom above the data (CI to 0.077) for the legend
ax = nexttile(tl); hold(ax, 'on');                                % B: power for diagonal bands
errorbar(ax, bd.gain, bd.rawRate, bd.rawRate - bd.rawLo, bd.rawHi - bd.rawRate, '-o', 'Color', [0.6 0.6 0.6], 'DisplayName', 'pixel test');   % raw
errorbar(ax, bd.gain, bd.calRate, bd.calRate - bd.calLo, bd.calHi - bd.calRate, '-o', 'Color', 'k', 'DisplayName', 'calibrated');   % calibrated
xlabel(ax, 'Peak response of a band RF (spikes/s)', 'FontSize', fs.label); ylabel(ax, 'Fraction detected', 'FontSize', fs.label);   % axes with units
legend(ax, 'Location', 'southeast', 'FontSize', fs.legend, 'Box', 'off');   % legend
ax.FontSize = fs.axes; ax.XScale = 'log'; ax.XTick = [5 10 20 40]; ylim(ax, [0 1]);   % log response axis
assert(all(abs(fig.Position(3:4) - [760 330]) < 1), 'ReportSFig8: simulation figure is not 760 x 330 px.');   % paper size
reportSplitFigure(fig, ["sfig8_A_stripe_spot_false_positives" "sfig8_B_stripe_band_detection"]);   % one PNG per axes group
close(fig);
end

if part == "CE" || part == "all"
%% C, D, E: the three steps of the stripe test on rec 81, phy 256 (captured, not written)
ex = [81 256];                                                    % stripe example (by rule, Fig2_SpatialTuning.m stripeEx)
reportCapture('clear');                                           % forget earlier catches
o = plotStripeDetectionSteps(fullfile(P, sprintf('stripeExample_%d_%d.mat', ex)), 'StripeDetectionSteps_81_256', d.stripeMBRatioThr);   % maps, profile, null (hook captures)
assert(o.isStripe && o.ratio > d.stripeMBRatioThr, 'ReportSFig8: the example is not a calibrated MB stripe (ratio %.3f).', o.ratio);   % the example must be a stripe
fprintf('C-E: S %.3f, threshold %.3f, ratio %.3f (calibration %.4f), p %.4g, angle %d deg, best direction %g deg\n', o.score, o.threshold, o.ratio, d.stripeMBRatioThr, o.p, o.stripeAngle, o.dirDeg);   % log
sz = {'map', [7 6], "sfig8_C_stripe_map"; 'profile', [8 6], "sfig8_D_stripe_line_sum_profile"; 'null', [8 6], "sfig8_E_stripe_shuffle_null"};   % step, figure size (cm) set by the function, file
for k = 1:3
    f = reportCapture('get', "_" + sz{k, 1});                     % the caught figure of this step
    f.Units = 'centimeters'; assert(all(abs(f.Position(3:4) - sz{k, 2}) < 1e-3), 'ReportSFig8: step %s is %.2f x %.2f cm, expected %g x %g.', sz{k, 1}, f.Position(3), f.Position(4), sz{k, 2});   % paper size
    reportSavePanel(f, sz{k, 3}, ExpectCm = sz{k, 2});            % export as drawn
end
end

if part == "F" || part == "all"
%% F: units with a stripe RF, responsive vs non-responsive (table of Fig2_SpatialTuning.m)
sfr = readtable(fullfile(P, 'Fig2_stripe_fraction_vs_baseline.csv'), 'TextType', 'string');   % written by Fig2_SpatialTuning.m
assert(height(sfr) == 4 && isequal(sfr.nUnits', [317 276 163 551]) && isequal(sfr.nStripe', [28 9 13 8]), 'ReportSFig8: stripe counts differ from 28/317, 9/276, 13/163, 8/551.');   % recorded counts (CLAUDE.md 2026-11-29)
assert(max(abs(sfr.fracStripe - sfr.nStripe ./ sfr.nUnits)) < 1e-12 && all(sfr.ciLo95 <= sfr.fracStripe & sfr.fracStripe <= sfr.ciHi95), 'ReportSFig8: fractions are not counts / units or lie outside their CI.');   % internal consistency
fprintf('F: MB %.1f%% vs %.1f%% baseline, SB %.1f%% vs %.1f%% baseline\n', 100 * sfr.fracStripe([1 2 3 4]));   % log
setName = ["responsive", "nonResponsive"]; barCol = [0.25 0.25 0.25; 0.75 0.75 0.75];   % responsive dark, baseline light
fig = figure('Units', 'centimeters', 'Position', [5 5 8 8.5], 'Color', 'w'); hold on;   % the paper figure size (8 x 8.5 cm)
hBar = gobjects(1, 2);                                            % bar handles for the legend
for k = 1:2
    rr = sfr(sfr.unitSet == setName(k), :);                       % this set, MB then SB
    assert(isequal(rr.stim', ["MB" "SB"]), 'ReportSFig8: row order of %s is not MB, SB.', setName(k));   % alignment
    x = (1:2) + (k - 1.5) * 0.36;                                 % grouped bar positions
    hBar(k) = bar(x, 100 * rr.fracStripe, 0.34, 'FaceColor', barCol(k, :), 'EdgeColor', 'none');   % percent stripe
    errorbar(x, 100 * rr.fracStripe, 100 * (rr.fracStripe - rr.ciLo95), 100 * (rr.ciHi95 - rr.fracStripe), 'k.', 'LineWidth', 1, 'CapSize', 4);   % 95% hierarchical-bootstrap CI
end
set(gca, 'XTick', 1:2, 'XLim', [0.4 2.6], 'FontSize', fs.axes, 'FontName', 'helvetica', 'Box', 'off');   % shared axes size
ylim([0, 100 * max(sfr.ciHi95) * 1.15 + eps]);                    % small headroom above the tallest CI
ylabel('Units with stripe RF (%)', 'FontSize', fs.label);         % what is plotted
legend(hBar, {'Responsive', 'Non-responsive (p > 0.5)'}, 'Box', 'off', 'FontSize', fs.legend, 'Location', 'northoutside', 'Orientation', 'vertical');   % legend above the axes
set(gca, 'Units', 'centimeters', 'Position', [1.8 2.4 5.9 3.8]); drawnow;   % fixed axes box as the paper panel: legend above, icons below
stimIconTicks(gca, ["MB" "SB"], ticks = 1:2);                     % icons under the two bar groups
reportSavePanel(fig, "sfig8_F_stripe_fraction_vs_baseline", ExpectCm = [8 8.5]);   % export as drawn
close(fig);
end

%% Local functions
function cleanupReport()
% Restore the paper defaults (printFig prints again, icons off).
reportCapture('off'); reportStyle('off');
end
