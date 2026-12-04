function out = plotStripeDetectionSteps(exampleFile, outPrefix, ratioThr)
% plotStripeDetectionSteps  The three steps of the stripe test for one example unit (talk / methods figure).
%
%   out = plotStripeDetectionSteps(exampleFile, outPrefix)
%
%   exampleFile - stripeExample_<exp>_<phy>.mat written by SpatialTuningIndex (stripeExampleKeys): the unit's
%                 9 x 9 shuffle-subtracted maps (one per MB direction), the full detectStripeRF output and its
%                 settings.
%   outPrefix   - output path without extension; three panels are written as separate files (one object per
%                 panel on a slide): <outPrefix>_map.jpg, _profile.jpg, _null.jpg.
%
%   1. map     : the map of the best direction (the one carrying the maximum score), with the detected
%                stripe orientation drawn through its centre.
%   2. profile : variance of the Radon projections (line sums) at each angle; S = max / min variance.
%   3. null    : S of the 1000 pixel-shuffled surrogates (MB: the max over directions, as the observed
%                score), the 95th percentile (threshold) and the observed S.
%   The function recomputes S from the saved map with the same angles and asserts it equals the stored
%   score, so the figure shows exactly what the test used. Display only: no statistic is computed here.
%   ratioThr    - optional (default 1): MB calibration factor (figureDesign stripeMBRatioThr, 2026-11-29); when > 1 the
%                 null panel also marks ratioThr x the shuffle threshold, the score an MB stripe must exceed.
%   Output struct: score, threshold, ratio, p, stripeAngle, bestDir, dirDeg.

if nargin < 3, ratioThr = 1; end                                  % pixel test only unless a calibration is given
fz = struct('axes', 9, 'label', 10); if isappdata(groot, 'reportPanelHook'), fz = struct('axes', figStyle().axes, 'label', figStyle().label); end   % committee report (capture hook set): shared figStyle fonts; paper: 9 / 10 pt
E = load(exampleFile);                                            % saved maps and detection output
need = {'stack', 'res', 'dirDeg', 'exp', 'phyID'};                % fields written by SpatialTuningIndex
assert(all(isfield(E, need)), 'plotStripeDetectionSteps: %s lacks %s.', exampleFile, strjoin(need(~isfield(E, need)), ', '));
r   = E.res;                                                      % detectStripeRF result
map = E.stack(:, :, r.bestDir);                                   % map that carries the maximum score
R   = radon(map, r.angles);                                       % line sums at each projection angle (as computeStripeness)
vp  = var(R, 0, 1);                                               % variance of the projection per angle
S   = max(vp) / min(vp);                                          % anisotropy score
assert(abs(S - r.stripeScore) < 1e-9 * max(1, S), ...
    'plotStripeDetectionSteps: recomputed S %.6f differs from the stored score %.6f.', S, r.stripeScore);   % same map, same test
thr = prctile(r.nullScores, 95);                                  % alpha = 0.05 threshold of the null
out = struct('score', S, 'threshold', thr, 'ratio', S / thr, 'p', r.stripePval, 'stripeAngle', r.stripeAngle, ...
    'bestDir', r.bestDir, 'dirDeg', E.dirDeg(r.bestDir), 'isStripe', r.isStripe);   % numbers for the slide text
fprintf('Rec %d phy %d: S = %.2f, threshold %.2f (ratio %.2f), p = %.3g, stripe angle %d deg, best direction %g deg, stripe %d\n', ...
    E.exp, E.phyID, S, thr, S / thr, r.stripePval, r.stripeAngle, out.dirDeg, r.isStripe);

% ---- 1. map with the stripe orientation ----
fig = figure('Units', 'centimeters', 'Position', [5 5 7 6], 'Color', 'w'); ax = axes(fig);
imagesc(ax, map); axis(ax, 'image'); hold(ax, 'on');              % row 1 at the top, as the RF panels and radon's frame
m = max(abs(map(:))); clim(ax, [-m m]);                           % symmetric colour scale around 0 (= shuffle level)
colormap(ax, blueWhiteRed(256)); cb = colorbar(ax); cb.Label.String = 'Response above shuffle (a.u.)';   % diverging map
c = (size(map, 1) + 1) / 2; L = size(map, 1) / 2;                 % centre and half length of the line
th = deg2rad(r.stripeAngle);                                      % stripe orientation, CCW from horizontal (y up)
plot(ax, c + L * [-cos(th) cos(th)], c - L * [-sin(th) sin(th)], 'k--', 'LineWidth', 1.5);   % y flipped: rows grow downward
set(ax, 'XTick', [], 'YTick', [], 'FontSize', fz.axes); if isappdata(groot, 'reportPanelHook'), cb.FontSize = fz.axes; cb.Label.FontSize = fz.label; end   % grid cells, no coordinates needed; fonts: 9 pt (paper) or figStyle (committee report capture)
saveOrCapture(fig, [outPrefix '_map.jpg']);   % export, or hand to the report driver

% ---- 2. variance of the projections by angle ----
fig = figure('Units', 'centimeters', 'Position', [5 5 8 6], 'Color', 'w'); ax = axes(fig); hold(ax, 'on');
plot(ax, r.angles, vp, 'k-', 'LineWidth', 1.5);                   % variance profile
[~, iMax] = max(vp); [~, iMin] = min(vp);                         % strongest and weakest projection
plot(ax, r.angles(iMax), vp(iMax), 'o', 'MarkerFaceColor', [0.8 0.2 0.2], 'MarkerEdgeColor', 'k', 'MarkerSize', 7);   % max
plot(ax, r.angles(iMin), vp(iMin), 'o', 'MarkerFaceColor', [0.2 0.4 0.8], 'MarkerEdgeColor', 'k', 'MarkerSize', 7);   % min
xlabel(ax, 'Projection angle (deg)', 'FontSize', fz.label); ylabel(ax, 'Variance of line sums', 'FontSize', fz.label);   % what is plotted
set(ax, 'XLim', [0 180], 'XTick', 0:45:180, 'FontSize', fz.axes, 'TickDir', 'out', 'Box', 'off');
saveOrCapture(fig, [outPrefix '_profile.jpg']);   % export, or hand to the report driver

% ---- 3. observed S against the shuffled maps ----
fig = figure('Units', 'centimeters', 'Position', [5 5 8 6], 'Color', 'w'); ax = axes(fig); hold(ax, 'on');
histogram(ax, r.nullScores, 40, 'FaceColor', [0.7 0.7 0.7], 'EdgeColor', 'none');   % 1000 shuffled maps
xline(ax, thr, 'k--', 'LineWidth', 1.2);                          % 95th percentile = threshold
if ratioThr > 1, xline(ax, ratioThr * thr, 'k-', 'LineWidth', 1.2); end   % calibrated MB threshold (5% of non-responsive units pass)
xline(ax, S, '-', 'Color', [0.8 0.2 0.2], 'LineWidth', 2);        % observed S
xlabel(ax, 'Stripe score S (max / min variance)', 'FontSize', fz.label); ylabel(ax, 'Shuffled maps', 'FontSize', fz.label);   % axes
set(ax, 'FontSize', fz.axes, 'TickDir', 'out', 'Box', 'off');
xlim(ax, [min(r.nullScores) * 0.95, max([r.nullScores; S; ratioThr * thr]) * 1.05]);   % observed S and both thresholds inside the axes
saveOrCapture(fig, [outPrefix '_null.jpg']);   % export, or hand to the report driver
end

function c = blueWhiteRed(n)
% Diverging colour map: blue (negative) -> white (0) -> red (positive).
h = floor(n / 2);                                                 % half length
up = linspace(0, 1, h)';                                          % ramp
c = [[up up ones(h, 1)]; [ones(n - h, 1) flipud(linspace(0, 1, n - h)') flipud(linspace(0, 1, n - h)')]];   % blue->white, white->red
end

function saveOrCapture(fig, file)
% Paper: export the panel as jpg and close it. Committee report (reportCapture hook set): hand the open figure to the hook under the file's name (nothing is written).
if isappdata(groot, 'reportPanelHook')                            % a report driver is capturing figures
    hook = getappdata(groot, 'reportPanelHook');                  % its callback (name, figure)
    [~, nm] = fileparts(file); hook(nm, fig);                     % the driver closes the figure
else
    exportgraphics(fig, file, 'Resolution', 300); close(fig);     % paper behaviour (unchanged)
end
end
