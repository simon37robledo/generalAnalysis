function fig = plotRFPairDistance(res, anAll, cmap, distLabel, ttl, opts)
% plotRFPairDistance  Panels of rfPairDistanceTest: RF distance by brain-distance bin (with the shuffle band) |
% per-recording rho by animal, with the mean and 95% CI over recordings (main posSet, all animals).
%   res        output of rfPairDistanceTest
%   anAll      animal order of the x axis (string); cmap: one colour row per animal (animalColours)
%   distLabel  x-axis label of the left panel, e.g. 'Distance between the two units (atlas, \mum)'
%   ttl        figure title
%   opts.LeftOnly  true: draw only the binned left panel (committee report); default false = both panels
%   opts.FigSizeCm [] = 1100 x 420 px; else [width height] in cm (committee report)
%   opts.YBreak    [a b]: broken y axis (LeftOnly only). Same y scale (cm per unit) as the unbroken panel: a stub from 0 to a, a break mark, then b to the top; the figure height shrinks by (b-a) units.
arguments
    res                                                           % output of rfPairDistanceTest
    anAll                                                         % animal order
    cmap                                                          % animal colours
    distLabel                                                     % x label of the left panel
    ttl                                                           % figure title
    opts.LeftOnly logical = false                                 % report: left panel only
    opts.FigSizeCm double = []                                    % report: figure size (cm)
    opts.YBreak double = []                                       % report: broken y axis [a b] (grid cells): keep 0..a, jump to b, same cm per unit; [] = off
end

fs = figStyle();                                                  % shared font sizes (2026-11-30 talk feedback)
if opts.LeftOnly, nTile = 1; else, nTile = 2; end   % report: only the binned panel
fig = figure('Position', [100 100 1100 420]); tl = tiledlayout(fig, 1, nTile, 'TileSpacing', 'compact');   % one or two panels
if ~isempty(opts.FigSizeCm), set(fig, 'Units', 'centimeters', 'Position', [5 5 opts.FigSizeCm]); end   % report: final size
if opts.LeftOnly && isempty(opts.FigSizeCm), fig.Units = 'centimeters'; fig.Position(3) = fig.Position(3) / 2; end   % report: the left panel keeps its original share of the figure (half the width), not the full width
B = res.bins; xb = 1:numel(B.n);                                   % bins on an ordinal axis
ax = nexttile(tl); hold(ax, 'on');
fill(ax, [xb fliplr(xb)], [B.nullLo fliplr(B.nullHi)], [0.85 0.85 0.85], 'EdgeColor', 'none');   % 95% shuffle range
plot(ax, xb, B.nullMed, 'Color', [0.5 0.5 0.5]);                   % shuffle median
plot(ax, xb, B.obs, 'k-o', 'MarkerFaceColor', 'k');                % observed
e = B.edges;
lab = arrayfun(@(k) sprintf('%d-%d', e(k), e(k + 1)), 1:numel(e) - 2, 'UniformOutput', false);   % closed bins
lab{end + 1} = sprintf('> %d', e(end - 1));                       % last, open bin
fprintf('plotRFPairDistance: pairs per bin = %s\n', mat2str(B.n(:)'));   % pair counts to the console (were '(n=...)' under the ticks; 2026-11-30 layout fix)
set(ax, 'XTick', xb, 'XTickLabel', lab, 'FontSize', fs.axes);   % bin labels only, at the shared axes size
yl = ylim(ax); ylim(ax, [0, max([yl(2), B.nullHi(:)', B.obs(:)'])]);   % y axis starts at 0 so the trend is not exaggerated (max ignores NaN)
% (v7: the y axis is no longer cropped to the data in LeftOnly mode - that zoom exaggerated the flat curve; use YBreak instead)
xlabel(ax, distLabel, 'FontSize', fs.label); ylabel(ax, 'RF centre distance (grid cells)', 'FontSize', fs.label);   % shared label size
if ~isempty(opts.YBreak)   % report: replace the single axes by two stacked axes with a break (same cm per unit)
    assert(opts.LeftOnly, 'plotRFPairDistance:YBreak', 'YBreak needs LeftOnly=true.');   % only the left panel is broken
    breakYAxis(ax, B, xb, lab, opts.YBreak, fs, distLabel);   % redraw the left panel on two axes
end
% (left title 'Unit pairs within a recording (grey: positions shuffled)' removed 2026-11-30: it belongs in the slide caption)
if opts.LeftOnly, ax = axes(figure('Visible', 'off')); else, ax = nexttile(tl); end; hold(ax, 'on');   % report: the right panel is drawn off-screen (its statistics still print) and closed below
an = string({res.recs.animal})'; [okA, ai] = ismember(an, anAll);
assert(all(okA), 'plotRFPairDistance: animal outside anAll.');     % colour registry must cover every animal
nU = [res.recs.nU]';
scatter(ax, ai + 0.12 * randn(numel(ai), 1), res.obs(:), 12 + 2 * nU, cmap(ai, :), 'filled', 'MarkerFaceAlpha', 0.7);   % one dot per recording
r1 = res.tests(res.tests.run == "all animals", :); r1 = r1(1, :);  % main posSet, all animals
yline(ax, 0, 'k:'); yline(ax, r1.meanRho, 'k-'); yline(ax, [r1.ciLo r1.ciHi], 'k--');   % zero, mean, 95% CI
set(ax, 'XTick', 1:numel(anAll), 'XTickLabel', anAll, 'FontSize', fs.axes); xlim(ax, [0.5 numel(anAll) + 0.5]);   % shared axes size
ylabel(ax, 'Spearman \rho (RF vs distance)', 'FontSize', fs.label);   % shared label size
[pTxt, pOp] = formatPValue(r1.pOneTailed, 1 / res.nPerm);         % p as printed
fprintf('Mean rho = %.2f [%.2f, %.2f], p %s %s (one-tailed), %d rec, %d an\n', r1.meanRho, r1.ciLo, r1.ciHi, pOp, pTxt, r1.nRec, r1.nAnimals);   % stats to the console: the title ran off the figure edge (2026-11-30 layout fix)
if strlength(string(ttl)) > 0, title(tl, ttl, 'FontSize', fs.title); end   % figure title only when one is passed (2026-11-30: none for the talk panel)
if opts.LeftOnly, close(ancestor(ax, 'figure')); end   % report: drop the off-screen right panel
end

function breakYAxis(ax, B, xb, lab, yb, fs, distLabel)
% breakYAxis  Replace the single left axes by two stacked axes with a broken y axis (committee report, 2026-12-03).
%   The unbroken axes shows 0..top over height h0 (cm), so the scale is s = h0/top cm per unit. The broken version keeps s:
%   a stub 0..yb(1), a gap with two diagonal break marks, then yb(2)..top. The figure shrinks by (yb(2)-yb(1))*s minus the gap.
fig = ancestor(ax, 'figure'); fig.Units = 'centimeters'; ax.Units = 'centimeters'; drawnow;   % positions in cm
p0 = ax.InnerPosition; top = ax.YLim(2); xl0 = ax.XLim;                          % original axes box (cm) and top of the y range
assert(ax.YLim(1) == 0 && yb(1) > 0 && yb(1) < yb(2) && yb(2) < top, 'plotRFPairDistance:YBreak', 'YBreak [%g %g] must satisfy 0 < a < b < top (%.3g).', yb(1), yb(2), top);   % valid break
dataLo = min([B.nullLo(:); B.obs(:)]); assert(dataLo >= yb(2), 'plotRFPairDistance:YBreak', 'Data start at %.3f, below the break end %.3f.', dataLo, yb(2));   % no data may fall in the skipped range
s = p0(4) / top;                                                  % cm per y unit of the original panel
gap = 0.25;                                                       % cm between the two axes (holds the break marks)
hLo = yb(1) * s; hUp = (top - yb(2)) * s;                         % heights of stub and data band (cm), same scale s
shrink = (yb(2) - yb(1)) * s - gap;                               % height removed from the figure (cm)
fprintf('plotRFPairDistance: y scale before = %.4f cm/unit, after = %.4f / %.4f cm/unit; figure height %.2f -> %.2f cm\n', s, hLo / yb(1), hUp / (top - yb(2)), fig.Position(4), fig.Position(4) - shrink);   % log: equal scales
delete(ax);                                                       % the unbroken axes goes
fig.Position(4) = fig.Position(4) - shrink;                       % shorter figure (bottom margin and top margin unchanged)
axL = axes(fig, 'Units', 'centimeters', 'Position', [p0(1) p0(2) p0(3) hLo]); hold(axL, 'on');   % stub axes (bottom)
axU = axes(fig, 'Units', 'centimeters', 'Position', [p0(1) p0(2) + hLo + gap p0(3) hUp]); hold(axU, 'on');   % data axes (top)
for a2 = [axL axU]                                                % identical content in both: the same curves, clipped by each y range
    fill(a2, [xb fliplr(xb)], [B.nullLo fliplr(B.nullHi)], [0.85 0.85 0.85], 'EdgeColor', 'none');   % 95% shuffle range
    plot(a2, xb, B.nullMed, 'Color', [0.5 0.5 0.5]);              % shuffle median
    plot(a2, xb, B.obs, 'k-o', 'MarkerFaceColor', 'k');           % observed
    xlim(a2, xl0); box(a2, 'off'); set(a2, 'FontSize', fs.axes);   % same x range as the unbroken axes
end
ylim(axL, [0 yb(1)]); ylim(axU, [yb(2) top]);                     % y ranges: stub and data band
set(axL, 'YTick', 0); tU = axU.YTick; set(axU, 'YTick', tU(tU > yb(2) + 0.1 * (top - yb(2))));   % stub: only 0; data band: ticks clear of the break (no label collision at the gap)
set(axL, 'XTick', xb, 'XTickLabel', lab); set(axU, 'XTick', [], 'XColor', 'none');   % bin labels only on the bottom axes
xlabel(axL, distLabel, 'FontSize', fs.label);           % x label under the bottom axes
yl = ylabel(axU, {'RF centre distance', '(grid cells)'}, 'FontSize', fs.label); drawnow;   % y label on the DATA axes (placed clear of its wider tick labels), then centred over both axes below
yl.Units = 'data'; yl.Position(2) = ((yb(2) - (gap + hLo) / s) + top) / 2;   % centre of the combined span in the data axes' coordinates (same scale s: stub bottom = yb(2) - (gap + hLo) / s)
for yy = [p0(2) + hLo, p0(2) + hLo + gap]                         % two diagonal marks on the y axis, one at each end of the gap
    annotation(fig, 'line', (p0(1) + [-0.12 0.12]) / fig.Position(3), (yy + [-0.08 0.08]) / fig.Position(4), 'Color', 'k', 'LineWidth', 0.75);   % short slash across the axis line
end
end
