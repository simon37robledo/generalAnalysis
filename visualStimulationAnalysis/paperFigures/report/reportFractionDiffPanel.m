function reportFractionDiffPanel(dIns, animalIns, df, name, iconA, iconB, pText)
% pText: p-value text printed above the axes. New panel: per-insertion A - B difference of the responsive fraction (points by animal), mean bar and 95% CI band from the analysis struct.
s = figStyle();                                                   % shared font sizes
f = figure('Color', 'w', 'Units', 'centimeters', 'Position', [5 5 5 7]);   % new panel: 5 x 7 cm (the height of the fraction panel H)
ax = axes(f, 'Units', 'centimeters', 'Position', [1.9 1.5 2.7 4.9]); hold(ax, 'on');   % axes box (cm): room for the y label and the icon row
cmap = animalColours(unique(animalIns));                          % fixed animal colours
an = unique(animalIns);                                           % animals
rs = RandStream('mt19937ar', 'Seed', 1);                          % fixed jitter, same picture on every run
xj = 1 + 0.35 * (rand(rs, numel(dIns), 1) - 0.5);                 % horizontal jitter
patch(ax, [0.5 1.5 1.5 0.5], [df.ciLo(1) df.ciLo(1) df.ciHi(1) df.ciHi(1)], [0.85 0.85 0.85], 'EdgeColor', 'none');   % 95% CI band
for a = 1:numel(an)
    k = animalIns == an(a);                                       % this animal's insertions
    scatter(ax, xj(k), dIns(k), 22, cmap(a, :), 'filled', 'MarkerFaceAlpha', 0.8);   % one point per insertion
end
plot(ax, [0.5 1.5], [df.mean(1) df.mean(1)], 'k-', 'LineWidth', 2.5);   % mean
yline(ax, 0, 'k:');                                               % no-difference line
xlim(ax, [0.5 1.5]); set(ax, 'XTick', 1, 'XTickLabel', {''}, 'FontSize', s.axes, 'Box', 'off');   % one column, icons below
ylabel(ax, '\Delta fraction responsive', 'FontSize', s.label);    % y label
yl = ylim(ax); yl(2) = yl(2) + 0.12 * diff(yl); ylim(ax, yl);   % headroom (12 % of the range) so the p text clears the highest point
text(ax, 1, yl(2), pText, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'bottom', 'FontSize', s.annot, 'Clipping', 'off');   % p-value above the axes
stimIcon(ax, 1, yl(1), iconA, sizeCm=0.75, dxCm=-0.75, dyCm=-(0.75/2 + 0.15));   % moving ball icon, left
text(ax, 0.5, -(0.75/2 + 0.15) / 4.9, '-', 'Units', 'normalized', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', 'FontSize', s.label, 'Clipping', 'off');   % minus sign between the icons (0.5 x axes width, icon-row height; axes are 4.9 cm high)
stimIcon(ax, 1, yl(1), iconB, sizeCm=0.75, dxCm=0.75, dyCm=-(0.75/2 + 0.15));    % static ball icon, right
reportSavePanel(f, name, 5, 7, NewPanel=true);                    % new panel: size given here, never changed afterwards
close(f);
end
