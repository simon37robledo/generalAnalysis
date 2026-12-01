function fig = plotRFPairDistance(res, anAll, cmap, distLabel, ttl)
% plotRFPairDistance  Panels of rfPairDistanceTest: RF distance by brain-distance bin (with the shuffle band) |
% per-recording rho by animal, with the mean and 95% CI over recordings (main posSet, all animals).
%   res        output of rfPairDistanceTest
%   anAll      animal order of the x axis (string); cmap: one colour row per animal (animalColours)
%   distLabel  x-axis label of the left panel, e.g. 'Distance between the two units (atlas, \mum)'
%   ttl        figure title

fs = figStyle();                                                  % shared font sizes (2026-11-30 talk feedback)
fig = figure('Position', [100 100 1100 420]); tl = tiledlayout(fig, 1, 2, 'TileSpacing', 'compact');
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
xlabel(ax, distLabel, 'FontSize', fs.label); ylabel(ax, 'RF centre distance (grid cells)', 'FontSize', fs.label);   % shared label size
% (left title 'Unit pairs within a recording (grey: positions shuffled)' removed 2026-11-30: it belongs in the slide caption)
ax = nexttile(tl); hold(ax, 'on');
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
end
