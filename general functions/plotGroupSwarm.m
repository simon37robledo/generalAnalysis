function stats = plotGroupSwarm(ax, tbl, params)
% plotGroupSwarm  Swarm of animal-coloured dots per group with a hierarchical-bootstrap 95% CI.
%
%   stats = plotGroupSwarm(ax, tbl, level="unit")
%
%   Same look and inference as the Figure 1 swarm panels (plotSwarmBootstrapWithComparisons) for
%   arbitrary groups (brain regions, depth bins): dots coloured by animal (animalColours), thick black
%   bar = observed mean, grey band = 95% percentile CI of a hierarchical bootstrap
%   (hierBootMatchFreq, levels animal -> insertion -> observation; arguments (data, nrep, ANIMAL,
%   INSERTION)). A CI is drawn only when >= minAnimals animals and >= minRec recordings contribute
%   (with fewer, the interval would reflect within-animal variation only).
%
%   tbl columns: value (double, no NaN), group (categorical; category order = x order), animal,
%                insertion (recording ID, unique across animals), n (optional: units behind an
%                insertion-level value; dot size and the printed unit count).
%   level "unit"     : one dot per unit (z, delta rate, tuning index ...).
%   level "insertion": one dot per recording x group (fractions, medians); build with the
%                      caller's own minimum number of units, dropping 0-denominator recordings
%                      BEFORE this call.
%   Output table: group, nUnits, nRec, nAnimals, mean, ciLo, ciHi (CI NaN when not drawn).

arguments
    ax (1,1)                                                      % target axes
    tbl table                                                     % observations
    params.level (1,1) string {mustBeMember(params.level, ["unit", "insertion"])} = "unit"   % dot granularity
    params.anAll string = string.empty                            % animal order for the colours (default: sorted)
    params.nBoot (1,1) double = 10000                             % bootstrap replicates
    params.seed (1,1) double = 1                                  % bootstrap seed (reproducible CIs)
    params.minAnimals (1,1) double = 2                            % animals needed for a CI
    params.minRec (1,1) double = 3                                % recordings needed for a CI
    params.ylabel char = ''                                       % y label
    params.clipPct (1,1) double = NaN                             % y axis upper limit = this percentile (NaN = none)
    params.connect (1,1) logical = false                          % join the dots of one recording across groups
    params.dotSize (1,1) double = 14                              % marker area of a unit dot
    params.shortLabels (1,1) logical = false                      % x labels without the recording / animal counts (crowded axes)
end

need = {'value', 'group', 'animal', 'insertion'};                 % mandatory columns
assert(all(ismember(need, tbl.Properties.VariableNames)), 'plotGroupSwarm: tbl needs columns %s.', strjoin(need, ', '));
assert(iscategorical(tbl.group), 'plotGroupSwarm: tbl.group must be categorical (its category order is the x order).');
val = tbl.value(:); assert(~any(isnan(val)), 'plotGroupSwarm: value has NaN (drop them before the call, never silently).');
animal = string(tbl.animal(:));                                   % animal per row
anAll = params.anAll; if isempty(anAll), anAll = unique(animal); end   % colour order
[okA, ai] = ismember(animal, anAll);                              % numeric animal index
assert(all(okA), 'plotGroupSwarm: %d rows have an animal not in anAll.', sum(~okA));
cmap = animalColours(anAll);                                      % fixed colour per animal
ins = double(tbl.insertion(:));                                   % recording per row
[gI, ~] = findgroups(ins);                                        % one animal per recording (hierBootMatchFreq level 2 must be unique across animals)
assert(all(accumarray(gI, ai, [], @(v) numel(unique(v))) == 1), 'plotGroupSwarm: a recording belongs to more than one animal.');
hasN = ismember('n', tbl.Properties.VariableNames);               % units behind each row
nRow = ones(height(tbl), 1); if hasN, nRow = double(tbl.n(:)); end
grp = categories(tbl.group); nG = numel(grp);                     % groups, in x order
gi = double(tbl.group(:));                                        % group index per row (NaN for undefined)
assert(~any(isnan(gi)), 'plotGroupSwarm: undefined group in tbl.group.');

rng(params.seed);                                                 % reproducible bootstrap
hold(ax, 'on');
st = nan(nG, 7); lab = strings(nG, 1);                            % statistics per group
ci = nan(nG, 2);                                                  % CI per group
for k = 1:nG                                                      % statistics and CI band first (drawn behind the dots)
    r = gi == k;                                                  % rows of this group
    nU = sum(nRow(r)); nR = numel(unique(ins(r))); nA = numel(unique(ai(r)));   % units, recordings, animals
    m = NaN; if any(r), m = mean(val(r)); end                     % observed mean
    if nA >= params.minAnimals && nR >= params.minRec
        b = hierBootMatchFreq(val(r), params.nBoot, ai(r), ins(r));   % animal -> recording -> observation
        ci(k, :) = prctile(b, [2.5 97.5]);                        % 95% percentile interval
        patch(ax, [k - 0.4, k + 0.4, k + 0.4, k - 0.4], ci(k, [1 1 2 2]), [0.85 0.85 0.85], 'EdgeColor', 'none', 'HandleVisibility', 'off');
    end
    st(k, :) = [nU, nR, nA, m, ci(k, :), double(~isnan(ci(k, 1)))];
    if params.shortLabels                                         % crowded axes (many groups): name and unit count only
        lab(k) = sprintf('%s\\newline n=%d', strrep(grp{k}, '_', '\_'), nU);
    else
        lab(k) = sprintf('%s\\newline n=%d\\newline %d rec, %d an', strrep(grp{k}, '_', '\_'), nU, nR, nA);   % x label with the counts
    end
end
if params.connect                                                 % lines joining one recording across groups
    for g = unique(gI)'
        rr = find(gI == g); [~, o] = sort(gi(rr)); rr = rr(o);    % rows of this recording in x order
        if numel(rr) > 1, plot(ax, gi(rr), val(rr), '-', 'Color', 0.5 * cmap(ai(rr(1)), :) + 0.5, 'LineWidth', 0.8, 'HandleVisibility', 'off'); end   % animal colour, faded toward white (no RGBA lines)
    end
end
for k = 1:nG                                                      % dots, then the mean bar on top
    r = find(gi == k); if isempty(r), continue, end
    sz = params.dotSize * ones(numel(r), 1); if params.level == "insertion", sz = 10 + 6 * sqrt(nRow(r)); end   % insertion dots grow with their units
    if params.connect                                             % small horizontal offset per animal, no swarm (lines need fixed x)
        xx = k + (ai(r) - (numel(anAll) + 1) / 2) * 0.06;
        scatter(ax, xx, val(r), sz, cmap(ai(r), :), 'filled', 'MarkerFaceAlpha', 0.7, 'HandleVisibility', 'off');
    else
        swarmchart(ax, repmat(k, numel(r), 1), val(r), sz, cmap(ai(r), :), 'filled', 'MarkerFaceAlpha', 0.5, ...
            'XJitter', 'density', 'XJitterWidth', 0.6, 'HandleVisibility', 'off');
    end
    plot(ax, [k - 0.4, k + 0.4], st(k, 4) * [1 1], 'k-', 'LineWidth', 3, 'HandleVisibility', 'off');   % observed mean
end
set(ax, 'XTick', 1:nG, 'XTickLabel', cellstr(lab), 'TickLabelInterpreter', 'tex', 'FontSize', figStyle().axes);   % tick labels at the shared axes size (2026-11-30 talk feedback)
xlim(ax, [0.4, nG + 0.6]); ylabel(ax, params.ylabel, 'FontSize', figStyle().label);   % y label at the shared label size
if params.shortLabels, set(ax, 'XTickLabelRotation', 0); end     % short two-line labels stay horizontal (no overlap)
if ~isnan(params.clipPct)                                         % outliers would flatten the panel
    yU = prctile(val, params.clipPct); nAbove = sum(val > yU);    % upper limit and the units beyond it
    ylim(ax, [min(0, min(val)), yU * 1.05]);
    if nAbove > 0, text(ax, nG + 0.55, yU * 1.05, sprintf('%d unit%s above axis', nAbove, repmat('s', 1, nAbove > 1)), 'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', 'FontSize', figStyle().small); end   % singular/plural; shared small-text size
end
stats = table(string(grp), st(:, 1), st(:, 2), st(:, 3), st(:, 4), st(:, 5), st(:, 6), ...
    'VariableNames', {'group', 'nUnits', 'nRec', 'nAnimals', 'mean', 'ciLo', 'ciHi'});   % numbers behind the panel
end
