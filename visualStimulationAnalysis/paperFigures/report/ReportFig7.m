%% REPORT FIGURE 7 - Pogona atlas regions and depth, panels B-I (panel A is made elsewhere) (v7, 2026-12-03)
% Committee-report redraw into panels_v7 from cached results only (Fig6_atlas_units.mat, Fig5 / Fig2 per-unit tables, the Fig 6
% csv tables); no statistic is recomputed. Main panels show the moving ball (MB) and the static ball (SB) only; the other stimuli
% are in ReportSFig10.m. v7 rule (skill report-figure-panels): nothing is resized after drawing; every figure has the size of its
% share of the paper figure (the paper 2 x 2 swarm figure is 26 x 14 cm -> 13 x 7 cm per swarm; the depth figure is 1300 x 340 px
% for 5 tiles; the counts figure 1700 x 330 px for 5 tiles; the within-region figure 800 x 640 px for 2 stacked tiles), one PNG per
% axes group (swarms C-F, depth G-H). Run in the MATLAB desktop session: part = "B" | "C" | "D" | "E" | "all"
% (B = counts heatmap, C = swarms C-F, D = depth G-H, E = within-region test I).

d = figureDesign();                                               % shared design
cleanup = onCleanup(@() reportStyle('off'));                      % always restore the paper defaults, even after an error
r = reportStyle();                                                % report constants + icon switch (set AFTER the cleanup object)
if ~exist("part", "var"), part = "all"; end                       % which part to run
fs = figStyle();                                                  % shared font sizes
dpiS = get(0, 'ScreenPixelsPerInch'); pxCm = @(w, h) [w h] / dpiS * 2.54;   % pixel size of a paper script's figure -> cm
pf = d.paperFigs;                                                 % Paper_figs (read only)
R = reportRegionData();                                           % unit tables (same joins as Fig6_RegionExploratory.m)
M = R.M; anAll = R.anAll; cmap = animalColours(anAll);            % units, animals, fixed colours
regAll = R.regAll;                                                % aDVR Str Cla BF ADC PDC Unl.

if part == "B" || part == "all"
%% B: units per animal and region, moving-ball and static-ball blocks (two tiles, each the size of one tile of the paper counts figure)
cnt = readtable(fullfile(pf, 'Fig6_region_counts.csv'), 'TextType', 'string');   % counts written by Fig6_Region.m
cnt.region(cnt.region == "Unlabelled") = "Unl.";                  % report name of the grey category
cnt.region = replace(cnt.region, ["Striatum" "Claustrum" "Basal forebr." "Ant. dors. ctx" "Post. dors. ctx"], ["Str" "Cla" "BF" "ADC" "PDC"]);   % report abbreviations
tileP = [1700 / 5, 330];                                          % one tile of the paper figure (1700 x 330 px, five stimuli), px
fig = figure('Position', [100 100 2 * tileP(1) tileP(2)], 'Color', 'w');   % two tiles side by side (a new panel: MB and SB only)
fig.Units = 'centimeters'; W = fig.Position(3); H = fig.Position(4);   % figure size in cm (the figure was created in pixels)
stB = ["MB", "SB"]; slot = (W - 1.6) / 2;                         % stimuli and one tile slot (cm)
for k = 1:2
    ax = axes(fig, 'Units', 'centimeters', 'Position', [1.6 + (k - 1) * slot + 0.15 * (k > 1), 1.2, slot - 0.5, H - 1.2 - 1.05]);   % tile, icon room above
    A = zeros(numel(anAll), numel(regAll));                       % units per animal x region
    for i = 1:numel(anAll)
        for j = 1:numel(regAll)
            q = cnt.stim == stB(k) & cnt.animal == anAll(i) & cnt.region == regAll(j);   % count row of this cell
            assert(sum(q) <= 1, 'ReportFig7: duplicate count row.');   % one row per cell
            if any(q), A(i, j) = cnt.nUnits(q); end               % missing cell = no unit
        end
    end
    chk = sum(M.present & M.stim == replace(stB(k), "SB", "RG"));   % units present during this block (unit table)
    assert(sum(A, 'all') == chk, 'ReportFig7: %s counts %d differ from the unit table %d.', stB(k), sum(A, 'all'), chk);   % alignment invariant
    imagesc(ax, log10(A + 1)); colormap(ax, flipud(gray)); clim(ax, [0 3.2]);   % shade = log10(units + 1), light grey for few units
    for i = 1:numel(anAll)
        for j = 1:numel(regAll)
            text(ax, j, i, sprintf('%d', A(i, j)), 'HorizontalAlignment', 'center', 'FontSize', fs.annot, 'Color', repmat(double(A(i, j) >= 150), 1, 3));   % count inside the cell (white on dark)
        end
    end
    set(ax, 'XTick', 1:numel(regAll), 'XTickLabel', cellstr(regAll), 'YTick', 1:numel(anAll), 'FontSize', fs.axes, 'TickLength', [0 0], 'Box', 'off', 'XTickLabelRotation', 0);   % region names
    if k == 1, set(ax, 'YTickLabel', cellstr(anAll)); else, set(ax, 'YTickLabel', {}); end   % animal names once
    drawnow; stimIcon(ax, 0.5, 0.5, stB(k), sizeCm=0.8, dxCm=0.5, dyCm=0.55);   % icon above the tile's top-left
    fprintf('B %s: %d units, per region %s\n', stB(k), sum(A, 'all'), mat2str(sum(A, 1)));   % log
end
reportSavePanel(fig, "fig7_B_units_per_region", ExpectCm=pxCm(2 * tileP(1), tileP(2)));   % export as drawn
close(fig);                                                       % done
end

if part == "C" || part == "all"
%% C-F: per-region swarms, one panel each: MB - SB z-score (C), stripe score (D), spatial tuning index (E), DSI (F) (exploratory; BH q in the supplementary table)
mb2 = R.mb2; u5 = R.u5; mbsb = R.mbsb; regShow = R.regShow;       % unit tables and the testable regions + unlabelled
ok2 = ~isnan(mb2.stripeRatio); okT = ~isnan(mb2.L_amplitude_diff);   % defined stripe score / tuning index
P = { mbsb, mbsb.z - mbsb.zRG, ["MB" "SB"], 'z-score difference'; ...
      mb2(ok2, :), mb2.stripeRatio(ok2), "MB", 'Stripe score / threshold'; ...
      mb2(okT, :), mb2.L_amplitude_diff(okT), "MB", 'Spatial tuning index'; ...
      u5, u5.DSIcorr, "MB", 'DSI above chance'};                  % {table, values, icon(s), y label}
nameC = ["fig7_C_region_zscore_diff", "fig7_D_region_stripe_score", "fig7_E_region_tuning_index", "fig7_F_region_DSI"];   % panel files
ref = readtable(fullfile(pf, 'Fig6_region_swarms_exploratory.csv'), 'TextType', 'string');   % numbers of the paper panels
refPanel = ["z_{MB} - z_{SB} (MB)", "Stripe score / threshold (MB)", "Spatial tuning index (MB)", "DSI - chance (MB)"];   % panel names in that table
for k = 1:4
    fig = figure('Units', 'centimeters', 'Position', [5 2 13 7], 'Color', 'w');   % one tile of the paper 2 x 2 figure (26 x 14 cm)
    fig.Units = 'centimeters'; W = fig.Position(3); H = fig.Position(4);   % figure size in cm (created in pixels)
    T = P{k, 1}; y = P{k, 2}(:);                                  % units and values
    assert(numel(y) == height(T), 'ReportFig7: panel %d values and units differ in length.', k);   % alignment invariant
    inR = ismember(T.reg, regShow);                               % testable regions + unlabelled only (as the paper panels)
    tb = table(y(inR), categorical(T.reg(inR), regShow, 'Ordinal', true), T.animal(inR), T.exp(inR), ...
        'VariableNames', {'value', 'group', 'animal', 'insertion'});   % plotGroupSwarm input
    ax = axes(fig, 'Units', 'centimeters', 'Position', [1.9, 1.45, W - 2.1, H - 1.45 - 1.05]);   % room for y label (left), tick lines (bottom), icons (top)
    g = plotGroupSwarm(ax, tb, level="unit", anAll=anAll, ylabel=P{k, 4}, clipPct=99, shortLabels=true);   % swarm + CI, name + n only
    ax.XTickLabel = replace(ax.XTickLabel, 'n=', '');             % the unit count only (defined in the legend), the two lines would touch otherwise
    delete(findobj(ax, 'Type', 'text', 'FontSize', fs.small));    % 'units above axis' note: stated in the legend instead
    nR = ref(ref.panel == refPanel(k), :);                        % paper numbers of this panel
    assert(height(nR) == 4 && isequal(nR.nUnits, g.nUnits) && max(abs(nR.mean - g.mean)) < 1e-9 && max(abs(nR.ciLo - g.ciLo), [], "omitnan") < 1e-9, ...
        'ReportFig7: panel %d means / counts differ from Fig6_region_swarms_exploratory.csv.', k);   % numbers unchanged
    drawnow; xl = ax.XLim; yl = ax.YLim;                          % limits are final: icons are placed from them
    stimIcon(ax, xl(1), yl(2), P{k, 3}(1), sizeCm=0.8, dxCm=0.5, dyCm=0.55);   % first icon above the panel's top-left
    if numel(P{k, 3}) == 2                                        % difference panel: icon - icon
        text(ax, 0.07, 1.06, char(8722), 'Units', 'normalized', 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', 'FontSize', fs.label, 'Clipping', 'off');   % minus sign
        stimIcon(ax, xl(1), yl(2), P{k, 3}(2), sizeCm=0.8, dxCm=1.7, dyCm=0.55);   % second icon
    end
    fprintf('%s (%s): means %s\n', nameC(k), P{k, 4}, mat2str(round(g.mean', 3)));   % log
    reportSavePanel(fig, nameC(k), ExpectCm=[13 7]);              % export as drawn (13 x 7 cm = half of the paper figure in each direction)
    close(fig);                                                   % done
end
end

if part == "D" || part == "all"
%% G, H: z-score against brain depth, MB (G) and SB (H) (within-recording rank correlation, as Fig6_Depth.m); one tile of the paper figure each (1300 x 340 px, five tiles)
tests = readtable(fullfile(pf, 'Fig6_depth_tests.csv'), 'TextType', 'string');   % rho_w, CI and p written by Fig6_Depth.m
stD = ["MB", "SB"]; code = ["MB", "RG"]; nExp = [404 188];        % panels, internal stimulus codes, unit counts of the tests   % the test uses 404 / 188 units (insertions with >= 3 responsive units), the plot shows every responsive unit with a depth
nameD = ["fig7_G_z_vs_depth_MB", "fig7_H_z_vs_depth_SB"];         % panel files
vd = M(M.depthValid, :); depthLim = [floor(min(vd.depthUm) / 500) * 500, ceil(max(vd.depthUm) / 500) * 500];   % common depth axis (um)
tileP = [1300 / 5, 340];                                          % one tile of the paper depth figure, px
for k = 1:2
    fig = figure('Position', [100 100 tileP], 'Color', 'w');      % one tile
    fig.Units = 'centimeters'; W = fig.Position(3); H = fig.Position(4);   % figure size in cm (created in pixels)
    ax = axes(fig, 'Units', 'centimeters', 'Position', [1.9, 1.3, W - 1.9 - 0.3, H - 1.3 - 1.05]);   % room for y label, x label and the icon above
    a = M(M.stim == code(k) & M.present & M.responsive & M.depthValid, :);   % plotted units: responsive, with a depth
    row = tests(tests.name == stD(k) + ": z", :);                 % test of this stimulus (all its responsive units)
    assert(height(row) == 1 && row.n == nExp(k) && height(a) >= row.n, "ReportFig7: %s test n %d (expected %d), plotted %d.", stD(k), row.n, nExp(k), height(a));   % numbers unchanged
    [~, ai] = ismember(a.animal, anAll);                          % colour index
    hold(ax, 'on'); scatter(ax, a.z, a.depthUm, 12, cmap(ai, :), 'filled', 'MarkerFaceAlpha', 0.6);   % one dot per unit
    set(ax, 'YDir', 'reverse', 'FontSize', fs.axes, 'Box', 'off'); ylim(ax, depthLim); xlim(ax, [0 max(a.z) * 1.03]);   % depth increases downwards
    xlabel(ax, 'z-score', 'FontSize', fs.label); ylabel(ax, 'Brain depth (\mum)', 'FontSize', fs.label);   % measure and depth
    xl = xlim(ax);                                                % right edge for the stats text
    text(ax, xl(2), depthLim(1), sprintf('\\rho_w = %.2f\n[%.2f, %.2f]\np = %.3f', row.rho, row.ciLo, row.ciHi, row.p), 'FontSize', fs.annot, ...
        'HorizontalAlignment', 'right', 'VerticalAlignment', 'top');   % rank correlation within recordings, 95% CI, exact p
    drawnow; stimIcon(ax, xl(1), depthLim(1), stD(k), sizeCm=0.8, dxCm=0.5, dyCm=0.55);   % stimulus icon above the panel
    fprintf('%s: n=%d rho %.4f [%.4f, %.4f] p=%.4f\n', nameD(k), height(a), row.rho, row.ciLo, row.ciHi, row.p);   % log
    if k == 2                                                     % animal colour legend once (empty region at depth)
        hL = gobjects(numel(anAll), 1);                           % legend handles
        for j = 1:numel(anAll), hL(j) = plot(ax, NaN, NaN, 'o', 'MarkerFaceColor', cmap(j, :), 'MarkerEdgeColor', 'none', 'DisplayName', char(anAll(j))); end   % registry colours
        legend(ax, hL, 'FontSize', fs.legend, 'Box', 'off', 'Location', 'southeast');   % animals
    end
    reportSavePanel(fig, nameD(k), ExpectCm=pxCm(tileP(1), tileP(2)));   % export as drawn
    close(fig);                                                   % done
end
end

if part == "E" || part == "all"
%% I: MB - SB z-score tested within each region (hierarchical bootstrap, Fig6_Region.m section "MB > SB inside each region"); one tile of the paper figure (800 x 640 px, two stacked tiles)
wt = readtable(fullfile(pf, 'Fig6_region_MBvsSB_within.csv'), 'TextType', 'string');   % table written by Fig6_Region.m
wt = wt(wt.measure == "z" & wt.region ~= "All atlas units", :);   % z-score rows, regions only
wt.region = replace(wt.region, ["Striatum" "Claustrum" "Basal forebr." "Ant. dors. ctx" "Post. dors. ctx" "Unlabelled"], ["Str" "Cla" "BF" "ADC" "PDC" "Unl."]);   % report abbreviations
wt = wt(arrayfun(@(x) find(wt.region == x), regAll), :);          % fixed region order
ad = wt(wt.region == "aDVR", :);                                  % the reference row of the brief
assert(ad.n == 170 && ad.nAnimals == 3 && abs(ad.mean - 2.28) < 0.005 && abs(ad.ciLo - 0.11) < 0.005 && abs(ad.ciHi - 3.42) < 0.005 && abs(ad.p - 0.019) < 5e-4 && abs(ad.qBH - 0.062) < 5e-4, ...
    'ReportFig7: aDVR row differs from 2.28 [0.11, 3.42], p = 0.019, q = 0.062, 170 units, 3 animals.');   % numbers unchanged
fig = figure('Position', [100 100 800 320], 'Color', 'w'); ax = axes(fig); hold(ax, 'on');   % one tile of the paper figure
n = height(wt); xline(ax, 0, 'k-', 'HandleVisibility', 'off');    % no difference
for i = 1:n
    if isnan(wt.p(i))                                             % region without enough animals / recordings
        text(ax, 0.1, i, 'too few animals / recordings', 'FontSize', fs.annot, 'Color', [0.5 0.5 0.5], 'VerticalAlignment', 'middle');   % not tested, stated
        continue
    end
    plot(ax, [wt.ciLo(i) wt.ciHi(i)], [i i], 'k-', 'LineWidth', 1.5);   % 95% CI
    plot(ax, wt.mean(i), i, 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 5);   % mean difference
    text(ax, 4.5, i, sprintf('p = %s\nq = %s',formatPValue(wt.p(i)), formatPValue(wt.qBH(i))), 'FontSize', fs.annot, 'VerticalAlignment', 'middle');   % exact p and BH q
end
lab = compose("%s (n = %d)", wt.region, wt.n);                    % row labels with the units behind each region
set(ax, 'YDir', 'reverse', 'YTick', 1:n, 'YTickLabel', cellstr(lab), 'FontSize', fs.axes, 'Box', 'off', 'TickDir', 'out');   % rows
ylim(ax, [0.4 n + 0.6]); xlim(ax, [-1.5 8.2]); xticks(ax, 0:2:4);   % tight limits
xlabel(ax, 'z-score difference (moving - static ball)', 'FontSize', fs.label);   % what is compared
drawnow; ti = ax.TightInset; ax.Position = [ti(1) + 0.01, ti(2) + 0.01, 1 - ti(1) - ti(3) - 0.02, 1 - ti(2) - ti(4) - 0.02];   % axes fill the figure (figure size unchanged)
reportSavePanel(fig, "fig7_I_MBminusSB_within_region", ExpectCm=pxCm(800, 320));   % export as drawn
close(fig);                                                       % done
end
