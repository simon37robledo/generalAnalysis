%% REPORT SUPPLEMENTARY FIGURE 10 - atlas regions and depth, everything that left main Figure 7 (v7, 2026-12-03)
% Committee-report redraw into panels_v7 from cached results only (Fig6_atlas_units.mat, Fig5 / Fig2 per-unit tables, the Fig 6 csv
% tables); no statistic is recomputed. v7 rule (skill report-figure-panels): one PNG per sub-axes, nothing resized after drawing; every
% figure has the size of its share of the paper figure (counts tile 1700 x 330 px / 5; depth z tile 1300 x 340 px / 5; fraction-depth tile
% 1500 x 380 px / 5; swarm tile 13 x 7 cm; within-region tile 800 x 320 px). Letters in reading order:
%   A-C units per region (moving bar, drifting grating, static grating) | D-E z-score against depth (moving bar, drifting grating) |
%   F delta-rate test within each region | G-K fraction responsive against depth (MB, SB, MBR, MG, SG) | L-O per-region swarms
%   (OSI, MG z, MBR z, SB z).
% Run in the MATLAB desktop session: part = "AC" | "DF" | "GK" | "LO" | "all".

d = figureDesign();                                               % shared design
cleanup = onCleanup(@() reportStyle('off'));                      % always restore the paper defaults, even after an error
r = reportStyle();                                                % report constants + icon switch (set AFTER the cleanup object)
if ~exist("part", "var"), part = "all"; end                       % which part to run
fs = figStyle();                                                  % shared font sizes
dpiS = get(0, 'ScreenPixelsPerInch'); pxCm = @(w, h) [w h] / dpiS * 2.54;   % pixel size of a paper script's figure -> cm
pf = d.paperFigs;                                                 % Paper_figs (read only)
R = reportRegionData();                                           % unit tables (same joins as Fig6_RegionExploratory.m)
M = R.M; anAll = R.anAll; cmap = animalColours(anAll); regAll = R.regAll;   % units, animals, colours, regions
code = containers.Map({'MB', 'SB', 'MBR', 'MG', 'SG'}, {'MB', 'RG', 'MBR', 'SDGm', 'SDGs'});   % paper name -> internal stimulus code

if part == "AC" || part == "all"
%% A, B, C: units per animal and region for the moving bar, drifting grating and static grating blocks (one tile each)
cnt = readtable(fullfile(pf, 'Fig6_region_counts.csv'), 'TextType', 'string');   % counts written by Fig6_Region.m
cnt.region(cnt.region == "Unlabelled") = "Unl.";                  % report name of the grey category
cnt.region = replace(cnt.region, ["Striatum" "Claustrum" "Basal forebr." "Ant. dors. ctx" "Post. dors. ctx"], ["Str" "Cla" "BF" "ADC" "PDC"]);   % report abbreviations
stA = ["MBR", "MG", "SG"]; nameA = ["sfig10_A_units_per_region_MBR", "sfig10_B_units_per_region_MG", "sfig10_C_units_per_region_SG"];   % stimuli and files
tileP = [1700 / 5, 330];                                          % one tile of the paper counts figure (px)
for k = 1:3
    fig = figure('Position', [100 100 tileP], 'Color', 'w'); fig.Units = 'centimeters';   % one tile (figure created in pixels, read in cm)
    W = fig.Position(3); H = fig.Position(4);                     % figure size (cm)
    ax = axes(fig, 'Units', 'centimeters', 'Position', [1.6, 1.2, W - 1.6 - 0.3, H - 1.2 - 1.05]);   % tile, icon room above
    A = zeros(numel(anAll), numel(regAll));                       % units per animal x region
    for i = 1:numel(anAll)
        for j = 1:numel(regAll)
            q = cnt.stim == stA(k) & cnt.animal == anAll(i) & cnt.region == regAll(j);   % count row of this cell
            assert(sum(q) <= 1, 'ReportSFig10: duplicate count row.');   % one row per cell
            if any(q), A(i, j) = cnt.nUnits(q); end               % missing cell = no unit
        end
    end
    chk = sum(M.present & M.stim == code(char(stA(k))));          % units present during this block (unit table)
    assert(sum(A, 'all') == chk, 'ReportSFig10: %s counts %d differ from the unit table %d.', stA(k), sum(A, 'all'), chk);   % alignment invariant
    imagesc(ax, log10(A + 1)); colormap(ax, flipud(gray)); clim(ax, [0 3.2]);   % shade = log10(units + 1)
    for i = 1:numel(anAll)
        for j = 1:numel(regAll)
            text(ax, j, i, sprintf('%d', A(i, j)), 'HorizontalAlignment', 'center', 'FontSize', fs.annot, 'Color', repmat(double(A(i, j) >= 150), 1, 3));   % count inside the cell
        end
    end
    set(ax, 'XTick', 1:numel(regAll), 'XTickLabel', cellstr(regAll), 'YTick', 1:numel(anAll), 'YTickLabel', cellstr(anAll), 'FontSize', fs.axes, 'TickLength', [0 0], 'Box', 'off', 'XTickLabelRotation', 0);   % region and animal names
    drawnow; stimIcon(ax, 0.5, 0.5, stA(k), sizeCm=0.8, dxCm=0.5, dyCm=0.55);   % icon above the tile's top-left
    fprintf('%s: %d units, per region %s\n', nameA(k), sum(A, 'all'), mat2str(sum(A, 1)));   % log
    reportSavePanel(fig, nameA(k), ExpectCm=pxCm(tileP(1), tileP(2)));   % export as drawn
    close(fig);                                                   % done
end
end

if part == "DF" || part == "all"
%% D, E: z-score against brain depth for the moving bar and the drifting grating (static grating: 2 responsive units, not tested)
tests = readtable(fullfile(pf, 'Fig6_depth_tests.csv'), 'TextType', 'string');   % rho_w, CI and p written by Fig6_Depth.m
stD = ["MBR", "MG"]; nameD = ["sfig10_D_z_vs_depth_MBR", "sfig10_E_z_vs_depth_MG"];   % stimuli and files
vd = M(M.depthValid, :); depthLim = [floor(min(vd.depthUm) / 500) * 500, ceil(max(vd.depthUm) / 500) * 500];   % common depth axis (um)
tileP = [1300 / 5, 340];                                          % one tile of the paper depth figure (px)
for k = 1:2
    fig = figure('Position', [100 100 tileP], 'Color', 'w'); fig.Units = 'centimeters';   % one tile
    W = fig.Position(3); H = fig.Position(4);                     % figure size (cm)
    ax = axes(fig, 'Units', 'centimeters', 'Position', [1.9, 1.3, W - 1.9 - 0.3, H - 1.3 - 1.05]);   % room for labels and the icon above
    a = M(M.stim == code(char(stD(k))) & M.present & M.responsive & M.depthValid, :);   % responsive units with a depth
    row = tests(tests.name == stD(k) + ": z", :);                 % test of this stimulus
    assert(height(row) == 1 && ~isnan(row.rho) && height(a) >= row.n, 'ReportSFig10: %s depth test missing or n %d > plotted %d.', stD(k), row.n, height(a));   % alignment
    [~, ai] = ismember(a.animal, anAll);                          % colour index
    hold(ax, 'on'); scatter(ax, a.z, a.depthUm, 12, cmap(ai, :), 'filled', 'MarkerFaceAlpha', 0.6);   % one dot per unit
    set(ax, 'YDir', 'reverse', 'FontSize', fs.axes, 'Box', 'off'); ylim(ax, depthLim); xlim(ax, [0 max(a.z) * 1.03]);   % depth increases downwards
    xlabel(ax, 'z-score', 'FontSize', fs.label); ylabel(ax, 'Brain depth (\mum)', 'FontSize', fs.label);   % measure and depth
    xl = xlim(ax);                                                % right edge for the stats text
    text(ax, xl(2), depthLim(1), sprintf('\\rho_w = %.2f\n[%.2f, %.2f]\np = %.3f', row.rho, row.ciLo, row.ciHi, row.p), 'FontSize', fs.annot, ...
        'HorizontalAlignment', 'right', 'VerticalAlignment', 'top');   % rank correlation within recordings, 95% CI, exact p
    drawnow; stimIcon(ax, xl(1), depthLim(1), stD(k), sizeCm=0.8, dxCm=0.5, dyCm=0.55);   % stimulus icon above the panel
    fprintf('%s: plotted %d units, test n=%d rho %.4f [%.4f, %.4f] p=%.4f\n', nameD(k), height(a), row.n, row.rho, row.ciLo, row.ciHi, row.p);   % log
    if k == 2                                                     % animal colour legend (empty region at depth)
        hL = gobjects(numel(anAll), 1);                           % legend handles
        for j = 1:numel(anAll), hL(j) = plot(ax, NaN, NaN, 'o', 'MarkerFaceColor', cmap(j, :), 'MarkerEdgeColor', 'none', 'DisplayName', char(anAll(j))); end   % registry colours
        legend(ax, hL, 'FontSize', fs.legend, 'Box', 'off', 'Location', 'southeast');   % animals
    end
    reportSavePanel(fig, nameD(k), ExpectCm=pxCm(tileP(1), tileP(2)));   % export as drawn
    close(fig);                                                   % done
end

%% F: MB - SB delta firing rate tested within each region (Fig6_Region.m, hierarchical bootstrap); one tile of the paper figure (800 x 320 px)
wt = readtable(fullfile(pf, 'Fig6_region_MBvsSB_within.csv'), 'TextType', 'string');   % table written by Fig6_Region.m
wt = wt(wt.measure == "delta rate" & wt.region ~= "All atlas units", :);   % delta-rate rows, regions only
wt.region = replace(wt.region, ["Striatum" "Claustrum" "Basal forebr." "Ant. dors. ctx" "Post. dors. ctx" "Unlabelled"], ["Str" "Cla" "BF" "ADC" "PDC" "Unl."]);   % report abbreviations
wt = wt(arrayfun(@(x) find(wt.region == x), regAll), :);          % fixed region order
ad = wt(wt.region == "aDVR", :);                                  % reference row
assert(ad.n == 170 && ad.nAnimals == 3 && abs(ad.mean - 1.83) < 0.005 && abs(ad.ciLo + 0.56) < 0.005 && abs(ad.ciHi - 3.60) < 0.005 && abs(ad.p - 0.147) < 5e-4, ...
    'ReportSFig10: aDVR delta-rate row differs from 1.83 [-0.56, 3.60], p = 0.147, 170 units.');   % numbers unchanged (paper csv)
fig = figure('Position', [100 100 800 320], 'Color', 'w'); ax = axes(fig); hold(ax, 'on');   % one tile of the paper figure
n = height(wt); xline(ax, 0, 'k-', 'HandleVisibility', 'off');    % no difference
for i = 1:n
    if isnan(wt.p(i))                                             % region without enough animals / recordings
        text(ax, 0.1, i, 'too few animals / recordings', 'FontSize', fs.annot, 'Color', [0.5 0.5 0.5], 'VerticalAlignment', 'middle');   % not tested, stated
        continue
    end
    plot(ax, [wt.ciLo(i) wt.ciHi(i)], [i i], 'k-', 'LineWidth', 1.5);   % 95% CI
    plot(ax, wt.mean(i), i, 'ko', 'MarkerFaceColor', 'k', 'MarkerSize', 5);   % mean difference
    text(ax, 11.5, i, sprintf('p = %s\nq = %s', formatPValue(wt.p(i)), formatPValue(wt.qBH(i))), 'FontSize', fs.small, 'VerticalAlignment', 'middle');   % exact p and BH q
end
lab = compose("%s (n = %d)", wt.region, wt.n);                    % row labels with the units behind each region
set(ax, 'YDir', 'reverse', 'YTick', 1:n, 'YTickLabel', cellstr(lab), 'FontSize', fs.axes, 'Box', 'off', 'TickDir', 'out');   % rows
ylim(ax, [0.4 n + 0.6]); xlim(ax, [-14 20]); xticks(ax, [-10 0 5 10]);   % tight limits
xlabel(ax, {'\Delta rate difference (spk/s)', 'moving - static ball'}, 'FontSize', fs.label);   % what is compared
drawnow; ti = ax.TightInset; ax.Position = [ti(1) + 0.01, ti(2) + 0.01, 1 - ti(1) - ti(3) - 0.02, 1 - ti(2) - ti(4) - 0.02];   % axes fill the figure (figure size unchanged)
reportSavePanel(fig, "sfig10_F_deltarate_within_region", ExpectCm=pxCm(800, 320));   % export as drawn
close(fig);                                                       % done
end

if part == "GK" || part == "all"
%% G-K: fraction of responsive units against depth, every stimulus (one dot per recording x 500 um bin with >= 5 units; as Fig6_Depth.m); one tile each
stF = ["MB", "SB", "MBR", "MG", "SG"];                            % paper names, in the order of the panel
nameF = ["sfig10_G_fraction_vs_depth_MB", "sfig10_H_fraction_vs_depth_SB", "sfig10_I_fraction_vs_depth_MBR", "sfig10_J_fraction_vs_depth_MG", "sfig10_K_fraction_vs_depth_SG"];   % files
tests = readtable(fullfile(pf, 'Fig6_depth_tests.csv'), 'TextType', 'string');   % within-recording rank correlations
ref = readtable(fullfile(pf, 'Fig6_depth_fraction_stats.csv'), 'TextType', 'string');   % numbers of the paper panel
binW = 500; v = M(M.depthValid, :);                               % depth bin (um) and units with a depth
edges = floor(min(v.depthUm) / binW) * binW : binW : ceil(max(v.depthUm) / binW) * binW;   % common depth bins
binLab = compose('%g-%g', edges(1:end-1)' / 1000, edges(2:end)' / 1000);   % bin names in mm, also the x order
tileP = [1500 / 5, 380];                                          % one tile of the paper fraction-depth figure (px)
for k = 1:5
    fig = figure('Position', [100 100 tileP], 'Color', 'w'); fig.Units = 'centimeters';   % one tile
    W = fig.Position(3); H = fig.Position(4);                     % figure size (cm)
    ax = axes(fig, 'Units', 'centimeters', 'Position', [1.5, 1.3, W - 1.5 - 0.3, H - 1.3 - 1.7]);   % tile, room above for the icon and the two-line statistics text
    a = v(v.stim == code(char(stF(k))) & v.present, :); a.bin = discretize(a.depthUm, edges);   % present units and their bin
    [g, ex, bn, an] = findgroups(a.exp, a.bin, a.animal);         % recording x bin groups
    nU = accumarray(g, 1); fr = accumarray(g, double(a.responsive), [], @mean);   % units and fraction responsive per recording x bin
    keep = nU >= 5;                                               % >= 5 units per dot (0-denominator and tiny cells dropped before the bootstrap)
    T = table(fr(keep), categorical(binLab(bn(keep)), binLab, 'Ordinal', true), an(keep), ex(keep), nU(keep), ...
        'VariableNames', {'value', 'group', 'animal', 'insertion', 'n'});   % input of plotGroupSwarm
    T.group = removecats(T.group);                                % drop depth bins with no dot
    st = plotGroupSwarm(ax, T, level="insertion", anAll=anAll, connect=false, ylabel='Fraction responsive', nBoot=10000, shortLabels=true);   % as Fig6_Depth.m (default seed)
    rf = ref(ref.stim == stF(k), :);                              % paper numbers of this stimulus
    assert(height(rf) == height(st) && max(abs(rf.mean - st.mean)) < 1e-9 && isequal(rf.nUnits, st.nUnits), 'ReportSFig10: %s fraction swarm differs from Fig6_depth_fraction_stats.csv.', stF(k));   % numbers unchanged
    ylim(ax, [-0.02 1.02]); xlabel(ax, 'Brain depth (mm)', 'FontSize', fs.label);   % limits and x label
    cats = categories(T.group); cen = strings(numel(cats), 1);    % bin-centre tick labels
    for j = 1:numel(cats), ab = sscanf(cats{j}, '%f-%f'); assert(numel(ab) == 2, 'ReportSFig10: bin label %s.', cats{j}); cen(j) = string(mean(ab)); end   % centre of each bin
    cen(2:2:end) = ""; set(ax, 'XTickLabel', cellstr(cen), 'XTickLabelRotation', 0);   % horizontal centres, every second bin labelled (neighbours touched)
    yticks(ax, 0:0.5:1);                                          % y ticks
    row = tests(tests.name == stF(k) + ": responsive (yes/no)", :);   % within-recording test
    drawnow; xl = xlim(ax); yl = ylim(ax); stimIcon(ax, xl(1), yl(2), stF(k), sizeCm=0.8, dxCm=0.5, dyCm=0.55);   % icon above the panel
    text(ax, 0.3, 1.02, sprintf('\\rho_w = %.2f\np = %.3f', row.rho, row.p), 'Units', 'normalized', 'FontSize', fs.annot, 'VerticalAlignment', 'bottom', 'Clipping', 'off');   % rank correlation within recordings, exact p, right of the icon
    fprintf('%s: rho_w %.3f p %.4f; bins %s\n', nameF(k), row.rho, row.p, strjoin(cats', ' '));   % log
    reportSavePanel(fig, nameF(k), ExpectCm=pxCm(tileP(1), tileP(2)));   % export as drawn
    close(fig);                                                   % done
end
end

if part == "LO" || part == "all"
%% L-O: per-region swarms: MB orientation selectivity (OSI above chance), drifting grating z, moving bar z, static ball z; one tile (13 x 7 cm) each
u5 = R.u5; regShow = R.regShow;                                   % Figure 5 table and the testable regions + unlabelled
resp = @(s) M(M.stim == s & M.present & M.responsive, :);         % responsive units of one stimulus
P = { u5, u5.OSIcorr, "MB", 'OSI above chance'; ...
      resp("SDGm"), resp("SDGm").z, "MG", 'z-score'; ...
      resp("MBR"), resp("MBR").z, "MBR", 'z-score'; ...
      resp("RG"), resp("RG").z, "SB", 'z-score'};                 % {table, values, icon, y label}
nameE = ["sfig10_L_region_OSI_MB", "sfig10_M_region_z_MG", "sfig10_N_region_z_MBR", "sfig10_O_region_z_SB"];   % files
ref = readtable(fullfile(pf, 'Fig6_region_swarms_exploratory.csv'), 'TextType', 'string');   % numbers of the paper panels
refPanel = ["OSI - chance (MB)", "z-score (MG)", "z-score (MBR)", "z-score (SB)"];   % panel names in that table
for k = 1:4
    fig = figure('Units', 'centimeters', 'Position', [5 2 13 7], 'Color', 'w');   % one tile of the paper 2 x 2 figure (26 x 14 cm)
    W = fig.Position(3); H = fig.Position(4);                     % figure size (cm)
    T = P{k, 1}; y = P{k, 2}(:);                                  % units and values
    assert(numel(y) == height(T), 'ReportSFig10: panel %d values and units differ in length.', k);   % alignment invariant
    inR = ismember(T.reg, regShow);                               % testable regions + unlabelled only (as the paper panels)
    tb = table(y(inR), categorical(T.reg(inR), regShow, 'Ordinal', true), T.animal(inR), T.exp(inR), ...
        'VariableNames', {'value', 'group', 'animal', 'insertion'});   % plotGroupSwarm input
    ax = axes(fig, 'Units', 'centimeters', 'Position', [1.9, 1.45, W - 2.1, H - 1.45 - 1.05]);   % room for y label, tick lines, icon
    g = plotGroupSwarm(ax, tb, level="unit", anAll=anAll, ylabel=P{k, 4}, clipPct=99, shortLabels=true);   % swarm + CI, name + n only
    ax.XTickLabel = replace(ax.XTickLabel, 'n=', '');             % the unit count only (defined in the legend)
    delete(findobj(ax, 'Type', 'text', 'FontSize', fs.small));    % 'units above axis' note: stated in the legend instead
    nR = ref(ref.panel == refPanel(k), :);                        % paper numbers of this panel
    assert(height(nR) == 4 && isequal(nR.nUnits, g.nUnits) && max(abs(nR.mean - g.mean)) < 1e-9 && max(abs(nR.ciLo - g.ciLo), [], "omitnan") < 1e-9, ...
        'ReportSFig10: panel %d means / counts differ from Fig6_region_swarms_exploratory.csv.', k);   % numbers unchanged
    drawnow; xl = ax.XLim; yl = ax.YLim;                          % limits are final: the icon is placed from them
    stimIcon(ax, xl(1), yl(2), P{k, 3}, sizeCm=0.8, dxCm=0.5, dyCm=0.55);   % icon above the panel's top-left
    fprintf('%s (%s): n %s, means %s\n', nameE(k), refPanel(k), mat2str(g.nUnits'), mat2str(round(g.mean', 3)));   % log
    reportSavePanel(fig, nameE(k), ExpectCm=[13 7]);              % export as drawn
    close(fig);                                                   % done
end
end
