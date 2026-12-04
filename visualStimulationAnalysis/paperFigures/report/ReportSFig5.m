%% REPORT SUPPLEMENTARY FIGURE 5 - eye movements (v8, 2026-12-03)
% Committee-report redraw into panels_v8 from the cached results of SFig1_EyeMovement.m (sfig1_EyeMovement_results.mat, the replotOnly
% source; the per-insertion / per-unit tables and the bootstrap tests are not recomputed). Panels drawn as that script's panels C, D, E,
% each in its own figure at the size of one tile of the paper figure (1500 x 840 px tiledlayout 2 x 3 -> 500 x 420 px), no titles; the
% statistics that were titles are short in-panel annotations. Letters in reading order:
%   A  does the eye follow the moving ball? tracking gain of the observed directions vs shuffled directions, one line per insertion
%   B  response vs eye displacement within condition: per-unit Spearman rho (moving ball, static ball), mean and 95% CI
%   C  across insertions: moving - static ball z difference against the median eye displacement in moving-ball trials
% Run in the MATLAB desktop session (one part).

d = figureDesign();                                               % shared design (paper folder)
cleanup = onCleanup(@() reportStyle('off'));                      % always restore the paper defaults, even after an error
r = reportStyle();                                                % report constants + icon switch (set AFTER the cleanup object)
fs = figStyle();                                                  % shared font sizes
dpiS = get(0, 'ScreenPixelsPerInch'); pxCm = @(w, h) [w h] / dpiS * 2.54;   % pixel size of a paper script's figure -> cm
tileP = [1500 / 3, 840 / 2];                                      % one tile of the paper figure (px)
R = load(fullfile(d.paperFigs, 'sfig1_EyeMovement_results.mat'), 'U', 'Rho', 'St', 'InsCorr', 'G', 'nBoot');   % cached results
U = R.U; Rho = R.Rho; St = R.St; InsCorr = R.InsCorr; G = R.G; nBoot = R.nBoot;   % tables
tblDir = fullfile(d.paperFigs, 'Stats summary tables');           % csv copies of the same tables
stCsv = readtable(fullfile(tblDir, 'Eye_movement_stats.csv'), 'TextType', 'string');   % tests as published
assert(height(stCsv) == height(St) && max(abs(stCsv.p - St.p)) < 1e-9 && max(abs(stCsv.mean - St.mean)) < 1e-9, 'ReportSFig5: cached St differs from Eye_movement_stats.csv.');   % numbers unchanged
icCsv = readtable(fullfile(tblDir, 'Eye_movement_vs_zdiff_insertions.csv'), 'TextType', 'string');   % insertion-level correlations as published
assert(height(icCsv) == height(InsCorr) && max(abs(icCsv.rho - InsCorr.rho)) < 1e-9 && max(abs(icCsv.p - InsCorr.p)) < 1e-9, 'ReportSFig5: cached InsCorr differs from its csv.');   % numbers unchanged
animals = unique(U.animal); cmap = animalColours(animals);        % fixed animal colours (as the paper panels)

%% A: tracking gain, observed vs shuffled directions
s = St(St.test == "MB tracking gain - shuffle null", :); assert(height(s) == 1, 'ReportSFig5: tracking test row missing.');   % its test
assert(abs(s.p - 0.0786) < 5e-5, 'ReportSFig5: tracking-gain p %.4f differs from 0.0786.', s.p);   % number unchanged (brief)
fig = figure('Position', [100 100 tileP], 'Color', 'w'); ax = axes(fig); hold(ax, 'on');   % one tile
rr = U(U.stim == "MB", :);                                        % moving-ball rows
for k = 1:height(rr)
    col = cmap(animals == rr.animal(k), :);                       % animal colour
    plot(ax, [1 2], [rr.trackGainNull(k) rr.trackGain(k)], '-', 'Color', [col 0.5]);   % same insertion
    scatter(ax, [1 2], [rr.trackGainNull(k) rr.trackGain(k)], 25, col, 'filled');   % shuffled and observed gain
end
set(ax, 'XTick', [1 2], 'XTickLabel', {'Shuffled directions', 'Observed'}, 'FontSize', fs.axes, 'Box', 'off'); xlim(ax, [0.5 2.5]);   % two conditions
ylabel(ax, 'Eye velocity / ball velocity (gain)', 'FontSize', fs.label);   % what the gain is
[pt, op] = formatPValue(s.p, 2 / nBoot);                          % p text as the paper panel
text(ax, 1.5, max(ylim(ax)) * 0.95, sprintf('p %s %s', op, pt), 'HorizontalAlignment', 'center', 'FontSize', fs.annot);   % in-panel p
drawnow; ti = ax.TightInset; ax.Position = [ti(1) + 0.01, ti(2) + 0.01, 1 - ti(1) - ti(3) - 0.02, 1 - ti(2) - ti(4) - 0.02];   % axes fill the figure
fprintf('A: n %d insertions, gain observed %s p %s %s\n', height(rr), mat2str(round(rr.trackGain', 2)), op, pt);   % log
reportSavePanel(fig, "sfig5_A_tracking_gain", ExpectCm=pxCm(tileP(1), tileP(2))); close(fig);   % export as drawn

%% B: per-unit Spearman rho (response, eye movement) within condition, moving ball and static ball
fig = figure('Position', [100 100 tileP], 'Color', 'w'); ax = axes(fig); hold(ax, 'on');   % one tile
stimB = ["MB" "SB"];                                              % columns
for si = 1:2
    q = Rho(Rho.stim == stimB(si) & isfinite(Rho.rhoMovement), :);   % units of this stimulus
    for a = 1:numel(animals)
        k = q.animal == animals(a);                               % units of this animal
        scatter(ax, si + 0.15 * randn(nnz(k), 1), q.rhoMovement(k), 12, cmap(a, :), 'filled', 'MarkerFaceAlpha', 0.5);   % one point per unit
    end
    s = St(St.test == stimB(si) + " response vs eye Movement: Spearman rho", :); assert(height(s) == 1, 'ReportSFig5: rho test row missing.');   % its bootstrap
    errorbar(ax, si + 0.35, s.mean, s.mean - s.ciLow, s.ciHigh - s.mean, 'k', 'LineWidth', 1.5, 'CapSize', 6);   % mean and 95% CI
    [pt, op] = formatPValue(s.p, 2 / nBoot);                      % p text
    text(ax, si, 0.45, sprintf('%.3f [%.3f, %.3f]\np %s %s', s.mean, s.ciLow, s.ciHigh, op, pt), 'HorizontalAlignment', 'center', 'FontSize', fs.annot);   % in-panel numbers
    fprintf('B %s: n %d units, rho %.3f [%.3f, %.3f] p %s %s\n', stimB(si), height(q), s.mean, s.ciLow, s.ciHigh, op, pt);   % log
end
yline(ax, 0, 'k:'); xlim(ax, [0.4 2.6]); ylim(ax, [-0.5 0.55]);   % zero line and limits as the paper panel
set(ax, 'XTick', [1 2], 'FontSize', fs.axes, 'Box', 'off');       % two columns
ylabel(ax, 'Spearman \rho (response, eye movement)', 'FontSize', fs.label);   % what is correlated
drawnow; ti = ax.TightInset; ax.Position = [ti(1) + 0.01, ti(2) + 0.01 + 0.6 / (tileP(2) / dpiS * 2.54), 1 - ti(1) - ti(3) - 0.02, 1 - ti(2) - ti(4) - 0.02 - 0.6 / (tileP(2) / dpiS * 2.54)];   % axes fill the figure, room under for the icons
stimIconTicks(ax, stimB, ticks=[1 2], sizeCm=0.55);               % icons instead of MB / SB tick text
reportSavePanel(fig, "sfig5_B_response_vs_eye_per_unit", ExpectCm=pxCm(tileP(1), tileP(2))); close(fig);   % export as drawn

%% C: insertion level, moving - static ball z difference vs eye displacement during moving-ball trials
c = InsCorr(InsCorr.eyeMeasure == "medStimPupil", :); assert(height(c) == 1, 'ReportSFig5: insertion correlation row missing.');   % its correlation
fig = figure('Position', [100 100 tileP], 'Color', 'w'); ax = axes(fig); hold(ax, 'on');   % one tile
for k = 1:height(G)
    scatter(ax, G.medStimPupil(k), G.zDiff(k), 30, cmap(animals == G.animal(k), :), 'filled');   % one point per insertion
end
set(ax, 'FontSize', fs.axes, 'Box', 'off');                       % style
xlabel(ax, 'Median eye displacement per moving-ball trial (pupil diameters)', 'FontSize', fs.label); ylabel(ax, 'Mean z, moving - static ball', 'FontSize', fs.label);   % what is plotted
text(ax, 0.98, 0.98, sprintf('\\rho = %.2f, p = %.3g\nn = %d insertions', c.rho, c.p, c.nInsertions), 'Units', 'normalized', ...
    'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', 'FontSize', fs.annot);   % in-panel statistics (was the title)
drawnow; ti = ax.TightInset; ax.Position = [ti(1) + 0.01, ti(2) + 0.01, 1 - ti(1) - ti(3) - 0.02, 1 - ti(2) - ti(4) - 0.02];   % axes fill the figure
fprintf('C: rho %.3f p %.4g n %d insertions\n', c.rho, c.p, c.nInsertions);   % log
reportSavePanel(fig, "sfig5_C_zdiff_vs_eye_per_insertion", ExpectCm=pxCm(tileP(1), tileP(2))); close(fig);   % export as drawn
