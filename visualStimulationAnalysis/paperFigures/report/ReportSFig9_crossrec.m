function ReportSFig9_crossrec()
% ReportSFig9_crossrec  Committee report S9 E, F: RF map across recordings in the atlas (POST HOC, 2026-12-04).
%   Redraws the result of paperFigures\SFig6_RFCrossRecording.m from its saved tables (nothing recomputed except
%   the per-animal permutation range, which the summary table does not store; seeded, same null as the test).
%   E: distance between the recordings' median RF centres against their 3D atlas distance, one dot per recording
%      pair, animal colours. F: Spearman rho per animal with its 95% permutation range, and the mean [95% CI].
%   New panels (no paper original): drawn at a fixed size with the figStyle fonts (skill report-figure-panels).
tabDir = 'W:\Large_scale_mapping_NP\Paper_figs\Stats summary tables';   % saved tables of the test
S = readtable(fullfile(tabDir, 'SFig6_RF_crossrec_pairdist.csv'), 'TextType', 'string');        % summary rows
P = readtable(fullfile(tabDir, 'SFig6_RF_crossrec_pairdist_pairs.csv'), 'TextType', 'string');  % one row per recording pair
main = S(S.level == "recording" & S.run == "all animals", :);       % the main result row
assert(height(main) == 1 && main.nPairs == 52 && main.nRec == 18 && main.nAnimals == 3, 'ReportSFig9_crossrec: main row changed.');   % numbers as in the test note
assert(abs(main.meanRho - 0.107) < 5e-4 && abs(main.pOneTailed - 0.276) < 5e-4, 'ReportSFig9_crossrec: mean rho / p changed.');   % +0.107, p = 0.276
P = P(~P.identicalPosition, :);                                    % tested pairs only (none are identical in this run)
an = unique(P.animal, 'stable'); an = sort(an);                    % animals in the test
cmapAll = animalColours(an);                                       % fixed animal colours
r = reportStyle(); fs = figStyle();                                %#ok<NASGU> report constants and fonts (icons not needed here)
cleanup = onCleanup(@() reportStyle('off'));                       % restore the paper defaults at the end

% per-animal observed rho and permutation null (relabel the recordings of the animal: same null as the test)
rng(1203);                                                         % seeded, as the test
nPerm = 10000; obs = nan(numel(an), 1); lo = obs; hi = obs;        % observed rho and 95% permutation range
for z = 1:numel(an)
    Q = P(P.animal == an(z), :);                                   % this animal's pairs
    recs = unique([Q.expA; Q.expB]);                               % its recordings
    n = numel(recs); Dat = nan(n); Drf = nan(n);                   % atlas and RF distance matrices
    for k = 1:height(Q)
        i = find(recs == Q.expA(k)); j = find(recs == Q.expB(k));   % indices of the pair
        Dat(i, j) = Q.atlasDistUm(k); Dat(j, i) = Q.atlasDistUm(k);   % symmetric atlas distance
        Drf(i, j) = Q.rfDistCells(k); Drf(j, i) = Q.rfDistCells(k);   % symmetric RF distance
    end
    m = triu(true(n), 1);                                          % each pair once
    assert(nnz(m) == height(Q) && ~any(isnan(Dat(m))), 'ReportSFig9_crossrec: %s pairs incomplete.', an(z));   % all pairs present
    obs(z) = corr(Drf(m), Dat(m), 'Type', 'Spearman');             % observed rho
    nul = zeros(nPerm, 1);                                         % null rhos
    for b = 1:nPerm
        pp = randperm(n); Dp = Dat(pp, pp);                        % positions permuted among the recordings
        nul(b) = corr(Drf(m), Dp(m), 'Type', 'Spearman');          % null rho
    end
    lo(z) = prctile(nul, 2.5); hi(z) = prctile(nul, 97.5);         % 95% permutation range
end
assert(abs(mean(obs) - main.meanRho) < 1e-6, 'ReportSFig9_crossrec: mean of per-animal rho %.4f differs from the table %.4f.', mean(obs), main.meanRho);   % reproduces the test

% E: one dot per recording pair
fE = figure('Color', 'w', 'Units', 'centimeters', 'Position', [5 5 9 7]);   % own handle (shared MATLAB)
ax = axes(fE); hold(ax, 'on');
for z = 1:numel(an)
    k = P.animal == an(z);                                         % this animal's pairs
    scatter(ax, P.atlasDistUm(k) / 1000, P.rfDistCells(k), 22, cmapAll(z, :), 'filled', 'MarkerFaceAlpha', 0.85, 'DisplayName', an(z));   % pairs
end
xlabel(ax, 'Atlas distance (mm)', 'FontSize', fs.label);   % x label (short: fits the panel)
ylabel(ax, 'RF-centre distance (grid cells)', 'FontSize', fs.label);   % y label (short: fits the 7 cm panel)
ax.FontSize = fs.axes; ax.TickDir = 'out'; ax.Box = 'off';         % figStyle ticks
xlim(ax, [0, max(P.atlasDistUm) / 1000 * 1.05]); ylim(ax, [0, max(P.rfDistCells) * 1.08]);   % from 0, so no zoomed axes
legend(ax, 'Location', 'northeastoutside', 'Box', 'off', 'FontSize', fs.legend);   % animal legend outside the data
ax.Units = 'centimeters'; ax.Position = [1.7 1.5 4.6 5.2];       % explicit margins so the labels are not cut at the figure edge
reportSavePanel(fE, "sfig9_E_rf_crossrec_pairs", 9, 7, NewPanel=true); close(fE);   % new panel at its drawing size

% F: rho per animal with the permutation range, and the mean [95% CI]
fF = figure('Color', 'w', 'Units', 'centimeters', 'Position', [5 5 6 7]);   % own handle
ax = axes(fF); hold(ax, 'on');
for z = 1:numel(an)
    plot(ax, [z z], [lo(z) hi(z)], '-', 'Color', [0.75 0.75 0.75], 'LineWidth', 6);   % 95% permutation range
    scatter(ax, z, obs(z), 40, cmapAll(z, :), 'filled', 'MarkerEdgeColor', 'k');   % observed rho
end
errorbar(ax, numel(an) + 1, main.meanRho, main.meanRho - main.ciLo, main.ciHi - main.meanRho, 'ks', 'MarkerFaceColor', 'k');   % mean [95% CI]
yline(ax, 0, 'k:');                                                % no map
set(ax, 'XTick', 1:numel(an) + 1, 'XTickLabel', [an; "mean"], 'FontSize', fs.axes, 'TickDir', 'out', 'Box', 'off');   % animals and mean
xlim(ax, [0.5, numel(an) + 1.5]); ylim(ax, [-1, 1]);               % full rho range
ylabel(ax, 'Spearman \rho', 'FontSize', fs.label);   % y label (over recording pairs: in the legend)
ax.Units = 'centimeters'; ax.Position = [1.7 1.7 4.0 5.0];       % explicit margins so the labels are not cut at the figure edge
text(ax, 0.6, 0.97, sprintf('p = %.2f (mean)', main.pOneTailed), 'HorizontalAlignment', 'left', 'VerticalAlignment', 'top', 'FontSize', fs.annot);   % one-tailed p of the mean, top-left where no data lie (the CI bar reaches 0.86 at the right)
reportSavePanel(fF, "sfig9_F_rf_crossrec_rho", 6, 7, NewPanel=true); close(fF);   % new panel at its drawing size
fprintf('S9 E/F: mean rho %.3f [%.3f, %.3f], one-tailed p %.3f; per animal %s\n', main.meanRho, main.ciLo, main.ciHi, main.pOneTailed, mat2str(obs', 3));   % log
end
