%% REPORT SUPPLEMENTARY FIGURE 11 - population bouts at about 10 Hz (v8, 2026-12-03)
% Committee-report redraw into panels_v8 from the cached results of SFig1_Rhythmicity.m (Rhythmicity_results.mat, its replotOnly source; nothing is
% recomputed). Each panel is the population spike spectrum above the spectrum of the same spikes jittered by +/-100 ms (dB), one thin line per
% recording, the thick line = median, the grey band = the tested 4-20 Hz range. The paper figure is a 2 x 2 tiled layout (1100 x 700 px); each panel
% is drawn alone at the size of one tile (550 x 350 px), no titles (the species / period / count that were titles are one short in-panel annotation).
% Counts are asserted against Rhythmicity_population.csv and Rhythmicity_species.csv. Letters follow the 2 x 2 layout of the paper figure (rows =
% baseline, stimulus; columns = species):
%   A  Pogona vitticeps, baseline (27 of 44 recordings with a significant 4-20 Hz peak) | B  Laudakia vulgaris, baseline (1 of 6)
%   C  Pogona vitticeps, stimulus (29 of 44; 25 recordings significant in both periods)  | D  Laudakia vulgaris, stimulus (1 of 6)
% The black curve (Pogona) is recording 74, the recording of the earlier example units (phy 292 and 403).
% Run in the MATLAB desktop session (one part).

d = figureDesign();                                               % shared design (paper folder)
cleanup = onCleanup(@() reportStyle('off'));                      % always restore the paper defaults, even after an error
r = reportStyle();                                                % report constants + icon switch (set AFTER the cleanup object)
fs = figStyle();                                                  % shared font sizes
dpiS = get(0, 'ScreenPixelsPerInch'); pxCm = @(w, h) [w h] / dpiS * 2.54;   % pixel size of a paper script's figure -> cm
P0 = d.paperFigs;                                                 % Paper_figs (read only)
exRec = 74;                                                       % recording of the earlier example units (black curve)
colSp = struct('Pogona', [0.85 0.37 0.01], 'Laudakia', [0.13 0.45 0.72]);   % fixed species colours (as the paper script)
tileP = [1100 / 2, 700 / 2];                                      % one tile of the paper figure (px)

Z = load(fullfile(P0, 'Rhythmicity_results.mat'), 'R', 'errMsg', 'exps');   % cached per-recording results
R = Z.R; exps = Z.exps; okK = find(Z.errMsg == "")';              % tested recordings (failed ones are listed in the paper script)
assert(~isempty(R{okK(1)}) && all(cellfun(@(c) ~isempty(c), R(okK))), 'ReportSFig11: an ok recording has no result.');   % fail loudly
f = R{okK(1)}.f; periods = R{okK(1)}.periods;                     % frequency axis and period names
assert(isequal(string(periods(:))', ["baseline" "stimulus"]), 'ReportSFig11: periods are not baseline, stimulus.');   % row order of popP
isSA = arrayfun(@(k) startsWith(R{k}.animal, "SA"), okK);         % Laudakia recordings
nRec = [nnz(~isSA) nnz(isSA)];                                    % Pogona, Laudakia
assert(isequal(nRec, [44 6]), 'ReportSFig11: %d / %d recordings, expected 44 Pogona and 6 Laudakia.', nRec(1), nRec(2));   % recorded numbers
% significance per recording x period from the cached population tables, compared with the published csv
PT = readtable(fullfile(P0, 'Rhythmicity_population.csv'), 'TextType', 'string');   % published per recording x period table
SP = readtable(fullfile(P0, 'Rhythmicity_species.csv'), 'TextType', 'string');      % published species summary
sps = ["Pogona" "Laudakia"]; nSig = zeros(2, 2); nBoth = zeros(1, 2);   % species x period counts
for c = 1:2
    for per = 1:2
        nSig(c, per) = sum(PT.sig(PT.species == sps(c) & PT.period == string(periods(per))));   % significant recordings
    end
    sB = PT.sig(PT.species == sps(c) & PT.period == "baseline"); sS = PT.sig(PT.species == sps(c) & PT.period == "stimulus");   % same recording order in both rows
    assert(isequal(PT.exp(PT.species == sps(c) & PT.period == "baseline"), PT.exp(PT.species == sps(c) & PT.period == "stimulus")), 'ReportSFig11: recording order differs between periods.');   % alignment
    nBoth(c) = sum(sB & sS);                                      % significant in both periods
end
assert(isequal(nSig, [27 29; 1 1]) && nBoth(1) == 25, 'ReportSFig11: counts %s / both %d differ from 27, 29 of 44 (25 both) and 1 of 6.', mat2str(nSig), nBoth(1));   % recorded numbers
assert(abs(SP.fracSigBaseline(SP.species == "Pogona") - 27 / 44) < 1e-9 && abs(SP.fracSigStimulus(SP.species == "Pogona") - 29 / 44) < 1e-9 && abs(SP.fracSigBoth(SP.species == "Pogona") - 25 / 44) < 1e-9 && ...
    abs(SP.fracSigBaseline(SP.species == "Laudakia") - 1 / 6) < 1e-9, 'ReportSFig11: species summary differs from the counts.');   % csv agrees
assert(all(ismember(exRec, exps(okK))), 'ReportSFig11: example recording %d was not tested.', exRec);   % black curve exists
word = ["P. vitticeps" "L. vulgaris"]; perWord = ["baseline" "stimulus"];   % short words for the annotation
file = ["A" "B"; "C" "D"];                                        % letters: rows = period, columns = species
tag = ["pogona_baseline" "laudakia_baseline"; "pogona_stimulus" "laudakia_stimulus"];   % file tags
for per = 1:2
    for c = 1:2
        fig = figure('Position', [100 100 tileP], 'Color', 'w'); ax = axes(fig); hold(ax, 'on');   % one tile
        patch(ax, [4 20 20 4], [-2 -2 14 14], [0.93 0.93 0.93], 'EdgeColor', 'none');   % tested band
        ks = okK(isSA == (c == 2));                               % recordings of this species
        Y = cell2mat(arrayfun(@(k) 10 * log10(R{k}.popP(per, :) ./ R{k}.popPsurr(per, :)), ks', 'UniformOutput', false));   % dB above jitter, one row per recording
        plot(ax, f, Y', 'Color', [colSp.(sps(c)) 0.25], 'LineWidth', 0.5);   % one line per recording
        plot(ax, f, median(Y, 1), 'Color', colSp.(sps(c)), 'LineWidth', 2.5);   % median
        if c == 1, plot(ax, f, 10 * log10(R{exps == exRec}.popP(per, :) ./ R{exps == exRec}.popPsurr(per, :)), 'k', 'LineWidth', 1.5); end   % the example recording
        yline(ax, 0, ':k');                                       % jitter level
        xlim(ax, [0 60]); ylim(ax, [-2 14]); set(ax, 'FontSize', fs.axes, 'Box', 'off');   % axes
        xlabel(ax, 'Frequency (Hz)', 'FontSize', fs.label); ylabel(ax, 'Population power above jitter (dB)', 'FontSize', fs.label);   % axes with units
        assert(numel(ks) == nRec(c), 'ReportSFig11: %d recordings in the panel, expected %d.', numel(ks), nRec(c));   % alignment
        text(ax, 0.98, 0.98, sprintf('%s, %s\n%d of %d significant', word(c), perWord(per), nSig(c, per), numel(ks)), 'Units', 'normalized', ...
            'HorizontalAlignment', 'right', 'VerticalAlignment', 'top', 'FontSize', fs.annot);   % species, period, count (was the title)
        drawnow; ti = ax.TightInset; ax.Position = [ti(1) + 0.01, ti(2) + 0.01, 1 - ti(1) - ti(3) - 0.02, 1 - ti(2) - ti(4) - 0.02];   % axes fill the figure (figure size unchanged)
        fprintf('%s: %s %s, %d of %d significant\n', file(per, c), word(c), perWord(per), nSig(c, per), numel(ks));   % log
        reportSavePanel(fig, "sfig11_" + file(per, c) + "_" + tag(per, c), ExpectCm = pxCm(tileP(1), tileP(2))); close(fig);   % export as drawn
    end
end
