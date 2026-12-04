%% REPORT SUPPLEMENTARY FIGURE 9 - receptive-field location along the probe and between recordings (v8, 2026-12-03)
% Committee-report redraw into panels_v8 from cached results only (RF-centre caches, the Figure 2 table, the published csv tables). Calls copied from
% SFig6_RFPairDistance.m, Fig6_RFPosition.m and SFig6_RFPairDistanceExplore.m; the pair test is rerun from the cached centres with its own seed and
% asserted equal to SFig6_rf_pairdist_all.csv. Skill report-figure-panels: no titles; a broken y axis (YBreak, original scale) instead of a zoomed one.
% Letters in reading order:
%   A  RF-centre distance of unit pairs within a recording by distance on the probe (observed vs shuffled positions), Pogona
%   B  the same for Laudakia
%   C  recording-median RF centre of every recording (moving ball, units of the Figure 2 set in the four atlas animals; dot size = units, colour = animal)
%   D  exploration: Spearman correlation across recordings between the recording's probe-distance rho (signed, and absolute) and recording properties
% Run in the MATLAB desktop session: part = "AB" | "C" | "D" | "all".

d = figureDesign();                                               % shared design
cleanup = onCleanup(@() reportStyle('off'));                      % always restore the paper defaults, even after an error
r = reportStyle();                                                % report constants + icon switch (set AFTER the cleanup object)
if ~exist("part", "var"), part = "all"; end                       % which part
fs = figStyle();                                                  % shared font sizes
P0 = d.paperFigs; tblDir = fullfile(P0, 'Stats summary tables');  % Paper_figs (read only), csv folder
dpiS = get(0, 'ScreenPixelsPerInch'); pxCm = @(w, h) [w h] / dpiS * 2.54;   % pixel size of a paper script's figure -> cm

if part == "AB" || part == "all"
%% A, B: RF-centre distance vs probe distance (left panel of plotRFPairDistance, broken y axis)
posSets = struct('name', "probe", 'cols', ["probeX" "probeY"]);   % probe-geometry distance (as SFig6_RFPairDistance.m)
CT = readtable(fullfile(P0, 'SFig6_rf_pairdist_all.csv'), 'TextType', 'string');   % published tests (both species)
% ---- Pogona: Figure 2 recordings and units
exps = intersect(d.exps, [40:43, 49:54, 64:66, 68:85, 87:97]);    % 9x9 MB recordings (as SFig6_RFPairDistance.m)
L2 = load('W:\Large_scale_mapping_NP\lizards\Combined_lizard_analysis\Ex_40-97_SpatialTuningIndex_linearlyMovingBall-rectGrid_RF_prefDir_allResp_splitHalf_presence.mat', 'tbl', 'stripeMBRatioThr');   % Figure 2 table
assert(isfield(L2, 'stripeMBRatioThr') && abs(L2.stripeMBRatioThr - d.stripeMBRatioThr) < 1e-12, 'ReportSFig9: Figure 2 cache has another MB stripe threshold.');   % fail loudly
t2 = L2.tbl(L2.tbl.onOff == 1 & L2.tbl.sizeIdx == 1 & L2.tbl.lumValue == 255 & L2.tbl.stimulus == "linearlyMovingBall", :);   % white, ON, size 1, MB
t2.exp = str2double(string(t2.experimentNum));                    % numeric recording ID (categorical -> value)
t2 = t2(ismember(t2.exp, exps), {'exp', 'phyID', 'isStripe'});    % Figure 2 MB units
Pp = rfUnits(t2, exps, fullfile(P0, 'SFig6_rf_centres_all.mat')); % RF centres + probe positions (cached centres)
resP = rfPairDistanceTest(Pp, posSets);                           % within-recording pair test
checkTest(resP, CT(CT.species == "Pogona" & CT.run == "all animals", :), 25, 6, 276);   % numbers unchanged
anP = unique(string({resP.recs.animal}));                         % animals
brokenPanel(resP, anP, [0.4 1.8], "sfig9_A_rf_distance_vs_probe_pogona", sprintf('Pogona\n%d units, %d recordings', 276, 25), fs);   % Fig 5 J break
% ---- Laudakia: 9x9 moving-ball recordings of Figure 7, responsive + present MB units at the figure speed
expsS = [44 45 47 48 56 98];                                      % SA8, SA9 (56), SA11 (98)
tS = table();                                                     % units
for ex = expsS
    o = linearlyMovingBallAnalysis(loadNPclassFromTable(ex));     % MB object
    S = o.StatisticsPerNeuron;                                    % figure-design statistics (bare call: cached)
    f = fieldnames(S); f = f(startsWith(string(f), "Speed")); s = S.(f{mbSpeedIndex(f, o.ResponseWindow)});   % figure speed
    ps = o.dataObj.convertPhySorting2tIc(o.spikeSortingFolder); phy = ps.phy_ID(string(ps.label') == 'good');   % good units, stats order
    assert(numel(phy) == numel(s.pvalsResponse), 'ReportSFig9: exp %d stats/units mismatch.', ex);   % alignment
    k = s.pvalsResponse(:) < 0.05 & logical(s.present(:));        % responsive and present in the MB block
    tS = [tS; table(repmat(ex, sum(k), 1), phy(k), false(sum(k), 1), 'VariableNames', {'exp', 'phyID', 'isStripe'})];   %#ok<AGROW>
end
Ps = rfUnits(tS, expsS, fullfile(P0, 'SFig6_rf_centres_SA.mat')); % RF centres + probe positions
resS = rfPairDistanceTest(Ps, posSets);                           % same test
checkTest(resS, CT(CT.species == "Laudakia" & CT.run == "all animals", :), 1, 1, 62);   % numbers unchanged
anS = unique(string({resS.recs.animal}));                         % animals
Bs = resS.bins; top = max([Bs.nullHi(:); Bs.obs(:)]); dLo = min([Bs.nullLo(:); Bs.obs(:)]);   % data range of the Laudakia curve
fprintf('B: Laudakia bins obs %s, null [%s, %s]\n', mat2str(round(Bs.obs(:)', 2)), mat2str(round(Bs.nullLo(:)', 2)), mat2str(round(Bs.nullHi(:)', 2)));   % log
ybS = [0.4, floor(10 * (dLo - 0.05)) / 10];                       % keep 0-0.4, skip up to just below the data
if ybS(2) - ybS(1) < 0.3, ybS = []; end                           % no empty band worth skipping: unbroken axis from 0
brokenPanel(resS, anS, ybS, "sfig9_B_rf_distance_vs_probe_laudakia", sprintf('Laudakia\n%d units, %d recording', 62, 1), fs);   % broken only when there is an empty range
end

if part == "C" || part == "all"
%% C: recording-median RF centre of every recording (cached unit table of Fig6_RFPosition.m, moving ball)
U = readtable(fullfile(P0, 'Fig6_rf_units.csv'), 'TextType', 'string');   % analysed units (both stimuli)
cnt = readtable(fullfile(P0, 'Fig6_rf_unit_counts.csv'), 'TextType', 'string');   % selection counts
vs = readtable(fullfile(P0, 'Fig6_rf_variance_share.csv'), 'TextType', 'string');   % between-recording variance share
a = U(U.stim == "MB", :); assert(height(a) == cnt.analysed(cnt.stim == "MB") && height(a) == 256, 'ReportSFig9: %d MB units, expected 256.', height(a));   % unit count unchanged
assert(vs.n(vs.stim == "MB") == 256 && abs(vs.shareBetween(vs.stim == "MB") - 0.4764) < 5e-4 && vs.p(vs.stim == "MB") < 0.001, 'ReportSFig9: variance share differs from 48 %% (p < 0.001).');   % recorded number (CLAUDE.md)
[g, ex] = findgroups(a.exp); nU = splitapply(@numel, a.rfX, g); an = splitapply(@(s) s(1), a.animal, g);   % recordings, units, animal
assert(all(splitapply(@(s) numel(unique(s)), a.animal, g) == 1), 'ReportSFig9: a recording spans two animals.');   % invariant
mx = splitapply(@median, a.rfX, g); my = splitapply(@median, a.rfY, g);   % recording-median RF centre (grid cells)
k3 = nU >= 3;                                                     % recordings used in the paper panel (>= 3 units)
animals = unique(an(k3)); cmap = animalColours(animals);          % fixed animal colours
fig = figure('Color', 'w', 'Units', 'centimeters', 'Position', [5 5 9.5 8.5]); ax = axes(fig); hold(ax, 'on');   % new panel (the paper figure was a 2 x 4 grid of small tiles by animal)
hL = gobjects(1, numel(animals));                                 % legend handles
for z = 1:numel(animals)
    kk = k3 & an == animals(z);                                   % this animal's recordings
    hL(z) = scatter(ax, mx(kk), my(kk), 15 + 6 * nU(kk), cmap(z, :), 'filled', 'MarkerFaceAlpha', 0.75, 'MarkerEdgeColor', 'k', 'DisplayName', animals(z));   % size = units
end
set(ax, 'YDir', 'reverse', 'XLim', [0.5 9.5], 'YLim', [0.5 9.5], 'XTick', 1:2:9, 'YTick', 1:2:9, 'FontSize', fs.axes, 'Box', 'on'); axis(ax, 'equal'); xlim(ax, [0.5 9.5]); ylim(ax, [0.5 9.5]);   % 9x9 grid, row 1 on top
xlabel(ax, 'Median RF centre, grid column (cell)', 'FontSize', fs.label); ylabel(ax, 'Median RF centre, grid row (cell)', 'FontSize', fs.label);   % axes with unit
legend(ax, hL, 'Location', 'eastoutside', 'Box', 'off', 'FontSize', fs.legend);   % animal legend
text(ax, 0.03, 0.97, sprintf('%d recordings\n%.0f%% of variance\nbetween recordings', nnz(k3), 100 * vs.shareBetween(vs.stim == "MB")), 'Units', 'normalized', 'VerticalAlignment', 'top', 'FontSize', fs.annot, 'BackgroundColor', 'none');   % short in-panel numbers
fprintf('C: %d recordings (>= 3 units) of %d, %d animals, between-recording share %.3f\n', nnz(k3), numel(ex), numel(animals), vs.shareBetween(vs.stim == "MB"));   % log
reportSavePanel(fig, "sfig9_C_rf_recording_medians", 9.5, 8.5, NewPanel = true);   % new panel: drawn at its own size
close(fig);
end

if part == "D" || part == "all"
%% D: exploration - per-recording probe-distance rho vs recording properties (Spearman, uncorrected)
Cr = readtable(fullfile(tblDir, 'SFig6_rf_pairdist_explore_correlations.csv'), 'TextType', 'string');   % published correlations
E = readtable(fullfile(tblDir, 'SFig6_rf_pairdist_explore.csv'), 'TextType', 'string');   % per-recording table behind them
assert(height(E) == 25 && height(Cr) == 14, 'ReportSFig9: %d recordings / %d correlations, expected 25 / 14.', height(E), height(Cr));   % layout
for i = 1:height(Cr)                                              % recompute every correlation from the per-recording table
    x = E.(Cr.predictor(i)); y = E.rho; if Cr.outcome(i) == "absRho", y = abs(y); end   % predictor, outcome
    m = ~isnan(x) & ~isnan(y); [rs, p] = corr(x(m), y(m), 'Type', 'Spearman');   % Spearman rho and p
    assert(nnz(m) == Cr.nRecordings(i) && abs(rs - Cr.spearman(i)) < 1e-9 && abs(p - Cr.p(i)) < 1e-9, 'ReportSFig9: correlation %s/%s differs from the csv.', Cr.outcome(i), Cr.predictor(i));   % numbers unchanged
end
pred = ["nUnits" "nPairs" "probeSpanUm" "probeYmedianUm" "fADVR" "fStriatum" "atlasDepthMedianUm"];   % rows
predLab = ["Units in the recording" "Unit pairs" ['Probe span of the units (' char(181) 'm)'] ['Median probe position (' char(181) 'm)'] "Fraction of units in aDVR" "Fraction of units in striatum" ['Median atlas depth (' char(181) 'm)']];   % row words
outc = ["rho" "absRho"]; outLab = ["Recording rho, signed" "Recording rho, absolute"];   % groups
F = table();                                                      % forest rows
for o = 1:2
    for q = 1:numel(pred)
        c = Cr(Cr.outcome == outc(o) & Cr.predictor == pred(q), :); assert(height(c) == 1, 'ReportSFig9: correlation row missing.');   % one row
        F = [F; table(predLab(q), c.spearman, NaN, NaN, compose("p = %.2g, n = %d", c.p, c.nRecordings), outLab(o), 'VariableNames', {'label', 'est', 'lo', 'hi', 'txt', 'group'})];   %#ok<AGROW>
    end
end
hPx = 90 + 24 * (height(F) + 2);                                  % 24 px per row incl. headers
fig = figure('Color', 'w', 'Position', [100 100 640 hPx]); ax = axes(fig);   % forest figure (as SFig1_MultiUnitForest.m)
plotTestForest(ax, F, xlim = [-1 1], xlabel = 'Spearman correlation across recordings', fontSize = fs.small, textWidth = 0.9);   % dots only (no interval)
hdr = findobj(ax, 'Type', 'text', 'FontWeight', 'bold');          % group headers
for h = hdr', h.Position(1) = ax.XLim(1) - 0.015 * diff(ax.XLim); h.HorizontalAlignment = 'right'; end   % into the label column
drawnow; ti = ax.TightInset; ax.Position = [ti(1) + 0.01, ti(2) + 0.01, 1 - ti(1) - ti(3) - 0.02, 1 - ti(2) - ti(4) - 0.02];   % axes fill the figure (figure size unchanged)
fig.Units = 'centimeters'; assert(all(abs(fig.Position(3:4) - [640 hPx] / dpiS * 2.54) < 1e-3), 'ReportSFig9: forest is not its drawn size.');   % size
reportSavePanel(fig, "sfig9_D_rho_vs_recording_properties", ExpectCm = pxCm(640, hPx));   % export as drawn
close(fig);
end

%% Local functions
function checkTest(res, ref, nRec, nAn, nUnits)
% The rerun pair test must equal the published all-animals row (seeded test).
r1 = res.tests(res.tests.run == "all animals", :); r1 = r1(1, :);  % all-animal row
assert(height(ref) == 1 && r1.nRec == nRec && r1.nAnimals == nAn && r1.nRec == ref.nRec && sum([res.recs.nU]) == nUnits && ref.nUnits == nUnits, 'ReportSFig9: counts differ (%d rec, %d animals, %d units).', r1.nRec, r1.nAnimals, sum([res.recs.nU]));   % counts unchanged
assert(abs(r1.meanRho - ref.meanRho) < 1e-6 && abs(r1.ciLo - ref.ciLo) < 1e-6 && abs(r1.ciHi - ref.ciHi) < 1e-6 && abs(r1.pOneTailed - ref.pOneTailed) < 1e-9, ...
    'ReportSFig9: rho %.4f [%.4f, %.4f] p %.5f differs from the csv %.4f [%.4f, %.4f] p %.5f.', r1.meanRho, r1.ciLo, r1.ciHi, r1.pOneTailed, ref.meanRho, ref.ciLo, ref.ciHi, ref.pOneTailed);   % numbers unchanged
fprintf('pair test: %d units, %d rec, rho %.3f [%.3f, %.3f], p one-tailed %.4f (= csv)\n', nUnits, r1.nRec, r1.meanRho, r1.ciLo, r1.ciHi, r1.pOneTailed);   % log
end

function brokenPanel(res, an, yBreak, name, note, fs)
% Left panel of plotRFPairDistance at its default size; with a break (same cm per unit, as ReportFig5 J) when yBreak is given.
fig0 = plotRFPairDistance(res, an, animalColours(an), 'Distance on the probe (\mum)', '', LeftOnly = true, YBreak = []);   % unbroken reference
fig0.Units = 'centimeters'; ax0 = findall(fig0, 'Type', 'axes'); ax0.Units = 'centimeters'; sz0 = fig0.Position(3:4); h0 = ax0.InnerPosition(4); top0 = ax0.YLim(2);   % size, axes height, y top
if isempty(yBreak)                                                % nothing to skip: the unbroken panel is the panel
    fig = fig0; axs = findall(fig, 'Type', 'axes'); axTop = axs(1);   % one axes
else
    fig = plotRFPairDistance(res, an, animalColours(an), 'Distance on the probe (\mum)', '', LeftOnly = true, YBreak = yBreak);   % same panel with the broken y axis
    fig.Units = 'centimeters'; axs = findall(fig, 'Type', 'axes'); set(axs, 'Units', 'centimeters'); [~, io] = sort(arrayfun(@(a) a.Position(2), axs)); axs = axs(io);   % stub axes first, data axes second
    sc = [axs(1).Position(4) / diff(axs(1).YLim), axs(2).Position(4) / diff(axs(2).YLim)];   % cm per unit after the break
    assert(all(abs(sc / (h0 / top0) - 1) < 1e-3), 'ReportSFig9: y scale changed by the break.');   % same cm per unit before and after
    assert(abs(fig.Position(3) / sz0(1) - 1) < 0.005, 'ReportSFig9: width changed.');   % width unchanged
    close(fig0); axTop = axs(1);                                  % the empty stub axes (below the break) holds the note, clear of the curve
end
text(axTop, 0.04, 0.96, note, 'Units', 'normalized', 'VerticalAlignment', 'top', 'FontSize', fs.annot);   % species and counts, in the panel
fprintf('%s: figure %.2f x %.2f cm (unbroken %.2f x %.2f)\n', name, fig.Position(3), fig.Position(4), sz0);   % log
reportSavePanel(fig, name);                                       % export as drawn
close(fig);
end

function P = rfUnits(units, exps, cacheF)
% RF centres (moving ball) of the given units plus their probe position (as SFig6_RFPairDistance.m; cached centres only). units: exp, phyID, isStripe.
assert(isfile(cacheF), 'ReportSFig9:noCentreCache', 'RF-centre cache %s missing: run SFig6_RFPairDistance.m first.', cacheF);   % never recompute here
C = load(cacheF, 'R', 'exps'); assert(isequal(C.exps, exps), 'ReportSFig9: centre cache %s has another recording list.', cacheF);   % fail loudly
R = C.R(C.R.stim == "MB", {'exp','phyID','animal','rfX','rfY'});  % moving-ball centres
n0 = height(units); P = innerjoin(units, R, 'Keys', {'exp','phyID'});   % pair by key, never by row
assert(height(P) == n0, 'ReportSFig9: %d units have no RF-centre row.', n0 - height(P));   % no silent drop
P = P(~P.isStripe & ~isnan(P.rfX) & ~isnan(P.rfY), :);            % no stripe RF (no point centre), defined centre
P.chKS = nan(height(P), 1); P.probeX = nan(height(P), 1); P.probeY = nan(height(P), 1);   % probe columns
for ex = unique(P.exp)'                                           % Kilosort channel and its probe position
    o = linearlyMovingBallAnalysis(loadNPclassFromTable(ex));     % MB object (sorting folder)
    ci = readtable(fullfile(o.spikeSortingFolder, 'cluster_info.tsv'), 'FileType', 'delimitedtext');   % phy cluster table
    pos = readNPY(fullfile(o.spikeSortingFolder, 'channel_positions.npy'));   % [nChannels x 2] (um)
    ii = find(P.exp == ex); [ok, row] = ismember(P.phyID(ii), ci.cluster_id);   % rows of this recording's units
    assert(all(ok), 'ReportSFig9: exp %d: %d units missing from cluster_info.tsv.', ex, sum(~ok));   % alignment
    ch = ci.ch(row); assert(all(ch >= 0 & ch < size(pos, 1)), 'ReportSFig9: exp %d channel outside channel_positions.', ex);   % valid channels
    P.chKS(ii) = ch; P.probeX(ii) = pos(ch + 1, 1); P.probeY(ii) = pos(ch + 1, 2);   % ch is 0-based
end
end
