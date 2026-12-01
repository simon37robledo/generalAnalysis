%% SUPPLEMENTARY FIGURE 6 (exploration) -- Which recordings have a HIGH within-recording rho in the RF pair-distance test?
% POST HOC, DESCRIPTIVE (2026-11-30, supervisor question: PV132 ~0.66, PV140 ~0.44 / ~0.35 look special: where are they?).
% Not a test of the map hypothesis (that is SFig6_RFPairDistance.m); nothing here is corrected for the choice of recordings.
% Reads only: Figure 2 table, SFig6_rf_centres_all.mat (RF centres), SFig6_rf_pairdist_all_perRecording.csv (rho per recording),
% Fig6_atlas_units.mat (atlas region / depth of the 4 clearing animals). Pogona only (no atlas for Laudakia).
% Per recording: rho (re-derived here and asserted equal to the CSV), n units, n pairs, probe span of the RF units,
% atlas region mix and median atlas depth (atlas animals), per-recording shuffle p (positions shuffled among the units).
% Outputs: Stats summary tables\SFig6_rf_pairdist_explore.csv (+ _correlations.csv), sfig6_explore_<panel>.jpg.

d = figureDesign();                                               % shared design (paths)
s = figStyle();                                                   % shared font sizes
paperFigPrefix('sfig6_explore');                                  % saved panels: sfig6_explore_<name>
tabDir = fullfile(d.paperFigs, 'Stats summary tables');           % supplementary CSV folder
rng(27);                                                          % reproducible shuffles

%% 1. Unit set, RF centres and probe positions (exactly as SFig6_RFPairDistance.m, Pogona part)
exps = intersect(d.exps, [40:43, 49:54, 64:66, 68:85, 87:97]);    % 9x9 MB recordings of Figure 2
L2 = load('W:\Large_scale_mapping_NP\lizards\Combined_lizard_analysis\Ex_40-97_SpatialTuningIndex_linearlyMovingBall-rectGrid_RF_prefDir_allResp_splitHalf_presence.mat', 'tbl', 'stripeMBRatioThr');   % Figure 2 table
assert(isfield(L2, 'stripeMBRatioThr') && abs(L2.stripeMBRatioThr - figureDesign().stripeMBRatioThr) < 1e-12, ...
    'Explore: Figure 2 cache lacks the calibrated MB stripe threshold: rerun Fig2_SpatialTuning first.');   % fail loudly
t2 = L2.tbl(L2.tbl.onOff == 1 & L2.tbl.sizeIdx == 1 & L2.tbl.lumValue == 255 & L2.tbl.stimulus == "linearlyMovingBall", :);   % white, ON, size 1, MB
t2.exp = str2double(string(t2.experimentNum));                    % numeric recording ID (categorical -> value)
t2 = t2(ismember(t2.exp, exps), {'exp','phyID','isStripe'});      % Figure 2 MB units
C = load(fullfile(d.paperFigs, 'SFig6_rf_centres_all.mat'), 'R', 'exps');   % cached RF centres of the test
assert(isequal(C.exps, exps), 'Explore: centre cache has another recording list than SFig6_RFPairDistance.');   % same universe
R = C.R(C.R.stim == "MB", {'exp','phyID','animal','rfX','rfY'});  % moving-ball centres
n0 = height(t2);                                                  % units before pairing
P = innerjoin(t2, R, 'Keys', {'exp','phyID'});                    % pair by key, never by row
assert(height(P) == n0, 'Explore: %d units have no RF-centre row.', n0 - height(P));   % no silent drop
P = P(~P.isStripe & ~isnan(P.rfX) & ~isnan(P.rfY), :);            % no stripe RF, defined centre (as the test)
P.chKS = nan(height(P), 1); P.probeX = nan(height(P), 1); P.probeY = nan(height(P), 1);   % probe position columns
for ex = unique(P.exp)'                                           % Kilosort channel and probe position per recording
    o = linearlyMovingBallAnalysis(loadNPclassFromTable(ex));     % MB object (gives the sorting folder)
    ci = readtable(fullfile(o.spikeSortingFolder, 'cluster_info.tsv'), 'FileType', 'delimitedtext');   % phy cluster table
    pos = readNPY(fullfile(o.spikeSortingFolder, 'channel_positions.npy'));   % [nChannels x 2] (um)
    ii = find(P.exp == ex); [ok, row] = ismember(P.phyID(ii), ci.cluster_id);   % rows of the units in cluster_info
    assert(all(ok), 'Explore: exp %d: %d units missing from cluster_info.tsv.', ex, sum(~ok));   % alignment
    ch = ci.ch(row); assert(all(ch >= 0 & ch < size(pos, 1)), 'Explore: exp %d: channel outside channel_positions.', ex);
    P.chKS(ii) = ch; P.probeX(ii) = pos(ch + 1, 1); P.probeY(ii) = pos(ch + 1, 2);   % ch is 0-based
end

%% 2. Per-recording statistics (rho as in rfPairDistanceTest: Spearman of probe distance vs RF distance, different channels only)
PR = readtable(fullfile(d.paperFigs, 'SFig6_rf_pairdist_all_perRecording.csv'));   % rho per recording written by the test
PR = PR(PR.species == "Pogona" & PR.distance == "probe", :);      % Pogona, probe distance
minUnits = 4;                                                     % the test's minimum
recs = unique(P.exp); recs = recs(arrayfun(@(e) sum(P.exp == e) >= minUnits, recs));   % recordings entering the test
assert(isequal(sort(recs(:)), sort(PR.exp(:))), 'Explore: recording list differs from the test CSV.');   % same recordings
nR = numel(recs); nPerm = 2000;                                   % shuffles per recording
T = table('Size', [nR 14], 'VariableTypes', ["double","string","double","double","double","double","double","double","double","double","double","double","double","double"], ...
    'VariableNames', {'exp','animal','rho','rhoCSV','nUnits','nPairs','probeSpanUm','probeYmedianUm','shuffleP','nullLo','nullHi','nShankX','pairRhoNaN','dummy'});   % result table
nulls = cell(nR, 1);                                              % null rho per recording (for the funnel)
for r = 1:nR
    ii = find(P.exp == recs(r)); n = numel(ii);                   % units of the recording
    [I, J] = find(triu(true(n), 1)); keep = P.chKS(ii(I)) ~= P.chKS(ii(J)); I = I(keep); J = J(keep);   % pairs on different channels
    rf = [P.rfX(ii), P.rfY(ii)]; pp = [P.probeX(ii), P.probeY(ii)];   % RF centres and probe positions
    rfD = vecnorm(rf(I, :) - rf(J, :), 2, 2);                     % RF distance per pair (fixed under the shuffle)
    rho = corr(vecnorm(pp(I, :) - pp(J, :), 2, 2), rfD, 'Type', 'Spearman');   % observed rho
    nul = nan(nPerm, 1);                                          % shuffled rho
    for b = 1:nPerm, q = pp(randperm(n), :); nul(b) = corr(vecnorm(q(I, :) - q(J, :), 2, 2), rfD, 'Type', 'Spearman'); end   % positions shuffled among units
    c = PR.rho(PR.exp == recs(r)); assert(abs(c - rho) < 1e-9, 'Explore: exp %d rho %.6f differs from the test CSV %.6f.', recs(r), rho, c);   % reproduces the test
    T.exp(r) = recs(r); T.animal(r) = string(P.animal(ii(1))); T.rho(r) = rho; T.rhoCSV(r) = c; T.nUnits(r) = n; T.nPairs(r) = numel(I);
    T.probeSpanUm(r) = max(pp(:, 2)) - min(pp(:, 2)); T.probeYmedianUm(r) = median(pp(:, 2));   % extent and centre of the RF units on the probe
    T.nShankX(r) = numel(unique(pp(:, 1)));                       % distinct x positions (shanks / columns) among the units
    T.shuffleP(r) = (1 + sum(abs(nul - median(nul)) >= abs(rho - median(nul)))) / (nPerm + 1);   % two-tailed shuffle p of this recording
    T.nullLo(r) = prctile(nul, 2.5); T.nullHi(r) = prctile(nul, 97.5); nulls{r} = nul;   % 95% null range
end
T.dummy = []; T.pairRhoNaN = [];                                  % drop unused columns
assert(sum(T.nUnits) == height(P(ismember(P.exp, recs), :)), 'Explore: unit count mismatch.');   % all units counted
fprintf('Explore: %d recordings, %d units, %d animals (test: 25 / 276 / 6).\n', nR, sum(T.nUnits), numel(unique(T.animal)));

%% 3. Atlas region mix and median atlas depth (the 4 clearing animals)
A = load(fullfile(d.paperFigs, 'Fig6_atlas_units.mat'), 'D');     % atlas table of all good units of those animals
Dt = A.D;                                                         % unit table: exp, phyID, region, regionKnown, depthUm
longNames = ["anterior dorsal ventricular ridge", "striatum", "claustrum", "basal forebrain", "anterior dorsal cortex", "posterior dorsal cortex"];   % atlas names
shortNames = ["aDVR", "Striatum", "Claustrum", "Basal forebr.", "Ant. dors. ctx", "Post. dors. ctx"];   % panel names
Dt.reg = repmat("Unlabelled", height(Dt), 1); [tf, loc] = ismember(string(Dt.region), longNames); Dt.reg(tf) = shortNames(loc(tf));   % short names (as Fig6_Region)
assert(all(tf == Dt.regionKnown), 'Explore: %d units in a labelled region missing from the name list.', sum(tf ~= Dt.regionKnown));   % no silent mislabel
T.atlas = false(nR, 1); T.fADVR = nan(nR, 1); T.fStriatum = nan(nR, 1); T.fClaustrum = nan(nR, 1); T.fOther = nan(nR, 1); T.fUnlabelled = nan(nR, 1); T.atlasDepthMedianUm = nan(nR, 1);   % atlas columns
for r = 1:nR
    if ~ismember(T.animal(r), unique(string(Dt.animal))), continue, end   % not an atlas animal
    ii = P.phyID(P.exp == recs(r)); K = Dt(Dt.exp == recs(r), :);  % this recording's RF units and its atlas rows
    [ok, row] = ismember(ii, K.phyID);                            % pair by key
    assert(all(ok), 'Explore: exp %d: %d RF units have no atlas row.', recs(r), sum(~ok));   % alignment (fail loudly)
    g = K.reg(row); T.atlas(r) = true;                            % region of each RF unit
    T.fADVR(r) = mean(g == "aDVR"); T.fStriatum(r) = mean(g == "Striatum"); T.fClaustrum(r) = mean(g == "Claustrum"); T.fUnlabelled(r) = mean(g == "Unlabelled");   % fractions
    T.fOther(r) = mean(~ismember(g, ["aDVR","Striatum","Claustrum","Unlabelled"]));   % other labelled regions (cortex, basal forebrain)
    T.atlasDepthMedianUm(r) = median(K.depthUm(row), 'omitnan');  % median depth below the brain surface
end
T = sortrows(T, 'rho', 'descend');                                % highest rho first
writetable(T, fullfile(tabDir, 'SFig6_rf_pairdist_explore.csv')); % table of every recording
disp(T);

%% 4. High (> 0.3) and low (< -0.3) rho recordings
disp('Recordings with rho > 0.3:'); disp(T(T.rho > 0.3, :));
disp('Recordings with rho < -0.3:'); disp(T(T.rho < -0.3, :));
fprintf('Per-recording shuffle p < 0.05 (two-tailed): %d of %d (about %.1f expected by chance; not corrected).\n', sum(T.shuffleP < 0.05), nR, 0.05 * nR);

%% 5. Across-recording correlations (descriptive Spearman)
vars = ["nUnits", "nPairs", "probeSpanUm", "probeYmedianUm", "fADVR", "fStriatum", "atlasDepthMedianUm"];   % candidate explanations
Cr = table();                                                     % correlation table
for v = vars
    for y = ["rho", "absRho"]
        yy = T.rho; if y == "absRho", yy = abs(T.rho); end        % signed or absolute rho
        x = T.(v); m = ~isnan(x) & ~isnan(yy);                    % complete recordings
        if sum(m) < 4, continue, end                              % too few for a correlation
        [rs, p] = corr(x(m), yy(m), 'Type', 'Spearman');          % Spearman rho and its p
        Cr = [Cr; table(y, v, sum(m), rs, p, 'VariableNames', {'outcome','predictor','nRecordings','spearman','p'})];   %#ok<AGROW>
    end
end
disp(Cr); writetable(Cr, fullfile(tabDir, 'SFig6_rf_pairdist_explore_correlations.csv'));

%% 6. Panels: RF centres of the top 3 recordings coloured by probe position + funnel plot
top3 = T.exp(1:3);                                                % three highest rho
an = unique(T.animal); cm = animalColours(an);                    % fixed animal colours
f = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 34 8.5]);   % one row of four panels
tl = tiledlayout(f, 1, 4, 'TileSpacing', 'compact', 'Padding', 'compact');
for k = 1:3
    ax = nexttile(tl); hold(ax, 'on');                            % RF map of one recording
    ii = P.exp == top3(k); tr = T(T.exp == top3(k), :);           % units and table row
    scatter(ax, P.rfX(ii), P.rfY(ii), 45, P.probeY(ii), 'filled', 'MarkerEdgeColor', 'k', 'LineWidth', 0.4);   % centres coloured by probe position
    set(ax, 'XLim', [0.5 9.5], 'YLim', [0.5 9.5], 'YDir', 'reverse', 'XTick', 1:2:9, 'YTick', 1:2:9, 'Box', 'on', 'FontSize', s.axes);   % 9x9 grid, row 1 on top
    axis(ax, 'square'); colormap(ax, parula); cb = colorbar(ax); cb.Label.String = 'Position on probe (\mum from tip)'; cb.Label.FontSize = s.label; cb.FontSize = s.axes;   % depth colour bar with unit
    xlabel(ax, 'RF centre, grid column (cell)', 'FontSize', s.label); ylabel(ax, 'RF centre, grid row (cell)', 'FontSize', s.label);   % labelled with unit
    title(ax, sprintf('%s, rec %d (rho %.2f, n %d)', tr.animal, tr.exp, tr.rho, tr.nUnits), 'FontSize', s.title, 'FontWeight', 'normal');   % name only plus rho and n
end
ax = nexttile(tl); hold(ax, 'on');                                % funnel plot
plot(ax, [min(T.nUnits) max(T.nUnits)], [0 0], '-', 'Color', [0.6 0.6 0.6]);   % zero line
plot(ax, T.nUnits, T.nullHi, '.', 'Color', [0.7 0.7 0.7], 'MarkerSize', 10); plot(ax, T.nUnits, T.nullLo, '.', 'Color', [0.7 0.7 0.7], 'MarkerSize', 10);   % each recording's own shuffle 95% range
for r = 1:nR, plot(ax, [T.nUnits(r) T.nUnits(r)], [T.nullLo(r) T.nullHi(r)], '-', 'Color', [0.8 0.8 0.8]); end   % null range as a vertical bar per recording
for r = 1:nR                                                      % observed rho
    scatter(ax, T.nUnits(r), T.rho(r), 40, cm(an == T.animal(r), :), 'filled', 'MarkerEdgeColor', 'k', 'LineWidth', 0.4);
end
for r = 1:3, text(ax, T.nUnits(r) + 0.6, T.rho(r), sprintf('%s %d', T.animal(r), T.exp(r)), 'FontSize', s.annot); end   % label the top three
xlabel(ax, 'Units in the recording (n)', 'FontSize', s.label); ylabel(ax, 'Spearman rho, probe vs RF distance', 'FontSize', s.label);   % labelled
set(ax, 'Box', 'on', 'FontSize', s.axes);                         % style
vs = linearlyMovingBallAnalysis(loadNPclassFromTable(top3(1)));   % any stimulus object: VStimAnalysis owns printFig
vs.printFig(f, 'rfCentres_top3_funnel', PaperFig=true);           % sfig6_explore_rfCentres_top3_funnel.jpg
close(f);                                                         % leave no figure behind
paperFigPrefix('');                                               % clear the prefix for later scripts
