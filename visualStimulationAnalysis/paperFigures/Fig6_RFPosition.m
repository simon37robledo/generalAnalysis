%% FIGURE 6 (RF position panels) — Does the RF location on the screen vary with atlas depth or position?
% Atlas animals (PV97, PV132, PV140, PV233; d.expsAtlas). Uses Fig6_atlas_units.mat (Fig6_Depth.m) for
% responsiveness, presence and atlas position, and getUnitRFCentres for the RF centre on the 9x9 stimulus
% grid (mean column/row of the top-10% cells of the shuffle-subtracted map, the April 2025 rule; MB averaged over directions,
% SB = ON map; white only). Units: the Figure 2 unit set (responsive to that stimulus, present in both the MB
% and SB blocks), not a stripe RF (a stripe has no point centre), centre defined.
% Tests:
%  (a) within recording: depthCorrTest (rank correlation within each recording, p from positions permuted
%      within recordings, 95% CI from the hierarchical bootstrap animal -> recording -> unit) of RF x and RF y
%      against depth and atlas x/y/z, MB and SB (16 tests, one BH family). Retinotopy along the shank.
%  (b) between recordings, within animal: Spearman rho of recording-median RF vs recording-median position
%      per animal (>= 4 recordings with >= 3 units), mean over animals; p from RF medians permuted among the
%      recordings of each animal (16 tests, one BH family). Descriptive: no CI (4 animals, 4-10 recordings).
%  (c) share of RF-centre variance between recordings (within animal), p from unit labels permuted within animal.
% Caveats: atlas axes are TIFF-local (not AP/ML/DV); head and eye position may differ between recordings, so
% (b)/(c) can reflect eye position as well as retinotopy; MB maps cover the central screen square only.

d = figureDesign();                                               % shared design
paperFigPrefix('fig6');                                           % panels are named fig6_<panel>
rng(1);                                                          % reproducible permutations and bootstrap
L = load(fullfile(d.paperFigs, 'Fig6_atlas_units.mat'), 'M');     % unit x stimulus measures with atlas position
M = L.M;
anAll = unique(M.animal);                                         % fixed animal order
cmap = animalColours(anAll);                                      % fixed colour per animal
posVar = ["depthUm", "atlasX_um", "atlasY_um", "atlasZ_um"];      % positions tested
posLab = ["depth", "atlas x", "atlas y", "atlas z"];              % labels (atlas axes are not AP/ML/DV)
rfVar = ["rfX", "rfY"]; rfLab = ["RF x", "RF y"];                 % RF coordinates (grid cells, 1-9)
stims = ["MB", "RG"]; stimLab = ["MB", "SB"];                     % internal code and paper name

%% RF centres of all good units (cached: the RF maps themselves are cached per recording)
cacheF = fullfile(d.paperFigs, 'Fig6_rf_centres.mat');            % centre cache
if isfile(cacheF)
    C = load(cacheF, 'R', 'exps'); assert(isequal(C.exps, d.expsAtlas), 'Fig6_RFPosition: centre cache has another recording list: delete %s.', cacheF);   % stale cache guard
    R = C.R;
else
    R = getUnitRFCentres(d.expsAtlas);                            % one row per good unit x stimulus
    exps = d.expsAtlas; save(cacheF, 'R', 'exps');                % cache
end

%% Stripe flag from the Figure 2 table (responsive units of each stimulus)
L2 = load('W:\Large_scale_mapping_NP\lizards\Combined_lizard_analysis\Ex_40-97_SpatialTuningIndex_linearlyMovingBall-rectGrid_RF_prefDir_allResp_splitHalf_presence.mat', 'tbl', 'stripeMBRatioThr');   % Figure 2 table and its MB stripe calibration
assert(isfield(L2, 'stripeMBRatioThr') && abs(L2.stripeMBRatioThr - figureDesign().stripeMBRatioThr) < 1e-12, ...
    'Figure 2 cache has MB stripes without the empirical threshold (before 2026-11-29): rerun Fig2_SpatialTuning first.');   % calibrated MB stripes only (fail loudly)
t2 = L2.tbl(L2.tbl.onOff == 1 & L2.tbl.sizeIdx == 1 & L2.tbl.lumValue == 255, :);   % white, ON, size 1 (as Fig 2)
t2.exp = str2double(string(t2.experimentNum));                    % numeric recording ID (categorical -> value)
t2.stim = repmat("MB", height(t2), 1); t2.stim(t2.stimulus == "rectGrid") = "RG";   % same codes as M

%% Unit sets per stimulus: the Figure 2 unit set (responsive to that stimulus, present in BOTH the MB and SB blocks,
% the Figure 1 presence rule), so the centres share units with the tuning index and stripe flags
U = table(); cnt = table();                                       % analysed units; counts of each selection step
for k = 1:2
    s2 = t2(t2.stim == stims(k) & ismember(t2.exp, d.expsAtlas), {'exp','phyID','isStripe'});   % Figure 2 units of the atlas recordings
    a = M(M.stim == stims(k), {'exp','phyID','animal','depthUm','atlasX_um','atlasY_um','atlasZ_um','stim','responsive','present'});   % atlas positions
    a = innerjoin(s2, a, 'Keys', {'exp','phyID'});                % pair by key, never by row
    assert(height(a) == height(s2), 'Fig6_RFPosition: %d Figure 2 %s units have no atlas row.', height(s2) - height(a), stims(k));   % no silent drop
    assert(all(a.responsive & a.present), 'Fig6_RFPosition: Figure 2 %s units that are not responsive/present in Fig6_atlas_units.', stims(k));   % same criterion
    a = innerjoin(a, R(R.stim == stims(k), {'exp','phyID','rfX','rfY','rfXodd','rfYodd','rfXeven','rfYeven','halfDist'}), 'Keys', {'exp','phyID'});   % RF centres
    assert(height(a) == height(s2), 'Fig6_RFPosition: %d Figure 2 %s units have no RF centre row.', height(s2) - height(a), stims(k));   % no silent drop
    nResp = height(a);                                            % Figure 2 units of this stimulus (atlas recordings)
    nStripe = sum(a.isStripe); a = a(~a.isStripe, :);             % drop stripes (no point centre)
    nNaN = sum(isnan(a.rfX)); a = a(~isnan(a.rfX), :);            % drop undefined centres
    a = removevars(a, {'responsive', 'present'});                 % no longer needed
    cnt = [cnt; table(stimLab(k), nResp, nStripe, nNaN, height(a), 'VariableNames', {'stim','responsive','stripe','noCentre','analysed'})];   %#ok<AGROW>
    a.stimLab = repmat(stimLab(k), height(a), 1);                 % paper name
    U = [U; a]; %#ok<AGROW>
end
disp(cnt); writetable(cnt, fullfile(d.paperFigs, 'Fig6_rf_unit_counts.csv'));   % selection counts
writetable(U, fullfile(d.paperFigs, 'Fig6_rf_units.csv'));        % per-unit table (supplement)

%% Split-half reliability of the centre (odd vs even repetitions)
rel = table();
for k = 1:2
    a = U(U.stim == stims(k) & ~isnan(U.rfXodd) & ~isnan(U.rfXeven), :);   % units with both half centres
    nullD = nan(height(a), 1);                                    % distance to another unit's even centre (same recording)
    for i = 1:height(a)
        o = find(a.exp == a.exp(i) & (1:height(a))' ~= i);        % other units of the recording
        if ~isempty(o), j = o(randi(numel(o))); nullD(i) = hypot(a.rfXodd(i) - a.rfXeven(j), a.rfYodd(i) - a.rfYeven(j)); end
    end
    rel = [rel; table(stimLab(k), height(a), corr(a.rfXodd, a.rfXeven, 'Type', 'Spearman'), corr(a.rfYodd, a.rfYeven, 'Type', 'Spearman'), ...
        median(a.halfDist), median(nullD, 'omitnan'), 'VariableNames', {'stim','n','rhoX_oddEven','rhoY_oddEven','medHalfDist','medOtherUnitDist'})];   %#ok<AGROW>
end
disp(rel); writetable(rel, fullfile(d.paperFigs, 'Fig6_rf_reliability.csv'));   % reliability table

%% (a) Within-recording tests
W = table();
for k = 1:2
    a = U(U.stim == stims(k), :);
    for c = 1:2
        for q = 1:4
            row = struct('stim', stimLab(k), 'name', stimLab(k) + ": " + rfLab(c) + " vs " + posLab(q), 'rho', NaN, 'ciLo', NaN, 'ciHi', NaN, 'p', NaN, 'n', NaN, 'nIns', NaN, 'nAnimals', NaN);
            ok = ~isnan(a.(posVar(q)));                           % units with a position
            try
                Rt = depthCorrTest(a.(posVar(q))(ok), a.(rfVar(c))(ok), a.exp(ok), a.animal(ok));   % within-recording rank correlation
                row.rho = Rt.rho; row.ciLo = Rt.ciLo; row.ciHi = Rt.ciHi; row.p = Rt.p; row.n = Rt.n; row.nIns = Rt.nIns; row.nAnimals = Rt.nAnimals;
            catch ME
                if ~contains(ME.message, 'fewer than 2 usable insertions'), rethrow(ME); end   % only "too few data" is tolerated
                warning('Fig6RF:tooFew', '%s: too few units per recording.', row.name);   % explicit
            end
            W = [W; struct2table(row)]; %#ok<AGROW>
        end
    end
end
okW = ~isnan(W.p); W.qBH = nan(height(W), 1); W.qBH(okW) = bhAdjust(W.p(okW));   % BH within this family
disp(W); writetable(W, fullfile(d.paperFigs, 'Fig6_rf_position_tests.csv'));

%% (b) Between recordings, within animal (recording medians)
nPerm = 10000; B = table(); Bpa = table();                        % tests; per-animal rho
for k = 1:2
    a = U(U.stim == stims(k), :);
    [g, ex] = findgroups(a.exp);                                  % recordings
    nU = splitapply(@numel, a.rfX, g);                            % units per recording
    anOf = splitapply(@(s) s(1), a.animal, g);                    % animal per recording
    med = @(v) splitapply(@(x) median(x, 'omitnan'), v, g);       % recording median
    keepR = nU >= 3;                                              % recordings with >= 3 units
    for c = 1:2
        rfM = med(a.(rfVar(c)));
        for q = 1:4
            posM = med(a.(posVar(q)));
            okR = keepR & ~isnan(posM);                           % usable recordings
            ans_ = unique(anOf(okR)); ans_ = ans_(arrayfun(@(z) sum(okR & anOf == z) >= 4, ans_));   % animals with >= 4 recordings
            rhoA = nan(numel(ans_), 1); idx = cell(numel(ans_), 1);
            for z = 1:numel(ans_)
                idx{z} = find(okR & anOf == ans_(z));             % this animal's recordings
                rhoA(z) = corr(posM(idx{z}), rfM(idx{z}), 'Type', 'Spearman');   % per-animal rank correlation
                Bpa = [Bpa; table(stimLab(k), rfLab(c), posLab(q), ans_(z), numel(idx{z}), rhoA(z), 'VariableNames', {'stim','rf','pos','animal','nRec','rho'})];   %#ok<AGROW>
            end
            stat = mean(rhoA);                                    % mean over animals
            nullS = nan(nPerm, 1);
            for b = 1:nPerm                                       % permute RF medians among each animal's recordings
                rr = zeros(numel(ans_), 1);
                for z = 1:numel(ans_), ii = idx{z}; rr(z) = corr(posM(ii), rfM(ii(randperm(numel(ii)))), 'Type', 'Spearman'); end
                nullS(b) = mean(rr);
            end
            pB = NaN; if ~isempty(ans_), pB = (1 + sum(abs(nullS) >= abs(stat))) / (nPerm + 1); end   % two-tailed permutation p
            B = [B; table(stimLab(k), stimLab(k) + ": " + rfLab(c) + " vs " + posLab(q), stat, pB, numel(ans_), sum(okR & ismember(anOf, ans_)), ...
                'VariableNames', {'stim','name','rho','p','nAnimals','nRec'})];   %#ok<AGROW>
        end
    end
end
okB = ~isnan(B.p); B.qBH = nan(height(B), 1); B.qBH(okB) = bhAdjust(B.p(okB));   % BH within this family
disp(B); writetable(B, fullfile(d.paperFigs, 'Fig6_rf_between_recordings.csv')); writetable(Bpa, fullfile(d.paperFigs, 'Fig6_rf_between_per_animal.csv'));

%% (c) Share of RF-centre variance between recordings (within animal)
V = table();
for k = 1:2
    a = U(U.stim == stims(k), :);
    obs = betweenShare(a.rfX, a.rfY, a.exp, a.animal);            % observed share
    nullV = nan(2000, 1);
    for b = 1:2000                                                % recording labels permuted among units of the same animal
        e = a.exp;
        for z = unique(a.animal)', ii = find(a.animal == z); e(ii) = e(ii(randperm(numel(ii)))); end
        nullV(b) = betweenShare(a.rfX, a.rfY, e, a.animal);
    end
    V = [V; table(stimLab(k), height(a), obs, median(nullV), (1 + sum(nullV >= obs)) / 2001, 'VariableNames', {'stim','n','shareBetween','nullMedian','p'})];   %#ok<AGROW>
end
disp(V); writetable(V, fullfile(d.paperFigs, 'Fig6_rf_variance_share.csv'));

%% Null calibration of test (a): depth shuffled within recordings, 200 runs (expect ~5% at 0.05)
a = U(U.stim == "MB" & ~isnan(U.depthUm), :); pNull = nan(200, 1);
for b = 1:200
    dP = a.depthUm;
    for e = unique(a.exp)', ii = find(a.exp == e); dP(ii) = dP(ii(randperm(numel(ii)))); end   % break any depth-RF relation
    Rt = depthCorrTest(dP, a.rfX, a.exp, a.animal, nPerm=1000, nBoot=10);   % p only (CI not needed)
    pNull(b) = Rt.p;
end
fprintf('Calibration (MB RF x vs shuffled depth): %d/200 p < 0.05.\n', sum(pNull < 0.05));

%% Panel 1: RF centres on the stimulus grid, coloured by depth, per animal
fig = figure('Position', [100 100 1500 760]); tl = tiledlayout(2, numel(anAll), 'TileSpacing', 'compact');
for k = 1:2
    for z = 1:numel(anAll)
        nexttile(tl); a = U(U.stim == stims(k) & U.animal == anAll(z), :);
        scatter(a.rfX + 0.15 * randn(height(a), 1), a.rfY + 0.15 * randn(height(a), 1), 14, a.depthUm / 1000, 'filled', 'MarkerFaceAlpha', 0.7);   % jitter: centres sit on a 1/8-cell lattice
        set(gca, 'YDir', 'reverse'); axis equal; xlim([0.5 9.5]); ylim([0.5 9.5]); box on;   % row 1 at the top, as the RF maps
        colormap(gca, turbo); clim([0 3]);                        % same depth scale everywhere
        xlabel('RF x (grid cell)'); ylabel('RF y (grid cell)');
        title(sprintf('%s %s (n=%d)', stimLab(k), anAll(z), height(a)));
    end
end
cb = colorbar(nexttile(tl, numel(anAll))); cb.Label.String = 'Atlas depth (mm)';
title(tl, 'RF centre of responsive, non-stripe units (9x9 stimulus grid)');
exportgraphics(fig, fullfile(d.paperFigs, 'sfig6_rf_centres_by_depth.jpg'), 'Resolution', 300);   % supplementary since 2026-11-25 (user)

%% Panel 2: forest of the within- and between-recording tests
txtW = compose('p = %.3g, q = %.2f (n=%d, %d rec, %d an)', W.p, W.qBH, W.n, W.nIns, W.nAnimals);
txtB = compose('p = %.3g, q = %.2f (%d rec, %d an)', B.p, B.qBH, B.nRec, B.nAnimals);
F = [table(W.name, W.rho, W.ciLo, W.ciHi, string(txtW), "Within recording: " + W.stim, 'VariableNames', {'label','est','lo','hi','txt','group'}); ...
     table(B.name, B.rho, nan(height(B), 1), nan(height(B), 1), string(txtB), "Between recordings (medians, within animal): " + B.stim, 'VariableNames', {'label','est','lo','hi','txt','group'})];
F.label = strtrim(extractAfter(F.label, ":"));                    % stimulus is in the group header
fig = figure('Position', [100 100 950 1100]); ax = axes(fig);
plotTestForest(ax, F, xlim=[-1 1], xlabel='Rank correlation of RF centre with position (within: \rho_w [95% CI]; between: mean per-animal \rho)', fontSize=6.5);
title(ax, 'RF location vs atlas position (axes are not AP/ML/DV)');
exportgraphics(fig, fullfile(d.paperFigs, [paperFigPrefix() 'rf_position_forest.jpg']), 'Resolution', 300);

%% Panel 3: recording medians per animal, coloured by median depth, labelled with the recording number
fig = figure('Position', [100 100 1500 760]); tl = tiledlayout(2, numel(anAll), 'TileSpacing', 'compact');
for k = 1:2
    for z = 1:numel(anAll)
        nexttile(tl); hold on; a = U(U.stim == stims(k) & U.animal == anAll(z), :);
        [g, ex] = findgroups(a.exp); nU = splitapply(@numel, a.rfX, g);   % recordings and their units
        mx = splitapply(@median, a.rfX, g); my = splitapply(@median, a.rfY, g); md = splitapply(@(v) median(v, 'omitnan'), a.depthUm, g);
        k3 = nU >= 3;                                             % recordings used in test (b)
        scatter(mx(k3), my(k3), 20 + 8 * nU(k3), md(k3) / 1000, 'filled', 'MarkerEdgeColor', 'k');   % size = units
        text(mx(k3) + 0.2, my(k3), string(ex(k3)), 'FontSize', 6);  % recording number
        set(gca, 'YDir', 'reverse'); axis equal; xlim([0.5 9.5]); ylim([0.5 9.5]); box on; colormap(gca, turbo); clim([0 3]);
        xlabel('Median RF x (grid cell)'); ylabel('Median RF y (grid cell)');
        title(sprintf('%s %s (%d rec)', stimLab(k), anAll(z), sum(k3)));
    end
end
cb = colorbar(nexttile(tl, numel(anAll))); cb.Label.String = 'Median atlas depth (mm)';
title(tl, 'Recording-median RF centre (recordings with >= 3 units; dot size = units)');
exportgraphics(fig, fullfile(d.paperFigs, 'sfig6_rf_recording_medians.jpg'), 'Resolution', 300);   % supplementary since 2026-11-25 (user)

%% Panel 5: RF centre vs depth and atlas x, y, z, centred within each recording (what test (a) ranks)
% One dot per unit: RF coordinate minus its recording's median against position minus the recording's median,
% so differences between recordings (shared RF region, different penetrations) are removed, as in the
% within-recording test. Titles quote test (a) (Fig6_rf_position_tests.csv: rho_w [95% CI], p, BH q); no new test.
% MB = main figure, SB = supplementary (SB centres are unreliable: split-half rho in Fig6_rf_reliability.csv).
for k = 1:2
    fig = figure('Position', [100 100 1300 600]); tl = tiledlayout(2, 4, 'TileSpacing', 'compact');
    a = U(U.stim == stims(k), :); [~, ai] = ismember(a.animal, anAll);   % units of this stimulus, animal colours
    for c = 1:2
        [gR, ~] = findgroups(a.exp);                              % recording of each unit
        medRF = splitapply(@median, a.(rfVar(c)), gR);            % recording median RF coordinate
        rfC = a.(rfVar(c)) - medRF(gR);                           % RF relative to its recording (grid cells)
        for q = 1:4
            ax = nexttile(tl); hold(ax, 'on');
            pos = a.(posVar(q)); ok = ~isnan(pos);                % units with this position
            medP = splitapply(@(v) median(v, 'omitnan'), pos, gR);   % recording median position
            posC = (pos - medP(gR)) / 1000;                       % position relative to its recording (mm)
            scatter(ax, posC(ok), rfC(ok), 12, cmap(ai(ok), :), 'filled', 'MarkerFaceAlpha', 0.6);
            xline(ax, 0, 'k:'); yline(ax, 0, 'k:');               % recording medians
            xlabel(ax, posLab(q) + " - recording median (mm)"); ylabel(ax, rfLab(c) + " - recording median (cells)");
            row = W(W.name == stimLab(k) + ": " + rfLab(c) + " vs " + posLab(q), :);   % test (a) of these units
            assert(height(row) == 1, 'Fig6_RFPosition: test row missing for %s.', rfLab(c) + " vs " + posLab(q));   % hard check
            if ~isnan(row.rho)
                title(ax, sprintf('\\rho_w = %.2f [%.2f, %.2f]', row.rho, row.ciLo, row.ciHi), 'FontWeight', 'normal', 'FontSize', 8);
                subtitle(ax, sprintf('p = %.3g, q = %.2f (n=%d)', row.p, row.qBH, row.n), 'FontSize', 7);
            else
                title(ax, 'too few units', 'FontWeight', 'normal', 'FontSize', 8);
            end
        end
    end
    title(tl, sprintf('%s: RF centre vs depth and atlas position, within recordings (atlas axes are not AP/ML/DV)', stimLab(k)));
    animalLegend(nexttile(tl, 4), anAll, cmap);                   % legend in the top-right tile
    fn = 'fig6_rf_vs_atlas_MB.jpg'; if stims(k) == "RG", fn = 'sfig6_rf_vs_atlas_SB.jpg'; end   % MB main, SB supplementary (user 2026-11-25)
    exportgraphics(fig, fullfile(d.paperFigs, fn), 'Resolution', 300);
end

%% Panel 4 (check): MB vs SB centre of units in both sets (do the two grids share orientation?)
J = innerjoin(U(U.stim == "MB", {'exp','phyID','animal','rfX','rfY'}), U(U.stim == "RG", {'exp','phyID','rfX','rfY'}), 'Keys', {'exp','phyID'});   % pair by key
fig = figure('Position', [100 100 800 380]); tl = tiledlayout(1, 2, 'TileSpacing', 'compact');
[~, ai] = ismember(J.animal, anAll);
for c = 1:2
    nexttile(tl); hold on;
    scatter(J.(rfVar(c) + "_left"), J.(rfVar(c) + "_right"), 18, cmap(ai, :), 'filled', 'MarkerFaceAlpha', 0.7); plot([1 9], [1 9], 'k:');
    axis square; xlim([0.5 9.5]); ylim([0.5 9.5]); xlabel("MB " + rfLab(c) + " (grid cell)"); ylabel("SB " + rfLab(c) + " (grid cell)");
    title(sprintf('n=%d, Spearman \\rho = %.2f', height(J), corr(J.(rfVar(c) + "_left"), J.(rfVar(c) + "_right"), 'Type', 'Spearman')));
end
exportgraphics(fig, fullfile(d.paperFigs, [paperFigPrefix() 'rf_MB_vs_SB_centre.jpg']), 'Resolution', 300);

%% (d) Pair distances (2026-11-27, user): are units that are close in the brain also close on the screen? (MB)
% Orientation-free retinotopy test inside recordings. For every pair of units of one recording: brain distance
% (3D atlas position, um) and RF distance (between the two RF centres, grid cells). Statistic: Spearman rho of the
% two distances per recording, averaged over recordings with >= 4 units. Pairs on the same Kilosort channel are
% left out (possible duplicate units). All units of a recording share one eye position, so eye position cannot
% create this effect. p: atlas positions shuffled among the units of each recording (exact permutation test);
% 95% CI: bootstrap of recordings within animals (animal -> recording); leave-one-animal-out; cross-check with
% probe-geometry distance (Kilosort channel_positions), which is exact within a recording.
% (Test and panel: rfPairDistanceTest / plotRFPairDistance, shared with SFig6_RFPairDistance.m for all animals.)
L6 = load(fullfile(d.paperFigs, 'Fig6_atlas_units.mat'), 'D');    % per-unit atlas table (has the Kilosort channel)
P = U(U.stim == "MB", {'exp','phyID','animal','atlasX_um','atlasY_um','atlasZ_um','depthUm','rfX','rfY'});   % slide-65 MB units
nP = height(P);                                                   % units before the join
P = innerjoin(P, L6.D(:, {'exp','phyID','chKS','shank'}), 'Keys', {'exp','phyID'});   % channel and shank, by key
assert(height(P) == nP, 'Fig6_RFPosition (d): %d MB units have no atlas-table row.', nP - height(P));   % no silent drop
noPos = isnan(P.atlasX_um) | isnan(P.atlasY_um) | isnan(P.atlasZ_um);   % units outside the scan mask
if any(noPos), warning('Fig6RF:noAtlasPos', '(d): %d MB units without an atlas position are left out.', sum(noPos)); end
P = P(~noPos, :);                                                 % analysed units
P.probeX = nan(height(P), 1); P.probeY = nan(height(P), 1);       % probe-geometry position (um)
for ex = unique(P.exp)'                                           % channel positions of each recording's sorting
    o = linearlyMovingBallAnalysis(loadNPclassFromTable(ex));      % MB object (gives the sorting folder)
    pos = readNPY(fullfile(o.spikeSortingFolder, 'channel_positions.npy'));   % [nChannels x 2] Kilosort x, y (um)
    ii = find(P.exp == ex);                                       % this recording's units
    assert(all(P.chKS(ii) >= 0 & P.chKS(ii) < size(pos, 1)), 'Fig6_RFPosition (d): exp %d channel outside channel_positions.', ex);
    P.probeX(ii) = pos(P.chKS(ii) + 1, 1); P.probeY(ii) = pos(P.chKS(ii) + 1, 2);   % chKS is 0-based
end
posSets = struct('name', {"atlas", "probe"}, 'cols', {["atlasX_um" "atlasY_um" "atlasZ_um"], ["probeX" "probeY"]});   % main, cross-check
res = rfPairDistanceTest(P, posSets);                             % within-recording pair test, LOAO, calibration
DT = res.tests; disp(DT); writetable(DT, fullfile(d.paperFigs, 'Fig6_rf_pairdist.csv'));   % tests
writetable(res.perRecording, fullfile(d.paperFigs, 'Fig6_rf_pairdist_perRecording.csv'));   % rho per recording
R2 = res.recs; nR = numel(R2); obsA = res.obs;                    % for the illustration below
fig = plotRFPairDistance(res, anAll, cmap, 'Distance between the two units in the brain (atlas, \mum)', ...
    'Are units that are close in the brain also close on the screen? (moving ball, scanned animals)');
exportgraphics(fig, fullfile(d.paperFigs, [paperFigPrefix() 'rf_pairdist.jpg']), 'Resolution', 300);

% Illustration: RF centres of the recordings with the most units, colour = depth, marker = shank
[~, o] = sort([R2.nU], 'descend'); show = o(1:min(6, nR));        % largest recordings
fig = figure('Position', [100 100 1200 640]); tl = tiledlayout(2, 3, 'TileSpacing', 'compact');
mk = 'os^d';                                                      % one marker per shank (0-3)
for r = show
    ax = nexttile(tl); hold(ax, 'on'); a = P(P.exp == R2(r).exp, :);
    for sh = unique(a.shank)'
        k = a.shank == sh;                                        % units of this shank
        scatter(ax, a.rfX(k) + 0.12 * randn(sum(k), 1), a.rfY(k) + 0.12 * randn(sum(k), 1), 30, a.depthUm(k) / 1000, mk(sh + 1), 'filled', ...
            'MarkerEdgeColor', 'k', 'DisplayName', sprintf('shank %d', sh));   % jitter: centres sit on a 1/8-cell lattice
    end
    set(ax, 'YDir', 'reverse'); axis(ax, 'equal'); xlim(ax, [0.5 9.5]); ylim(ax, [0.5 9.5]); box(ax, 'on');   % row 1 at the top
    colormap(ax, turbo); clim(ax, [0 3]); legend(ax, 'Location', 'eastoutside', 'FontSize', 6, 'Box', 'off');
    title(ax, sprintf('rec %d (%s), %d units, \\rho = %.2f', R2(r).exp, R2(r).animal, R2(r).nU, obsA(r)));
end
cb = colorbar(ax); cb.Label.String = 'Atlas depth (mm)';
title(tl, 'RF centres (moving ball) coloured by depth, marker = shank');
exportgraphics(fig, fullfile(d.paperFigs, [paperFigPrefix() 'rf_by_shank.jpg']), 'Resolution', 300);

%% Local functions
function animalLegend(ax, anAll, cmap)
% Animal colour legend on axes ax (dummy markers, so data handles need no names), as in Fig6_Depth.m.
hold(ax, 'on');
h = gobjects(numel(anAll), 1);                                    % one handle per animal
for k = 1:numel(anAll)
    h(k) = plot(ax, NaN, NaN, 'o', 'MarkerFaceColor', cmap(k, :), 'MarkerEdgeColor', 'none', ...
        'DisplayName', anAll(k));                                 % invisible marker carrying the colour
end
legend(ax, h, 'Location', 'eastoutside', 'FontSize', 7, 'Box', 'off');   % legend outside the data
end

function s = betweenShare(x, y, rec, animal)
% Share of the 2D RF-centre variance (after removing each animal's mean) that lies between recordings.
x = x - groupMean(x, animal); y = y - groupMean(y, animal);      % centre within animal
mx = groupMean(x, rec); my = groupMean(y, rec);                   % recording means
s = sum(mx .^ 2 + my .^ 2) / sum(x .^ 2 + y .^ 2);                % between / total sum of squares
end

function m = groupMean(v, g)
% Mean of v within each group, returned per row.
[gi, ~] = findgroups(g); mu = splitapply(@mean, v, gi); m = mu(gi);
end

function q = bhAdjust(p)
% Benjamini-Hochberg adjusted p-values.
[ps, o] = sort(p(:)); m = numel(ps);
qs = min(1, cummin(ps .* m ./ (1:m)', 'reverse'));               % step-up adjustment
q = zeros(m, 1); q(o) = qs;
end
