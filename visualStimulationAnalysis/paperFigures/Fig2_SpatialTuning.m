%% FIGURE 2 — Spatial tuning of moving-ball (MB) vs static-ball (SB, rect grid) responses
% Units: responsive (permutation p < 0.05) AND present in both the MB and SB blocks, read
% from the Figure 1 statistics caches (run Fig1_MBvsRG.m first). MB uses the figure speed
% (mbSpeedIndex, 500 px/s), as in Figure 1.
% Index: L_amplitude_diff on 9x9 grid maps of the receptive field, split half
% (MB preferred direction chosen on odd repetitions and the index measured on
% even, and vice versa; SB averaged over the same halves).
% Stripes: anisotropy on the 9x9 stimulus grid vs a pixel-permutation null; MB
% takes the max over directions in the observed score and in every surrogate.
% Stripe baseline: the same pipeline on non-responsive units (p > 0.5, unitSet
% "nonResponsive"); % stripe in responsive vs baseline units is shown with CIs only.
% Group comparisons in analyzeStripeNeurons that select on the same RFs are
% descriptive (CIs only, no p-value).
% Run the cells in order; rasters must be drawn in an interactive session.

d    = figureDesign();                                            % shared design (recordings, output folder)
paperFigPrefix('fig2');                                           % saved panels are named fig2_<panel>
exps = intersect(d.exps, [40:43, 49:54, 64:66, 68:85, 87:97]);    % MB with 9 parallel trajectories (full 9x9 coverage):
                                                                  % excludes 1, 8 (single trajectory, 8 directions, SB 4x4);
                                                                  % 84, 88, 96 use their second (9x9) MB session
                                                                  % (linearlyMovingBallAnalysis picks it by default)
tuneArgs = {'indexType', "L_amplitude_diff", 'topPercent', 5, 'useRF', true, 'prefDir', true, ...
    'onOff', 1, 'sizeIdx', 1, 'lumValue', 255, 'unionResponsive', false, 'allResponsive', true, ...
    'splitHalf', true, 'stripeMBRatioThr', d.stripeMBRatioThr};   % index design (shared by both calls); white only, as Figure 1;
                                                                  % MB stripes with the empirical threshold (2026-11-29, user)

%% Receptive fields on each half of the repetitions (slow: run once, cached per recording)
% Computes and caches ...-odd/-even RF files (and speed 2 where a unit's Figure-1
% speed is 2). SpatialTuningIndex would do this on demand; this cell only makes
% the long computation explicit and resumable.
for ex = exps
    NP = loadNPclassFromTable(ex);                                % recording
    for half = ["all", "odd", "even"]
        rectGridAnalysis(NP).CalculateReceptiveFields(AllResponsiveNeurons=false, trialHalf=half);   % SB maps
        mb = linearlyMovingBallAnalysis(NP);                      % MB analysis object
        assert(numel(unique(mb.VST.offsets)) == 9, ...            % Figure 2 needs the full 9x9 trajectory coverage
            'Fig2: recording %d has %d MB trajectories, not 9.', ex, numel(unique(mb.VST.offsets)));
        for sp = 1:numel(unique(mb.VST.speed))                    % every recorded speed
            mb.CalculateReceptiveFields(AllResponsiveNeurons=false, trialHalf=half, speed=sp);       % MB maps
        end
    end
end

%% Spatial tuning index and stripe detection (swarm MB vs SB, hierarchical bootstrap)
stripeEx = [81 256];                                              % stripe example (rule in the example cell) whose maps are saved for the detection figure
results = SpatialTuningIndex(exps, tuneArgs{:}, overwrite=true, PaperFig=true, ...
    plotRFs=false, plotRFunion=false, detectStripe=true, testStripeDetection=false, ...
    stripeExampleKeys=stripeEx, stripeExampleDir=d.paperFigs);    % cache name does not encode every param: always overwrite

%% Paired locality score: units responsive AND present for both MB and SB, MB - SB per unit
pairedArgs = tuneArgs; pairedArgs{find(strcmp(pairedArgs(1:2:end), 'allResponsive')) * 2} = false;   % intersection mode
resPaired = SpatialTuningIndex(exps, pairedArgs{:}, overwrite=true, PaperFig=true, ...
    plotRFs=false, plotRFunion=false, detectStripe=true, testStripeDetection=false);   % paired hierarchical bootstrap of MB - SB

%% Paired MB - SB result: effect, 95% CI, p, n, animals (CSV)
% Reads the stats struct the paired call above saved (blocks{1,2}.diffs) and checks it
% against the paired cache, so a stale struct cannot be reported.
argVal = @(name) pairedArgs{find(strcmp(pairedArgs(1:2:end), name)) * 2};   % value of one name-value argument
pairName = sprintf('SpatialTuningIndex-%s-linearlyMovingBall-rectGrid-RF1-prefDir1-allResp0-tp-%d', ...
    argVal('indexType'), argVal('topPercent'));                   % statsName SpatialTuningIndex builds in paired mode
P = load(fullfile(d.paperFigs, [pairName '_statsStruct.mat']));    % saveStatsStruct output
assert(iscell(P.blocks) && numel(P.blocks) == 3 && isfield(P.blocks{1,2}, 'diffs'), ...
    'Fig2: %s has no paired-difference block.', pairName);       % expected {title, stats, unit} layout
D = P.blocks{1,2}.diffs;                                          % one row: MB - SB per unit
assert(height(D) == 1 && D.group == "MB-SB", 'Fig2: expected one MB-SB difference row.');   % paired mode only
if exist('resPaired', 'var') && isfield(resPaired, 'ps')          % paired call ran in this session
    assert(abs(resPaired.ps - D.p) < 1e-12, 'Fig2: stats struct p (%.4f) differs from resPaired.ps (%.4f).', D.p, resPaired.ps);   % same run
end
Tp = SpatialTuningIndex(exps, pairedArgs{:}, overwrite=false, plot=false, ...
    plotRFs=false, plotRFunion=false, detectStripe=true);         % paired cache (loads; a recompute matches the cell above)
Tp = Tp.tbl(Tp.tbl.onOff == 1 & Tp.tbl.sizeIdx == 1 & Tp.tbl.lumValue == 255, :);   % plotted condition (white)
J  = innerjoin(Tp(Tp.stimulus == "linearlyMovingBall", {'experimentNum','phyID','animal'}), ...
    Tp(Tp.stimulus == "rectGrid", {'experimentNum','phyID'}), 'Keys', {'experimentNum','phyID'});   % pair by key, not row
assert(height(J) == D.n, 'Fig2: paired cache has %d MB-SB units, stats struct has %d (stale struct).', height(J), D.n);   % same unit set
pairAnimals = unique(string(J.animal));                           % contributing animals
assert(numel(pairAnimals) == D.nAnimals, 'Fig2: animal count differs between cache and stats struct.');   % same animals
pairTbl = table(string(argVal('indexType')), D.n, D.nAnimals, D.nInsertions, strjoin(pairAnimals, ';'), ...
    D.mean, D.ciLo, D.ciHi, D.p, D.effect, D.effectLo, D.effectHi, D.propPos, D.propPosLo, D.propPosHi, string(P.savedOn), ...
    'VariableNames', {'index','nUnits','nAnimals','nInsertions','animals','meanDiff_MBminusSB','ciLo95','ciHi95', ...
    'pOneTailed_MBgtSB','cohenDz','cohenDzLo','cohenDzHi','propMBgtSB','propLo','propHi','statsSavedOn'});   % one row
disp(pairTbl);                                                    % p is one-tailed P(boot <= 0); the CI is two-sided 95%
writetable(pairTbl, fullfile(d.paperFigs, 'Fig2_paired_MBminusSB_locality.csv'));   % supplementary numbers

%% Leave-one-animal-out: paired MB - SB index (units responsive to both; supervisor feedback 2026-11-28)
% The same per-unit differences as the paired panel; each run drops one animal and bootstraps again
% (hierBootMatchFreq, animal -> insertion -> unit, 10000 replicates). One-tailed p = P(boot <= 0), the
% panel's convention. The "all animals" row is checked against the panel and takes its CI and p (the
% panel's own run), so the forest and the panel print the same numbers. With 5 animals the bootstrap
% p cannot fall below ~0.008 if one animal goes the other way (p floor, CLAUDE.md).
idxName = char(argVal('indexType'));                              % index column (L_amplitude_diff)
Kmb = Tp(Tp.stimulus == "linearlyMovingBall", {'experimentNum', 'phyID', 'animal', idxName});   % MB index per unit
Ksb = Tp(Tp.stimulus == "rectGrid", {'experimentNum', 'phyID', idxName});                      % SB index per unit
Kmb = renamevars(Kmb, idxName, 'idxMB'); Ksb = renamevars(Ksb, idxName, 'idxSB');             % unambiguous names before the join
Jd  = innerjoin(Kmb, Ksb, 'Keys', {'experimentNum', 'phyID'});   % pair by key, never by row position
assert(height(Jd) == D.n, 'Fig2: %d paired units for the LOAO, the panel has %d.', height(Jd), D.n);   % same unit set
dIdx = Jd.idxMB - Jd.idxSB;                                       % per-unit MB - SB index
assert(~any(isnan(dIdx)), 'Fig2: NaN paired differences (drop rule needed, never silent).');   % fail loudly
assert(abs(mean(dIdx) - D.mean) < 1e-9, 'Fig2: paired mean %.6f differs from the panel mean %.6f.', mean(dIdx), D.mean);   % same numbers
anP = string(Jd.animal);                                          % animal of each paired unit
insP = str2double(string(Jd.experimentNum));                      % recording number = globally unique insertion ID
animalsP = unique(anP);                                           % contributing animals (5)
rng(0);                                                           % reproducible bootstrap
lp = table();                                                     % one row per run
for k = 0:numel(animalsP)
    keep = true(height(Jd), 1); name = "none";                    % k = 0: all animals
    if k > 0, keep = anP ~= animalsP(k); name = animalsP(k); end  % drop one animal
    b = hierBootMatchFreq(dIdx(keep), 10000, findgroups(anP(keep)), insP(keep));   % (data, nrep, ANIMAL, INSERTION)
    lp = [lp; table(name, sum(keep), numel(unique(anP(keep))), numel(unique(insP(keep))), mean(dIdx(keep)), ...
        prctile(b, 2.5), prctile(b, 97.5), mean(b <= 0), "loao", 'VariableNames', ...
        {'leftOut', 'nUnits', 'nAnimals', 'nInsertions', 'meanDiff', 'ciLo95', 'ciHi95', 'pOneTailed', 'source'})];   %#ok<AGROW>
end
lp(1, {'ciLo95', 'ciHi95', 'pOneTailed', 'source'}) = {D.ciLo, D.ciHi, D.p, "panel"};   % all animals: the panel's run
disp(lp);
writetable(lp, fullfile(d.paperFigs, 'LeaveOneAnimalOut_Fig2_paired.csv'));   % read by LOAOForests

%% Stripe RFs: responsive units vs non-responsive baseline (descriptive, CIs only)
% Baseline = units present in the block with p > 0.5 for that stimulus (unitSet
% "nonResponsive"); same white-only maps, split half, per-unit speed, stripe settings
% and 1000 surrogates as the responsive set. Point = observed fraction of units with
% a stripe RF; 95% CI = hierarchical bootstrap of the 0/1 stripe flag (animal, insertion).
resResp = SpatialTuningIndex(exps, tuneArgs{:}, overwrite=false, plot=false, ...
    plotRFs=false, plotRFunion=false, detectStripe=true, testStripeDetection=false);   % responsive cache written two cells up
resBase = SpatialTuningIndex(exps, tuneArgs{:}, unitSet="nonResponsive", overwrite=true, plot=false, ...
    plotRFs=false, plotRFunion=false, detectStripe=true, testStripeDetection=false);   % baseline ('_nonResp' cache; slow)
% MB stripe calibration (2026-11-29, user: empirical threshold): the pixel shuffle is too lenient for the smooth MB maps
% (14% of non-responsive units passed its score test). The threshold in figureDesign is the 95th percentile of the
% non-responsive units' score / own shuffle threshold, so 5% of them pass the score test; re-derived here and asserted.
bMB = resBase.tbl(resBase.tbl.stimulus == "linearlyMovingBall" & resBase.tbl.onOff == 1 & resBase.tbl.sizeIdx == 1 & resBase.tbl.lumValue == 255, :);
ratioBase = bMB.stripeBestScore ./ bMB.stripeNullThr;              % non-responsive MB units, ratio to their own threshold
assert(abs(prctile(ratioBase, 95) - d.stripeMBRatioThr) < 1e-6, ...
    'Fig2: MB stripe threshold %.10f from the non-responsive units differs from figureDesign (%.10f): update figureDesign.', ...
    prctile(ratioBase, 95), d.stripeMBRatioThr);                   % threshold belongs to these data
fprintf('MB stripe threshold %.4f x shuffle threshold: %d of %d non-responsive units pass the score test (pixel test alone: %d)\n', ...
    d.stripeMBRatioThr, sum(ratioBase > d.stripeMBRatioThr), numel(ratioBase), sum(ratioBase > 1));   % calibration check
stimLong  = ["linearlyMovingBall", "rectGrid"];                   % stimulus labels in the tables
stimShort = ["MB", "SB"];                                         % labels in the figure
setTbl    = {resResp.tbl, resBase.tbl};                           % responsive, baseline
setName   = ["responsive", "nonResponsive"];                      % unit-set labels
rng(0);                                                           % reproducible bootstrap
sfr = table();                                                    % one row per stimulus x unit set
for s = 1:2
    keysSet = cell(1, 2);                                         % (experiment, phyID) keys per set, for the disjointness check
    for k = 1:2
        t = setTbl{k};                                            % this unit set
        t = t(t.stimulus == stimLong(s) & t.onOff == 1 & t.sizeIdx == 1 & t.lumValue == 255, :);   % plotted condition (white)
        assert(height(unique(t(:, {'experimentNum','phyID'}))) == height(t), ...
            'Fig2: duplicate units in the %s %s table.', setName(k), stimShort(s));   % one row per unit
        assert(any(t.stripeBestPval < 1), 'Fig2: %s %s table has no stripe test results (cache without detectStripe).', ...
            setName(k), stimShort(s));                            % a detection run gives p < 1 for some unit
        keysSet{k} = t(:, {'experimentNum','phyID'});             % unit keys
        ins = str2double(string(t.experimentNum));                % insertion = recording number (globally unique)
        an  = findgroups(string(t.animal));                       % animal codes
        b   = hierBootMatchFreq(double(t.isStripe), 10000, an, ins);   % (data, nrep, ANIMAL, INSERTION)
        sfr = [sfr; table(stimShort(s), setName(k), height(t), sum(t.isStripe), numel(unique(an)), numel(unique(ins)), ...
            mean(t.isStripe), prctile(b, 2.5), prctile(b, 97.5), sum(t.isStripe & ins == 81), ...
            'VariableNames', {'stim','unitSet','nUnits','nStripe','nAnimals','nInsertions','fracStripe','ciLo95','ciHi95','nStripeRec81'})];   %#ok<AGROW>
    end
    nOverlap = height(innerjoin(keysSet{1}, keysSet{2}));         % units in both sets
    assert(nOverlap == 0, 'Fig2: %d %s units are in both the responsive and baseline sets.', nOverlap, stimShort(s));   % p < 0.05 vs p > 0.5
end
disp(sfr);
writetable(sfr, fullfile(d.paperFigs, 'Fig2_stripe_fraction_vs_baseline.csv'));   % supplementary numbers

fig = figure('Units', 'centimeters', 'Position', [5 5 7 6]); hold on;   % new panel
barCol = [0.25 0.25 0.25; 0.75 0.75 0.75];                        % responsive dark, baseline light
hBar   = gobjects(1, 2);                                          % bar handles for the legend
for k = 1:2
    r  = sfr(sfr.unitSet == setName(k), :);                       % this set, MB then SB
    x  = (1:2) + (k - 1.5) * 0.36;                                % grouped bar positions
    hBar(k) = bar(x, 100 * r.fracStripe, 0.34, 'FaceColor', barCol(k, :), 'EdgeColor', 'none');   % percent stripe
    errorbar(x, 100 * r.fracStripe, 100 * (r.fracStripe - r.ciLo95), 100 * (r.ciHi95 - r.fracStripe), ...
        'k.', 'LineWidth', 1, 'CapSize', 4);                      % 95% hierarchical-bootstrap CI
    for j = 1:2
        fprintf('Stripe fraction %s %s: %d/%d units\n', char(r.stim(j)), char(r.unitSet(k)), r.nStripe(j), r.nUnits(j));   % counts go to the console, not onto the panel (2026-11-30 layout fix)
    end
end
mbR = sfr(sfr.stim == "MB" & sfr.unitSet == "responsive", :);     % responsive MB row
set(gca, 'XTick', 1:2, 'XTickLabel', stimShort, 'XLim', [0.4 2.6], 'FontSize', figStyle().axes, 'FontName', 'helvetica');   % shared axes size
ylim([0, 100 * max(sfr.ciHi95) * 1.15 + eps]);                    % small headroom above the tallest CI (legend sits outside the axes)
ylabel('Units with stripe RF (%)', 'FontSize', figStyle().label); % percentage of units in each set (shorter label, shared size)
hLeg = legend(hBar, {'Responsive', 'Non-responsive (p > 0.5)'}, 'Box', 'off', 'FontSize', figStyle().legend, 'Location', 'northoutside', 'Orientation', 'vertical');   % legend above the axes, never over bars
fprintf('MB stripes from rec 81: %d of %d\n', mbR.nStripeRec81, mbR.nStripe);   % was the panel title; console only
fig.Position(3:4) = [8 8.5];                                      % taller figure: room for the legend above and the icons below (cm)
set(gca, 'Units', 'centimeters', 'Position', [1.8 2.4 5.9 3.8]);  % fixed axes box: legend above (northoutside), tick text or icons below
drawnow;                                                          % settle the layout before icons are placed
if figStyle().stimIcons                                           % stimulus icons instead of the MB / SB tick text (off by default)
    stimIconTicks(gca, ["MB" "SB"], ticks=1:2);                   % icons under the two bar groups
end
exportgraphics(fig, fullfile(d.paperFigs, [paperFigPrefix() 'StripeFraction_vs_baseline.jpg']), 'Resolution', 300);   % fig2_ panel

%% Stripe diagonal: original (BL->TR, 20-55 deg) vs mirror (BR->TL, 125-160 deg), descriptive
% Since 2026-11-12 both diagonals count as stripes (SpatialTuningIndex stripeDiagonal="both";
% the mirror was added after the BL->TR-only results had been seen). Fraction of units whose
% stripe follows each diagonal, per stimulus and unit set; 95% CI = hierarchical bootstrap of
% the 0/1 flag (animal, insertion), as the panel above. CIs only, no p-value.
diagName  = ["BLtoTR", "BRtoTL"];                                 % stripeDiagonal values
diagLabel = ["BL\rightarrowTR (20-55\circ)", "BR\rightarrowTL (125-160\circ)"];   % legend labels
rng(0);                                                           % reproducible bootstrap
sdg = table();                                                    % one row per stimulus x unit set x diagonal
for s = 1:2
    for k = 1:2
        t = setTbl{k};                                            % this unit set
        t = t(t.stimulus == stimLong(s) & t.onOff == 1 & t.sizeIdx == 1 & t.lumValue == 255, :);   % plotted condition (white)
        assert(ismember('stripeDiagonal', t.Properties.VariableNames), ...
            'Fig2: %s table has no stripeDiagonal column (cache from before 2026-11-12): rerun SpatialTuningIndex.', setName(k));
        assert(all(t.isStripe == (t.stripeDiagonal ~= "")), 'Fig2: isStripe and stripeDiagonal disagree (%s %s).', ...
            setName(k), stimShort(s));                            % every stripe has exactly one diagonal
        ins = str2double(string(t.experimentNum));                % insertion = recording number (globally unique)
        an  = findgroups(string(t.animal));                       % animal codes
        for g = 1:2
            flag = double(t.stripeDiagonal == diagName(g));       % 1 = stripe on this diagonal
            b    = hierBootMatchFreq(flag, 10000, an, ins);       % (data, nrep, ANIMAL, INSERTION)
            sdg  = [sdg; table(stimShort(s), setName(k), diagName(g), height(t), sum(flag), mean(flag), ...
                prctile(b, 2.5), prctile(b, 97.5), 'VariableNames', ...
                {'stim','unitSet','diagonal','nUnits','nStripe','fracStripe','ciLo95','ciHi95'})];   %#ok<AGROW>
        end
    end
end
disp(sdg);
writetable(sdg, fullfile(d.paperFigs, 'Fig2_stripe_diagonal_original_vs_mirror.csv'));   % supplementary numbers

fig = figure('Units', 'centimeters', 'Position', [5 5 11 6]);     % new panel: one tile per stimulus
tiledlayout(fig, 1, 2, 'TileSpacing', 'compact');                 % MB | SB
diagCol = [0.20 0.40 0.75; 0.85 0.45 0.10];                       % original blue, mirror orange
for s = 1:2
    ax = nexttile; hold(ax, 'on');                                % this stimulus
    hB = gobjects(1, 2);                                          % bar handles for the legend
    for g = 1:2
        r = sdg(sdg.stim == stimShort(s) & sdg.diagonal == diagName(g), :);   % responsive then non-responsive
        assert(height(r) == 2 && isequal(r.unitSet', setName), 'Fig2: unexpected rows for %s %s.', stimShort(s), diagName(g));
        x = (1:2) + (g - 1.5) * 0.36;                             % grouped bar positions (unit set on x)
        hB(g) = bar(ax, x, 100 * r.fracStripe, 0.34, 'FaceColor', diagCol(g, :), 'EdgeColor', 'none');   % percent of units
        errorbar(ax, x, 100 * r.fracStripe, 100 * (r.fracStripe - r.ciLo95), 100 * (r.ciHi95 - r.fracStripe), ...
            'k.', 'LineWidth', 1, 'CapSize', 4);                  % 95% hierarchical-bootstrap CI
        for j = 1:2
            text(ax, x(j), 100 * r.ciHi95(j), sprintf('%d/%d', r.nStripe(j), r.nUnits(j)), 'HorizontalAlignment', 'center', ...
                'VerticalAlignment', 'bottom', 'FontSize', 6, 'FontName', 'helvetica');   % stripe units / units
        end
    end
    set(ax, 'XTick', 1:2, 'XTickLabel', ["Responsive", "Non-resp."], 'XLim', [0.4 2.6], 'FontSize', 8, 'FontName', 'helvetica');
    ylim(ax, [0, 100 * max(sdg.ciHi95) * 1.3 + eps]);            % same y range in both tiles, room for labels
    title(ax, stimShort(s), 'FontSize', 8);                       % stimulus
    if s == 1, ylabel(ax, 'Units with stripe RF (% of units)'); end
    if s == 1, legend(ax, hB, diagLabel, 'Box', 'off', 'FontSize', 6, 'Location', 'northeast'); end   % MB tile: top right is free of labels
end
exportgraphics(fig, fullfile(d.paperFigs, [paperFigPrefix() 'StripeDiagonal_original_vs_mirror.jpg']), 'Resolution', 300);   % fig2_ panel

%% Stripe score per unit (talk, supervisor feedback 2026-11-28): how far above its own threshold each unit is
% Ratio = the unit's stripe score / the 95th percentile of its own pixel-permutation null (MB: max over the
% 4 directions in the score and in every surrogate, as in the detection). The score test passes above the
% stimulus's threshold (SB: 1; MB: d.stripeMBRatioThr, the empirical calibration); a stripe must also be diagonal
% and excitatory, so some units above the threshold are not stripes (open dots).
% Same units and conditions as the fraction panel; descriptive (median per group, no test).
grpLab = ["MB resp.", "MB non-resp.", "SB resp.", "SB non-resp."];   % x labels: stimulus x unit set
fig = figure('Units', 'centimeters', 'Position', [5 5 12 7.5], 'Color', 'w'); ax = axes(fig); hold(ax, 'on');   % new panel
swr = table();                                                    % one row per group (CSV)
gi = 0;                                                           % group index = x position
rsJ = RandStream('twister', 'Seed', 1);                           % private jitter stream: the global RNG is left untouched
for s = 1:2
    for k = 1:2
        gi = gi + 1;                                              % next group
        t = setTbl{k};                                            % this unit set
        t = t(t.stimulus == stimLong(s) & t.onOff == 1 & t.sizeIdx == 1 & t.lumValue == 255, :);   % plotted condition (white)
        assert(all(t.stripeNullThr > 0), ...
            'Fig2: %s %s units lack a stripe null threshold (cache from before 2026-11-29): rerun with detectStripe.', setName(k), stimShort(s));   % NaN > 0 is false
        ratio = t.stripeBestScore ./ t.stripeNullThr;             % score relative to the unit's own threshold
        col = animalColours(string(t.animal));                    % fixed animal colours
        st = logical(t.isStripe);                                 % classified stripe units
        xj = gi + 0.5 * (rand(rsJ, height(t), 1) - 0.5);          % ONE x jitter per unit (width 0.5, private seeded stream), shared by stripe and other units so one column reads as one distribution (as Fig 5 DSI swarm)
        if any(~st)                                               % other units: faint
            scatter(ax, xj(~st), ratio(~st), 10, col(~st, :), 'filled', 'MarkerFaceAlpha', 0.35, 'MarkerEdgeColor', 'none');   % faint, no edge, drawn first
        end
        if any(st)                                                % stripe units: solid, black edge, on top
            scatter(ax, xj(st), ratio(st), 18, col(st, :), 'filled', 'MarkerEdgeColor', 'k');   % filled with a black edge
        end
        plot(ax, gi + [-0.32 0.32], median(ratio) * [1 1], 'k-', 'LineWidth', 2);   % group median
        thrS = 1; if s == 1, thrS = d.stripeMBRatioThr; end        % score-test threshold of this stimulus
        swr = [swr; table(stimShort(s), setName(k), height(t), sum(st), sum(ratio > thrS), median(ratio), ...
            'VariableNames', {'stim', 'unitSet', 'nUnits', 'nStripe', 'nAboveThreshold', 'medianRatio'})];   %#ok<AGROW>
    end
end
plot(ax, [0.5 2.5], d.stripeMBRatioThr * [1 1], 'k--');           % MB: empirical threshold (5% of non-responsive units pass)
plot(ax, [0.5 2.5], [1 1], ':', 'Color', [0.55 0.55 0.55]);       % MB: pixel-shuffle threshold alone (too lenient), for reference
plot(ax, [2.5 4.5], [1 1], 'k--');                                % SB: pixel-shuffle threshold (calibrated)
% Per-column count labels ('28/317') removed (2026-11-30 talk feedback: the counts are in Fig2_stripe_score_ratio.csv and the slide caption).
set(ax, 'XTick', 1:4, 'XTickLabel', grpLab, 'XLim', [0.4 4.6], 'FontSize', figStyle().axes, 'TickDir', 'out', 'Box', 'off');   % shared axes size
ylabel(ax, 'Stripe score / threshold', 'FontSize', figStyle().label);   % short label so it fits the 4.8 cm axes (2026-11-30 layout fix); 1 = the unit's 95th-percentile null
if figStyle().stimIcons                                           % stimulus icons + 'resp.' / 'non-resp.' text instead of the 'MB resp.' tick text (switch off by default)
    ax.Units = 'centimeters'; ax.Position = [1.7 2.4 9.9 4.8];    % raise the axes bottom: room for the icon and the text line under it
    drawnow;                                                      % settle the layout before icons are placed from the axes position
    stimIconTicks(ax, ["MB" "MB" "SB" "SB"], ticks=1:4);          % icons under the four columns (removes the tick text)
    xlI = xlim(ax);                                               % x limits, to convert the column centres to normalized axes units
    setTxt = ["resp." "non-resp." "resp." "non-resp."];           % unit set of each column
    for g = 1:4
        text(ax, (g - xlI(1)) / diff(xlI), -(0.15 + 0.75 + 0.12) / 4.8, setTxt(g), 'Units', 'normalized', ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', 'FontSize', figStyle().axes, 'Clipping', 'off');   % unit-set text under the icon (axes height 4.8 cm)
    end
end
disp(swr);
writetable(swr, fullfile(d.paperFigs, 'Fig2_stripe_score_ratio.csv'));   % numbers behind the panel
exportgraphics(fig, fullfile(d.paperFigs, [paperFigPrefix() 'StripeScoreSwarm.jpg']), 'Resolution', 300);   % fig2_ panel

%% Stripe score without a threshold: responsive vs non-responsive units (2026-12-01, POST HOC, supervisor feedback)
% Mark (30 Nov talk): the same method for MB and SB and no threshold-based numbers. Statistic per stimulus: mean of
% the score / own-shuffle-threshold ratio (as the swarm above), responsive minus non-responsive units. Unpaired
% hierarchical bootstrap (bootstrapTwoSampleDifference: animals, then insertions, then the units of each group within
% the drawn insertion), seeded; two-tailed p. No stripe threshold enters the test or the panel.
nBootS = 10000;                                                   % bootstrap replicates
sst = table();                                                    % one row per stimulus (CSV)
fig = figure('Units', 'centimeters', 'Position', [5 5 12 7.5], 'Color', 'w'); ax = axes(fig); hold(ax, 'on');   % threshold-free panel
rsJ = RandStream('twister', 'Seed', 1);                           % private jitter stream (same jitter scheme as above)
for s = 1:2
    G = cell(1, 2);                                               % responsive, non-responsive units of this stimulus
    for k = 1:2
        t = setTbl{k};                                            % this unit set
        t = t(t.stimulus == stimLong(s) & t.onOff == 1 & t.sizeIdx == 1 & t.lumValue == 255, :);   % same condition as the swarm
        assert(all(t.stripeNullThr > 0), 'Fig2: %s %s units lack a stripe null threshold.', setName(k), stimShort(s));   % as above
        G{k} = table(string(t.animal), string(t.experimentNum), repmat(setName(k), height(t), 1), t.stripeBestScore ./ t.stripeNullThr, ...   % insertion = recording number (unique across animals)
            'VariableNames', {'animal', 'insertion', 'stimulus', 'ratio'});   % one row per unit, group label in 'stimulus'
        x0 = 2 * (s - 1) + k;                                     % column: MB resp, MB non-resp, SB resp, SB non-resp
        col = animalColours(G{k}.animal);                         % fixed animal colours
        scatter(ax, x0 + 0.5 * (rand(rsJ, height(t), 1) - 0.5), G{k}.ratio, 10, col, 'filled', 'MarkerFaceAlpha', 0.5, 'MarkerEdgeColor', 'none');   % every unit alike (no stripe marking)
        plot(ax, x0 + [-0.32 0.32], median(G{k}.ratio) * [1 1], 'k-', 'LineWidth', 2);   % group median
    end
    T2 = [G{1}; G{2}];                                            % both groups
    rng(1, 'twister');                                            % seeded: the p does not depend on earlier RNG use
    [pS, bd] = bootstrapTwoSampleDifference(T2, cellstr(setName), nBootS, 'ratio');   % unpaired hierarchical bootstrap
    ci = prctile(bd, [2.5 97.5]);                                 % 95% interval of the difference
    dObs = mean(G{1}.ratio) - mean(G{2}.ratio);                   % observed difference of means
    [pt, op] = formatPValue(pS, 2 / nBootS);                      % p as printed on panels
    sst = [sst; table(stimShort(s), height(G{1}), height(G{2}), numel(unique(T2.animal)), mean(G{1}.ratio), mean(G{2}.ratio), ...
        median(G{1}.ratio), median(G{2}.ratio), dObs, ci(1), ci(2), pS, 'VariableNames', {'stim', 'nResp', 'nNonResp', 'nAnimals', ...
        'meanResp', 'meanNonResp', 'medianResp', 'medianNonResp', 'diff', 'ciLo', 'ciHi', 'p'})];   %#ok<AGROW>
    yTop = max(T2.ratio);                                         % bracket height
    plot(ax, 2 * (s - 1) + [1 1 2 2], yTop * [1.03 1.06 1.06 1.03], 'k-');   % comparison bracket
    text(ax, 2 * (s - 1) + 1.5, yTop * 1.08, sprintf('p %s %s', op, pt), 'HorizontalAlignment', 'center', ...
        'VerticalAlignment', 'bottom', 'FontSize', figStyle().annot);   % exact p
end
set(ax, 'XTick', 1:4, 'XTickLabel', grpLab, 'XLim', [0.4 4.6], 'FontSize', figStyle().axes, 'TickDir', 'out', 'Box', 'off');   % axes
ylabel(ax, 'Stripe score (re. own shuffle)', 'FontSize', figStyle().label);   % 1 = the unit's own 95th-percentile null (no stripe threshold)
if figStyle().stimIcons                                           % icons as in the swarm above
    ax.Units = 'centimeters'; ax.Position = [1.7 2.4 9.9 4.8]; drawnow;   % room under the axes
    stimIconTicks(ax, ["MB" "MB" "SB" "SB"], ticks=1:4);          % icons under the columns
    xlI = xlim(ax); setTxt = ["resp." "non-resp." "resp." "non-resp."];   % unit-set text under each icon
    for g = 1:4
        text(ax, (g - xlI(1)) / diff(xlI), -(0.15 + 0.75 + 0.12) / 4.8, setTxt(g), 'Units', 'normalized', ...
            'HorizontalAlignment', 'center', 'VerticalAlignment', 'top', 'FontSize', figStyle().axes, 'Clipping', 'off');
    end
end
disp(sst);                                                        % console
writetable(sst, fullfile(d.paperFigs, 'Stats summary tables', 'Fig2_stripe_score_resp_vs_nonresp.csv'));   % numbers behind the panel
exportgraphics(fig, fullfile(d.paperFigs, [paperFigPrefix() 'StripeScoreSwarm_test.jpg']), 'Resolution', 300);   % fig2_ panel (talk)

%% How a stripe is detected (talk): the three steps on the stripe example (maps saved by the call above)
for k = 1:size(stripeEx, 1)
    plotStripeDetectionSteps(fullfile(d.paperFigs, sprintf('stripeExample_%d_%d.mat', stripeEx(k, 1), stripeEx(k, 2))), ...
        fullfile(d.paperFigs, sprintf('%sStripeDetectionSteps_%d_%d', paperFigPrefix(), stripeEx(k, 1), stripeEx(k, 2))), ...
        d.stripeMBRatioThr);                                      % _map/_profile/_null panels per unit; null panel marks the MB calibration
end

%% Stripe units vs responsive non-stripe units (depth, z, OSI/DSI, direction)
% Includes the per-direction stripe score (fig2_StripeNeurons_perDirectionScore.jpg, 2026-11-18): every MB
% unit's score per direction / its 95th-percentile max-statistic null, and the fraction above 1 per direction
% (descriptive, CIs only). Replaces the best-direction bar count (StripeNeurons_dirDist).
stripeArgs ={'indexType', "L_amplitude_diff", 'onOff', 1, 'sizeIdx', 1, 'lumValue', 255, 'useRF', true, ...
    'prefDir', true, 'unionResponsive', false, 'allResponsive', true, 'splitHalf', true};   % must match the call above
resStripe = analyzeStripeNeurons(exps, stripeArgs{:}, PaperFig=true);

%% Leave-one-animal-out: MB vs SB index (two-sample hierarchical bootstrap, as in SpatialTuningIndex)
rng(0);                                                           % reproducible bootstrap (unseeded until 2026-11-13: p drifted 0.330 -> 0.340 between runs)
S   = results;                                                    % SpatialTuningIndex output
tbl = S.tbl(S.tbl.onOff == 1 & S.tbl.sizeIdx == 1 & S.tbl.lumValue == 255, :);   % plotted condition (white)
animals = categories(removecats(tbl.animal));                     % animals in the figure
loao = table('Size', [numel(animals) + 1, 6], 'VariableTypes', {'string','double','double','double','double','double'}, ...
    'VariableNames', {'leftOut','nMB','nSB','meanMB','meanSB','pOneTailed'});   % one row per run
for k = 0:numel(animals)
    keep = true(height(tbl), 1);                                  % k = 0: all animals
    if k > 0, keep = tbl.animal ~= animals{k}; end                % drop one animal
    mb = tbl(keep & tbl.stimulus == "linearlyMovingBall", :);     % MB units
    sb = tbl(keep & tbl.stimulus == "rectGrid", :);               % SB units
    bMB = hierBootMatchFreq(mb.L_amplitude_diff, 10000, double(mb.animal), double(mb.experimentNum));   % animal, then insertion
    bSB = hierBootMatchFreq(sb.L_amplitude_diff, 10000, double(sb.animal), double(sb.experimentNum));
    name = "none"; if k > 0, name = string(animals{k}); end       % label of the left-out animal
    loao(k + 1, :) = {name, height(mb), height(sb), mean(mb.L_amplitude_diff), mean(sb.L_amplitude_diff), ...
        mean(bSB >= bMB)};                                        % P(SB >= MB), same convention as SpatialTuningIndex
end
disp(loao);
writetable(loao, fullfile(d.paperFigs, 'LeaveOneAnimalOut_Fig2_SpatialTuning.csv'));   % supplementary table

%% Example neurons: rasters and receptive fields (interactive session)
NP = loadNPclassFromTable(81);                                    % SB example recording
vsRe = rectGridAnalysis(NP);
vsRe.plotRaster(MergeNtrials=1, overwrite=true, AllResponsiveNeurons=false, exNeuronsPhyID=288, exNeurons=[], selectedLum=255, oneTrial=true, PaperFig=true)
colorbarLimsRG = vsRe.PlotReceptiveFields(exNeurons=15, allStimParamsCombined=false, PaperFig=true, overwrite=true);   % phy 288: position 15 with the 2026-11-05 labels (was 14)

% MB example by rule (decided 2026-11-07): among the 321 MB-responsive units of the unpaired index
% (white) with a tuning index >= the median (2.647), no stripe RF, and a grid-test RF cell off the
% 9x9 grid edge (as the Fig 5 example, Fig5_directionTuning_units.mat 'cell'), the unit with the
% highest MB z: rec 74 phy 292 (PV140, index 3.77, z 34.9, preferred direction 180 deg = down, RF
% right of centre). The legend must say "strongest unit by this rule". Replaces rec 74 phy 727
% (median rule, too sparse) and rec 75 phy 66 (RF in the screen corner).
% 2026-11-29 (user, after the supervisor's question on the bouts in the raw traces): rec 74 is the most rhythmic
% of the 44 Pogona recordings (rhythmicityCheck), so both examples are re-selected with the same rules among
% units with below-median stimulus-period rhythmicity (S < 2.20; scratch selectLowRhythmExamples.m,
% Fig2_examples_lowRhythm_20261129.mat). Location example: rec 90 (PV51) phy 745 (index 9.28, z 10.2, down).
NP = loadNPclassFromTable(90);                                    % MB location example recording
vs = linearlyMovingBallAnalysis(NP);                              % its 9x9 MB session
vs.plotRaster('exNeuronsPhyID', 745, 'overwrite', true, 'MergeNtrials', 2, 'PaperFig', true, OneLuminosity='white', OneDirection='down', bin=20, OffsetInsets=true)   % raster, preferred direction; insets: screen path of each block (2026-12-01)
colorbarLims = vs.PlotReceptiveFields('exNeurons', 13, 'overwrite', true, 'OneDirection', 'down', 'OneLuminosity', 'white', 'PaperFig', true);   % phy 745: good-unit position 13 (checked 2026-11-29)
% Stripe example (2026-11-29, user: "a clearer stripe"; supersedes rec 69 phy 570 and rec 74 phy 403): among the
% MB stripe units with >= the median stimulus-period spikes in their stripe direction (251, white, 500 px/s) and
% below-median rhythmicity (S < 2.20) (the 10 candidates of Fig2_examples_lowRhythm_20261129.mat), the highest
% stripe score relative to the unit's own threshold (score / 95th-percentile null, Fig2_stripe_perDirectionScore_units.csv):
% rec 81 (PV140) phy 256, ratio 1.38, stripe for UPWARD motion, 953 spikes. Without the spike floor the top unit
% (rec 73 phy 576, ratio 1.69) fires ~20 spikes in 180 trials: its "stripe" is a few sparse pixels.
NP = loadNPclassFromTable(81);                                    % MB stripe example recording
vs = linearlyMovingBallAnalysis(NP);                              % its 9x9 MB session
vs.plotRaster('exNeuronsPhyID', 256, 'overwrite', true, 'MergeNtrials', 2, 'PaperFig', true, OneLuminosity='white', OneDirection='up', bin=20, OffsetInsets=true)   % raster, the stripe direction; insets: screen path of each block (2026-12-01)
colorbarLims = vs.PlotReceptiveFields('exNeurons', 14, 'overwrite', true, 'OneDirection', 'up', 'OneLuminosity', 'white', 'PaperFig', true);   % phy 256: good-unit position 14 (checked 2026-11-29)
