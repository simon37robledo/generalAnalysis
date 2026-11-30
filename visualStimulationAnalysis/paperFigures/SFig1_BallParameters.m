%% SUPPLEMENTARY FIGURE 1 (ball parameters) — black vs white ball, ball speed, ball size (Pogona; EXPLORATORY)
% Supports Figure 1 (MB > SB): does the moving-ball response depend on the ball's luminance, speed or size?
% Every comparison has 1-2 animals, so every result is exploratory and every panel says so. With k animals
% the two-tailed hierarchical-bootstrap p cannot go below ~2/k^k when one animal's mean is <= 0
% (k = 2: 0.5; CLAUDE.md "Hierarchical-bootstrap p floor"); with 1 animal the CI is within-animal only.
%
% Design (2026-11-26, user): the Figure 1 test (figureDesign; MB spatial-grid test, 300 ms window from the
% ball's closest approach to each cell; SB 300 ms ON + 300 ms OFF windows; both vs a 300 ms pre-trial
% baseline) is run separately at each level of the parameter, so the unit selection is symmetric:
% a unit counts when it is present during the block (per-block presence ratio >= 0.7, every compared
% level) and responsive (p < 0.05) to EITHER (ANY) level. Measures: bias-corrected z (ZScoreU) and the
% split-half cross-validated peak delta rate (DeltaRateCV, spikes/s). Levels are paired per unit by key
% (innerjoin on exp, phyID). Cross-animal inference: hierBootMatchFreq(data, nrep, ANIMAL, INSERTION),
% 1e5 replicates, seeded; two-tailed p = 2 x the smaller tail.
%   B1 black vs white (MB 9x9 and SB): recordings 84, 85, 87-91 (PV51) and 92-94, 96 (PV233), the only
%      ones with black and white balls/squares, interleaved in one block on the grey (127) visual field.
%      White = the Figure 1 caches (read only). Black = Lock {'luminosities', 1}, cacheTag "lum1".
%      Black and white have identical trial counts per condition (asserted), so the Figure 1 null
%      calibration applies; the null is also rerun on the black layout of recording 84.
%   B2 speed: (a) MB 9x9 with two speeds (125 and 500 px/s) in recordings 49, 51, 53 (PV97 only): the
%      per-speed results already in the Figure 1 cache (Speed1/Speed2). (b) the central-trajectory MB
%      block (MBc: one path, 4 directions x 3 sizes x 2 speeds x black/white, 15 repetitions) of
%      recordings 84, 88 (PV51), 92, 94, 96 (PV233): white, 120 px, each speed tested on its own
%      (cacheTag "mbc_s120"). The slow ball takes 4x longer to cross a cell, but both use the same
%      300 ms window from the closest approach. (a) and (b) have different layouts and are not pooled.
%   B3 size (MBc only): white, 500 px/s (the Figure 1 speed), each size (60, 120, 240 px) tested on its
%      own (cacheTag "mbc_s<size>"); units responsive to any size; per-unit OLS slope of z and of the
%      delta rate against log2(size) (= change per doubling); preferred size = argmax z (descriptive:
%      chosen and shown on the same data). SB size is not testable: every SB recording shows a single
%      square size (tilingRatios = 1).
% Null calibration first (checkMovingWindowNullFPR): the grid test on the MBc layout at each speed, and
% on the black-ball layout, must give a ~5% false-positive rate before any result is used (asserted).
% Outputs (Paper_figs under npDataRoot): sfig1_ballparam_*.jpg, SFig1_BallParam_*.csv.
% Per-recording tagged caches (StatisticsPerNeuron_<tag>.mat) never touch the Figure 1 caches.

d        = figureDesign();                                        % shared design (recording lists, statistics)
outDir   = fullfile(npDataRoot(), 'Paper_figs');                  % every paper output goes under npDataRoot
figPre   = 'sfig1_ballparam_';                                    % panel file prefix (supports Figure 1)
csvPre   = 'SFig1_BallParam_';                                    % table file prefix
nBoot    = 1e5;                                                   % bootstrap replicates for p and CI
bootSeed = 0;                                                     % seed before every bootstrap (reproducible)
alpha    = 0.05;                                                  % responsiveness threshold (as Figure 1)
expsBW   = [84 85 87:91 92 93 94 96];                             % black + white ball recordings (PV51, PV233)
expsSp9  = [49 51 53];                                            % 9x9 MB with two speeds (PV97)
expsMBc  = [84 88 92 94 96];                                      % recordings with the central size/speed block
mbcArgs  = {'MultipleOffsets', false, 'Multiplesizes', true};     % constructor of the MBc session
mbcSizes = [60 120 240];                                          % MBc ball sizes (px)
figSpeed = 500;                                                   % Figure 1 MB speed (px/s) in every MBc recording
lumW = 255; lumB = 1;                                             % white and black pixel values (by value, not index)
figLock  = {"luminosities", 255};                                 % Figure 1 lock (white)
rerunNull = false;                                                % true = rerun the null calibration even if its CSV exists
nullN    = 1200;                                                  % simulated neurons per firing rate (7200 per layout): units of one
                                                                  % simulated recording share sign flips, so 240 per rate scattered 5-6.5%
assert(all(ismember([expsBW expsSp9 expsMBc], d.exps)), 'SFig1_BallParameters: recordings outside d.exps.');   % same recording set as Figure 1

%% 0. Null calibration (gate): grid test on the MBc layout at each speed and on the black-ball layout
nullCsv = fullfile(outDir, [csvPre 'nullFPR.csv']);               % null false-positive rates
if isfile(nullCsv) && ~rerunNull
    NF = readtable(nullCsv, 'TextType', 'string');                % reuse the stored calibration
else
    NF = table();                                                 % one row per layout x test x rate
    layoutsNull = { ...                                           % {label, speed index, constructor args, MB lock, RG lock}
        "MBc 120px white slow", 1, mbcArgs, {"sizes", 120, "luminosities", lumW}, figLock; ...
        "MBc 120px white fast", 2, mbcArgs, {"sizes", 120, "luminosities", lumW}, figLock; ...
        "9x9 black + SB black", 1, {},      {"luminosities", lumB},               {"luminosities", lumB}};
    for k = 1:size(layoutsNull, 1)
        [F, ~, I] = checkMovingWindowNullFPR(84, speedIdx = layoutsNull{k, 2}, mbArgs = layoutsNull{k, 3}, ...
            lock = layoutsNull{k, 4}, rgLock = layoutsNull{k, 5}, selfTest = false, nPerRate = nullN);   % simulated no-response neurons, rec 84 layout, default seed
        F.layout = repmat(layoutsNull{k, 1}, height(F), 1);       % which layout
        F.nCatMB = repmat(I.nCatMB, height(F), 1);                % MB conditions in this layout
        F.tcMB   = repmat(I.tcMB, height(F), 1);                  % MB trials per condition
        F.stimDurMB = repmat(I.stimDurMB, height(F), 1);          % MB sweep duration (ms)
        NF = [NF; F]; %#ok<AGROW>
    end
    NF.test = string(NF.test);                                    % text column for the CSV
    writetable(NF, nullCsv);                                      % store the calibration
end
gate = groupsummary(NF(ismember(NF.test, ["MB_grid", "RG_onoff"]), :), {'layout', 'test'}, 'sum', {'nSig', 'n'});   % pooled over rates
gate.FPR = gate.sum_nSig ./ gate.sum_n;                           % pooled false-positive rate
gate = gate(~(gate.test == "RG_onoff" & ~contains(gate.layout, "SB")), :);   % RG rows only count for the SB-black layout
disp(gate(:, {'layout', 'test', 'sum_n', 'sum_nSig', 'FPR'}));
assert(all(gate.FPR >= 0.03 & gate.FPR <= 0.07), ...
    'SFig1_BallParameters: a null false-positive rate is outside [3%%, 7%%]; do not use these tests.');   % proceed only at ~5%

%% 1. Per-recording statistics (white = Figure 1 caches, read only; other levels = tagged caches)
U = table();                                                      % one row per unit x comparison x level
survey = table();                                                 % stimulus parameters of every analysed session
warning('off', 'linearlyMovingBallAnalysis:insufficientOffsets'); % expected: 84, 88, 96 switch to the 9x9 session
warning('off', 'linearlyMovingBallAnalysis:insufficientSizes');   % expected: the MBc session is the other one
try                                                               % restore both warnings even if a recording errors (loop body not re-indented)
for ex = unique([expsBW expsSp9 expsMBc])
    NP = loadNPclassFromTable(ex);                                % recording
    animal = string(regexp(NP.recordingName, 'PV\d+', 'match', 'once'));   % animal ID
    assert(animal ~= "", 'SFig1_BallParameters: recording %d is not a Pogona recording.', ex);   % Pogona only
    mb = linearlyMovingBallAnalysis(NP);                          % Figure 1 MB session (9x9)
    [Smb, rwMB] = figureCache(mb, figLock);                       % Figure 1 MB statistics (read only) and response windows
    phy = goodPhyIDs(mb);                                         % phy cluster IDs of the good units
    survey = [survey; sessionSurvey(ex, "MB 9x9", mb)]; %#ok<AGROW>

    % ---- B1: black vs white, MB 9x9 and SB ----
    if ismember(ex, expsBW)
        assertBalancedLevels(rwMB.Speed1.C, rwMB.colNames{1}(5:end), {{"luminosities", lumW}, {"luminosities", lumB}}, ex, "MB");   % equal trials per condition
        Sb = taggedStats(mb, Smb.params, {"luminosities", lumB}, "lum1");   % black-ball grid test
        assert(numel(Sb.Speed1.trialDirections) == numel(Smb.Speed1.trialDirections), ...
            'SFig1_BallParameters: rec %d MB black and white trial counts differ.', ex);   % same layout
        assert(numel(unique(rwMB.Speed1.C(:, 5))) == 1 && rwMB.Speed1.C(1, 5) == figSpeed, ...
            'SFig1_BallParameters: rec %d 9x9 MB is not a single 500 px/s speed.', ex);   % one speed only
        U = [U; unitRows(ex, animal, phy, "BW_MB", "white", Smb.Speed1); ...
                unitRows(ex, animal, phy, "BW_MB", "black", Sb.Speed1)]; %#ok<AGROW>

        rg = rectGridAnalysis(NP);                                % Figure 1 SB session
        [Srg, rwRG] = figureCache(rg, figLock);                   % Figure 1 SB statistics (read only)
        assert(isequal(goodPhyIDs(rg), phy), 'SFig1_BallParameters: rec %d MB and SB unit lists differ.', ex);   % same sorting
        assertBalancedLevels(rwRG.C, rwRG.colNames{1}(5:end), {{"luminosities", lumW}, {"luminosities", lumB}}, ex, "SB");   % equal trials per position
        Srb = taggedStats(rg, Srg.params, {"luminosities", lumB}, "lum1");  % black-square ON + OFF test
        U = [U; unitRows(ex, animal, phy, "BW_SB", "white", Srg); ...
                unitRows(ex, animal, phy, "BW_SB", "black", Srb)]; %#ok<AGROW>
        survey = [survey; sessionSurvey(ex, "SB", rg)]; %#ok<AGROW>
    end

    % ---- B2a: speed, 9x9 MB with two speeds (Figure 1 cache, per-speed results) ----
    if ismember(ex, expsSp9)
        assert(isfield(Smb, 'Speed2'), 'SFig1_BallParameters: rec %d Figure 1 cache has no Speed2.', ex);   % two speeds expected
        for s = ["Speed1", "Speed2"]
            v = unique(rwMB.(s).C(:, 5));                         % speed of this field (px/s)
            assert(isscalar(v), 'SFig1_BallParameters: rec %d %s mixes speeds.', ex, s);   % one speed per field
            U = [U; unitRows(ex, animal, phy, "Speed_MB9x9", speedLabel(v), Smb.(s))]; %#ok<AGROW>
        end
    end

    % ---- B2b and B3: central-trajectory block (MBc), white, each size on its own ----
    if ismember(ex, expsMBc)
        mc = linearlyMovingBallAnalysis(NP, mbcArgs{:});          % the session with 3 sizes x 2 speeds
        assert(~strcmp(mc.visualStimulationFile, mb.visualStimulationFile), ...
            'SFig1_BallParameters: rec %d MBc and 9x9 sessions are the same file.', ex);   % must be the other session
        assert(numel(unique(mc.VST.offsets)) == 1 && isequal(unique(mc.VST.ballSizes), mbcSizes), ...
            'SFig1_BallParameters: rec %d MBc session does not have 1 offset and sizes %s.', ex, mat2str(mbcSizes));   % layout check
        assert(isequal(goodPhyIDs(mc), phy), 'SFig1_BallParameters: rec %d MBc and 9x9 unit lists differ.', ex);   % same sorting
        rwC = mc.ResponseWindow;                                  % MBc response windows (condition matrix per speed)
        survey = [survey; sessionSurvey(ex, "MBc", mc)]; %#ok<AGROW>
        for s = ["Speed1", "Speed2"]                              % equal trials per direction for every size, white
            assertBalancedLevels(rwC.(s).C, rwC.colNames{1}(5:end), ...
                arrayfun(@(z) {"sizes", z, "luminosities", lumW}, mbcSizes, 'UniformOutput', false), ex, "MBc " + s);
        end
        spV = [unique(rwC.Speed1.C(:, 5)), unique(rwC.Speed2.C(:, 5))];   % speed of each field (px/s)
        assert(numel(spV) == 2 && any(spV == figSpeed), 'SFig1_BallParameters: rec %d MBc speeds %s.', ex, mat2str(spV));   % slow + Figure 1 speed
        for z = mbcSizes
            Sz = taggedStats(mc, Smb.params, {"sizes", z, "luminosities", lumW}, "mbc_s" + z);   % grid test, this size, both speeds
            if z == 120                                           % B2b: speed at 120 px (the 9x9 size)
                for s = ["Speed1", "Speed2"]
                    U = [U; unitRows(ex, animal, phy, "Speed_MBc", speedLabel(unique(rwC.(s).C(:, 5))), Sz.(s))]; %#ok<AGROW>
                end
            end
            sF = "Speed" + find(spV == figSpeed);                 % field at the Figure 1 speed
            U = [U; unitRows(ex, animal, phy, "Size_MBc", string(z), Sz.(sF))]; %#ok<AGROW>
        end
    end
end
catch ME                                                          % a recording failed
    warning('on', 'linearlyMovingBallAnalysis:insufficientOffsets');   % restore the warnings first
    warning('on', 'linearlyMovingBallAnalysis:insufficientSizes');
    rethrow(ME);                                                  % then fail loudly with the original error
end
warning('on', 'linearlyMovingBallAnalysis:insufficientOffsets');  % restore the warnings
warning('on', 'linearlyMovingBallAnalysis:insufficientSizes');
disp(survey);
writetable(survey, fullfile(outDir, [csvPre 'stimulusSurvey.csv']));   % per-session stimulus parameters
writetable(U, fullfile(outDir, [csvPre 'units.csv']));            % every unit x comparison x level

%% 2. Paired comparisons (B1, B2): difference per unit, fraction responsive per insertion
comps = { ...                                                     % {comparison, level A, level B, title}
    "BW_MB",       "white", "black", "Moving ball (9x9): white vs black"; ...
    "BW_SB",       "white", "black", "Static ball: white vs black square"; ...
    "Speed_MB9x9", "fast",  "slow",  "Moving ball (9x9): 500 vs 125 px/s"; ...
    "Speed_MBc",   "fast",  "slow",  "Moving ball (central path, 120 px): 500 vs 125 px/s"};
T = table(); A = table(); Fr = table();                           % tests, per-animal means, per-insertion fractions
for c = 1:size(comps, 1)
    [cmp, la, lb, ttl] = comps{c, :};                             % this comparison
    [J, frac] = pairLevels(U, cmp, la, lb, alpha);                % paired responsive units; per-insertion fractions
    anAll = unique(J.animal);                                     % animals of this comparison (colour order)
    fig = figure('Position', [80 80 1250 380], 'Color', 'w');     % 4 panels
    tl = tiledlayout(fig, 1, 4, 'TileSpacing', 'compact');
    % Panel A: z at each level (unit dots, animal colours)
    L = [table(J.zA, repmat(la, height(J), 1), J.animal, J.exp, 'VariableNames', {'value','lvl','animal','insertion'}); ...
         table(J.zB, repmat(lb, height(J), 1), J.animal, J.exp, 'VariableNames', {'value','lvl','animal','insertion'})];
    L.group = categorical(L.lvl, [la lb]);                        % x order = A, B
    plotGroupSwarm(nexttile(tl), L, anAll = anAll, nBoot = 1e4, seed = bootSeed, minAnimals = 1, minRec = 2, ylabel = 'z-score', clipPct = 99);
    title(sprintf('z per level (%d units)', height(J)));
    % Panels B, C: z difference and delta-rate difference (A - B), hierarchical bootstrap mean, CI and p
    meas = {"z", J.zA - J.zB, 'z_{' + la + '} - z_{' + lb + '}'; "deltaRate", J.dA - J.dB, '\Delta rate_{' + la + '} - \Delta rate_{' + lb + '} (spk/s)'};
    for m = 1:2
        r = bootTest(meas{m, 2}, J.animal, J.exp, anAll, nBoot, bootSeed);   % mean, CI, p
        D = table(meas{m, 2}, categorical(repmat(la + "-" + lb, height(J), 1)), J.animal, J.exp, 'VariableNames', {'value','group','animal','insertion'});
        st = plotGroupSwarm(nexttile(tl), D, anAll = anAll, nBoot = nBoot, seed = bootSeed, minAnimals = 1, minRec = 2, ylabel = char(meas{m, 3}), clipPct = 99);
        assert(abs(st.ciLo - r.ciLo) < 1e-12 && abs(st.ciHi - r.ciHi) < 1e-12, 'SFig1_BallParameters: panel CI differs from the reported CI.');   % same bootstrap
        yline(0, 'k:');                                           % no difference
        [pt, op] = formatPValue(r.p, 2 / nBoot);                  % p as printed
        title(sprintf('%.2f [%.2f, %.2f], p %s %s', r.mean, r.ciLo, r.ciHi, op, pt));
        T = [T; [table(string(cmp), la, lb, meas{m, 1}, 'VariableNames', {'comparison','levelA','levelB','measure'}), r]]; %#ok<AGROW>
        A = [A; perAnimal(cmp, meas{m, 1}, meas{m, 2}, J)]; %#ok<AGROW>
    end
    % Panel D: fraction responsive per insertion at each level (insertion dots joined per recording)
    Fl = [table(frac.fracA, repmat(la, height(frac), 1), frac.animal, frac.exp, frac.nPresent, 'VariableNames', {'value','lvl','animal','insertion','n'}); ...
          table(frac.fracB, repmat(lb, height(frac), 1), frac.animal, frac.exp, frac.nPresent, 'VariableNames', {'value','lvl','animal','insertion','n'})];
    Fl.group = categorical(Fl.lvl, [la lb]);                      % x order = A, B
    plotGroupSwarm(nexttile(tl), Fl, level = "insertion", anAll = anAll, nBoot = 1e4, seed = bootSeed, minAnimals = 1, minRec = 2, connect = true, ylabel = 'Fraction responsive (per insertion)');
    r = bootTest(frac.fracA - frac.fracB, frac.animal, frac.exp, anAll, nBoot, bootSeed);   % insertion-level difference
    [pt, op] = formatPValue(r.p, 2 / nBoot);
    title(sprintf('\\Delta %.3f [%.3f, %.3f], p %s %s', r.mean, r.ciLo, r.ciHi, op, pt));
    T = [T; [table(string(cmp), la, lb, "fractionResponsive", 'VariableNames', {'comparison','levelA','levelB','measure'}), r]]; %#ok<AGROW>
    frac.comparison = repmat(string(cmp), height(frac), 1);       % label the fraction rows
    Fr = [Fr; frac]; %#ok<AGROW>
    title(tl, sprintf('%s — %s', ttl, exploratoryNote(numel(anAll), numel(unique(J.exp)))), 'FontWeight', 'bold');   % caveat on every figure
    exportgraphics(fig, fullfile(outDir, [figPre char(cmp) '.jpg']), 'Resolution', 300);   % save the panel
    close(fig);                                                   % only figures this script opened
end

%% 2b. Talk panel (supervisor 2026-11-28: balls on the axes): moving ball, BLACK minus white
% Same paired units, bootstrap and seed as the BW_MB panels above; only the sign is flipped, so up =
% the black ball drives the stronger response. A two-tailed p does not change with the sign (asserted).
[J, frac] = pairLevels(U, "BW_MB", "white", "black", alpha);       % same pairing as the BW_MB panels
anAll = unique(J.animal);                                         % animals, same colour order as above
fig = figure('Position', [80 80 700 420], 'Color', 'w');          % two panels for one slide
tl = tiledlayout(fig, 1, 2, 'TileSpacing', 'loose');              % delta rate | fraction responsive
ax1 = nexttile(tl);                                               % panel 1: per-unit delta-rate difference
v = J.dB - J.dA;                                                  % black - white split-half delta rate (spk/s)
r = bootTest(v, J.animal, J.exp, anAll, nBoot, bootSeed);         % mean, 95% CI, two-tailed p
rRef = T(T.comparison == "BW_MB" & T.measure == "deltaRate", :);  % white - black row reported above
assert(height(rRef) == 1 && abs(r.p - rRef.p) < 1e-12 && abs(r.mean + rRef.mean) < 1e-12, ...
    'SFig1_BallParameters: black - white delta rate is not the sign-flipped white - black result.');   % same test
D = table(v, categorical(repmat("black - white", height(J), 1)), J.animal, J.exp, ...
    'VariableNames', {'value','group','animal','insertion'});     % one dot per unit
plotGroupSwarm(ax1, D, anAll = anAll, nBoot = nBoot, seed = bootSeed, minAnimals = 1, minRec = 2, ...
    ylabel = 'Black − white \Delta rate (spikes/s)', clipPct = 99, shortLabels = true);   % same swarm as panel C
yline(ax1, 0, 'k:');                                              % no difference
set(ax1, 'XTickLabel', {''}, 'FontSize', 12);                     % the icons below replace the group label
fprintf('Talk panel, black - white delta rate: %+.2f [%.2f, %.2f], p = %.3g (%d units)\n', r.mean, r.ciLo, r.ciHi, r.p, height(J));   % printed on the slide as text
xl = xlim(ax1); yl = ylim(ax1);                                   % final axis limits for the icon positions
ballIcon(ax1, xl(1) + 0.09 * diff(xl), yl(2) - 0.07 * diff(yl), 0); % black ball at the top: black stronger
text(ax1, xl(1) + 0.17 * diff(xl), yl(2) - 0.07 * diff(yl), 'stronger', 'FontSize', 11);   % meaning of up
ballIcon(ax1, xl(1) + 0.09 * diff(xl), yl(1) + 0.07 * diff(yl), 1); % white ball at the bottom: white stronger
text(ax1, xl(1) + 0.17 * diff(xl), yl(1) + 0.07 * diff(yl), 'stronger', 'FontSize', 11);   % meaning of down
ax2 = nexttile(tl);                                               % panel 2: fraction responsive per insertion
Fl = [table(frac.fracA, repmat("white", height(frac), 1), frac.animal, frac.exp, frac.nPresent, 'VariableNames', {'value','lvl','animal','insertion','n'}); ...
      table(frac.fracB, repmat("black", height(frac), 1), frac.animal, frac.exp, frac.nPresent, 'VariableNames', {'value','lvl','animal','insertion','n'})];   % white, then black
Fl.group = categorical(Fl.lvl, ["white" "black"]);                % x order = white, black
plotGroupSwarm(ax2, Fl, level = "insertion", anAll = anAll, nBoot = 1e4, seed = bootSeed, minAnimals = 1, minRec = 2, ...
    connect = true, ylabel = 'Fraction responsive (per recording)', shortLabels = true);   % same as panel D
r2 = bootTest(frac.fracB - frac.fracA, frac.animal, frac.exp, anAll, nBoot, bootSeed);   % black - white, per insertion
rRef2 = T(T.comparison == "BW_MB" & T.measure == "fractionResponsive", :);   % white - black row reported above
assert(height(rRef2) == 1 && abs(r2.p - rRef2.p) < 1e-12, 'SFig1_BallParameters: fraction p changed with the sign.');   % same test
set(ax2, 'XTickLabel', {'', ''}, 'FontSize', 12);                 % the icons below replace the labels
fprintf('Talk panel, black - white fraction responsive: %+.3f [%.3f, %.3f], p = %.3g (%d recordings)\n', r2.mean, r2.ciLo, r2.ciHi, r2.p, height(frac));   % printed on the slide
yl = ylim(ax2);                                                   % icons just below the x axis
ballIcon(ax2, 1, yl(1) - 0.09 * diff(yl), 1);                     % white ball under the white column
ballIcon(ax2, 2, yl(1) - 0.09 * diff(yl), 0);                     % black ball under the black column
exportgraphics(fig, fullfile(outDir, [figPre 'BW_MB_talk.jpg']), 'Resolution', 300);   % talk panel
close(fig);                                                       % only figures this script opened

%% 3. Size (B3, MBc, white, 500 px/s): slope per doubling and preferred size
S3 = U(U.comparison == "Size_MBc", :);                            % size rows
W3 = unstack(S3(:, {'exp','animal','phyID','level','z','dRate','p','present'}), {'z','dRate','p','present'}, 'level', ...
    'GroupingVariables', {'exp','animal','phyID'}, 'VariableNamingRule', 'modify');   % one row per unit, one column per size
zC = "z_" + mbcSizes; dC = "dRate_" + mbcSizes; pC = "p_" + mbcSizes; prC = "present_" + mbcSizes;   % column names per size
W3.Properties.VariableNames = regexprep(W3.Properties.VariableNames, '^(\w+)_x(\d+)$', '$1_$2');   % 'z_x60' -> 'z_60'
assert(all(ismember([zC dC pC prC], W3.Properties.VariableNames)), 'SFig1_BallParameters: size columns missing after unstack.');   % every size present
assert(height(W3) * numel(mbcSizes) == height(S3), 'SFig1_BallParameters: size rows do not pair one per unit and size.');   % key pairing
keep = all(W3{:, prC} == 1, 2) & any(W3{:, pC} < alpha, 2);      % present at every size, responsive to any size
W3 = W3(keep, :);                                                 % analysed units
x  = log2(mbcSizes); xc = (x - mean(x)) / sum((x - mean(x)).^2);  % OLS slope weights against log2(size)
W3.slopeZ = W3{:, zC} * xc';                                      % z change per size doubling
W3.slopeD = W3{:, dC} * xc';                                      % delta-rate change per doubling (spk/s)
[~, iPref] = max(W3{:, zC}, [], 2);                               % preferred size index (argmax z, descriptive)
W3.prefSize = mbcSizes(iPref)';                                   % preferred size (px)
anAll = unique(W3.animal);                                        % animals (colour order)
fig = figure('Position', [80 80 1250 380], 'Color', 'w');
tl = tiledlayout(fig, 1, 4, 'TileSpacing', 'compact');
L = table(reshape(W3{:, zC}, [], 1), repelem(string(mbcSizes'), height(W3)), repmat(W3.animal, numel(mbcSizes), 1), repmat(W3.exp, numel(mbcSizes), 1), ...
    'VariableNames', {'value','lvl','animal','insertion'});       % z per unit and size
L.group = categorical(L.lvl, string(mbcSizes));                   % x order = size
plotGroupSwarm(nexttile(tl), L, anAll = anAll, nBoot = 1e4, seed = bootSeed, minAnimals = 1, minRec = 2, ylabel = 'z-score', clipPct = 99);
title(sprintf('z per ball size, px (%d units)', height(W3)));
measS = {"slopeZ", W3.slopeZ, 'z change per size doubling'; "slopeDeltaRate", W3.slopeD, '\Delta rate change per doubling (spk/s)'};
for m = 1:2
    r = bootTest(measS{m, 2}, W3.animal, W3.exp, anAll, nBoot, bootSeed);   % mean slope, CI, p
    D = table(measS{m, 2}, categorical(repmat("slope", height(W3), 1)), W3.animal, W3.exp, 'VariableNames', {'value','group','animal','insertion'});
    st = plotGroupSwarm(nexttile(tl), D, anAll = anAll, nBoot = nBoot, seed = bootSeed, minAnimals = 1, minRec = 2, ylabel = measS{m, 3}, clipPct = 99);
    assert(abs(st.ciLo - r.ciLo) < 1e-12 && abs(st.ciHi - r.ciHi) < 1e-12, 'SFig1_BallParameters: panel CI differs from the reported CI.');   % same bootstrap
    yline(0, 'k:');                                               % no size dependence
    [pt, op] = formatPValue(r.p, 2 / nBoot);
    title(sprintf('%.2f [%.2f, %.2f], p %s %s', r.mean, r.ciLo, r.ciHi, op, pt));
    T = [T; [table("Size_MBc", "log2 size", "", measS{m, 1}, 'VariableNames', {'comparison','levelA','levelB','measure'}), r]]; %#ok<AGROW>
    A = [A; perAnimal("Size_MBc", measS{m, 1}, measS{m, 2}, W3)]; %#ok<AGROW>
end
ax = nexttile(tl); hold(ax, 'on');                                % preferred-size distribution per animal
P3 = table();                                                     % counts behind the panel
for a = 1:numel(anAll)
    n = arrayfun(@(z) sum(W3.prefSize(W3.animal == anAll(a)) == z), mbcSizes);   % units preferring each size
    P3 = [P3; table(anAll(a), sum(n), n(1), n(2), n(3), 'VariableNames', {'animal','nUnits','pref60','pref120','pref240'})]; %#ok<AGROW>
end
P3 = [P3; table("all", sum(P3.nUnits), sum(P3.pref60), sum(P3.pref120), sum(P3.pref240), 'VariableNames', P3.Properties.VariableNames)];
hb = bar(ax, categorical(P3.animal(1:end-1)), P3{1:end-1, 3:5} ./ P3.nUnits(1:end-1), 'stacked');   % fraction preferring each size
colS = [0.80 0.80 0.80; 0.55 0.55 0.55; 0.25 0.25 0.25];          % light = small, dark = large
for j = 1:3, hb(j).FaceColor = colS(j, :); hb(j).DisplayName = sprintf('%d px', mbcSizes(j)); end
yline(ax, [1 2] / 3, 'r:', 'HandleVisibility', 'off');            % equal thirds (no preference)
ylabel(ax, 'Fraction of units (preferred size = max z)'); legend(ax, 'Location', 'eastoutside', 'Box', 'off');
title(ax, 'Preferred size (descriptive)');
title(tl, sprintf('Moving ball (central path, 500 px/s): ball size — %s', exploratoryNote(numel(anAll), numel(unique(W3.exp)))), 'FontWeight', 'bold');   % caveat
exportgraphics(fig, fullfile(outDir, [figPre 'Size_MBc.jpg']), 'Resolution', 300);
close(fig);                                                       % only figures this script opened
disp(P3); writetable(P3, fullfile(outDir, [csvPre 'preferredSize.csv']));

%% 4. Tables
T.pFloor = arrayfun(@pFloor, T.nAnimals);                         % p floor given the number of animals (NaN: 1 animal)
[pt, op] = arrayfun(@(p) formatPValue(p, 2 / nBoot), T.p, 'UniformOutput', false);   % p as printed on the panels
T.pText = string(op) + " " + string(pt);                          % e.g. "< 0.0001" where p = 0 (no replicate crossed 0)
disp(T); writetable(T, fullfile(outDir, [csvPre 'tests.csv']));   % every test: mean, CI, p
disp(A); writetable(A, fullfile(outDir, [csvPre 'perAnimal.csv']));   % per-animal means and signs
writetable(Fr, fullfile(outDir, [csvPre 'fractionPerInsertion.csv']));   % per-insertion fractions responsive


% =========================================================================
% Local functions
% =========================================================================
function [S, rw] = figureCache(o, figLock)
% Figure 1 statistics cache of a stimulus object, read directly from disk (never recomputed or written).
f = fullfile(o.visualStimAnalysisFolder, 'StatisticsPerNeuron.mat');   % untagged figure cache
assert(isfile(f), 'SFig1_BallParameters: no Figure 1 cache %s (run Fig1_MBvsRG.m).', f);   % must exist
S = load(f);                                                      % cached statistics
assert(S.params.statsVersion == 10 && isequal(string(S.params.Lock{1}), string(figLock{1})) && ...
    isequal(S.params.Lock{2}, figLock{2}) && S.params.SpatialGridMode, ...
    'SFig1_BallParameters: %s is not a Figure 1 cache (version, lock or design differ).', f);   % Figure 1 design only
rw = o.ResponseWindow;                                            % cached condition matrices
end

function S = taggedStats(o, figParams, lock, tag)
% Figure 1 design with another Lock, written to StatisticsPerNeuron_<tag>.mat (computed once, then loaded).
skip = {'overwrite', 'returnDefaults', 'statsVersion', 'cacheTag', 'Lock'};   % not passed (internal or replaced)
fn = setdiff(fieldnames(figParams), skip, 'stable');              % Figure 1 parameters
args = cell(1, 2 * numel(fn));                                    % name-value list
for k = 1:numel(fn), args(2*k-1:2*k) = {fn{k}, figParams.(fn{k})}; end
S = o.StatisticsPerNeuron(args{:}, Lock = lock, cacheTag = tag, overwrite = false);   % tagged cache (never the figure cache)
assert(S.params.cacheTag == string(tag), 'SFig1_BallParameters: result is not from the %s cache.', tag);   % hard check
end

function phy = goodPhyIDs(o)
% Phy cluster IDs of the good units, in the order of every per-unit statistics array.
ps  = o.dataObj.convertPhySorting2tIc(o.spikeSortingFolder);      % phy sorting
phy = ps.phy_ID(string(ps.label') == 'good');                     % somatic units
phy = phy(:);                                                     % column
end

function R = unitRows(ex, animal, phy, cmp, level, s)
% One row per unit: p, z, split-half delta rate and per-block presence of one level.
n = numel(phy);                                                   % units of this recording
assert(numel(s.pvalsResponse) == n && numel(s.ZScoreU) == n && numel(s.DeltaRateCV) == n && numel(s.present) == n, ...
    'SFig1_BallParameters: rec %d %s %s has %d values for %d units.', ex, cmp, level, numel(s.ZScoreU), n);   % unit ordering invariant
R = table(repmat(ex, n, 1), repmat(animal, n, 1), phy, repmat(string(cmp), n, 1), repmat(string(level), n, 1), ...
    s.pvalsResponse(:), s.ZScoreU(:), s.DeltaRateCV(:), logical(s.present(:)), ...
    'VariableNames', {'exp','animal','phyID','comparison','level','p','z','dRate','present'});
end

function assertBalancedLevels(C, colNames, locks, ex, what)
% Every level must give the same number of conditions and the same trials per condition (same null).
cnt = cell(1, numel(locks));                                      % trials per condition, per level
for k = 1:numel(locks)
    [~, cat] = applyCategoryFocus(C, colNames, "all", locks{k});  % production trial selection
    cnt{k} = accumarray(cat, 1)';                                 % trials per condition
end
assert(all(cellfun(@(c) isequal(c, cnt{1}), cnt)) && all(cnt{1} == cnt{1}(1)), ...
    'SFig1_BallParameters: rec %d %s levels have unequal trials per condition.', ex, what);   % balanced and equal
end

function lab = speedLabel(v)
% "fast" for the Figure 1 speed (500 px/s), "slow" for 125 px/s.
assert(isscalar(v) && ismember(v, [125 500]), 'SFig1_BallParameters: unexpected speed %s.', mat2str(v));   % known speeds only
lab = "slow"; if v == 500, lab = "fast"; end
end

function ballIcon(ax, x, y, lum)
% Draw a ball of luminance lum (0 black, 1 white) on a grey square (the grey visual field), unclipped.
hold(ax, 'on');                                                   % keep the plotted data
axis(ax, 'manual');                                               % freeze the limits: an icon outside the axes must not stretch them
plot(ax, x, y, 's', 'MarkerSize', 22, 'MarkerFaceColor', [0.5 0.5 0.5], 'MarkerEdgeColor', 'none', 'Clipping', 'off');   % grey screen
plot(ax, x, y, 'o', 'MarkerSize', 13, 'MarkerFaceColor', lum * [1 1 1], 'MarkerEdgeColor', lum * [1 1 1], 'Clipping', 'off');   % the ball
end

function [J, frac] = pairLevels(U, cmp, la, lb, alpha)
% Pair two levels per unit by key (exp, phyID); keep units present at both and responsive to either.
Ua = U(U.comparison == cmp & U.level == la, {'exp','animal','phyID','p','z','dRate','present'});   % level A
Ub = U(U.comparison == cmp & U.level == lb, {'exp','phyID','p','z','dRate','present'});            % level B
assert(height(Ua) == height(Ub) && height(Ua) > 0, 'SFig1_BallParameters: %s levels have %d vs %d units.', cmp, height(Ua), height(Ub));
Ua = renamevars(Ua, {'p','z','dRate','present'}, {'pA','zA','dA','presA'});   % level-A names
Ub = renamevars(Ub, {'p','z','dRate','present'}, {'pB','zB','dB','presB'});   % level-B names
J = innerjoin(Ua, Ub, 'Keys', {'exp','phyID'});                   % pair by key, never by row position
assert(height(J) == height(Ua), 'SFig1_BallParameters: %s pairing lost units.', cmp);   % every unit paired
pres = J.presA & J.presB;                                         % present during the block at both levels
[g, ex, an] = findgroups(J.exp(pres), J.animal(pres));            % insertions with present units
frac = table(ex, an, splitapply(@numel, J.pA(pres), g), splitapply(@(p) mean(p < alpha), J.pA(pres), g), ...
    splitapply(@(p) mean(p < alpha), J.pB(pres), g), 'VariableNames', {'exp','animal','nPresent','fracA','fracB'});   % 0-denominator insertions never appear
J = J(pres & (J.pA < alpha | J.pB < alpha), :);                   % responsive to either level
assert(~any(isnan([J.zA; J.zB; J.dA; J.dB])), 'SFig1_BallParameters: %s has NaN z or delta rate in analysed units.', cmp);   % fail loudly
end

function r = bootTest(v, animal, exp, anAll, nBoot, seed)
% Hierarchical bootstrap of the mean (animal -> insertion -> observation): mean, 95% CI, two-tailed p.
v = v(:); assert(~any(isnan(v)), 'SFig1_BallParameters: NaN values in a bootstrap.');   % never drop silently
[ok, ai] = ismember(string(animal), anAll); assert(all(ok), 'SFig1_BallParameters: animal outside anAll.');   % animal index
rng(seed);                                                        % reproducible replicates
b = hierBootMatchFreq(v, nBoot, ai, double(exp));                 % (data, nrep, ANIMAL, INSERTION)
ci = prctile(b, [2.5 97.5]);                                      % 95% percentile CI
p = min(1, 2 * min(mean(b <= 0), mean(b >= 0)));                  % two-tailed p
r = table(numel(v), numel(unique(exp)), numel(unique(ai)), mean(v), ci(1), ci(2), p, ...
    'VariableNames', {'nUnits','nRec','nAnimals','mean','ciLo','ciHi','p'});
end

function A = perAnimal(cmp, measure, v, J)
% Mean of a per-unit value per animal, with its sign (directional consistency; no inference).
[g, an] = findgroups(J.animal);                                   % animals
A = table(repmat(string(cmp), numel(an), 1), repmat(string(measure), numel(an), 1), an, splitapply(@numel, v, g), ...
    splitapply(@(e) numel(unique(e)), J.exp, g), splitapply(@mean, v, g), ...
    'VariableNames', {'comparison','measure','animal','nUnits','nRec','mean'});   % units, recordings, mean per animal
A.sign = sign(A.mean);                                            % +1 = level A higher
end

function f = pFloor(k)
% Smallest two-tailed hierarchical-bootstrap p when one of k animals has a mean <= 0: ~2 / k^k.
% With one animal there is no animal level to resample: NaN (the CI is within-animal only).
f = NaN; if k > 1, f = min(1, 2 / k^k); end
end

function s = exploratoryNote(nAn, nRec)
% Panel title suffix: animals, recordings and the p floor (or the within-animal caveat).
if nAn > 1
    s = sprintf('EXPLORATORY (%d animals, %d recordings; p floor ~%.2g if one animal disagrees)', nAn, nRec, pFloor(nAn));
else
    s = sprintf('EXPLORATORY (1 animal, %d recordings; CI and p within-animal only)', nRec);
end
end

function T = sessionSurvey(ex, kind, o)
% Stimulus parameters of one session (by value): luminances, sizes, speeds, trajectories, background.
V = o.VST; [~, fn] = fileparts(o.visualStimulationFile);          % stimulus parameters and file name
u2s = @(x) strjoin(string(unique(x(:)')), '/');                   % unique values as text
if kind == "SB"
    T = table(ex, kind, string(fn), u2s(V.luminosities), u2s(V.rectLuminosity), "tilingRatio " + u2s(V.tilingRatios), "", "", "", ...
        V.visualFieldBackgroundLuminance, numel(V.luminosities), ...
        'VariableNames', {'exp','session','file','lumCode','lumPixel','size','speed','nOffsets','nDirections','background','nTrials'});
else
    lum = 255 + 0 * V.directions; if isfield(V, 'Luminosities'), lum = V.Luminosities; end   % old files: white only
    T = table(ex, kind, string(fn), u2s(lum), u2s(lum), u2s(V.ballSizes) + " px", u2s(V.speeds) + " px/s", ...
        string(numel(unique(V.offsets))), string(numel(unique(V.directions))), V.visualFieldBackgroundLuminance, numel(V.directions), ...
        'VariableNames', {'exp','session','file','lumCode','lumPixel','size','speed','nOffsets','nDirections','background','nTrials'});
end
end
