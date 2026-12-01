%% FIGURE 6 (exploratory) - every response property per atlas region (2026-11-30, talk feedback)
% The supervisor asked how all response properties are organised in the pallium, not only MB - SB.
% This script (run AFTER Fig2_SpatialTuning, Fig5_DirectionTuning and Fig6_Depth, whose outputs it reads):
%   (1) tests the measures that are NOT in the Figure 6 family (Fig6_Region.m) with the same
%       within-recording region contrast (regionContrastTest), as a SEPARATE Benjamini-Hochberg family
%       labelled exploratory (user, 2026-11-30: the existing family and its q-values stay unchanged):
%       MB stripe score / own shuffle threshold, MB OSI (chance-corrected), MB orientation-selective,
%       MG (SDGm) z and SG (SDGs) z of responsive units;
%   (2) draws per-region swarms of eight properties for the talk (two figures of four panels):
%       MB - SB z, MB stripe score, MB tuning index, MB DSI | MB OSI, MG z, MBR z, SG z.
% Both added after seeing earlier results: exploratory, no claim rests on them. SG (SDGs) has 2 responsive units in the
% atlas animals, so the talk panel shows SB z instead (the SG test row stays in the table, untestable).

d = figureDesign();                                               % shared design
paperFigPrefix('fig6');                                           % saved panels are named fig6_<panel>
s = figStyle();                                                   % shared font sizes
L = load(fullfile(d.paperFigs, 'Fig6_atlas_units.mat'), 'M', 'D');   % per-unit table written by Fig6_Depth.m
longNames  = ["anterior dorsal ventricular ridge", "striatum", "claustrum", "basal forebrain", "anterior dorsal cortex", "posterior dorsal cortex"];   % atlas names (as Fig6_Region)
shortNames = ["aDVR", "Striatum", "Claustrum", "Basal forebr.", "Ant. dors. ctx", "Post. dors. ctx"];   % panel names
regAll = [shortNames, "Unlabelled"];                              % x order (grey category last)
testRegs = ["aDVR", "Striatum", "Claustrum"];                     % regions with enough animals for a test (as Fig6_Region)
regShow = [testRegs, "Unlabelled"];                               % talk panels: the other regions have 2 animals and <= 12 units
M = labelRegions(L.M, longNames, shortNames);                     % unit x stimulus measures with M.reg
D = labelRegions(L.D, longNames, shortNames);                     % unit table with D.reg
anAll = unique(M.animal);                                         % animal order for colours
rng(1);                                                           % reproducible permutations and bootstrap (as Fig6_Region)

%% Inputs: Figure 2 table (tuning index, stripe score) and Figure 5 table (DSI, OSI)
L2 = load('W:\Large_scale_mapping_NP\lizards\Combined_lizard_analysis\Ex_40-97_SpatialTuningIndex_linearlyMovingBall-rectGrid_RF_prefDir_allResp_splitHalf_presence.mat', 'tbl', 'stripeMBRatioThr');   % Figure 2 (as Fig6_Region)
assert(isfield(L2, 'stripeMBRatioThr') && abs(L2.stripeMBRatioThr - d.stripeMBRatioThr) < 1e-12, ...
    'Figure 2 cache without the calibrated MB stripes: rerun Fig2_SpatialTuning first.');   % calibrated stripes only
t2 = L2.tbl(L2.tbl.onOff == 1 & L2.tbl.sizeIdx == 1 & L2.tbl.lumValue == 255, :);   % white only
t2.exp = str2double(string(t2.experimentNum));                    % numeric recording ID (categorical -> value)
mb2 = innerjoin(t2(t2.stimulus == "linearlyMovingBall", {'exp','phyID','L_amplitude_diff','stripeBestScore','stripeNullThr'}), ...
    D(:, {'exp','phyID','animal','reg'}), 'Keys', {'exp','phyID'});   % MB units of the atlas animals
assert(all(mb2.stripeNullThr(~isnan(mb2.stripeNullThr)) > 0),'Fig6_RegionExploratory: non-positive stripe threshold.');   % ratio defined
mb2.stripeRatio = mb2.stripeBestScore ./ mb2.stripeNullThr;       % stripe score / own 95th-percentile null (Fig 2 swarm)
L5 = load(fullfile(d.paperFigs, 'Fig5_directionTuning_units.mat'), 'U');   % Figure 5 per-unit table
u5 = L5.U(L5.U.stim == "MB" & L5.U.responsive & L5.U.present & ~isnan(L5.U.DSIcorr), {'exp','phyID','DSIcorr','OSIcorr','pOSI'});
u5 = innerjoin(u5, D(:, {'exp','phyID','animal','reg'}), 'Keys', {'exp','phyID'});   % atlas animals only
mbsb = innerjoin(M(M.stim == "MB", {'exp','phyID','animal','reg','z','responsive','present'}), ...
    renamevars(M(M.stim == "RG", {'exp','phyID','z','responsive','present'}), {'z','responsive','present'}, {'zRG','respRG','presRG'}), ...
    'Keys', {'exp','phyID'});                                     % pair MB and SB by key (as Fig6_Region)
mbsb = mbsb(mbsb.present & mbsb.presRG & (mbsb.responsive | mbsb.respRG), :);   % present in both, responsive to either
resp = @(st) M(M.stim == st & M.present & M.responsive, :);       % responsive units of one stimulus

%% (1) Exploratory region tests: measures outside the Figure 6 family
ex = struct('name', {}, 'T', {}, 'y', {});                        % exploratory measures
a = mb2(~isnan(mb2.stripeRatio), :); ex(end+1) = struct('name', "MB: stripe score / threshold", 'T', a, 'y', a.stripeRatio);
ex(end+1) = struct('name', "MB: OSI", 'T', u5, 'y', u5.OSIcorr);  % chance-corrected orientation selectivity
ex(end+1) = struct('name', "MB: orientation-selective", 'T', u5, 'y', double(u5.pOSI < 0.05));   % binary
for st = ["SDGm", "SDGs"]
    r = resp(st); lab = "MG"; if st == "SDGs", lab = "SG"; end    % paper names
    ex(end+1) = struct('name', lab + ": z", 'T', r, 'y', r.z);    %#ok<SAGROW> z of responsive units
end
tests = table();                                                  % one row per exploratory test
for k = 1:numel(ex)
    T = ex(k).T; y = ex(k).y(:);                                  % this measure
    assert(numel(y) == height(T), '%s: values and units differ in length.', ex(k).name);   % alignment invariant
    keep = T.reg ~= "Unlabelled";                                 % labelled units only (as Fig6_Region)
    for rr = testRegs
        R = regionContrastTest(y(keep), T.reg(keep) == rr, T.exp(keep), T.animal(keep));   % within-recording contrast
        tests = [tests; table(ex(k).name, rr, R.diff, R.ciLo, R.ciHi, R.p, R.pBoot, R.nIn, R.nOut, R.nRec, R.nAnimals, string(R.note), ...
            'VariableNames', {'measure','region','diff','ciLo','ciHi','p','pBoot','nIn','nOut','nRec','nAnimals','note'})];   %#ok<AGROW>
    end
end
ok = ~isnan(tests.p);                                             % tests that could be run
tests.qBH_exploratory = nan(height(tests), 1);                    % BH within THIS family only
tests.qBH_exploratory(ok) = bhAdjust(tests.p(ok));                % separate from the Figure 6 family
disp(tests);                                                      % console
writetable(tests, fullfile(d.paperFigs, 'Fig6_region_tests_exploratory.csv'));   % supplementary table

%% (2) Talk panels: per-region swarms of eight properties
P = { ...                                                         % {table, values, stimulus icon, y label}
    mbsb, mbsb.z - mbsb.zRG, "MB", 'z_{MB} - z_{SB}'; ...
    mb2(~isnan(mb2.stripeRatio), :), mb2.stripeRatio(~isnan(mb2.stripeRatio)), "MB", 'Stripe score / threshold'; ...
    mb2(~isnan(mb2.L_amplitude_diff), :), mb2.L_amplitude_diff(~isnan(mb2.L_amplitude_diff)), "MB", 'Spatial tuning index'; ...
    u5, u5.DSIcorr, "MB", 'DSI - chance'; ...
    u5, u5.OSIcorr, "MB", 'OSI - chance'; ...
    resp("SDGm"), resp("SDGm").z, "MG", 'z-score'; ...
    resp("MBR"), resp("MBR").z, "MBR", 'z-score'; ...
    resp("RG"), resp("RG").z, "SB", 'z-score'};                    % SB, not SG: SG has 2 responsive units in the atlas animals
names = ["MBminusSB_stripe_tuning_DSI", "OSI_MG_MBR_SB"];         % two figures of four panels
st = table();                                                     % swarm numbers (supplement)
for fi = 1:2
    f = figure('Color', 'w', 'Units', 'centimeters', 'Position', [2 2 26 14]);   % one slide wide
    tl = tiledlayout(f, 2, 2, 'TileSpacing', 'loose', 'Padding', 'compact');   % four panels
    for k = (fi - 1) * 4 + (1:4)
        T = P{k, 1}; y = P{k, 2}(:);                              % units and values
        assert(numel(y) == height(T), 'Panel %d: values and units differ in length.', k);   % alignment invariant
        inR = ismember(T.reg, regShow);                           % talk panels: testable regions + unlabelled only
        tb = table(y(inR), categorical(T.reg(inR), regShow, 'Ordinal', true), T.animal(inR), T.exp(inR), ...
            'VariableNames', {'value', 'group', 'animal', 'insertion'});   % plotGroupSwarm input
        ax = nexttile(tl);                                        % this panel
        g = plotGroupSwarm(ax, tb, level="unit", anAll=anAll, ylabel=P{k, 4}, clipPct=99, shortLabels=true);   % swarm + CI, name + n only
        title(ax, ' ', 'FontSize', 22);                           % empty title: room above the panel for the stimulus icon
        g.panel = repmat(string(P{k, 4}) + " (" + P{k, 3} + ")", height(g), 1); st = [st; g]; %#ok<AGROW> numbers
        ax.FontSize = s.axes; ax.YLabel.FontSize = s.label;      % shared sizes
        drawnow;                                                  % final layout before placing the icon
        stimIcon(ax, ax.XLim(1), ax.YLim(2), P{k, 3}, sizeCm=0.8, dxCm=0.45, dyCm=0.55);   % stimulus icon above the panel's top-left
    end
    vsP = linearlyMovingBallAnalysis(loadNPclassFromTable(97));   % any stimulus object (printFig is a VStimAnalysis method)
    vsP.printFig(f, "RegionSwarms_" + names(fi), PaperFig=true);   % fig6_RegionSwarms_<name>.jpg
end
writetable(st, fullfile(d.paperFigs, 'Fig6_region_swarms_exploratory.csv'));   % swarm means and CIs

%% ---------------------------------------------------------------------------------------------
function T = labelRegions(T, longNames, shortNames)
% Add T.reg: short region name, or "Unlabelled" for atlas ID 0 / -1 (copy of Fig6_Region.m labelRegions).
T.reg = repmat("Unlabelled", height(T), 1);                       % default: unlabelled
[tf, loc] = ismember(string(T.region), longNames);                % atlas names known to the figure
T.reg(tf) = shortNames(loc(tf));                                  % short names
assert(all(tf == T.regionKnown), 'Fig6_RegionExploratory: %d units sit in a labelled region not in the name list.', sum(tf ~= T.regionKnown));   % no silent mislabel
end

function q = bhAdjust(p)
% Benjamini-Hochberg adjusted p-values (copy of Fig6_Region.m bhAdjust).
[ps, o] = sort(p(:)); m = numel(ps);                              % sorted p-values and their order
qs = min(1, cummin(ps .* m ./ (1:m)', 'reverse'));               % step-up adjustment
q = zeros(m, 1); q(o) = qs;                                       % back to the input order
end
