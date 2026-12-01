%% SUPPLEMENTARY FIGURE 6 — Are units that are close on the probe also close on the screen? (all animals)
% Same within-recording pair test as Fig6_RFPosition.m section (d) (rfPairDistanceTest), but with probe-geometry
% distance (Kilosort channel_positions, um), which needs no brain scan, so every recording with RF centres enters.
% In the four scanned animals probe and atlas distance gave the same answer (2026-11-27). Moving ball only (its
% centres are reliable). All units of a recording share one eye position, so eye position cannot create the effect.
%   Pogona: the Figure 2 recordings (9x9 moving ball, white) and unit set (responsive to MB, present in both the MB
%           and SB blocks, no stripe RF, defined centre), 6 animals.
%   Laudakia (separate, not pooled): 9x9 moving-ball recordings of Figure 7 (SA8 44, 45, 47, 48; SA9 56; SA11 98);
%           units responsive to MB at the figure speed and present in the MB block; stripe RFs are NOT excluded
%           (stripe detection was not run for Laudakia).
% Outputs: SFig6_rf_pairdist_all.csv (+ _perRecording), sfig6_rf_pairdist_pogona.jpg, sfig6_rf_pairdist_laudakia.jpg.

d = figureDesign();                                               % shared design
paperFigPrefix('sfig6');                                          % supplementary panels: sfig6_<name>
posSets = struct('name', "probe", 'cols', ["probeX" "probeY"]);   % probe-geometry distance
T = table(); PRall = table();                                     % tests and per-recording rho of both species

%% Pogona: the Figure 2 recordings and units
exps = intersect(d.exps, [40:43, 49:54, 64:66, 68:85, 87:97]);    % 9x9 MB recordings (as Fig2_SpatialTuning.m)
L2 = load('W:\Large_scale_mapping_NP\lizards\Combined_lizard_analysis\Ex_40-97_SpatialTuningIndex_linearlyMovingBall-rectGrid_RF_prefDir_allResp_splitHalf_presence.mat', 'tbl', 'stripeMBRatioThr');   % Figure 2 table and its MB stripe calibration
assert(isfield(L2, 'stripeMBRatioThr') && abs(L2.stripeMBRatioThr - figureDesign().stripeMBRatioThr) < 1e-12, ...
    'Figure 2 cache has MB stripes without the empirical threshold (before 2026-11-29): rerun Fig2_SpatialTuning first.');   % calibrated MB stripes only (fail loudly)
t2 = L2.tbl(L2.tbl.onOff == 1 & L2.tbl.sizeIdx == 1 & L2.tbl.lumValue == 255 & L2.tbl.stimulus == "linearlyMovingBall", :);   % white, ON, size 1, MB
t2.exp = str2double(string(t2.experimentNum));                    % numeric recording ID (categorical -> value)
t2 = t2(ismember(t2.exp, exps), {'exp','phyID','isStripe'});      % Figure 2 MB units
P = rfUnits(t2, exps, fullfile(d.paperFigs, 'SFig6_rf_centres_all.mat'));   % RF centres + probe positions
res = rfPairDistanceTest(P, posSets);                             % within-recording pair test
res.tests.species = repmat("Pogona", height(res.tests), 1); T = [T; res.tests];
res.perRecording.species = repmat("Pogona", height(res.perRecording), 1); PRall = [PRall; res.perRecording];
anP = unique(string({res.recs.animal})); fig = plotRFPairDistance(res, anP, animalColours(anP), ...
    'Distance between the two units on the probe (\mum)', '');   % no figure title (2026-11-30 talk feedback: the slide caption carries it)
exportgraphics(fig, fullfile(d.paperFigs, [paperFigPrefix() 'rf_pairdist_pogona.jpg']), 'Resolution', 300);
axs = flipud(findobj(fig, 'Type', 'axes'));                       % [binned curve, per-recording rho] (creation order)
tileName = ["rf_pairdist_pogona_bins", "rf_pairdist_pogona_perRec"];
for k = 1:numel(axs)                                              % one image per panel, titles left to the slide text
    title(axs(k), '');
    exportgraphics(axs(k), fullfile(d.paperFigs, [paperFigPrefix() char(tileName(k)) '.jpg']), 'Resolution', 300);
end

%% Laudakia: 9x9 moving-ball recordings of Figure 7
expsSA = [44 45 47 48 56 98];                                     % SA8, SA9 (56), SA11 (98)
tS = table();
for ex = expsSA                                                   % responsive + present MB units at the figure speed
    o = linearlyMovingBallAnalysis(loadNPclassFromTable(ex));
    S = o.StatisticsPerNeuron;                                    % figure-design statistics (bare call: cached)
    f = fieldnames(S); f = f(startsWith(string(f), "Speed")); s = S.(f{mbSpeedIndex(f, o.ResponseWindow)});   % figure speed
    ps = o.dataObj.convertPhySorting2tIc(o.spikeSortingFolder); phy = ps.phy_ID(string(ps.label') == 'good');   % good units, stats order
    assert(numel(phy) == numel(s.pvalsResponse), 'SFig6_RFPairDistance: exp %d stats/units mismatch.', ex);   % alignment
    k = s.pvalsResponse(:) < 0.05 & logical(s.present(:));        % responsive and present in the MB block
    tS = [tS; table(repmat(ex, sum(k), 1), phy(k), false(sum(k), 1), 'VariableNames', {'exp','phyID','isStripe'})];   %#ok<AGROW>
end
PS = rfUnits(tS, expsSA, fullfile(d.paperFigs, 'SFig6_rf_centres_SA.mat'));   % RF centres + probe positions
resS = rfPairDistanceTest(PS, posSets);                           % same test
resS.tests.species = repmat("Laudakia", height(resS.tests), 1); T = [T; resS.tests];
resS.perRecording.species = repmat("Laudakia", height(resS.perRecording), 1); PRall = [PRall; resS.perRecording];
anS = unique(string({resS.recs.animal})); fig = plotRFPairDistance(resS, anS, animalColours(anS), ...
    'Distance between the two units on the probe (\mum)', 'Laudakia: units close on the probe vs close on the screen (moving ball)');
exportgraphics(fig, fullfile(d.paperFigs, [paperFigPrefix() 'rf_pairdist_laudakia.jpg']), 'Resolution', 300);

disp(T); writetable(T, fullfile(d.paperFigs, 'SFig6_rf_pairdist_all.csv'));   % every test
writetable(PRall, fullfile(d.paperFigs, 'SFig6_rf_pairdist_all_perRecording.csv'));   % rho per recording

%% Local functions
function P = rfUnits(units, exps, cacheF)
% RF centres (moving ball) of the given units plus their probe position. units: exp, phyID, isStripe.
if isfile(cacheF)                                                 % RF centres are slow: cached per recording list
    C = load(cacheF, 'R', 'exps'); assert(isequal(C.exps, exps), 'SFig6_RFPairDistance: centre cache %s has another recording list: delete it.', cacheF);
    R = C.R;
else
    R = getUnitRFCentres(exps); save(cacheF, 'R', 'exps');        % one row per good unit x stimulus
end
R = R(R.stim == "MB", {'exp','phyID','animal','rfX','rfY'});      % moving-ball centres
n0 = height(units);
P = innerjoin(units, R, 'Keys', {'exp','phyID'});                 % pair by key, never by row
assert(height(P) == n0, 'SFig6_RFPairDistance: %d units have no RF-centre row.', n0 - height(P));   % no silent drop
P = P(~P.isStripe & ~isnan(P.rfX) & ~isnan(P.rfY), :);            % no stripe RF (no point centre), defined centre
P.chKS = nan(height(P), 1); P.probeX = nan(height(P), 1); P.probeY = nan(height(P), 1);
for ex = unique(P.exp)'                                           % Kilosort channel and its probe position
    o = linearlyMovingBallAnalysis(loadNPclassFromTable(ex));      % MB object (sorting folder)
    ci = readtable(fullfile(o.spikeSortingFolder, 'cluster_info.tsv'), 'FileType', 'delimitedtext');   % phy cluster table
    pos = readNPY(fullfile(o.spikeSortingFolder, 'channel_positions.npy'));   % [nChannels x 2] (um)
    ii = find(P.exp == ex); [ok, row] = ismember(P.phyID(ii), ci.cluster_id);
    assert(all(ok), 'SFig6_RFPairDistance: exp %d: %d units missing from cluster_info.tsv.', ex, sum(~ok));   % alignment
    ch = ci.ch(row); assert(all(ch >= 0 & ch < size(pos, 1)), 'SFig6_RFPairDistance: exp %d channel outside channel_positions.', ex);
    P.chKS(ii) = ch; P.probeX(ii) = pos(ch + 1, 1); P.probeY(ii) = pos(ch + 1, 2);   % ch is 0-based
end
end
