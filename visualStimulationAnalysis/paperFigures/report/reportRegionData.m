function R = reportRegionData()
% reportRegionData  Per-unit tables behind the atlas-region panels of the committee report (2026-12-02).
%   Copies the data preparation of Fig6_RegionExploratory.m (same files, same joins, nothing recomputed) so that
%   ReportFig7 / ReportSFig10 can redraw the panels. Returns a struct with M (unit x stimulus measures with region),
%   D (unit table), anAll (animals), mbsb (MB - SB pairs), mb2 (Figure 2 table, MB), u5 (Figure 5 table, MB), abbr (map).
d = figureDesign();                                               % shared design
L = load(fullfile(d.paperFigs, 'Fig6_atlas_units.mat'), 'M', 'D');   % per-unit table written by Fig6_Depth.m
longNames  = ["anterior dorsal ventricular ridge", "striatum", "claustrum", "basal forebrain", "anterior dorsal cortex", "posterior dorsal cortex"];   % atlas names
shortNames = ["aDVR", "Str", "Cla", "BF", "ADC", "PDC"];          % report abbreviations (defined in the figure legend)
M = labelRegions(L.M, longNames, shortNames);                     % unit x stimulus measures with M.reg
D = labelRegions(L.D, longNames, shortNames);                     % unit table with D.reg
L2 = load('W:\Large_scale_mapping_NP\lizards\Combined_lizard_analysis\Ex_40-97_SpatialTuningIndex_linearlyMovingBall-rectGrid_RF_prefDir_allResp_splitHalf_presence.mat', 'tbl', 'stripeMBRatioThr');   % Figure 2 table
assert(isfield(L2, 'stripeMBRatioThr') && abs(L2.stripeMBRatioThr - d.stripeMBRatioThr) < 1e-12, 'reportRegionData: Figure 2 cache without the calibrated MB stripes.');   % calibrated stripes only
t2 = L2.tbl(L2.tbl.onOff == 1 & L2.tbl.sizeIdx == 1 & L2.tbl.lumValue == 255, :);   % white only
t2.exp = str2double(string(t2.experimentNum));                    % numeric recording ID (categorical -> value)
mb2 = innerjoin(t2(t2.stimulus == "linearlyMovingBall", {'exp','phyID','L_amplitude_diff','stripeBestScore','stripeNullThr'}), ...
    D(:, {'exp','phyID','animal','reg'}), 'Keys', {'exp','phyID'});   % MB units of the atlas animals (pair by key)
assert(all(mb2.stripeNullThr(~isnan(mb2.stripeNullThr)) > 0), 'reportRegionData: non-positive stripe threshold.');   % ratio defined
mb2.stripeRatio = mb2.stripeBestScore ./ mb2.stripeNullThr;       % stripe score / own 95th-percentile null
L5 = load(fullfile(d.paperFigs, 'Fig5_directionTuning_units.mat'), 'U');   % Figure 5 per-unit table
u5 = L5.U(L5.U.stim == "MB" & L5.U.responsive & L5.U.present & ~isnan(L5.U.DSIcorr), {'exp','phyID','DSIcorr','OSIcorr','pOSI'});   % analysable MB units
u5 = innerjoin(u5, D(:, {'exp','phyID','animal','reg'}), 'Keys', {'exp','phyID'});   % atlas animals only
mbsb = innerjoin(M(M.stim == "MB", {'exp','phyID','animal','reg','z','responsive','present'}), ...
    renamevars(M(M.stim == "RG", {'exp','phyID','z','responsive','present'}), {'z','responsive','present'}, {'zRG','respRG','presRG'}), ...
    'Keys', {'exp','phyID'});                                     % pair MB and SB by key
mbsb = mbsb(mbsb.present & mbsb.presRG & (mbsb.responsive | mbsb.respRG), :);   % present in both, responsive to either
R = struct('M', M, 'D', D, 'anAll', unique(M.animal), 'mbsb', mbsb, 'mb2', mb2, 'u5', u5, ...
    'regAll', [shortNames, "Unl."], 'regShow', ["aDVR", "Str", "Cla", "Unl."]);   % region order and the testable regions
R.M.reg(R.M.reg == "Unlabelled") = "Unl."; R.D.reg(R.D.reg == "Unlabelled") = "Unl.";   % short name of the grey category
R.mbsb.reg(R.mbsb.reg == "Unlabelled") = "Unl."; R.mb2.reg(R.mb2.reg == "Unlabelled") = "Unl."; R.u5.reg(R.u5.reg == "Unlabelled") = "Unl.";
end

function T = labelRegions(T, longNames, shortNames)
% Add T.reg: short region name, or "Unlabelled" for atlas ID 0 / -1 (copy of Fig6_RegionExploratory.m).
T.reg = repmat("Unlabelled", height(T), 1);                       % default: unlabelled
[tf, loc] = ismember(string(T.region), longNames);                % atlas names known to the figure
T.reg(tf) = shortNames(loc(tf));                                  % short names
assert(all(tf == T.regionKnown), 'reportRegionData: %d units sit in a labelled region not in the name list.', sum(tf ~= T.regionKnown));   % no silent mislabel
end
