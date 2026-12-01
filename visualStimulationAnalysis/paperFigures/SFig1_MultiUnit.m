%% SUPPLEMENTARY — multi-unit (BombCell 'MUA') replication of the main comparisons (Figures 1, 3, 4, 7)
% The main analysis uses BombCell single units ('good'). Here the SAME recordings, stimuli, windows,
% statistics and unit-presence rule (per-block presence >= 0.7) are run on the BombCell multi-unit
% clusters instead: analysisVariant('mua') reads labels from <sorting parent>\mua_<sorting folder>, written by
% makeMUAVariantLabels (BombCell MUA -> GOOD, GOOD -> NOISE; NOISE and NON-SOMA unchanged; single units
% are excluded, not mixed in). Caches: <stim>_Analysis_mua; pooled structs, figures and leave-one-animal-out
% tables: Paper_figs\Sensitivity_mua (analysisVariant). Main labels, caches and figures are not touched.
% Needs makeMUAVariantLabels(exps) to have been run first (VStimAnalysis refuses a variant without labels).
% Every comparison is run twice, as in the main scripts: responsive units, and allPresentUnits=true
% (selection-free: every unit present in both blocks). The arguments are copied from the main scripts:
%   Fig 1  MB-RG on d.exps                  : Fig1_MBvsRG.m  lines 16, 22, 27, 29 (markUnits omitted: it marks
%                                             example units by position in the single-unit list)
%   Fig 3  SDGm-SDGs on d.expsSDG           : Fig3_MovingVsStatic.m  lines 15, 18, 23, 25
%   Fig 4  RG-SDGs on d.expsSDG             : Fig4_Locality.m  lines 18-22
%          MB-MBR on d.exps                 : Fig4_Locality.m  lines 31-35
%          MB-SDGm on d.expsSDG             : Fig4_Locality.m  lines 40-44
%   Fig 7  Laudakia MB-RG on [28:32 44 45 47 48 56 98]  : Fig7_SA.m  lines 30-34
%          Laudakia SDGm-SDGs on [28:32 56]             : Fig7_SA.m  lines 39-45 (loop's first pair only)
% Recordings 1 and 8 are excluded from gratings via d.expsSDG; Lock = d.lock(stims) (luminosity 255 for MB, RG).
% Not run by the figure scripts: this recomputes the statistics of every recording (long batch).

analysisVariant('mua');                                           % all objects built below use the multi-unit labels/caches
try
    d = figureDesign();                                           % shared design; d.paperFigs -> Paper_figs\Sensitivity_mua
    paperFigPrefix('sfig1_MUA');                                  % saved panels are named sfig1_MUA_<panel>
    expsSA    = [28:32 44 45 47 48 56 98];                        % Laudakia MB-RG recordings (Fig7_SA.m expsMBSB)
    expsSASDG = [28:32 56];                                       % Laudakia recordings with usable gratings (Fig7_SA.m expsSDG)

    % one row per comparison: {recordings, stimulus pair, LOAO label, LOAO file stem}
    jobs = { ...
        d.exps,    {'MB', 'RG'},     'MUA Figure 1 MB-SB',          'LeaveOneAnimalOut_MUA_Fig1_MB-RG'; ...        % Fig 1
        d.expsSDG, {'SDGm', 'SDGs'}, 'MUA Figure 3',                'LeaveOneAnimalOut_MUA_SDGm-SDGs'; ...         % Fig 3
        d.expsSDG, {'RG', 'SDGs'},   'MUA Figure 4 static',         'LeaveOneAnimalOut_MUA_RG-SDGs'; ...           % Fig 4 static locality
        d.exps,    {'MB', 'MBR'},    'MUA Figure 4 MB-MBR',         'LeaveOneAnimalOut_MUA_MB-MBR'; ...            % Fig 4 moving locality (bar)
        d.expsSDG, {'MB', 'SDGm'},   'MUA Figure 4 MB-SDGm',        'LeaveOneAnimalOut_MUA_MB-SDGm'; ...           % Fig 4 moving locality (grating)
        expsSA,    {'MB', 'RG'},     'MUA Figure 7 MB-SB',          'LeaveOneAnimalOut_MUA_SA_MB-RG'; ...          % Fig 7 MB vs SB
        expsSASDG, {'SDGm', 'SDGs'}, 'MUA Figure 7 SDGm-SDGs',      'LeaveOneAnimalOut_MUA_SA_SDGm-SDGs'};         % Fig 7 gratings (2 animals)
    for j = 1:size(jobs, 1)                                       % each comparison in turn
        exps  = jobs{j, 1};                                       % recordings of this comparison
        stims = jobs{j, 2};                                       % compared stimuli
        assert(numel(stims) == 2, 'SFig1_MultiUnit: each job compares two stimuli.');   % ComparePairs takes a pair
        args = [d.statsArgs, {'ComparePairs', stims, 'Lock', d.lock(stims)}];   % same call as the main scripts
        % responsive units
        AllExpAnalysis(exps, args{:});                            % per-recording stats + pooled comparison (multi-unit labels)
        leaveOneAnimalOut(d.structPath(exps, stims), figLabel=jobs{j, 3}, outName=jobs{j, 4});   % leave-one-animal-out
        % selection-free check: every unit present in both blocks
        AllExpAnalysis(exps, args{:}, allPresentUnits=true);      % all present units, no responsiveness filter
        leaveOneAnimalOut(strrep(d.structPath(exps, stims), '_analysisStruct.mat', '_allPresent_analysisStruct.mat'), ...
            figLabel=[jobs{j, 3} ' (all present units)'], outName=[jobs{j, 4} '_allPresent']);   % its own LOAO table
    end
catch ME
    analysisVariant('');                                          % never leave the session in the variant
    rethrow(ME);                                                  % show the original error
end
analysisVariant('');                                              % back to the main analysis
