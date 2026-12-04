function reportFig6Cache()
% reportFig6Cache  Add the DSI/OSI 95th-percentile columns to the Figure 5 per-unit cache (2026-12-02).
%   Recomputes directionTuningUnits exactly as Fig5_DirectionTuning.m (same loop, nPerm 2000, seed 1 per call), then
%   asserts that every column of the old cache is bit-identical, and only then saves the new table (old file backed up).
d = figureDesign();                                               % shared design
cacheF = fullfile(d.paperFigs, 'Fig5_directionTuning_units.mat'); % per-unit cache of the paper
bakF = fullfile(d.paperFigs, 'Fig5_directionTuning_units_before_DSIvsThr_20261202.mat');   % backup of the old cache
Old = load(cacheF, 'U'); Old = Old.U;                             % old table
if ismember('DSIvsThr', Old.Properties.VariableNames), disp('cache already has DSIvsThr: nothing to do'); return, end   % no recompute needed
if ~isfile(bakF), copyfile(cacheF, bakF); end                     % back up first
stims = ["MB", "SDGm", "MBR"]; ctor = {@linearlyMovingBallAnalysis, @StaticDriftingGratingAnalysis, @linearlyMovingBarAnalysis};   % as Fig 5
U = table();                                                      % one row per unit x stimulus
for ex = d.exps
    NP = loadNPclassFromTable(ex);                                % recording
    animal = string(regexp(NP.recordingName, '(PV|SA)\d+', 'match', 'once'));   % animal ID
    for s = 1:numel(stims)
        if stims(s) == "SDGm" && ~ismember(ex, d.expsSDG), continue, end   % recordings 1, 8 out of gratings
        try
            o = ctor{s}(NP); o.ResponseWindow;                    % stimulus object (errors if absent)
        catch
            continue                                              % stimulus not recorded here
        end
        Ts = directionTuningUnits(o, stims(s), nPerm=2000);       % per-unit tuning (new columns included)
        Ts.exp = repmat(ex, height(Ts), 1); Ts.animal = repmat(animal, height(Ts), 1);   % identifiers
        U = [U; Ts];                                              %#ok<AGROW>
        fprintf('rec %d %s done\n', ex, stims(s));                % progress
    end
end
assert(height(U) == height(Old), 'reportFig6Cache: %d rows now, %d in the old cache.', height(U), height(Old));   % same unit universe
for v = string(Old.Properties.VariableNames)                      % every old column must be identical
    assert(isequaln(U.(v), Old.(v)), 'reportFig6Cache: column %s differs from the old cache.', v);   % bit-identical (NaN equal)
end
fprintf('all %d old columns bit-identical over %d rows\n', width(Old), height(Old));   % report
save(cacheF, 'U');                                                % new cache = old columns + 4 new ones
disp('saved'); 
end
