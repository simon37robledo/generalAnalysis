%% SUPPLEMENTARY to Figure 1 - onset vs crossing responses to the moving ball (2026-11-30, EXPLORATORY)
% Prompted by the lab-meeting talk (30 Nov): MB rasters look bimodal, with a response when the ball
% appears (onset) and one when it crosses the receptive field. Designed after seeing the rasters: post hoc.
%   (1) MB onset vs SB ON, same test: the first 300 ms after onset of each stimulus, fixed window,
%       max over conditions after the sign flip (SpatialGridMode=false; SB without its OFF window).
%       Asks whether the MB > SB result is only due to the longer moving-ball response.
%   (2) Classes of MB units: onset test (1) vs the main grid ("crossing") test - onset only / crossing
%       only / both, among units present in the MB block. Descriptive.
% Caveat: edge cells are crossed ~230 ms after onset in the entering directions, so the onset window
% also holds crossing responses of units with an edge RF (counted below).
% Tagged caches (StatisticsPerNeuron_onset300.mat) and outputs (_onset300); figure caches untouched.

d = figureDesign();                                               % shared design
paperFigPrefix('sfig1_onset');                                    % panels named sfig1_onset_<panel>
tag   = "onset300";                                               % cache / output tag
stims = {'MB', 'RG'};                                             % moving vs static ball
args  = d.statsArgs;                                              % figure arguments, then the onset design:
args{find(strcmp(args, 'SpatialGridMode')) + 1} = false;          % fixed window from onset (not the grid test)
args{find(strcmp(args, 'offWindowStims')) + 1}  = {};             % SB: ON window only, as MB
args = [args, {'ComparePairs', stims, 'Lock', d.lock(stims), 'BaseRespWindow', 300, 'statsTag', tag}];   % 300 ms, tagged

%% (1) MB onset vs SB ON, responsive units and all present units, with leave-one-animal-out
[~, sumOn] = AllExpAnalysis(d.exps, args{:});                     % per-recording tagged stats + pooled comparison
fOn = strrep(d.structPath(d.exps, stims), '_analysisStruct.mat', "_" + tag + "_analysisStruct.mat");   % its struct
assert(isfile(fOn), 'SFig1_OnsetCrossing: struct %s not written.', fOn);   % AllExpAnalysis naming as expected
leaveOneAnimalOut(char(fOn), figLabel='MB onset vs SB ON', outName='LeaveOneAnimalOut_MB-RG_onset300');
[~, sumOnAll] = AllExpAnalysis(d.exps, args{:}, allPresentUnits=true);   % selection-free check
disp(sumOn); disp(sumOnAll);                                      % console: z / delta p-values and CIs

%% (2) Onset vs crossing classes of MB units (main grid test vs onset test), per recording
rows = {};                                                        % one table per recording
for ex = d.exps
    NP = loadNPclassFromTable(ex);                                % recording object
    G  = unitStimMeasures(NP, "MB");                              % main grid test (figure cache)
    O  = unitStimMeasures(NP, "MB", tag);                         % onset test (tagged cache, read-only)
    if isempty(G), continue, end                                  % no MB in this recording
    assert(isequal(G.phyID, O.phyID), 'Exp %d: grid and onset units differ.', ex);   % same units, same order
    if ~isequal(G.present, O.present)                             % grid and fixed-window tests define the block slightly differently
        warning('SFig1_OnsetCrossing:presence', 'Exp %d: %d units differ in presence between the two MB tests; kept only if present in both.', ...
            ex, sum(G.present ~= O.present));                     % explicit, never silent (black+white recordings, e.g. 94)
    end
    G.present = G.present & O.present;                            % present in both tests
    an = string(regexp(NP.recordingName, '(PV|SA)\d+', 'match', 'once'));   % animal of this recording (as getUnitDepths)
    rows{end+1} = table(repmat(ex, height(G), 1), repmat(an, height(G), 1), G.phyID, G.present, ...
        G.responsive, O.responsive, G.z, O.z, 'VariableNames', ...
        {'exp', 'animal', 'phyID', 'present', 'crossResp', 'onsetResp', 'zCross', 'zOnset'});   %#ok<SAGROW>
end
U = vertcat(rows{:});                                             % all MB units
U = U(U.present, :);                                              % present in the MB block
U.class = repmat("neither", height(U), 1);                        % class per unit
U.class(U.onsetResp & ~U.crossResp) = "onset only";               % onset window only
U.class(~U.onsetResp & U.crossResp) = "crossing only";            % grid (crossing) test only
U.class(U.onsetResp & U.crossResp)  = "both";                     % both
tbl = groupcounts(U, {'animal', 'class'});                        % counts per animal and class
disp(tbl); disp(groupcounts(U, 'class'));                         % console summary
tblDir = fullfile(npDataRoot(), 'Paper_figs', 'Stats summary tables');   % CSV folder
writetable(U, fullfile(tblDir, 'SFig1_onset_vs_crossing_units.csv'));     % per unit
writetable(tbl, fullfile(tblDir, 'SFig1_onset_vs_crossing_counts.csv'));  % per animal and class

%% Caveat: grid cells crossed within the onset window (geometry of one 9x9 recording)
NP = loadNPclassFromTable(74); vs = linearlyMovingBallAnalysis(NP);   % PV140, 9x9 one-speed layout
rw = vs.ResponseWindow.Speed1; C = rw.C;                          % trial layout
crossF = computeBallGridCrossings(vs, 1, struct('GridSize', 9));  % [nTrials x 81] closest-approach frame
nFr = vs.VST.nFrames; if ndims(nFr) == 3, nFr = reshape(nFr(1, :, :), size(nFr, 2), size(nFr, 3)); end
uDir = unique(C(:, 2)); uOff = unique(C(:, 3));                   % levels
nFrT = arrayfun(@(t) nFr(uOff == C(t, 3), uDir == C(t, 2)), (1:size(C, 1))');   % frames per trial
crossMs = (crossF - 1) .* (rw.stimDur ./ nFrT);                   % crossing time (ms after onset)
early = any(crossMs < 300, 1);                                    % cells crossed < 300 ms in some trial
fprintf('Cells crossed within the onset window in at least one direction: %d of 81 (edge cells).\n', sum(early));

%% Panel: classes per animal (stacked fractions), counts in the CSV, not on the panel
s = figStyle();                                                   % shared font sizes
cls = ["onset only", "both", "crossing only"];                    % plotted classes (neither omitted)
ans_ = unique(U.animal);                                          % animals
F = zeros(numel(ans_), numel(cls));                               % fraction of responsive units per class
for a = 1:numel(ans_)
    ua = U(U.animal == ans_(a) & U.class ~= "neither", :);        % responsive units of this animal
    for c = 1:numel(cls), F(a, c) = mean(ua.class == cls(c)); end % class fractions
end
f = figure('Color', 'w', 'Position', [100 100 520 340]);          % one panel
b = bar(categorical(ans_), F, 'stacked', 'EdgeColor', 'none');    % stacked fractions per animal
b(1).FaceColor = [0.85 0.55 0.25]; b(2).FaceColor = [0.55 0.55 0.75]; b(3).FaceColor = [0.20 0.35 0.65];   % class colours
ylabel('Fraction of responsive units', 'FontSize', s.label);      % y label
legend(cls, 'Location', 'eastoutside', 'FontSize', s.legend, 'Box', 'off');   % classes
set(gca, 'FontSize', s.axes, 'Box', 'off'); ylim([0 1]);          % axes
vs.printFig(f, 'MB_onset_vs_crossing_classes', PaperFig=true);    % sfig1_onset_MB_onset_vs_crossing_classes.jpg
