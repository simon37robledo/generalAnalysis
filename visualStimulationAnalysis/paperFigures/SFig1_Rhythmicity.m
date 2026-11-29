%% SUPPLEMENTARY FIGURE — Rhythmic spiking (4-20 Hz bouts) during the moving-ball (MB) block
% Supports Fig 1 (supervisor feedback item 17, 2026-11-28): the raw-voltage insets of the example
% rasters (rec 74 phy 292 localized, phy 403 stripe; PV140) show bouts of spiking about every
% 100 ms. Is that rhythm typical of the recordings, or particular to the examples?
%
% Test (rhythmicityCheck, one call per recording; MB block = the session every figure uses):
%   Population: all good units' spikes summed in 5 ms bins, Welch spectrum (500 ms Hann windows,
%   2 Hz resolution) separately for the baseline (inter-trial interval from offset + 250 ms to the
%   next onset) and the stimulus period (onset -> offset). 200 surrogates with every spike jittered
%   uniformly by +/- 100 ms. Statistic = max over 4-20 Hz of the per-frequency z-score against the
%   surrogates, minus the positive part of its median over 40-90 Hz (broadband excess from bursts);
%   leave-one-out surrogate null, p = (1 + #{S_surr >= S}) / 201 (floor 0.005). "Significant peak"
%   = p < 0.05 AND the maximum strictly inside 4-20 Hz (a maximum at the 4 Hz edge is the tail of
%   slow, non-rhythmic structure, not a peak).
%   Units: the same statistic on the spectrum of each unit's autocorrelogram (computeACG, +/- 500 ms,
%   5 ms bins, Blackman-Tukey), per period, against each unit's own jittered spikes (rhythmicity
%   index = S). Units with < 100 spikes in a period are not testable there.
%
% Decision rule (fixed before the run by the main session): "typical" = at least 50% of Pogona
% recordings have a significant population peak in BOTH baseline and stimulus periods.
% Species: Pogona under curare + low isoflurane, Laudakia awake: descriptive comparison only
% (species, anaesthesia and probe type are confounded).
%
% Null calibration (Poisson spike trains on real layouts, per-unit per-period rates matched to the
% recording): homogeneous within each period (rec 74 = PV140 and rec 44 = SA8 layouts), plus a stress
% test with non-rhythmic evoked transients in every stimulus trial, plus a 10 Hz positive control.
%
% Outputs (d.paperFigs): Rhythmicity_population.csv, Rhythmicity_units.csv, Rhythmicity_species.csv,
% Rhythmicity_perAnimal.csv, Rhythmicity_nullCalibration.csv, Rhythmicity_examples.csv,
% Rhythmicity_results.mat; panels sfig1_rhythm_*.jpg.
% Run with matlab -batch (no rasters are drawn). Set replotOnly = true before running to redraw.

d = figureDesign();                                                         % shared design (recordings, output folder)
paperFigPrefix('sfig1');                                                    % panels saved as sfig1_<name>
expsPV = d.exps;                                                            % Pogona recordings (every figure)
expsSA = [28:32 44 45 47 48 56 98];                                         % Laudakia MB recordings (Fig7_SA.m expsMBSB)
exps = [expsPV, expsSA];                                                    % all recordings tested
exRec = 74; exPhy = [292 403]; exName = ["localized" "stripe"];             % the example units (rec 74, PV140)
calRecs = [74 44];                                                          % null-calibration layouts (Pogona PV140, Laudakia SA8)
nSim = struct('pop', 200, 'unit', 20, 'transient', 100, 'rhythm', 50);      % simulated recordings per calibration condition
colSp = struct('Pogona', [0.85 0.37 0.01], 'Laudakia', [0.13 0.45 0.72]);   % fixed species colours (not per-animal)
resultsF = fullfile(d.paperFigs, 'Rhythmicity_results.mat');                % computed results, for redrawing

if ~exist('replotOnly', 'var'), replotOnly = false; end                     % default: compute
if replotOnly
    load(resultsF, 'R', 'errMsg', 'Cal', 'exps');                           % previous run
else
    %% Real recordings (parallel over recordings; each seeds its own rng with its experimentNum)
    if isempty(gcp('nocreate')), parpool('Processes', 8); end               % 8 workers (another MATLAB session shares the machine)
    R = cell(numel(exps), 1);                                               % rhythmicityCheck output per recording
    errMsg = strings(numel(exps), 1);                                       % failure message per recording ("" = ok)
    parfor k = 1:numel(exps)
        try
            R{k} = rhythmicityCheck(exps(k));                               % population + unit tests
        catch err                                                           % listed below, never dropped silently
            errMsg(k) = string(err.identifier) + ": " + string(err.message);
        end
    end
    save(resultsF, 'R', 'errMsg', 'exps', '-v7.3');                         % save now: the calibration below takes a while

    %% Null calibration
    Cal = table();                                                          % one row per simulated recording x period (x unit level)
    for cr = calRecs
        Rk = R{exps == cr};                                                 % the real recording that sets the layout and rates
        assert(~isempty(Rk), 'SFig1_Rhythmicity:calLayout', 'Calibration layout %d failed: %s', cr, errMsg(exps == cr));
        kinds = "poisson";                                                  % homogeneous Poisson on every layout
        if cr == calRecs(1), kinds = ["poisson" "poissonUnit" "transient" "transientUnit" "rhythm10"]; end   % full set on rec 74
        for kind = kinds
            switch kind                                                     % simulations per condition
                case "poisson", n = nSim.pop;
                case {"poissonUnit", "transientUnit"}, n = nSim.unit;
                case "transient", n = nSim.transient;
                case "rhythm10", n = nSim.rhythm;
            end
            C = cell(n, 1);                                                 % results per simulation
            parfor s = 1:n
                sim = simRecording(Rk, erase(kind, "Unit"), s);             % simulated spike trains on the real layout
                o = rhythmicityCheck(sim, unitLevel=contains(kind, "Unit"), seed=1e6 + s);   % same test (own seed)
                if contains(kind, "Unit")                                   % unit-level FPR: testable units only
                    U = o.units(~isnan(o.units.p), :);                      % units with >= minSpikes in the period
                    C{s} = table(repmat(cr, height(U), 1), repmat(kind, height(U), 1), repmat(s, height(U), 1), ...
                        U.period, U.p, U.sig, 'VariableNames', {'layout', 'kind', 'sim', 'period', 'p', 'sig'});
                else                                                        % population FPR
                    C{s} = table(repmat(cr, 2, 1), repmat(kind, 2, 1), [s; s], o.pop.period, o.pop.p, o.pop.sig, ...
                        'VariableNames', {'layout', 'kind', 'sim', 'period', 'p', 'sig'});
                end
            end
            Cal = [Cal; vertcat(C{:})]; %#ok<AGROW>                         % collect
            fprintf('Calibration %s on rec %d: %d simulations done.\n', kind, cr, n);
        end
    end
    save(resultsF, 'Cal', '-append');                                       % add the calibration (redraw with replotOnly = true)
end

%% Recordings that failed (explicit list)
bad = errMsg ~= "";                                                         % failed recordings
for k = find(bad)'
    warning('SFig1_Rhythmicity:failed', 'experimentNum %d not tested: %s', exps(k), errMsg(k));
end
assert(all(~bad(ismember(exps, calRecs))), 'SFig1_Rhythmicity:calLayout', 'A calibration layout failed.');
okK = find(~bad)';                                                          % tested recordings

%% Population table
P = table();                                                                % one row per recording x period
for k = okK
    Pk = R{k}.pop;                                                          % this recording's two rows
    Pk.exp = repmat(exps(k), height(Pk), 1);                                % experimentNum
    P = [P; Pk]; %#ok<AGROW>
end
P.species = repmat("Pogona", height(P), 1);                                 % species from the animal ID
P.species(startsWith(P.animal, "SA")) = "Laudakia";                         % SA = Laudakia vulgaris
assert(all(ismember(P.exp(P.species == "Pogona"), expsPV)) && all(ismember(P.exp(P.species == "Laudakia"), expsSA)), ...
    'SFig1_Rhythmicity:species', 'Species from the animal ID disagrees with the recording lists.');
P = movevars(P, {'exp', 'species'}, 'Before', 1);                           % keys first
writetable(P, fullfile(d.paperFigs, 'Rhythmicity_population.csv'));         % per recording x period

% Per recording: significant in both periods
Rec = unstack(P(:, {'exp', 'species', 'animal', 'period', 'sig'}), 'sig', 'period');   % one row per recording
assert(all(ismember({'baseline', 'stimulus'}, Rec.Properties.VariableNames)), 'SFig1_Rhythmicity:periods', 'Missing period.');
Rec.both = Rec.baseline & Rec.stimulus;                                     % significant peak in both periods

%% Decision rule (fixed in advance): >= 50% of Pogona recordings significant in BOTH periods
isPV = Rec.species == "Pogona";                                             % Pogona recordings
fracPV = mean(Rec.both(isPV));                                              % fraction significant in both periods
typical = fracPV >= 0.5;                                                    % decision
decisionTxt = "not typical"; if typical, decisionTxt = "typical"; end      % decision as text
fprintf('\nDECISION: %d/%d Pogona recordings (%.0f%%) have a significant 4-20 Hz population peak in both periods -> %s\n', ...
    sum(Rec.both(isPV)), sum(isPV), 100 * fracPV, upper(decisionTxt));

%% Species and per-animal summaries (descriptive)
Sp = table();                                                               % one row per species
for sp = ["Pogona" "Laudakia"]
    r = Rec(Rec.species == sp, :);                                          % this species' recordings
    pb = P(P.species == sp & P.period == "baseline", :); ps = P(P.species == sp & P.period == "stimulus", :);   % rows per period
    Sp = [Sp; table(sp, height(r), numel(unique(r.animal)), mean(r.baseline), mean(r.stimulus), mean(r.both), ...
        median(pb.peakHz(pb.sig)), median(ps.peakHz(ps.sig)), median(pb.peakDb(pb.sig)), median(ps.peakDb(ps.sig)), ...
        'VariableNames', {'species', 'nRecordings', 'nAnimals', 'fracSigBaseline', 'fracSigStimulus', 'fracSigBoth', ...
        'medPeakHzBaseline', 'medPeakHzStimulus', 'medPeakDbBaseline', 'medPeakDbStimulus'})]; %#ok<AGROW>
end
An = groupsummary(Rec, {'species', 'animal'}, {'mean', 'sum'}, {'baseline', 'stimulus', 'both'});   % per animal
writetable(An, fullfile(d.paperFigs, 'Rhythmicity_perAnimal.csv'));        % per animal

%% Unit table, Figure 1 units, example percentiles
U = table();                                                                % one row per unit x period
for k = okK
    Uk = R{k}.units;                                                        % this recording's units
    Uk.exp = repmat(exps(k), height(Uk), 1);                                % experimentNum
    U = [U; Uk]; %#ok<AGROW>
end
U.species = repmat("Pogona", height(U), 1); U.species(startsWith(U.animal, "SA")) = "Laudakia";   % species
U = movevars(U, {'exp', 'species'}, 'Before', 1);                           % keys first
keyRec = unique(U(:, {'exp', 'animal', 'realIns'}), 'rows');                % recording -> (animal, insertion)
assert(height(unique(keyRec(:, {'animal', 'realIns'}), 'rows')) == height(keyRec), ...
    'SFig1_Rhythmicity:keys', 'Two recordings share an (animal, insertion) key: Figure 1 units cannot be matched.');
F1 = load(d.structPath(d.exps, {'MB', 'RG'}), 'TableStimComp');             % Figure 1 units (MB-RG analysis struct)
TS = F1.TableStimComp(F1.TableStimComp.stimulus == "MB", :);                % one row per Figure 1 unit
TS.realIns = str2double(string(TS.realInsertion));                          % numeric categorical: never double()
TS.unitIdx = str2double(string(TS.NeurID));                                 % index among the recording's good units
U.fig1 = false(height(U), 1);                                               % Figure 1 unit flag
U.zMB = nan(height(U), 1);                                                  % Figure 1 MB z-score
for i = 1:height(TS)
    m = U.animal == string(TS.animal(i)) & U.realIns == TS.realIns(i) & U.unitIdx == TS.unitIdx(i);   % both periods of the unit
    assert(sum(m) == 2, 'SFig1_Rhythmicity:fig1Match', 'Figure 1 unit %s ins %d unit %d matched %d rows (expected 2).', ...
        string(TS.animal(i)), TS.realIns(i), TS.unitIdx(i), sum(m));
    U.fig1(m) = true; U.zMB(m) = TS.('Z-score')(i);                         % flag and z
end
assert(sum(U.fig1) == 2 * height(TS), 'SFig1_Rhythmicity:fig1Match', 'Figure 1 units not matched one-to-one.');
fprintf('Figure 1 units matched: %d.\n', height(TS));
writetable(U, fullfile(d.paperFigs, 'Rhythmicity_units.csv'));              % per unit x period

% Unit summary per species (stimulus and baseline): testable and significant fractions
for per = ["baseline" "stimulus"]                                           % new columns start as NaN (not 0) for every species
    for nm = ["unitsTestable_" "unitsFracSig_" "fig1Testable_" "fig1FracSig_" "fig1MedianS_"]
        Sp.(nm + per) = nan(height(Sp), 1);
    end
end
for sp = ["Pogona" "Laudakia"]
    for per = ["baseline" "stimulus"]
        u = U(U.species == sp & U.period == per, :);                        % good units of this species and period
        tst = ~isnan(u.p);                                                  % testable (>= 100 spikes)
        Sp.(sprintf('unitsTestable_%s', per))(Sp.species == sp) = sum(tst);                  % count
        Sp.(sprintf('unitsFracSig_%s', per))(Sp.species == sp) = mean(u.sig(tst));          % fraction with a significant peak
    end
end
uF = U(U.fig1, :);                                                          % Figure 1 units
for per = ["baseline" "stimulus"]
    u = uF(uF.period == per, :); tst = ~isnan(u.p);                         % testable Figure 1 units
    Sp.(sprintf('fig1Testable_%s', per))(Sp.species == "Pogona") = sum(tst);                 % count
    Sp.(sprintf('fig1FracSig_%s', per))(Sp.species == "Pogona") = mean(u.sig(tst));         % significant fraction
    Sp.(sprintf('fig1MedianS_%s', per))(Sp.species == "Pogona") = median(u.S(tst));         % median rhythmicity index
end
Sp.decisionTypical = repmat(typical, height(Sp), 1);                        % the decision (Pogona rule) on every row
writetable(Sp, fullfile(d.paperFigs, 'Rhythmicity_species.csv'));           % species summary

Ex = table();                                                               % example units: index and percentile among Figure 1 units
for j = 1:numel(exPhy)
    for per = ["baseline" "stimulus"]
        e = U(U.exp == exRec & U.phyID == exPhy(j) & U.period == per, :);   % the example unit
        assert(height(e) == 1, 'SFig1_Rhythmicity:example', 'Example rec %d phy %d not found once.', exRec, exPhy(j));
        ref = uF.S(uF.period == per & ~isnan(uF.S));                        % Figure 1 units testable in this period
        pct = 100 * mean(ref <= e.S);                                       % percentile (NaN index -> 0, flagged below)
        if isnan(e.S), pct = NaN; end                                       % untestable: no percentile
        Ex = [Ex; table(exName(j), exPhy(j), per, e.fig1, e.nSpikes, e.rateHz, e.peakHz, e.S, e.p, e.sig, pct, numel(ref), ...
            'VariableNames', {'example', 'phyID', 'period', 'fig1', 'nSpikes', 'rateHz', 'peakHz', 'S', 'p', 'sig', ...
            'percentileFig1', 'nFig1Testable'})]; %#ok<AGROW>
    end
end
writetable(Ex, fullfile(d.paperFigs, 'Rhythmicity_examples.csv'));         % example units
disp(Ex);

%% Null calibration table
Cal.layoutSpecies = repmat("Pogona", height(Cal), 1);                       % species of the layout
Cal.layoutSpecies(Cal.layout == calRecs(2)) = "Laudakia";                   % rec 44 = SA8
Cal.p05 = Cal.p < 0.05;                                                     % p < 0.05 alone (without the interior rule)
G = groupsummary(Cal, {'layout', 'layoutSpecies', 'kind', 'period'}, {'mean', 'sum'}, {'sig', 'p05'});   % rates per condition
[~, ci] = binofit(G.sum_sig, G.GroupCount);                                 % 95% binomial CI of the significant-peak rate
G.ciLow = ci(:, 1); G.ciHigh = ci(:, 2);                                    % CI bounds
writetable(G, fullfile(d.paperFigs, 'Rhythmicity_nullCalibration.csv'));    % calibration
disp(G);

%% Panels
f = R{okK(1)}.f;                                                            % frequency axis (same for every recording)
fig = figure('Visible', 'off', 'Position', [50 50 1100 700], 'Color', 'w');  % population spectra
tl = tiledlayout(fig, 2, 2, 'TileSpacing', 'compact');
sps = ["Pogona" "Laudakia"];                                                % columns
for per = 1:2
    for c = 1:2
        ax = nexttile(tl); hold(ax, 'on');
        patch(ax, [4 20 20 4], [-2 -2 14 14], [0.93 0.93 0.93], 'EdgeColor', 'none');   % tested band
        ks = okK(arrayfun(@(k) startsWith(R{k}.animal, "SA") == (c == 2), okK));   % recordings of this species
        Y = cell2mat(arrayfun(@(k) 10 * log10(R{k}.popP(per, :) ./ R{k}.popPsurr(per, :)), ks', 'UniformOutput', false));   % dB above jitter
        plot(ax, f, Y', 'Color', [colSp.(sps(c)) 0.25], 'LineWidth', 0.5);  % one line per recording
        plot(ax, f, median(Y, 1), 'Color', colSp.(sps(c)), 'LineWidth', 2.5);   % median
        if c == 1                                                           % the example recording
            plot(ax, f, 10 * log10(R{exps == exRec}.popP(per, :) ./ R{exps == exRec}.popPsurr(per, :)), 'k', 'LineWidth', 1.5);
        end
        yline(ax, 0, ':k');                                                 % jitter level
        xlim(ax, [0 60]); ylim(ax, [-2 14]);                                % axes
        nSig = sum(P.sig(P.species == sps(c) & P.period == R{okK(1)}.periods(per)));   % significant recordings
        title(ax, sprintf('%s, %s: %d/%d significant', sps(c), R{okK(1)}.periods(per), nSig, numel(ks)));
        xlabel(ax, 'Frequency (Hz)'); ylabel(ax, 'Population power above jitter (dB)');
    end
end
title(tl, sprintf('Population spike spectra vs \\pm100 ms jitter (grey band 4-20 Hz; black = rec %d)', exRec));
exportgraphics(fig, fullfile(d.paperFigs, [paperFigPrefix() 'rhythm_PopSpectra.jpg']), 'Resolution', 300);
close(fig);

fig = figure('Visible', 'off', 'Position', [50 50 1300 420], 'Color', 'w');  % prevalence
tl = tiledlayout(fig, 1, 3, 'TileSpacing', 'compact');
ax = nexttile(tl); hold(ax, 'on');                                          % p baseline vs p stimulus
for sp = sps
    pb = P.p(P.species == sp & P.period == "baseline"); ps = P.p(P.species == sp & P.period == "stimulus");   % same recording order
    jit = @(n) 1 + 0.06 * randn(n, 1);                                      % small jitter: many p sit at the 1/201 floor
    scatter(ax, -log10(pb) .* jit(numel(pb)), -log10(ps) .* jit(numel(ps)), 30, colSp.(sp), 'filled', 'MarkerFaceAlpha', 0.6);
end
xline(ax, -log10(0.05), ':k'); yline(ax, -log10(0.05), ':k');               % p = 0.05
xlabel(ax, '-log_{10} p, baseline'); ylabel(ax, '-log_{10} p, stimulus'); legend(ax, sps, 'Location', 'southeast');
title(ax, 'Population test per recording (p floor 1/201)');
ax = nexttile(tl); hold(ax, 'on');                                          % fractions significant
B = [Sp.fracSigBaseline, Sp.fracSigStimulus, Sp.fracSigBoth];               % species x {baseline, stimulus, both}
bh = bar(ax, B', 'grouped');                                                % bars
for c = 1:2, bh(c).FaceColor = colSp.(sps(c)); end                          % species colours
yline(ax, 0.5, '--k', '50% rule');                                          % decision threshold
xticks(ax, 1:3); xticklabels(ax, {'baseline', 'stimulus', 'both'}); ylim(ax, [0 1]);
ylabel(ax, 'Fraction of recordings with a 4-20 Hz peak');
title(ax, sprintf('Pogona %d/%d both -> %s', sum(Rec.both(isPV)), sum(isPV), decisionTxt));   % decision in the title
legend(ax, sps, 'Location', 'northwest');
ax = nexttile(tl); hold(ax, 'on');                                          % peak frequencies of significant recording-periods
edges = 3:2:21;                                                             % 2 Hz bins centred on the spectral bins
for sp = sps
    for per = ["baseline" "stimulus"]
        x = P.peakHz(P.species == sp & P.period == per & P.sig);            % significant peaks
        ls = '-'; if per == "stimulus", ls = '--'; end                      % line style per period
        histogram(ax, x, edges, 'DisplayStyle', 'stairs', 'EdgeColor', colSp.(sp), 'LineStyle', ls, 'LineWidth', 1.5);
    end
end
legend(ax, {'Pogona baseline', 'Pogona stimulus', 'Laudakia baseline', 'Laudakia stimulus'}, 'Location', 'northeast');
xlabel(ax, 'Peak frequency (Hz)'); ylabel(ax, 'Recordings (significant)');
title(ax, 'Peak frequency');
exportgraphics(fig, fullfile(d.paperFigs, [paperFigPrefix() 'rhythm_Prevalence.jpg']), 'Resolution', 300);
close(fig);

fig = figure('Visible', 'off', 'Position', [50 50 1300 420], 'Color', 'w');  % units
tl = tiledlayout(fig, 1, 3, 'TileSpacing', 'compact');
ax = nexttile(tl); hold(ax, 'on');                                          % rhythmicity index distribution
s = uF.S(uF.period == "stimulus" & ~isnan(uF.S));                           % Figure 1 units, stimulus period
histogram(ax, s, 40, 'FaceColor', colSp.Pogona, 'EdgeColor', 'none');       % distribution
for j = 1:numel(exPhy)
    e = Ex(Ex.phyID == exPhy(j) & Ex.period == "stimulus", :);              % example
    xline(ax, e.S, 'k', sprintf('%s (phy %d): %.0fth pct', e.example, e.phyID, e.percentileFig1), 'LineWidth', 1.5);
end
xlabel(ax, 'Rhythmicity index S (stimulus period)'); ylabel(ax, 'Figure 1 units');
title(ax, sprintf('%d testable Figure 1 units; %.0f%% significant', numel(s), 100 * mean(uF.sig(uF.period == "stimulus" & ~isnan(uF.S)))));
Rex = R{exps == exRec};                                                     % example recording
for j = 1:numel(exPhy)
    ax = nexttile(tl);                                                      % example ACG
    iu = find(Rex.units.phyID(1:numel(Rex.blockRateHz)) == exPhy(j), 1);    % unit row (first period block = unit order)
    bar(ax, Rex.acgLag, Rex.acg(iu, :, 2), 1, 'FaceColor', [0.3 0.3 0.3], 'EdgeColor', 'none');   % stimulus-period ACG
    xlabel(ax, 'Lag (ms)'); ylabel(ax, 'Spike pairs');
    title(ax, sprintf('rec %d phy %d (%s), stimulus ACG', exRec, exPhy(j), exName(j)));
end
exportgraphics(fig, fullfile(d.paperFigs, [paperFigPrefix() 'rhythm_Units.jpg']), 'Resolution', 300);
close(fig);

fig = figure('Visible', 'off', 'Position', [50 50 900 420], 'Color', 'w');   % null calibration
ax = axes(fig); hold(ax, 'on');
lbl = G.kind + " rec" + string(G.layout) + " " + G.period;                  % bar labels
bar(ax, 100 * G.mean_sig, 'FaceColor', [0.6 0.6 0.6]);                      % significant-peak rate
errorbar(ax, 1:height(G), 100 * G.mean_sig, 100 * (G.mean_sig - G.ciLow), 100 * (G.ciHigh - G.mean_sig), 'k.', 'LineWidth', 1);
yline(ax, 5, '--r', '5%');                                                  % nominal level
xticks(ax, 1:height(G)); xticklabels(ax, lbl); xtickangle(ax, 35);
ylabel(ax, 'Significant peaks (%)'); set(ax, 'TickLabelInterpreter', 'none');
title(ax, 'Null calibration (Poisson, matched rates) and 10 Hz positive control');
exportgraphics(fig, fullfile(d.paperFigs, [paperFigPrefix() 'rhythm_NullCalibration.jpg']), 'Resolution', 300);
close(fig);
disp(Sp);

%% ========================================================================
function sim = simRecording(Rk, kind, s)
% Simulated recording on a real layout: per-unit rates matched per period (stimulus / non-stimulus).
%   kind "poisson"    homogeneous Poisson within each period (no rhythm, rate steps at on/offsets)
%   kind "transient"  + per unit and trial ~2 extra spikes at one of 4 unit-specific latencies
%                     (gamma, mean 50 ms): sharp, stimulus-locked, non-rhythmic responses
%   kind "rhythm10"   rates modulated 20% at 10 Hz, phase common to all units, random per interval
rs = rng(s, 'twister');                                                     % reproducible per simulation
U = Rk.units;                                                               % real units (both periods)
nU = numel(Rk.blockRateHz);                                                 % units
rb = U.rateHz(U.period == "baseline"); rst = U.rateHz(U.period == "stimulus");   % per-unit rates (unit order)
assert(numel(rb) == nU && numel(rst) == nU, 'simRecording:units', 'Unit table does not match the layout.');
on = Rk.on; off = Rk.off;                                                   % trial times (ms)
tA = on(1) - 2000; tB = off(end) + 2000;                                    % block range (as rhythmicityCheck)
iv = [tA, on(1); reshape([on, off]', 2, [])'; [off(1:end-1), on(2:end)]; off(end), tB];   % all intervals
isStim = [false; true(numel(on), 1); false(numel(on) - 1, 1); false];       % stimulus intervals
[iv, o] = sortrows(iv); isStim = isStim(o);                                 % time order
len = iv(:, 2) - iv(:, 1);                                                  % interval lengths (ms)
phi = 2 * pi * rand(size(iv, 1), 1);                                        % 10 Hz phase per interval (common to units)
lat = 100 + 1900 * rand(nU, 4);                                             % transient latencies per unit (4 conditions)
spikes = cell(nU, 1);                                                       % simulated spike times
m = 0.2 * (kind == "rhythm10");                                             % modulation depth (0 = none)
for u = 1:nU
    r = rb(u) * ~isStim + rst(u) * isStim;                                  % rate per interval (Hz)
    n = poissrnd(r .* len / 1000 * (1 + m));                                % candidate counts (thinning envelope)
    j = repelem((1:numel(len))', n);                                        % interval of each candidate
    t = iv(j, 1) + rand(numel(j), 1) .* len(j);                             % uniform candidate times
    if m > 0                                                                % thinning to the 10 Hz modulated rate
        keep = rand(numel(t), 1) < (1 + m * sin(2 * pi * 10 * t / 1000 + phi(j))) / (1 + m);
        t = t(keep);                                                        % accepted spikes
    end
    if kind == "transient"                                                  % evoked, stimulus-locked transients
        nT = poissrnd(2, numel(on), 1);                                     % extra spikes per trial
        tr = repelem((1:numel(on))', nT);                                   % trial of each extra spike
        L = lat(u, mod(tr - 1, 4) + 1)';                                    % latency of that trial's condition
        te = on(tr) + L + gamrnd(2, 25, numel(tr), 1);                      % extra spike times
        t = [t; te(te < off(tr))];                                          % keep those inside the trial
    end
    spikes{u} = sort(t);                                                    % spike train
end
sim = struct('spikes', {spikes}, 'on', on, 'off', off, 'name', sprintf('sim_%s_%d', kind, s), 'seed', s);
rng(rs);                                                                    % restore the caller's rng
end
