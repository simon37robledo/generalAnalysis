function T = makeMUAVariantLabels(exps)
% makeMUAVariantLabels  Build the multi-unit label folders for analysisVariant('mua').
%
%   T = makeMUAVariantLabels(exps)
%
%   For every recording in exps (rows of Experiment_Excel.xlsx) the main sorting folder
%   <parent>\kilosort4 is left untouched and a sibling folder <parent>\mua_kilosort4 is created
%   holding the same Kilosort/phy files (spike_times.npy, spike_clusters.npy, channel_map.npy,
%   channel_positions.npy, cluster_info.tsv, cluster_group.tsv) and a relabelled
%   cluster_bc_unitType.tsv in which BombCell MUA -> GOOD and BombCell GOOD -> NOISE
%   (NOISE and NON-SOMA unchanged; same rows, same order). With analysisVariant('mua') every analysis
%   then treats the multi-unit clusters as the 'good' units and the single units are excluded
%   (the single units are NOT added: this is a multi-unit-only replication).
%   sorting_tIc*.mat are NOT copied: VStimAnalysis builds sorting_tIc.mat on first use.
%
%   Output T (one row per recording): exp, animal, nGoodMain, nMUAMain, nGoodVariant, firing-rate
%   median / 95th percentile (spikes / recording duration, whole recording) of the MUA and of the
%   good clusters of the main labels, and a status string ('created', 'exists', or 'FAILED: ...').
%   Saved to Paper_figs\Stats summary tables\MUA_variant_label_counts.csv. A recording that fails
%   is reported in T and with a warning; the others are still processed.

arguments
    exps (1,:) double                                          % rows of Experiment_Excel.xlsx
end

varName   = 'mua';                                             % variant tag = folder prefix (analysisVariant('mua'))
filesCopy = {'spike_times.npy', 'spike_clusters.npy', 'channel_map.npy', 'channel_positions.npy', ...
             'cluster_info.tsv', 'cluster_group.tsv'};         % Kilosort/phy files copied unchanged
labelsOK  = {'GOOD', 'MUA', 'NOISE', 'NON-SOMA'};              % the only BombCell labels expected in cluster_bc_unitType.tsv
tsvName   = 'cluster_bc_unitType.tsv';                         % BombCell label file rewritten for the variant
outCsv    = fullfile(npDataRoot(), 'Paper_figs', 'Stats summary tables', 'MUA_variant_label_counts.csv');   % table output
startDir  = pwd;                                               % loadNPclassFromTable changes the current folder: restore it at the end
cleanDir  = onCleanup(@() cd(startDir));                       % restored even if the function errors
xl        = readtable(fullfile(npDataRoot(), 'Experiment_Excel.xlsx'));   % recording table (animal IDs)

nE = numel(exps);                                              % number of recordings
T  = table(exps(:), strings(nE, 1), nan(nE, 1), nan(nE, 1), nan(nE, 1), nan(nE, 1), nan(nE, 1), nan(nE, 1), nan(nE, 1), strings(nE, 1), ...
    'VariableNames', {'exp', 'animal', 'nGoodMain', 'nMUAMain', 'nGoodVariant', 'rateMedMUA', 'rateP95MUA', 'rateMedGood', 'rateP95Good', 'status'});   % result table, filled per recording

for k = 1:nE                                                   % one recording at a time
    ex = exps(k);                                              % row of the experiment table
    try
        assert(ex >= 1 && ex <= height(xl), 'makeMUAVariantLabels:badExp', 'Recording %d is not a row of Experiment_Excel.xlsx.', ex);   % valid row
        T.animal(k) = string(xl.Animal_ID{ex});                % animal ID from the table
        NP = loadNPclassFromTable(ex);                         % recording object (duration, sampling rate, folders)
        dur = NP.recordingDuration_ms / 1000;                  % recording duration (s)
        assert(isfinite(dur) && dur > 0, 'makeMUAVariantLabels:badDuration', 'Recording %d: invalid duration %g.', ex, dur);   % rates need it
        mainDir = findMainSortingFolder(NP.recordingDir);      % the primary Kilosort4 / BombCell folder (same rule as VStimAnalysis)
        [ksParent, ksName] = fileparts(mainDir);               % variant folder sits beside it
        srcDir = mainDir;                                      % folder holding the Kilosort / BombCell files
        if ~isfile(fullfile(srcDir, tsvName)) || ~isfile(fullfile(srcDir, 'cluster_info.tsv'))   % old recordings (1, 8): sorting sits in the recording folder
            srcDir = NP.recordingDir;                          % and 'kilosort' is an empty stub (convertPhySorting2tIc falls back the same way)
        end
        assert(isfile(fullfile(srcDir, tsvName)) && isfile(fullfile(srcDir, 'cluster_info.tsv')), 'makeMUAVariantLabels:noBombCell', ...
            'Recording %d: no %s / cluster_info.tsv in %s or the recording folder.', ex, tsvName, mainDir);   % BombCell labels needed
        varDir = fullfile(ksParent, [varName '_' ksName]);     % <parent>\mua_<name>

        % ---- main labels -> variant labels (row order and cluster_id unchanged) ----
        Tmain = readtable(fullfile(srcDir, tsvName), 'FileType', 'text', 'Delimiter', '\t');   % main BombCell labels
        assert(all(ismember({'cluster_id', 'bc_unitType'}, Tmain.Properties.VariableNames)), 'makeMUAVariantLabels:columns', ...
            'Recording %d: %s lacks cluster_id / bc_unitType.', ex, tsvName);   % expected columns
        labMain = upper(string(Tmain.bc_unitType));            % labels as upper-case strings
        assert(all(ismember(labMain, labelsOK)), 'makeMUAVariantLabels:unknownLabel', ...
            'Recording %d: unexpected BombCell label(s): %s', ex, strjoin(unique(labMain(~ismember(labMain, labelsOK)))', ', '));   % fail loudly
        assert(numel(unique(Tmain.cluster_id)) == height(Tmain), 'makeMUAVariantLabels:dupID', 'Recording %d: duplicate cluster_id.', ex);   % unique IDs
        labVar = labMain;                                      % start from the main labels
        labVar(labMain == "MUA")  = "GOOD";                    % multi-unit clusters become the analysed units
        labVar(labMain == "GOOD") = "NOISE";                   % single units are excluded (never mixed in)
        Tvar = Tmain;                                          % same rows and cluster_id
        Tvar.bc_unitType = cellstr(labVar);                    % relabelled column (cellstr, as in the main file)

        % ---- assertions on the relabelling ----
        nGoodMain = sum(labMain == "GOOD");  nMUAMain = sum(labMain == "MUA");   % counts in the main labels
        nGoodVar  = sum(labVar == "GOOD");                     % good units of the variant
        assert(nGoodVar == nMUAMain, 'makeMUAVariantLabels:count', 'Recording %d: variant GOOD (%d) ~= main MUA (%d).', ex, nGoodVar, nMUAMain);   % MUA -> GOOD
        assert(isequal(Tvar.cluster_id, Tmain.cluster_id), 'makeMUAVariantLabels:ids', 'Recording %d: cluster_id list changed.', ex);   % same IDs, same order
        keep = ~ismember(labMain, ["GOOD", "MUA"]);            % rows that must be unchanged (NOISE, NON-SOMA)
        assert(isequal(labVar(keep), labMain(keep)), 'makeMUAVariantLabels:otherLabels', 'Recording %d: a NOISE / NON-SOMA label changed.', ex);   % no other change
        assert(all(labVar(labMain == "MUA") == "GOOD") && all(labVar(labMain == "GOOD") == "NOISE"), 'makeMUAVariantLabels:map', ...
            'Recording %d: MUA/GOOD mapping failed.', ex);     % exact mapping
        % every labelled cluster must exist in cluster_info.tsv (otherwise the counts would not match what the analysis loads)
        info = readtable(fullfile(srcDir, 'cluster_info.tsv'), 'FileType', 'text', 'Delimiter', '\t');   % clusters Kilosort/phy kept
        assert(all(ismember(Tmain.cluster_id, info.cluster_id)), 'makeMUAVariantLabels:notInInfo', ...
            'Recording %d: BombCell cluster_id(s) missing from cluster_info.tsv.', ex);   % convertPhySorting2tIc matches by id

        % ---- create (or verify) the variant folder ----
        if isfolder(varDir)                                    % already built: it must match exactly
            assert(sameTsv(fullfile(varDir, tsvName), Tvar), 'makeMUAVariantLabels:differs', ...
                'Recording %d: %s exists with different labels. Remove it or inspect it; not overwritten.', ex, varDir);   % never overwrite silently
            for f = filesCopy                                  % copied files must be identical in size (tsv files compared in text)
                a = dir(fullfile(srcDir, f{1}));  b = dir(fullfile(varDir, f{1}));   % source / copy listing
                assert(~isempty(b) && a.bytes == b.bytes, 'makeMUAVariantLabels:differs', ...
                    'Recording %d: %s in %s differs from the main file (size).', ex, f{1}, varDir);   % size check (cheap, files are large)
            end
            T.status(k) = "exists";                            % nothing to do
            fprintf('Recording %d: %s already exists and matches; skipped.\n', ex, varDir);   % message
        else
            mkdir(varDir);                                     % new variant folder
            for f = filesCopy                                  % copy the unchanged Kilosort/phy files
                [ok, msg] = copyfile(fullfile(srcDir, f{1}), fullfile(varDir, f{1}));   % byte copy
                assert(ok, 'makeMUAVariantLabels:copy', 'Recording %d: copying %s failed: %s', ex, f{1}, msg);   % fail loudly
            end
            writetable(Tvar, fullfile(varDir, tsvName), 'FileType', 'text', 'Delimiter', '\t');   % relabelled BombCell table
            assert(sameTsv(fullfile(varDir, tsvName), Tvar), 'makeMUAVariantLabels:writeback', 'Recording %d: written labels do not read back identically.', ex);   % verify on disk
            T.status(k) = "created";                           % done
            fprintf('Recording %d: created %s (%d MUA -> GOOD).\n', ex, varDir, nMUAMain);   % message
        end

        % ---- firing rates (whole recording) of the MUA and the good clusters of the main labels ----
        spkCl = double(readNPY(fullfile(srcDir, 'spike_clusters.npy')));   % cluster id of every spike
        spkCl = spkCl(:);                                      % column
        nSpk  = accumarray(spkCl + 1, 1, [max([spkCl; Tmain.cluster_id]) + 1, 1]);   % spikes per cluster id (index = id + 1)
        rate  = nSpk(Tmain.cluster_id + 1) / dur;              % spikes / s over the whole recording, aligned to Tmain rows
        rMUA  = rate(labMain == "MUA");  rGood = rate(labMain == "GOOD");   % rates by main label
        T.nGoodMain(k) = nGoodMain;  T.nMUAMain(k) = nMUAMain;  T.nGoodVariant(k) = nGoodVar;   % counts
        T.rateMedMUA(k)  = median(rMUA);   T.rateP95MUA(k)  = prctile(rMUA, 95);    % MUA rate summary (NaN if no MUA)
        T.rateMedGood(k) = median(rGood);  T.rateP95Good(k) = prctile(rGood, 95);   % good rate summary
    catch ME
        T.status(k) = "FAILED: " + string(ME.message);         % record the failure, keep going
        warning('makeMUAVariantLabels:failed', 'Recording %d failed: %s', ex, ME.message);   % explicit warning
    end
end

nFail = sum(startsWith(T.status, "FAILED"));                   % failures
if nFail > 0                                                   % say it loudly
    warning('makeMUAVariantLabels:failures', '%d of %d recordings failed: %s', nFail, nE, strjoin(string(T.exp(startsWith(T.status, "FAILED")))', ', '));   % list
end
if ~isfolder(fileparts(outCsv)), mkdir(fileparts(outCsv)); end % output folder
writetable(T, outCsv);                                         % save the table
fprintf('Table saved to %s\n', outCsv);                         % report
end

function mainDir = findMainSortingFolder(recDir)
% Main sorting folder of a recording: the same search VStimAnalysis uses ('kilosort*' in the recording folder, else up to 2 parents).
d = dir(fullfile(recDir, 'kilosort*'));  d = d([d.isdir]);     % folders in the recording folder
folderPart = recDir;                                           % folder being searched
n = 0;                                                         % parent levels tried
while isempty(d) && n < 2                                      % go up at most two levels (as findFolderInExperiment)
    folderPart = fileparts(folderPart);                        % parent folder
    d = dir(fullfile(folderPart, 'kilosort*'));  d = d([d.isdir]);   % search there
    n = n + 1;                                                 % one level up
end
assert(~isempty(d), 'makeMUAVariantLabels:noSorting', 'No kilosort folder found for %s.', recDir);   % never create one
assert(isscalar(d), 'makeMUAVariantLabels:ambiguous', 'Several kilosort folders in %s.', folderPart);   % VStimAnalysis would also fail
mainDir = fullfile(folderPart, d.name);                        % full path
end

function ok = sameTsv(path, Tvar)
% True if the label file at path has exactly the cluster_id list and labels of table Tvar.
if ~isfile(path), ok = false; return; end                      % missing file
Tdisk = readtable(path, 'FileType', 'text', 'Delimiter', '\t'); % what is on disk
ok = isequal(Tdisk.cluster_id, Tvar.cluster_id) && isequal(string(Tdisk.bc_unitType), string(Tvar.bc_unitType));   % ids and labels, same order
end
