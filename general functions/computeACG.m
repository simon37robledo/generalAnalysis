function [counts, bin_centers] = computeACG(spike_times_samples, fs, win_ms, bin_ms)
% computeACG  Autocorrelogram of one spike train.
%
%   [counts, bin_centers] = computeACG(spike_times_samples, fs, win_ms, bin_ms)
%
%   Histogram of every pairwise spike-time difference t_j - t_i (i ~= j) with
%   -win_ms < t_j - t_i < win_ms, in bins of bin_ms (edges -win_ms : bin_ms : win_ms).
%   Self-pairs are excluded; coincident spikes (difference 0) count once per order.
%
%   spike_times_samples  spike times in samples (any order)
%   fs                   sampling rate (Hz); pass 1000 for times already in ms
%   win_ms, bin_ms       half-window and bin width (ms)
%   counts               1 x nBins pair counts;  bin_centers  1 x nBins lag centres (ms)
%
%   Moved out of plotRawWaveforms.m (2026-11-28) for rhythmicityCheck. Output is
%   identical to the old spike-wise loop; the loop now runs over lags (k-th next
%   spike of sorted times), which is O(n x spikes-per-window) instead of O(n^2).

st_ms       = sort(spike_times_samples(:)) / fs * 1000;   % spike times in ms, ascending (pair set does not depend on order)
edges       = -win_ms : bin_ms : win_ms;                  % bin edges of the lag axis
bin_centers = edges(1:end-1) + bin_ms / 2;                % lag at each bin centre
counts      = zeros(1, numel(bin_centers));               % pair counts per lag bin
n           = numel(st_ms);                               % number of spikes
for lag = 1:n-1                                           % k-th following spike, k = 1, 2, ...
    dl = st_ms(1+lag:end) - st_ms(1:end-lag);             % difference to the lag-th next spike (>= 0, sorted times)
    keep = dl < win_ms;                                   % pairs inside the window
    if ~any(keep)                                         % no pair at this lag: none at any larger lag either (sorted)
        break
    end
    dl = dl(keep);                                        % in-window differences
    counts = counts + histcounts(dl, edges) + histcounts(-dl, edges);   % both orders of each pair (+d and -d)
end
end
