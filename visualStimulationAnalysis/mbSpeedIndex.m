function k = mbSpeedIndex(spF, rw)
% MBSPEEDINDEX  Moving-ball speed used by every paper figure (2026-11-27, user decision: 500 px/s).
%
%   v = mbSpeedIndex()         the figure speed in px/s (500).
%   k = mbSpeedIndex(spF, rw)  index into spF (cell list of 'Speed*' field names, in the CALLER's order)
%                              of the field shown at the figure speed; 1 when spF holds a single field.
%     rw  ResponseWindow struct of the same stimulus object (its Speed* fields hold the condition
%         matrix C, from which each field's speed is read by column name, never by position).
%
%   Recordings 49, 51 and 53 (PV97) show the 9x9 moving ball at 125 and 500 px/s. Until 2026-11-27
%   each unit took the speed with the lower p, uncorrected for the two tries (about twice the false-
%   positive rate for those units) and with z / delta rate from the better speed. Every other
%   recording shows 500 px/s only, so the figures now use 500 px/s throughout. Single-speed
%   recordings (including recordings 1 and 8) keep their only speed. Errors if two or more speeds
%   are present and none is the figure speed.

FIG_SPEED = 500;                                                   % px/s, the speed of every single-speed 9x9 recording
if nargin == 0                                                     % query: return the figure speed itself
    k = FIG_SPEED;
    return
end
spF = cellstr(spF);                                                % accept string or cell input
assert(~isempty(spF) && all(startsWith(spF, 'Speed')), ...
    'mbSpeedIndex: spF must list Speed* field names.');            % caller passed the right list
if isscalar(spF)                                                   % one speed: nothing to choose
    k = 1;
    return
end
names = rw.colNames{1}(5:end);                                     % stimulus-parameter names (C column 2 onward)
col   = find(strcmpi(names, 'Speeds')) + 1;                        % C column holding the speed (C(:,1) = onset times)
assert(isscalar(col), 'mbSpeedIndex: no single Speeds column in the condition matrix.');   % fail loudly
v = zeros(1, numel(spF));                                          % speed (px/s) of each field
for i = 1:numel(spF)
    assert(isfield(rw, spF{i}), 'mbSpeedIndex: ResponseWindow has no field %s.', spF{i});   % stats and rw must match
    u = unique(rw.(spF{i}).C(:, col));                             % speeds of this field's trials
    assert(isscalar(u), 'mbSpeedIndex: field %s mixes speeds %s.', spF{i}, mat2str(u'));   % one speed per field
    v(i) = u;                                                      % store it
end
k = find(v == FIG_SPEED);                                          % the field at the figure speed
assert(isscalar(k), 'mbSpeedIndex:noFigureSpeed', ...
    'mbSpeedIndex: speeds %s px/s do not include the figure speed %d px/s.', mat2str(v), FIG_SPEED);   % fail loudly
end
