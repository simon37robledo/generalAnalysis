function hAx = stimIcon(ax, x, y, stim, opts)
% stimIcon  Draw a small stimulus icon at data point (x, y) of axes ax (2026-11-30: icons instead of
%           the abbreviations MB / SB / MG / SG / MBR / FFF, after the lab-meeting talk).
%
%   stimIcon(ax, 2, 0, "MB")                       % icon centred at x = 2, y = 0 (data units of ax)
%   stimIcon(ax, 2, 0, "SG", sizeCm=0.8, dyCm=-0.6) % shifted 0.6 cm down (e.g. below the x axis)
%
%   Icons (screen = grey square, as the experiment's grey background; ball and bar white, lum 255):
%     MB  white ball + arrow        SB  white ball on a faint 3x3 grid (flashed at grid positions)
%     MG  square-wave grating + arrow   SG  square-wave grating
%     MBR white bar + arrow         FFF white square (full-field flash)
%   Each icon is its own small axes (no distortion by the data aspect ratio). Call it AFTER the axis
%   limits and the figure size are final: the icon is placed from the current limits and stays there.

arguments
    ax (1,1) matlab.graphics.axis.Axes      % host axes
    x (1,1) double                          % icon centre, data x
    y (1,1) double                          % icon centre, data y
    stim (1,1) string                       % MB, SB (or RG), MG (or SDGm), SG (or SDGs), MBR, FFF
    opts.sizeCm (1,1) double = 0.75         % icon width = height (cm)
    opts.dxCm (1,1) double = 0              % extra horizontal shift (cm)
    opts.dyCm (1,1) double = 0              % extra vertical shift (cm), e.g. negative to sit below the axis
end

stim = upper(stim);                                               % accept any case
alias = struct('RG', "SB", 'SDGM', "MG", 'SDGS', "SG", 'LINEARLYMOVINGBALL', "MB", 'RECTGRID', "SB");   % analysis names -> icon names
if isfield(alias, char(stim)), stim = alias.(char(stim)); end     % map an alias
assert(ismember(stim, ["MB" "SB" "MG" "SG" "MBR" "FFF"]), 'stimIcon: unknown stimulus "%s".', stim);   % fail loudly

% --- position of the icon in centimetres of the figure -------------------------------------------
fig = ancestor(ax, 'figure');                                     % host figure
oldU = ax.Units; ax.Units = 'centimeters'; p = ax.Position; ax.Units = oldU;   % axes box (cm)
xl = xlim(ax); yl = ylim(ax);                                     % frozen limits
if isa(ax.XAxis, 'matlab.graphics.axis.decorator.CategoricalRuler'), xl = ax.XAxis.NumericLimits; end   % categorical x axis (swarm panels): category k sits at x = k, use the numeric limits
if isa(ax.YAxis, 'matlab.graphics.axis.decorator.CategoricalRuler'), yl = ax.YAxis.NumericLimits; end   % same for a categorical y axis
fx = (x - xl(1)) / diff(xl); fy = (y - yl(1)) / diff(yl);         % fraction of the axes box
if strcmp(ax.XDir, 'reverse'), fx = 1 - fx; end                   % reversed axes
if strcmp(ax.YDir, 'reverse'), fy = 1 - fy; end
if strcmp(ax.XScale, 'log'), fx = (log10(x) - log10(xl(1))) / diff(log10(xl)); end   % log axes
if strcmp(ax.YScale, 'log'), fy = (log10(y) - log10(yl(1))) / diff(log10(yl)); end
cx = p(1) + fx * p(3) + opts.dxCm; cy = p(2) + fy * p(4) + opts.dyCm;   % icon centre (cm)
s = opts.sizeCm;                                                  % icon size (cm)
hAx = axes(fig, 'Units', 'centimeters', 'Position', [cx - s/2, cy - s/2, s, s]);   % icon axes
hold(hAx, 'on'); axis(hAx, [-1 1 -1 1]); axis(hAx, 'off'); hAx.Clipping = 'off';   % unit square, no box
hAx.Units = 'normalized';                                         % follow figure resizes like the host axes
hAx.HandleVisibility = 'off';                                     % never becomes gca (later plotting goes to the host)

% --- drawing ------------------------------------------------------------------------------------
grey = [0.5 0.5 0.5];                                             % screen background
th = linspace(0, 2*pi, 60);                                       % circle outline
switch stim
    case {"MB", "SB", "MBR"}
        fill(hAx, [-1 1 1 -1], [-1 -1 1 1], grey, 'EdgeColor', 'none');   % grey screen
    case {"MG", "SG"}
        for k = -1:0.5:0.5                                        % 4 periods: black and white bars
            fill(hAx, [k k+0.25 k+0.25 k], [-1 -1 1 1], 'k', 'EdgeColor', 'none');   % black bar
            fill(hAx, [k+0.25 k+0.5 k+0.5 k+0.25], [-1 -1 1 1], 'w', 'EdgeColor', 'none');   % white bar
        end
    case "FFF"
        fill(hAx, [-1 1 1 -1], [-1 -1 1 1], 'w', 'EdgeColor', 'k', 'LineWidth', 0.5);   % white full field
end
switch stim
    case "MB"
        fill(hAx, -0.25 + 0.32*cos(th), 0.2 + 0.32*sin(th), 'w', 'EdgeColor', 'none');   % white ball
    case "SB"
        for g = [-2/3 0 2/3]                                      % faint 3x3 grid of flash positions
            plot(hAx, [g g], [-1 1], ':', 'Color', [0.7 0.7 0.7], 'LineWidth', 0.5);
            plot(hAx, [-1 1], [g g], ':', 'Color', [0.7 0.7 0.7], 'LineWidth', 0.5);
        end
        fill(hAx, 0.32*cos(th), 0.32*sin(th), 'w', 'EdgeColor', 'none');   % white ball at one position
    case "MBR"
        fill(hAx, [-0.42 -0.18 -0.18 -0.42], [-0.9 -0.9 0.9 0.9], 'w', 'EdgeColor', 'none');   % white bar
end
if ismember(stim, ["MB" "MG" "MBR"])                              % moving stimuli: an arrow
    ay = -0.62;                                                   % arrow height inside the icon
    fill(hAx, [-0.75 0.45 0.45 -0.75], [ay-0.07 ay-0.07 ay+0.07 ay+0.07], [1 0.85 0], 'EdgeColor', 'k', 'LineWidth', 0.4);   % shaft
    fill(hAx, [0.45 0.85 0.45], [ay-0.25 ay ay+0.25], [1 0.85 0], 'EdgeColor', 'k', 'LineWidth', 0.4);   % head
end
plot(hAx, [-1 1 1 -1 -1], [-1 -1 1 1 -1], 'k-', 'LineWidth', 0.5); % thin frame (screen edge)
end
