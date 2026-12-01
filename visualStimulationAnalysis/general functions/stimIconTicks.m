function h = stimIconTicks(ax, stims, opts)
% stimIconTicks  Replace categorical tick labels of ax by stimulus icons (2026-11-30, talk feedback).
%
%   stimIconTicks(ax, ["MB" "SB"])          % icons under x ticks 1 and 2 (default: the current XTick)
%   stimIconTicks(ax, ["MB" "MG" "MBR"], axis="x", ticks=[1 2 3])
%   stimIconTicks(ax, ["MB" "SB"], axis="y") % icons left of the y ticks
%
%   Freezes the axis limits, clears the tick labels of that axis and draws one stimulus icon
%   (stimIcon) per tick, just outside the axes. Call it after the axes limits and figure size are final.

arguments
    ax (1,1) matlab.graphics.axis.Axes      % host axes
    stims (1,:) string                      % one stimulus per tick
    opts.axis (1,1) string {mustBeMember(opts.axis, ["x" "y"])} = "x"   % which axis carries the icons
    opts.ticks double = []                  % tick positions (default: the axis' current ticks)
    opts.sizeCm (1,1) double = 0.75         % icon size (cm)
    opts.gapCm (1,1) double = 0.15          % gap between the axis line and the icon (cm)
end

xlim(ax, xlim(ax)); ylim(ax, ylim(ax));                           % freeze limits (icons are placed from them)
if opts.axis == "x"
    t = opts.ticks; if isempty(t), t = ax.XTick; end              % tick positions
    assert(numel(t) == numel(stims), 'stimIconTicks: %d ticks, %d stimuli.', numel(t), numel(stims));   % one icon per tick
    if ~isa(ax.XAxis, 'matlab.graphics.axis.decorator.CategoricalRuler'), ax.XTick = t; end   % categorical axes already tick at 1..n (numeric ticks are invalid there)
    ax.XTickLabel = [];                             % ticks kept, labels removed
    yl = ylim(ax); y0 = yl(1); if strcmp(ax.YDir, 'reverse'), y0 = yl(2); end   % axis line (bottom)
    h = gobjects(1, numel(t));                                    % icon axes
    for k = 1:numel(t)
        h(k) = stimIcon(ax, t(k), y0, stims(k), sizeCm=opts.sizeCm, dyCm=-(opts.sizeCm/2 + opts.gapCm));   % below the axis
    end
else
    t = opts.ticks; if isempty(t), t = ax.YTick; end              % tick positions
    assert(numel(t) == numel(stims), 'stimIconTicks: %d ticks, %d stimuli.', numel(t), numel(stims));   % one icon per tick
    ax.YTick = t; ax.YTickLabel = [];                             % ticks kept, labels removed
    xl = xlim(ax); x0 = xl(1); if strcmp(ax.XDir, 'reverse'), x0 = xl(2); end   % axis line (left)
    h = gobjects(1, numel(t));                                    % icon axes
    for k = 1:numel(t)
        h(k) = stimIcon(ax, x0, t(k), stims(k), sizeCm=opts.sizeCm, dxCm=-(opts.sizeCm/2 + opts.gapCm));   % left of the axis
    end
end
end
