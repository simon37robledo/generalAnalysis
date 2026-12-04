function reportAnyIconTicks(ax, marginsCm)
% reportAnyIconTicks  Swarm x ticks as stimulus icons, the 'Union' column written as the word 'Any' (committee report, 2026-12-02).
%   ax         host axes (categorical x axis whose labels are Union / MB / SB / MBR / MG / SG)
%   marginsCm  [left bottom right top] margins around the axes box in the figure (cm); the bottom one holds the icons
arguments
    ax (1,1) matlab.graphics.axis.Axes                              % swarm axes
    marginsCm (1,4) double = [1.9 1.3 0.3 0.4]                      % room for y label + ticks, icon row, nothing right, nothing above
end
fig = ancestor(ax, 'figure');                                       % host figure
labs = string(ax.XTickLabel(:))';                                   % current tick text, one per column
fig.Units = 'centimeters'; ax.Units = 'centimeters';                % position everything in cm
W = fig.Position(3); H = fig.Position(4);                           % figure size (cm)
ax.Position = [marginsCm(1), marginsCm(2), W - marginsCm(1) - marginsCm(3), H - marginsCm(2) - marginsCm(4)];   % axes box with the margins
known = ["MB" "SB" "MG" "SG" "MBR" "FFF"];                          % names that have an icon
isIcon = ismember(labs, known);                                     % columns drawn as icons
assert(all(isIcon | labs == "Union"), 'reportAnyIconTicks: unexpected tick label(s): %s', strjoin(labs(~isIcon & labs ~= "Union"), ', '));   % fail loudly
xlim(ax, xlim(ax)); ylim(ax, ylim(ax));               % freeze the limits (icons are placed from them)
ax.XTickLabel(isIcon) = {''};                                       % icons replace the text of these ticks
ax.XTickLabel(labs == "Union") = {'Any'};                           % the union column is the word 'Any'
y0 = ylim(ax); y0 = y0(1);                                          % bottom of the axes
for k = find(isIcon)                                                % one icon under every stimulus column
    stimIcon(ax, k, y0, labs(k), sizeCm=0.75, dyCm=-(0.75/2 + 0.15));   % below the axis line
end
end
