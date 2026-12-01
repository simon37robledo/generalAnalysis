function plotTestForest(ax, T, params)
% plotTestForest  Forest plot of test estimates with 95% intervals and exact p-values.
%
%   plotTestForest(ax, T)
%
%   One row per test: estimate (dot), 95% interval (line) and a text column to the right
%   (exact p, q, n ...). Rows with a NaN estimate are not tested: drawn in grey with the reason.
%
%   T columns (table):
%     label   string   row label (y axis)
%     est     double   estimate (rho_w, contrast, ...), NaN = not tested
%     lo, hi  double   95% interval (NaN allowed when only the estimate exists)
%     txt     string   text right of the interval (e.g. "p = 0.027, q = 0.27")
%     group   string   optional: rows with the same group are drawn together under a bold header
%     note    string   optional: reason shown for a NaN row
%     color   [n x 3]  optional: row colour (default black)
%   Name-value: xlim ([-1 1], the data range of the axis), xlabel, textWidth (fraction of the
%   axis range reserved for the text column, 1.1), fontSize (figStyle().small = 9).

arguments
    ax (1,1)                                                      % target axes
    T table                                                       % rows to draw
    params.xlim (1,2) double = [-1 1]                             % data range of the x axis
    params.xlabel char = ''                                       % x label
    params.textWidth (1,1) double = 1.1                           % room for the text column (fraction of the data range)
    params.fontSize (1,1) double = figStyle().small            % font size of labels and text (shared small-text size, 2026-11-30)
end

need = {'label', 'est', 'lo', 'hi', 'txt'};                       % mandatory columns
assert(all(ismember(need, T.Properties.VariableNames)), 'plotTestForest: T needs columns %s.', strjoin(need, ', '));   % fail loudly
hasGroup = ismember('group', T.Properties.VariableNames);         % optional columns
hasNote = ismember('note', T.Properties.VariableNames);
hasColor = ismember('color', T.Properties.VariableNames);
n = height(T);                                                    % rows
hold(ax, 'on');
rng_ = params.xlim(2) - params.xlim(1);                           % data range
xText = params.xlim(2) + 0.04 * rng_;                             % x of the text column
yPos = zeros(n, 1); y = 0; lastGroup = "";                        % row positions (headers take a row)
for i = 1:n
    if hasGroup && string(T.group(i)) ~= lastGroup                % new group: header row
        y = y + 1;
        text(ax, params.xlim(1), y, string(T.group(i)), 'FontWeight', 'bold', 'FontSize', params.fontSize + 1, ...
            'VerticalAlignment', 'middle', 'HorizontalAlignment', 'left');   % group header
        lastGroup = string(T.group(i));
    end
    y = y + 1; yPos(i) = y;                                       % this row
    col = [0 0 0]; if hasColor, col = T.color(i, :); end          % row colour
    if isnan(T.est(i))                                            % not tested: grey text with the reason
        why = "not tested"; if hasNote && strlength(string(T.note(i))) > 0, why = "not tested: " + string(T.note(i)); end
        text(ax, params.xlim(1) + 0.06 * rng_, y, why, 'Color', [0.55 0.55 0.55], 'FontSize', params.fontSize, 'VerticalAlignment', 'middle');   % clear of the y tick marks
        continue
    end
    if ~isnan(T.lo(i)) && ~isnan(T.hi(i))                         % interval
        plot(ax, [T.lo(i) T.hi(i)], [y y], '-', 'Color', col, 'LineWidth', 1.2);
    end
    plot(ax, T.est(i), y, 'o', 'MarkerFaceColor', col, 'MarkerEdgeColor', col, 'MarkerSize', 5);   % estimate
    text(ax, xText, y, string(T.txt(i)), 'FontSize', params.fontSize, 'VerticalAlignment', 'middle');   % exact p / q / n
end
xline(ax, 0, 'k:');                                               % no effect
set(ax, 'YDir', 'reverse', 'YTick', yPos, 'YTickLabel', T.label, 'FontSize', params.fontSize, 'TickLabelInterpreter', 'none', 'TickLength', [0 0]);   % no tick marks: text starts next to the axis
ylim(ax, [0.3, y + 0.7]);
xlim(ax, [params.xlim(1), params.xlim(2) + params.textWidth * rng_]);   % data range plus the text column
xt = get(ax, 'XTick'); set(ax, 'XTick', xt(xt >= params.xlim(1) & xt <= params.xlim(2)));   % ticks only inside the data range
xlabel(ax, params.xlabel, 'FontSize', figStyle().label);   % x label at the shared label size
end
