function files = reportSplitFigure(fig, names, opts)
% reportSplitFigure  Cut a finished multi-panel figure into one PNG per panel, left to right (committee report, v8 2026-12-03).
%   The figure is rendered ONCE at the report resolution and the image is cut at the boundaries between its axes groups,
%   so every part is pixel-identical to the same region of the paper figure (skill report-figure-panels: never resize).
%   v7 copied the axes into new figures with copyobj; the copies lost the drawing order of the swarm mean bars (bar of
%   one group stretched, the other group's / the difference panel's bar hidden under its CI patch). Cutting the render
%   copies no object, and a pixel check (parts re-joined == full render) fails loudly on any cut error.
%
%   files = reportSplitFigure(fig, ["fig3_B_zscore" "fig3_C_zscore_diff"]);
%   files = reportSplitFigure(fig, names, PadCm=0.3);     % white margin right of every part but the last
%   files = reportSplitFigure(fig, names, CutCm=[5.4]);   % explicit cut positions (cm from the left edge)
arguments
    fig (1,1) matlab.ui.Figure                                     % the finished figure (paper size)
    names (1,:) string                                             % one PNG name per part, left to right
    opts.CutCm double = []                                         % cut positions (cm), numel(names)-1 values; [] = automatic
    opts.PadCm (1,1) double = 0                                    % white margin added right of every part but the last (cm)
end
r = reportStyle();                                                 % report constants (dpi, output folder; keeps the icon override)
fig.Units = 'centimeters'; drawnow;                                % size in cm
W = fig.Position(3); H = fig.Position(4);                          % figure size (cm)
axAll = findall(fig, 'Type', 'axes');                              % every axes (main + hidden icon axes)
isMain = arrayfun(@(a) strcmp(a.HandleVisibility, 'on'), axAll);   % main axes (icon axes have HandleVisibility off)
mainAx = axAll(isMain);                                            % main axes
assert(numel(mainAx) >= numel(names), 'reportSplitFigure: %d main axes for %d panels.', numel(mainAx), numel(names));   % fail loudly
outer = zeros(numel(mainAx), 4);                                   % outer boxes of the main axes (cm)
for k = 1:numel(mainAx)
    u = mainAx(k).Units; mainAx(k).Units = 'centimeters';          % read in cm without moving the axes
    outer(k, :) = mainAx(k).OuterPosition;                         % outer box (cm)
    mainAx(k).Units = u;                                           % restore the units (no layout change)
end
[~, ord] = sort(outer(:, 1)); outer = outer(ord, :); mainAx = mainAx(ord);   % left to right
if isempty(opts.CutCm)                                             % automatic: midpoint between neighbouring outer boxes
    cuts = (outer(1:end-1, 1) + outer(1:end-1, 3) + outer(2:end, 1)) / 2;   % right edge of i and left edge of i+1
    cuts = cuts(1:numel(names)-1);                                 % only as many cuts as panels
else
    cuts = opts.CutCm(:);                                          % caller's cuts
end
assert(numel(cuts) == numel(names) - 1, 'reportSplitFigure: need %d cut(s).', numel(names) - 1);   % one cut fewer than parts
edges = [0; cuts; W];                                              % part boundaries (cm)

% A cut must not run through a plotted object: check every axes / colourbar / legend box against every cut
objs = [axAll(:); findall(fig, 'Type', 'colorbar'); findall(fig, 'Type', 'legend')];   % objects that a cut could slice
for k = 1:numel(objs)
    u = objs(k).Units; objs(k).Units = 'centimeters'; p = objs(k).Position; objs(k).Units = u;   % object box (cm), units restored
    for c = cuts'
        assert(~(p(1) < c - 0.05 && p(1) + p(3) > c + 0.05), 'reportSplitFigure:cutThrough', ...
            'A cut at %.2f cm runs through a %s spanning %.2f-%.2f cm: give CutCm explicitly.', c, class(objs(k)), p(1), p(1) + p(3));   % fail loudly
    end
end

% Shared x label of a tiled layout: hide it in place (white, so the layout does not reflow) and write one copy under each part
tl = findall(fig, 'Type', 'tiledlayout');                          % tiled layout, if any
ov = gobjects(0);                                                  % overlay axes for the per-part labels
if ~isempty(tl) && ~isempty(tl(1).XLabel.String)                   % a shared x label exists
    txt = string(tl(1).XLabel.String); fs = tl(1).XLabel.FontSize; % its text and font size
    tl(1).XLabel.Color = [1 1 1];                                  % invisible on the white background, layout unchanged
    ov = axes(fig, 'Units', 'centimeters', 'Position', [0 0 W H], 'Visible', 'off', 'XLim', [0 W], 'YLim', [0 H], 'HitTest', 'off');   % full-figure axes in cm
    for p = 1:numel(names)                                         % one label per part, centred under its main axes
        inP = outer(:, 1) + outer(:, 3) / 2 >= edges(p) & outer(:, 1) + outer(:, 3) / 2 < edges(p + 1);   % main axes of this part
        lo = edges(p); hi = edges(p + 1);                          % default: the part's width
        if any(inP)                                                % centre under the axes of this part
            ib = cell2mat(arrayfun(@(a) a.Position, mainAx(inP), 'UniformOutput', false));   % inner boxes (normalized or cm)
            if all(strcmp({mainAx(inP).Units}, 'normalized')), ib(:, [1 3]) = ib(:, [1 3]) * W; end   % to cm
            lo = min(ib(:, 1)); hi = max(ib(:, 1) + ib(:, 3));     % x extent of the axes (cm)
        end
        th = text(ov, (lo + hi) / 2, 0.47, txt, 'HorizontalAlignment', 'center', 'VerticalAlignment', 'middle', ...
            'FontSize', fs, 'FontName', 'Helvetica', 'Interpreter', 'none');   % the label under this part
        if th.Extent(3) > edges(p + 1) - edges(p) - 0.1, th.String = 'Time (s)'; end   % too wide for a narrow part: short word label
        th.Position(1) = min(max(th.Position(1), edges(p) + th.Extent(3) / 2 + 0.05), edges(p + 1) - th.Extent(3) / 2 - 0.05);   % keep inside the part
    end
end

% Render once and cut
tmp = [tempname '.png'];                                           % temporary full render
exportgraphics(fig, tmp, 'Resolution', r.dpi, 'BackgroundColor', 'white', 'Padding', 'figure');   % whole figure at the report resolution
img = imread(tmp); delete(tmp);                                    % full image
if ~isempty(ov), delete(ov); tl(1).XLabel.Color = [0.15 0.15 0.15]; end   % restore the figure (shared label back, overlay removed)
ppc = size(img, 2) / W;                                            % pixels per cm (horizontal)
assert(abs(ppc - r.dpi / 2.54) / (r.dpi / 2.54) < 0.02, 'reportSplitFigure: render is %.1f px/cm, expected %.1f.', ppc, r.dpi / 2.54);   % the render has the figure size
colEdge = round(edges * ppc); colEdge(end) = size(img, 2);         % column boundaries (pixels)
padPx = round(opts.PadCm * ppc);                                   % pad width (pixels)
files = strings(1, numel(names)); rejoin = [];                     % output paths; parts joined again for the check
for p = 1:numel(names)
    part = img(:, colEdge(p) + 1:colEdge(p + 1), :);               % this part's columns, full height
    rejoin = [rejoin, part];                                       %#ok<AGROW> % re-join (without pads) for the pixel check
    if p < numel(names) && padPx > 0                               % white margin right of the part
        part = [part, 255 * ones(size(part, 1), padPx, size(part, 3), 'like', part)];   %#ok<AGROW> % pad
    end
    files(p) = fullfile(r.outDir, names(p) + ".png");              % output path
    imwrite(part, files(p));                                       % write the part
    expW = (edges(p + 1) - edges(p)) + opts.PadCm * (p < numel(names));   % expected width (cm)
    gotW = size(part, 2) / ppc;                                    % written width (cm)
    assert(abs(gotW - expW) < 2 / ppc, 'reportSplitFigure: %s is %.2f cm wide, expected %.2f.', names(p), gotW, expW);   % size invariant
    fprintf('reportSplitFigure: %s (%.2f x %.2f cm figure -> %.2f x %.2f cm print)\n', files(p), gotW, H, gotW * r.k, H * r.k);   % log
end
assert(isequal(rejoin, img), 'reportSplitFigure:pixelCheck', 'The parts re-joined differ from the full render.');   % pixel check: nothing lost or moved
end
