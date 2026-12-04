function file = reportSavePanel(fig, name, widthCm, heightCm, opts)
% reportSavePanel  Export a finished figure AS DRAWN as a report panel PNG (2026-12-03, user review of v6).
%   The user's rule (skill report-figure-panels): never change a panel's dimensions or proportions; white space is
%   fine. v6 resized every figure to a layout slot after drawing and stretched rasters (aspect 1.2 -> 2.4-2.8), so
%   the default now keeps the figure's size. The report places every panel at k = 0.65 of its exported size
%   (reportStyle.m, build_docx.py), so figStyle fonts print at the same size in every panel.
%
%   reportSavePanel(fig, 'fig2_C_raster_MB')                                   % keep size (default)
%   reportSavePanel(fig, 'fig2_C_raster_MB', PaperJpg='fig1_Raster-...jpg')    % also assert the paper panel's size
%   reportSavePanel(fig, 'fig2_C_raster_MB', ExpectCm=[w h])                    % assert a sub-panel's original size
%   reportSavePanel(fig, 'fig1_X_new', 8, 5, NewPanel=true)                    % only for panels with no paper original
arguments
    fig (1,1) matlab.ui.Figure                                     % the finished figure
    name (1,1) string                                              % file name without extension
    widthCm double = []                                            % figure width (cm, on screen) - NewPanel only
    heightCm double = []                                           % figure height (cm, on screen) - NewPanel only
    opts.PaperJpg (1,1) string = ""                                % paper panel (file in Paper_figs) whose size must match
    opts.ExpectCm double = []                                      % expected figure size [w h] in cm (sub-panels)
    opts.NewPanel (1,1) logical = false                            % allow setting a size (new panels only)
    opts.TolPct (1,1) double = 2                                   % allowed size deviation (%)
end
r = reportStyle();                                                 % constants (keeps the icon override on)
fig.Units = 'centimeters';                                         % read and (new panels) set the size in cm
if ~isempty(widthCm) || ~isempty(heightCm)                         % a size was requested
    if ~opts.NewPanel                                              % resizing an existing panel stretches it: refuse
        error('reportSavePanel:noResize', '%s: do not resize a drawn panel (report-figure-panels rule); pass NewPanel=true only for a new panel.', name);
    end
    pos = fig.Position;                                            % keep the screen origin
    fig.Position = [pos(1:2), widthCm, heightCm];                  % new panel: its drawing size
    drawnow;                                                       % apply before export
end
drawnow;                                                           % let the layout settle before export
sz = fig.Position(3:4);                                            % figure size as drawn (cm)
if strlength(opts.PaperJpg) > 0                                    % compare with the paper panel (printed at 300 dpi, PaperPositionMode auto)
    jpg = fullfile('W:\Large_scale_mapping_NP\Paper_figs', opts.PaperJpg);   % paper panel path
    assert(isfile(jpg), 'reportSavePanel: paper panel %s not found.', jpg);   % fail loudly
    info = imfinfo(jpg);                                           % pixel size of the paper panel
    opts.ExpectCm = [info.Width info.Height] / 300 * 2.54;         % paper figure size in cm
end
if ~isempty(opts.ExpectCm)                                         % an expected size is known
    dev = abs(sz ./ opts.ExpectCm - 1) * 100;                      % deviation per dimension (%)
    assert(all(dev <= opts.TolPct), 'reportSavePanel:size', '%s: figure %.2f x %.2f cm differs from the original %.2f x %.2f cm (%.1f / %.1f %%).', ...
        name, sz(1), sz(2), opts.ExpectCm(1), opts.ExpectCm(2), dev(1), dev(2));   % a stretched or resized panel fails here
end
file = fullfile(r.outDir, name + ".png");                          % output path in the report panel folder
exportgraphics(fig, file, 'Resolution', r.dpi, 'BackgroundColor', 'white', 'Padding', 'figure');   % PNG of the whole figure at the report resolution
fprintf('reportSavePanel: %s (figure %.1f x %.1f cm -> %.1f x %.1f cm print)\n', file, sz(1), sz(2), sz(1) * r.k, sz(2) * r.k);   % log what was written
end
