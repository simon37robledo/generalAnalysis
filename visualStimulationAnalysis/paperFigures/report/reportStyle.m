function r = reportStyle(mode)
% reportStyle  Size rule for the committee-report panels (2026-12-02).
%   Every report panel is drawn with the figStyle fonts on a figure of (print size / k) and placed in the
%   report at k x its exported size, so every panel prints with the same font size (ticks 11 pt x 0.65 =
%   7.2 pt, labels 12 pt x 0.65 = 7.8 pt) without rescaling in Illustrator. build_docx.py ("rep:" panels)
%   uses the same k and DPI: change them in both places together.
%
%   r = reportStyle();         % returns the constants and switches on the report figStyle override
%   reportStyle('off');        % removes the override (paper defaults again)
%
%   Fields: k (print scale), dpi (export resolution), outDir (report panel folder), slot widths in print
%   cm: full, twoThird, half, third, quarter.
arguments
    mode (1,1) string = "on"                                       % "on" = set the override, "off" = clear it
end
r.k        = 0.62;                                                 % print size = exported size x k (0.65 until v6; 0.62 since v7 so native-size panel pairs fit a row, same for every panel)
r.dpi      = 300;                                                  % export resolution (pixels per figure inch)
r.outDir   = 'W:\Large_scale_mapping_NP\Paper_figs\Committee_report\_build\panels_v8';   % report panels only, never the paper panels (v7+: kept at their drawn size; v8: splits cut from the render)
% Slot widths: 17 cm text minus 0.2 cm table-cell padding per panel (build_docx PADCM). Since v7 (2026-12-03) they
% are only a layout guide (print cm = figure cm x k): panels are never resized to fit them (reportSavePanel).
r.full     = 16.8;                                                 % one panel across the text (cm, print)
r.twoThird = 11.0;                                                 % 2/3 slot, paired with a third (cm, print)
r.half     = 8.3;                                                  % two panels per row (cm, print)
r.third    = 5.4;                                                  % three panels per row (cm, print)
r.quarter  = 4.0;                                                  % four panels per row (cm, print)
if mode == "off"                                                   % restore the paper defaults
    if isappdata(groot, 'figStyleOverride'), rmappdata(groot, 'figStyleOverride'); end   % drop the override
else
    setappdata(groot, 'figStyleOverride', struct('stimIcons', true));   % icons instead of MB/SB tick text (user 2026-12-02)
end
if ~isfolder(r.outDir), mkdir(r.outDir); end                       % create the report panel folder once
end
