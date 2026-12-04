function s = figStyle()
% figStyle  One set of font sizes for every paper and talk panel (2026-11-30, after the lab meeting:
%           axis text was too small at slide scale). Plotting functions read their sizes from here
%           instead of hard-coding them, so a later change is made in one place.
%
%   s = figStyle();  ax.FontSize = s.axes;  xlabel(..., 'FontSize', s.label);
%
%   Fields (points):
%     axes   tick labels and the default axes font (set with ax.FontSize)
%     label  x / y / colorbar labels
%     title  panel titles (use sparingly: the slide caption carries the message)
%     annot  in-plot text: p-values, CIs, reference-line labels
%     legend legend entries
%     small  dense text that must stay small (forest-plot row values, raster group labels)
%     font   font name

s.axes   = 11;            % tick labels (was 7-8 in most functions)
s.label  = 12;            % axis labels
s.title  = 12;            % panel titles
s.annot  = 10;            % in-plot annotations
s.legend = 10;            % legend entries
s.small  = 9;             % dense text (forest rows, raster group labels)
s.font   = 'Helvetica';   % font used by the existing formatAxes helper
s.stimIcons = false;      % stimulus icons (stimIconTicks) instead of MB/SB/... labels; switched on for the redraw
                          %   batch once every plotting function supports it (2026-11-30)
% Session override (2026-12-02, committee-report drivers): reportStyle() stores a struct of fields to
% replace here, so report panels can switch on icons without changing the paper default.
ov = getappdata(groot, 'figStyleOverride');                        % [] unless a report driver set it
if isstruct(ov)                                                    % an override is active in this session
    fn = fieldnames(ov);                                           % fields to replace
    for i = 1:numel(fn)                                            % each overridden field
        assert(isfield(s, fn{i}), 'figStyle: unknown override field "%s".', fn{i});   % fail loudly on a typo
        s.(fn{i}) = ov.(fn{i});                                    % replace the default value
    end
end
end
