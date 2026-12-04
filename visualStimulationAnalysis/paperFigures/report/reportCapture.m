function out = reportCapture(action, pattern, fig)
% reportCapture  Catch the figures that plotting functions would print, for the committee-report drivers (2026-12-02).
%   While capture is on, VStimAnalysis.printFig hands every finished figure to this function and prints nothing, so the
%   paper panels and structs in Paper_figs are never touched.
%
%   reportCapture('on');                 % start catching (clears earlier catches)
%   f = reportCapture('get', 'Zscore-Swarm');   % newest caught figure whose print name contains the text (errors if none)
%   n = reportCapture('names');          % print names caught so far
%   reportCapture('clear');              % close every caught figure and forget them
%   reportCapture('off');                % stop catching (and close the caught figures)
arguments
    action (1,1) string                                             % on / get / names / clear / off / store (internal)
    pattern (1,1) string = ""                                       % name pattern (get) or print name (store)
    fig = []                                                        % figure handle (store only)
end
out = [];                                                           % default output
switch action
    case "on"
        reportCapture('clear');                                     % forget earlier catches
        setappdata(groot, 'reportPanelHook', @(nm, f) reportCapture('store', string(nm), f));   % printFig now calls this
    case "store"
        s = getappdata(groot, 'reportCaptured');                    % caught so far
        e = struct('name', pattern, 'fig', fig);                    % this catch
        if isempty(s), s = e; else, s(end+1) = e; end               %#ok<AGROW> append
        setappdata(groot, 'reportCaptured', s);                     % keep
    case "names"
        s = getappdata(groot, 'reportCaptured'); if isempty(s), out = strings(0, 1); else, out = [s.name]'; end   % names so far
    case "get"
        s = getappdata(groot, 'reportCaptured');                    % caught figures
        assert(~isempty(s), 'reportCapture:none', 'No figure caught yet.');   % fail loudly
        k = find(arrayfun(@(e) contains(e.name, pattern) && isgraphics(e.fig), s), 1, 'last');   % newest match that is still open
        assert(~isempty(k), 'reportCapture:noMatch', 'No caught figure contains "%s"; caught: %s', pattern, strjoin([s.name], ' | '));   % fail loudly
        out = s(k).fig;                                             % figure handle
    case "clear"
        s = getappdata(groot, 'reportCaptured');                    % caught figures
        for e = s(:)', if isgraphics(e.fig), close(e.fig); end, end % close them
        setappdata(groot, 'reportCaptured', []);                    % forget
    case "off"
        reportCapture('clear');                                     % close the caught figures
        if isappdata(groot, 'reportPanelHook'), rmappdata(groot, 'reportPanelHook'); end   % printFig prints again
end
end
