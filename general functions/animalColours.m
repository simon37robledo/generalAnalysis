function cmap = animalColours(names)
% animalColours  Fixed colour per animal, identical in every figure and comparison.
%
%   cmap = animalColours(names)
%
%   names - cellstr / string / categorical of animal IDs (e.g. categories(tbl.animal)).
%   cmap  - numel(names) x 3 RGB matrix, row k = colour of names(k).
%
%   Before 2026-11-17 each panel coloured animals by lines(nAnimals) over the animals present
%   in that panel, so the same animal changed colour between comparisons (e.g. SA9 yellow in
%   MB vs SB, orange-red in the grating panels), and lines(8) repeats its first colour (two
%   Pogona animals were both blue). Colours now come from this fixed registry.
%   Pogona and Laudakia are never pooled in one comparison, so the two species reuse the
%   same palette slots; a mixed call warns.

%   2026-11-28 (supervisor: PV132 and PV51 were both reddish, PV140 hard to read): a validated
%   8-colour palette (dataviz reference palette, checked with its colour-vision validator) assigned
%   so that the animals shown together in the main figures stay distinct: every 4-animal set of the
%   eye, atlas and grating figures passes the normal-vision floor (all-pairs dE >= 15.6) and has a
%   colour-blind dE >= 6.9 (legal with a legend). All 8 Pogona animals together cannot all be
%   separated by colour alone, so slides with all 8 carry a legend.

names = cellstr(string(names));                                     % accept cellstr, string or categorical
blue    = [ 42 120 214] / 255;                                      % #2a78d6
orange  = [235 104  52] / 255;                                      % #eb6834
aqua    = [ 27 175 122] / 255;                                      % #1baf7a
yellow  = [237 161   0] / 255;                                      % #eda100
magenta = [232 123 164] / 255;                                      % #e87ba4
green   = [  0 131   0] / 255;                                      % #008300
violet  = [ 98  80 214] / 255;                                      % #6250d6
red     = [227  73  72] / 255;                                      % #e34948
registry = {'PV103','PV132','PV140','PV233','PV27','PV35','PV51','PV97', ...   % Pogona
            'SA5','SA8','SA9','SA11'};                                         % Laudakia
palette  = [orange; aqua; red; green; violet; magenta; blue; yellow; ...      % colour of each Pogona entry, same order
            blue; magenta; yellow; green];                          % Laudakia: the best-separated 4-colour set (all pairs pass)
slot     = 1:numel(registry);                                       % one palette row per registry entry
assert(size(palette, 1) == numel(registry), 'animalColours: palette and registry differ in length.');   % alignment guard
unknown  = [0.5 0.5 0.5];                                           % grey for an animal missing from the registry

cmap = zeros(numel(names), 3);                                      % output, one row per name
for k = 1:numel(names)
    idx = find(strcmp(registry, names{k}));                         % position in the registry
    if isscalar(idx)
        cmap(k, :) = palette(slot(idx), :);                         % fixed colour of this animal
    else
        cmap(k, :) = unknown;                                       % not registered: grey, never a silent reuse
        warning('animalColours:unknownAnimal', ...
            'Animal "%s" is not in the animalColours registry: drawn grey. Add it to the registry.', names{k});
    end
end

if any(startsWith(names, 'PV')) && any(startsWith(names, 'SA'))    % both species in one call
    warning('animalColours:mixedSpecies', ...
        'Pogona and Laudakia animals in one call: they share palette slots, so colours repeat.');
end
end
