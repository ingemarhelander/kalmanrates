function settings = lineSearchSettings(which, configFile)
% lineSearchSettings - Inställningarna som jämförs i utvärderingen (#97).
%
% Alla polynomsökningar använder Newton (ls_maxMethod newton). 'bas' är
% ls_- och ext_-raderna i kalmanOptimizeMain.config. Övriga ändrar en
% parameter i taget från bas. Sist kommer backtracking (line_search.m).
%
% In:   which       (valfri) 'all' (standard), 'quick' (8 inställningar),
%                   eller en cellarray med namn ur 'all'
%       configFile  (valfri) config att utgå från, standard
%                   scripts/kalmanOptimizeMain.config
% Ut:   settings    struct-array med
%                     name       t.ex. 'bas', 'c = 0.05', 'backtracking'
%                     parameter  ändrad parameter ('' för bas/backtracking)
%                     value      dess värde (text)
%                     method     'polynomial' eller 'backtracking'
%                     lsOpts     opts till line_search_main
%                     extOpts    utökningens opts ([] = av), som
%                                select_extension_opts i kalmanOptimizeMain

    if nargin < 1 || isempty(which)
        which = 'all';
    end
    if nargin < 2 || isempty(configFile)
        evalDir = fileparts(mfilename('fullpath'));
        configFile = fullfile(fileparts(evalDir), 'kalmanOptimizeMain.config');
    end
    config = readConfig(configFile);

    [baseLs, baseExtConfig] = base_options(config);

    % Parameter, värden. 'ext:' = rad ext_<namn> i config.
    variations = {
        'nGrid',          {50, 200, 5000}
        'h',              {1e-2, 1e-5}
        'c',              {0.001, 0.05, 0.2}
        'dMin',           {1e-10, 1e-6, 1e-4}
        'maxEvals',       {10, 25, 100}
        'minEvals',       {3, 6}
        'alphaMin',       {1e-14, 1e-6}
        'shrinkAlphaMax', {0}
        'deltaF',         {1, 10, 1000, 1e4}
        'initialPoints',  {1, [1 1/2], [1 1/2 1/4], [1 3/4 1/2 1/4 1/8]}
        'maxLineSearch',  {3, 10}
        'ext:enable',     {0}
        'ext:dS',         {0.25, 1}
        'ext:startAlpha', {0.9, 0.99}
        'ext:maxEvals',   {5}
    };

    settings = make_setting('bas', '', '', 'polynomial', baseLs, baseExtConfig);
    for i = 1:size(variations, 1)
        param = variations{i, 1};
        for j = 1:numel(variations{i, 2})
            value = variations{i, 2}{j};
            ls = baseLs;
            ext = baseExtConfig;
            if startsWith(param, 'ext:')
                key = param(5:end);
                if isfield(ext, key) && isequal(ext.(key), value)
                    continue                 % samma som bas
                end
                ext.(key) = value;
            else
                if isfield(ls, param) && isequal(ls.(param), value)
                    continue
                end
                ls.(param) = value;
            end
            name = sprintf('%s = %s', strrep(param, 'ext:', 'ext_'), value_text(value));
            settings(end+1) = make_setting(name, param, value_text(value), ...
                                           'polynomial', ls, ext); %#ok<AGROW>
        end
    end
    settings(end+1) = make_setting('backtracking', '', '', 'backtracking', struct(), baseExtConfig);

    if ischar(which) || isstring(which)
        switch lower(char(which))
            case 'all'
                return
            case 'quick'
                which = {'bas', 'c = 0.05', 'deltaF = 10', 'deltaF = 1000', ...
                         'initialPoints = [1 0.5]', 'maxEvals = 25', ...
                         'ext_enable = 0', 'backtracking'};
            otherwise
                error('lineSearchSettings:UnknownSet', 'Okänt urval: %s (all eller quick).', which);
        end
    end
    names = {settings.name};
    missing = setdiff(which, names);
    if ~isempty(missing)
        error('lineSearchSettings:UnknownSetting', 'Okänd inställning: %s', strjoin(missing, ', '));
    end
    settings = settings(ismember(names, which));
end

function [ls, ext] = base_options(config)
% ls_-raderna utan prefix (som select_line_search), men tyst och Newton.
    ls = struct();
    keys = fieldnames(config);
    for i = 1:numel(keys)
        if startsWith(keys{i}, 'ls_')
            ls.(keys{i}(4:end)) = config.(keys{i});
        end
    end
    ls.maxMethod = 'newton';
    ls.verbose = 0;
    ls.showDegree = 0;
    ls.saveFits = 0;
    if ~isfield(ls, 'deltaF'), ls.deltaF = 100; end
    if ~isfield(ls, 'initialPoints'), ls.initialPoints = [1 3/4 1/2 1/4]; end
    if ischar(ls.initialPoints)
        ls.initialPoints = sscanf(ls.initialPoints, '%f')';
    end

    % ext_-raderna som de står i config (enable med)
    ext = struct('enable', 1);
    for i = 1:numel(keys)
        if startsWith(keys{i}, 'ext_')
            ext.(keys{i}(5:end)) = config.(keys{i});
        end
    end
end

function s = make_setting(name, parameter, value, method, lsOpts, extConfig)
    s = struct('name', name, 'parameter', parameter, 'value', value, ...
               'method', method, 'lsOpts', lsOpts, ...
               'extOpts', {extension_opts(extConfig)});
end

function extOpts = extension_opts(ext)
% Samma som select_extension_opts i kalmanOptimizeMain.m, men från
% ext_-raderna utan prefix. Utskrifter av.
    if isfield(ext, 'enable') && ext.enable == 0
        extOpts = [];
        return
    end
    extOpts = rmfield(ext, intersect(fieldnames(ext), {'enable'}));
    extOpts.pole = 1/0.99;
    margin = 1e-5;
    if isfield(extOpts, 'limitMargin')
        margin = extOpts.limitMargin;
        extOpts = rmfield(extOpts, 'limitMargin');
    end
    extOpts.alphaLimit = extOpts.pole - margin;
    extOpts.verbose = false;
end

function t = value_text(value)
    if ischar(value)
        t = value;
    elseif isscalar(value)
        t = num2str(value);
    else
        t = mat2str(value, 4);
    end
end
