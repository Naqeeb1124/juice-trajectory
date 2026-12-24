function root = setup_project()
root = fileparts(mfilename('fullpath'));
folders = {'src','src/ephemeris','src/lambert','src/flyby','src/design','src/dynamics', 'src/shooting','src/optimal', 'src/certified','simulink','tests'};
for k = 1:numel(folders)
    p = fullfile(root, folders{k});
    if isfolder(p)
        addpath(p);
    end
end
addpath(root);
for folder = {'build', fullfile('results', 'figures')}
    if ~isfolder(fullfile(root, folder{1}))
        mkdir(fullfile(root, folder{1}));
    end
end
addpath(fullfile(root, 'build'));
tools = fullfile(getenv('USERPROFILE'), 'tools', 'casadi-3.8.2');
if isfolder(tools)
    addpath(tools);
end
if exist('cspice_furnsh', 'file') == 0
    candidates = {getenv('MICE_ROOT'), fullfile(getenv('USERPROFILE'), 'tools', 'mice')};
    for k = 1:numel(candidates)
        if ~isempty(candidates{k}) && isfolder(fullfile(candidates{k}, 'src', 'mice'))
            addpath(fullfile(candidates{k}, 'src', 'mice'), fullfile(candidates{k}, 'lib'));
            break
        end
    end
end
if exist('cspice_furnsh', 'file') == 0
    error('setup:mice', 'MICE not found. Set MICE_ROOT to the MICE folder.');
end
end
