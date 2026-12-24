function load_kernels()
root = fileparts(fileparts(fileparts(mfilename('fullpath'))));
k = fullfile(root, 'kernels');
cspice_kclear;
cspice_furnsh(fullfile(k, 'lsk', 'naif0012.tls'));
cspice_furnsh(fullfile(k, 'pck', 'pck00011.tpc'));
cspice_furnsh(fullfile(k, 'pck', 'gm_de440.tpc'));
cspice_furnsh(fullfile(k, 'spk', 'de440.bsp'));
end
