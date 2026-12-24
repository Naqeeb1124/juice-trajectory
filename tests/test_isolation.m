function tests = test_isolation()
tests = functiontests(localfunctions);
end

function test_only_validation_reads_the_spacecraft_ephemeris(t)
root = fileparts(fileparts(mfilename('fullpath')));
files = dir(fullfile(root, '**', '*.m'));
words = {['juice' '_orb'], ['juice' '_cog'], ['juice' '_*'], ['juice' '_crema'], ['''-' '28'''], ['.o' 'em']};
for k = 1:numel(files)
    folder = files(k).folder;
    if contains(folder, [filesep 'validation']) || contains(folder, [filesep 'build'])
        continue
    end
    text = fileread(fullfile(folder, files(k).name));
    for w = 1:numel(words)
        verifyFalse(t, contains(text, words{w}, 'IgnoreCase', true), sprintf('%s contains %s', files(k).name, words{w}));
    end
end
end

function test_design_kernels_hold_no_spacecraft(t)
setup_project();
load_kernels();
count = cspice_ktotal('SPK');
verifyEqual(t, count, 1);
file = cspice_kdata(1, 'SPK');
verifyTrue(t, contains(file, 'de440'));
ids = cspice_spkobj(file, 100);
verifyFalse(t, any(ids < 0));
end
