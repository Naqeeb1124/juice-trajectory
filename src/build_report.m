function build_report()
root = setup_project();
if system('pdflatex --version') ~= 0
    fprintf('pdflatex not found, report.pdf was not rebuilt\n');
    return
end
here = pwd;
back = onCleanup(@() cd(here));
cd(fullfile(root, 'docs'));
for pass = 1:3
    [status, text] = system('pdflatex -interaction=nonstopmode -halt-on-error report.tex');
    if status ~= 0
        error('report:latex', '%s', text(max(1, end - 1500):end));
    end
end
fprintf('docs/report.pdf rebuilt\n');
end
