function run_all(stages)
if nargin < 1
    stages = {'prepare', 'stage1', 'stage2', 'stage3', 'stage4', 'flight', 'certified', 'validation', 'figures', 'report', 'tests'};
end
root = setup_project();
load_kernels();
for k = 1:numel(stages)
    fprintf('\n%s\n', stages{k});
    clock = tic;
    switch stages{k}
        case 'prepare'
            build_ephemeris_file();
            build_mex({'ephemeris', 'lambert_solve', 'match_next_leg', 'mga_evaluate', 'lunar_earth_assist', 'propagate_nbody', 'nbody_acceleration'});
        case 'stage1'
            stage1_known_dates();
        case 'stage2'
            run_backbone_search();
            run_design_search(100, 'design_joi_main.mat', 1, {'EVEEJ'});
            run_design_search(40, 'design_joi_others.mat', 1, {'EVVEJ', 'EVEVEJ', 'EVVEEJ', 'EVEEEJ'});
            run_design_search(50, 'design_cruise.mat', 0, {'EVEEJ', 'EVEVEJ', 'EVVEEJ'});
            search_other_legs(4, 24);
        case 'stage3'
            run_nbody_design('night');
            run_nbody_design('day');
            run_nbody_design('fixed');
            run_arrival_sweep();
        case 'stage4'
            refine_free_design();
            solve_finite_burns('fixed');
            solve_finite_burns('free');
            confirm_with_casadi('fixed', 0.10, 3e-6);
            confirm_with_casadi('free', 0.07, 1e-5);
            export_reference();
        case 'flight'
            build_mex({'guidance_step', 'navigation_step', 'tracking_step', 'all_bodies'});
            build_flight_model();
            flight_gates('nominal');
            flight_gates('open');
            flight_gates('closed');
            convergence_study();
            monte_carlo(120, 0, 'monte_carlo');
            replay_flight('flight_closed.mat', fullfile(root, 'results', 'juice_flight_replay.mp4'));
        case 'certified'
            run_certified_search(1 / 512);
            scan_box();
        case 'validation'
            addpath(fullfile(root, 'validation'));
            validate_design();
            validate_flight();
            explain_arrival();
            analyse_forces();
            explain_drift();
            plot_validation();
            load_kernels();
        case 'figures'
            make_figures();
        case 'report'
            export_results();
            export_numbers();
            build_report();
        case 'tests'
            r = runtests(fullfile(root, 'tests'));
            disp(table({r.Name}.', [r.Passed].', 'VariableNames', {'test', 'passed'}));
            fprintf('%d of %d tests passed\n', nnz([r.Passed]), numel(r));
    end
    fprintf('%s finished in %.0f s\n', stages{k}, toc(clock));
end
end

function build_ephemeris_file()
if exist('ephemeris_mex', 'file') ~= 3
    build_ephemeris(false);
else
    build_ephemeris(true);
end
end
