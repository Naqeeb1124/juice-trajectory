function flight_gates(mode)
root = setup_project();
load_kernels();
flight = make_flight_plan();
s = default_flight_settings();
rng(11);
switch mode
    case 'reread'
        for m = {'nominal', 'open', 'closed'}
            S = load(fullfile(root, 'build', ['flight_' m{1} '.mat']));
            q = summarise_flight(struct('six_hour_record', S.r.record, 'flyby_record', S.r.flyby, 'manoeuvre_record', S.r.burns), flight);
            q.wall_time = S.r.wall_time;
            q.settings = S.r.settings;
            fprintf('sizes %s %s %s last time %.1f of %.1f days\n', mat2str(size(q.record)), mat2str(size(q.flyby)), mat2str(size(q.burns)), q.record(end, 1) / 86400, flight.stop_time / 86400);
            print_flight(m{1}, q);
            if strcmp(m{1}, 'nominal')
                compare_arcs(q, flight);
            end
        end
        return
    case 'nominal'
        r = run_flight(s);
        print_flight('errors off', r);
        compare_arcs(r, flight);
    case 'open'
        s.closed_loop = 0;
        s.injection_error = [zeros(3, 1); flight.injection_sigma(2) * randn(3, 1)];
        r = run_flight(s);
        print_flight('open loop with injection error', r);
    case 'closed'
        s.errors = 1;
        s.srp_error = flight.srp_sigma * randn;
        s.injection_error = [flight.injection_sigma(1) * randn(3, 1); flight.injection_sigma(2) * randn(3, 1)];
        r = run_flight(s);
        print_flight('closed loop with all errors', r);
end
fresh = abs(flight.epoch + r.record(:, 1) - r.record(:, 20)) < 1;
d = vecnorm(r.record(fresh, 10:12) - r.record(fresh, 2:4), 2, 2);
fprintf('  navigation error when tracked: median %.3f km, 95 percent %.3f km, within 3 sigma %.1f percent\n', median(d), prctile(d, 95), 100 * mean(d < 3 * r.record(fresh, 22)));
save(fullfile(root, 'build', ['flight_' mode '.mat']), 'r');
end

function compare_arcs(r, flight)
t = flight.epoch + r.record(:, 1);
edges = [flight.epoch + 86400, flight.slot_time, flight.epoch + flight.stop_time];
for k = 1:numel(edges) - 1
    inside = find(t > edges(k) + 2 * 3600 & t < edges(k + 1) - 600);
    if numel(inside) < 2
        continue
    end
    a = inside(1);
    b = inside(end);
    y = r.record(a, 2:7).';
    [~, z] = propagate_nbody_mex(t(a), y, t(b), 1, flight.force_options, 1e-13, 1e-7, 0);
    fprintf('  arc %2d %6.1f days difference from MATLAB propagator %.4f km\n', k, (t(b) - t(a)) / 86400, norm(z(1:3) - r.record(b, 2:4).'));
end
end
