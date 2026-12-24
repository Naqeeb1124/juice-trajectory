function q = match_problem(ev, settings)
E = load('ephemeris.mat', 'mu');
n = numel(ev);
q.ev = ev;
q.settings = settings;
q.t_ref = [ev.t];
q.index = cell(1, n);
q.fixed_dir = zeros(3, n);
x = [];
scale = [];
for k = 1:n
    e = ev(k);
    switch e.type
        case 'launch'
            p = hyperbola_asymptotes(e.state, E.mu(4), 2);
            s = [1; 0.1; 0.1; 0.1];
        case 'dsm'
            p = e.state;
            s = [10; 0.05; 0.05; 0.05];
        case 'flyby'
            [vi, vo] = both_asymptotes(e.state, E.mu(e.body));
            q.fixed_dir(:, k) = vo / norm(vo);
            p = [vi; 0; 0];
            s = [0.2; 0.1; 0.1; 0.1; 0.02; 0.02];
        case 'arrival'
            [p, ~] = both_asymptotes(e.state, E.mu(7));
            s = [5; 0.1; 0.1; 0.1];
    end
    q.index{k} = numel(x) + (1:numel(p) + 1);
    x = [x; 0; p];
    scale = [scale; s];
end
q.x0 = x;
q.scale = scale;
q.legs = {};
last = 1;
for k = 2:n
    if ~strcmp(ev(k).type, 'dsm')
        chain = last:k - 1;
        t_left = ev(k - 1).t;
        t_mid = 0.5 * (t_left + ev(k).t);
        q.legs{end + 1} = struct('chain', chain, 'target', k, 't_mid', t_mid);
        last = k;
    end
end
end

function [vi, vo] = both_asymptotes(y, mu)
vo = hyperbola_asymptotes(y, mu, 2);
vi = hyperbola_asymptotes(y, mu, 1);
end
