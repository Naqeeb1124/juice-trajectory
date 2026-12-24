function found = multistart_design(p, count)
[Z, lb, ub] = make_starts(p, count);
found = {};
if isempty(Z)
    return
end
m = mga_functions(p);
opts = optimoptions('fmincon', 'Algorithm', 'sqp', 'Display', 'off', 'MaxIterations', 150, ...
    'MaxFunctionEvaluations', 3e4, 'StepTolerance', 1e-9, 'ConstraintTolerance', 1e-6, ...
    'OptimalityTolerance', 1e-6, 'FiniteDifferenceType', 'central', 'FiniteDifferenceStepSize', 1e-6);
problem = createOptimProblem('fmincon', 'x0', Z(:, 1), 'objective', m.objective, 'nonlcon', m.constraints, ...
    'lb', lb, 'ub', ub, 'options', opts);
ms = MultiStart('Display', 'off', 'UseParallel', false, 'FunctionTolerance', 1e-5, 'XTolerance', 1e-4);
warning('off', 'all');
[~, ~, ~, ~, solutions] = run(ms, problem, CustomStartPointSet(Z.'));
for k = 1:numel(solutions)
    if solutions(k).Exitflag <= 0
        continue
    end
    s = mga_solution(solutions(k).X, p);
    [c, ceq] = m.constraints(solutions(k).X);
    s.violation = max([0; c(:); abs(ceq(:))]);
    s.z = solutions(k).X;
    s.p = p;
    s.objective = solutions(k).Fval;
    s.hits = numel(solutions(k).X0);
    if s.violation < 1e-5
        found{end + 1} = s;
    end
end
end
