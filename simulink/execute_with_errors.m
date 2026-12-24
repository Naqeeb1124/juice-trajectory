function dv = execute_with_errors(command, random, scale, execution)
s = norm(command);
[along, across] = execution_sigmas(s, execution);
u = command / max(s, 1e-15);
e = random(1:3);
dv = command + scale * (along * dot(e, u) * u + across * (e - dot(e, u) * u));
end
