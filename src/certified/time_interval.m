function T = time_interval(x, lambda, N)
p = enclosure(3.141592653589793, 3.1415926535897936);
u = 1 - square(x);
y = sqrt(1 - square(lambda) .* u);
w = sqrt(u);
s = w .* (y - lambda .* x);
c = x .* y + lambda .* u;
psi = 2 * atan(s ./ (1 + c));
T = ((psi + enclosure(N) .* p) ./ w - x + lambda .* y) ./ u;
end
