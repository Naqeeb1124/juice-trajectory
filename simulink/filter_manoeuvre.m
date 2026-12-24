function [x, S] = filter_manoeuvre(x, S, dv, sigma_along, sigma_across, sigma_position)
x(4:6) = x(4:6) + dv;
x(8:10) = 0;
S(8:10, :) = 0;
u = dv / max(norm(dv), 1e-15);
L = sigma_across * eye(3) + (sigma_along - sigma_across) * (u * u.');
P = [S(4:6, :) L];
A = [S zeros(10, 6)];
A(4:6, 1:13) = P;
A(1:3, 14:16) = sigma_position * eye(3);
A(8:10, 11:13) = L;
[~, R] = qr(A.', 0);
S = R(1:10, 1:10).';
end
