function [r, v] = ephemeris(t, body)
E = coder.load('ephemeris.mat');
switch body
    case 1
        [r, v] = chebyshev_eval(E.Sun.t0, E.Sun.h, E.Sun.coef, t);
    case 2
        [r, v] = chebyshev_eval(E.Mercury.t0, E.Mercury.h, E.Mercury.coef, t);
    case 3
        [r, v] = chebyshev_eval(E.Venus.t0, E.Venus.h, E.Venus.coef, t);
    case 4
        [r, v] = chebyshev_eval(E.Earth.t0, E.Earth.h, E.Earth.coef, t);
    case 5
        [r, v] = chebyshev_eval(E.Earth.t0, E.Earth.h, E.Earth.coef, t);
        [rm, vm] = chebyshev_eval(E.Moon.t0, E.Moon.h, E.Moon.coef, t);
        r = r + rm;
        v = v + vm;
    case 6
        [r, v] = chebyshev_eval(E.Mars.t0, E.Mars.h, E.Mars.coef, t);
    case 7
        [r, v] = chebyshev_eval(E.Jupiter.t0, E.Jupiter.h, E.Jupiter.coef, t);
    case 8
        [r, v] = chebyshev_eval(E.Saturn.t0, E.Saturn.h, E.Saturn.coef, t);
    case 9
        [r, v] = chebyshev_eval(E.Uranus.t0, E.Uranus.h, E.Uranus.coef, t);
    otherwise
        [r, v] = chebyshev_eval(E.Neptune.t0, E.Neptune.h, E.Neptune.coef, t);
end
end
