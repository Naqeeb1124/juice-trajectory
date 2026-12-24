# JUICE from physics alone

This project rebuilds the cruise of ESA's JUICE spacecraft, from launch in 2023 to Jupiter in 2031, from physics and published mission constraints. It designs the trajectory in MATLAB and then flies it in Simulink with navigation errors and correction manoeuvres.

The spacecraft ephemeris is never an input to the design or the flight. Only the `validation` folder reads it, and a test fails if any other file does.

The full derivations, results and limits are in [docs/report.pdf](docs/report.pdf).

![Trajectory](results/figures/trajectory.png)

## Results

RESULTS_TABLE

## What was derived, assumed and only used for checking

**Derived and written here**

- Multi-revolution Lambert solver with a fixed revolution count and branch
- Flyby geometry and the combined Moon and Earth flyby
- Search over dates, revolutions, branches and planet sequences
- N-body equations of motion, state transition matrix and integrator
- Two-sided multiple shooting with exact derivatives
- Primer vector and finite burns
- Tracking model, square-root filter and guidance
- Interval arithmetic and the certified search

**Taken from data or papers**

- Planet and Moon positions and masses: JPL DE440
- Launcher limits, minimum altitudes, perihelion limit, engine, mass: ESA papers cited in the report
- Tracking noise, manoeuvre errors and correction slots: ESA navigation papers
- For the FIXED design only: launch day, planned lunar altitude of 750 km and planet sequence

**Assumed**

- Escape declination between -8 and +2 degrees. The centre is published. The width is not.
- Solar pressure from a flat 85 m2 array facing the Sun with coefficient 1.3
- Launch injection error of 1 m/s per axis at perigee
- Signals without light time or media delays, because truth and filter share the same model
- Capture orbit of 14 by 240 Jupiter radii to price the arrival speed

**Only used for checking**

- pykep: Lambert arcs, flybys and totals of the search
- GMAT: n-body arcs with the same force terms
- CasADi with IPOPT: a second optimiser for the final trajectories
- JUICE spacecraft kernel: comparison with the flown trajectory

## Correction to an earlier claim

An earlier version of this repository reported a 2.7 km/s mismatch in the arrival V-infinity at Jupiter. That comparison was wrong. Its reference, 11.28 km/s, was the speed relative to Jupiter two days before arrival, deep in the gravity field. The V-infinity from the hyperbolic energy is 5.749 km/s. Measured against that value, the old model arrived 2.8 km/s too fast.

## Running it

Requirements: MATLAB R2024b with Simulink, Stateflow, MATLAB Coder, Optimization, Global Optimization and Parallel Computing toolboxes, a C compiler, [MICE](https://naif.jpl.nasa.gov/naif/toolkit_MATLAB.html) and CasADi 3.8.

1. Put MICE on the path or set `MICE_ROOT`. Put CasADi on the path.
2. Download these kernels.

| File | Folder | Source |
|---|---|---|
| `naif0012.tls` | `kernels/lsk` | [NAIF](https://naif.jpl.nasa.gov/pub/naif/generic_kernels/lsk/) |
| `pck00011.tpc`, `gm_de440.tpc` | `kernels/pck` | [NAIF](https://naif.jpl.nasa.gov/pub/naif/generic_kernels/pck/) |
| `de440.bsp` | `kernels/spk` | [NAIF](https://naif.jpl.nasa.gov/pub/naif/generic_kernels/spk/planets/) |
| newest `juice_orbc_*.bsp` | `validation/kernels` | [ESA](https://spiftp.esac.esa.int/data/SPICE/JUICE/kernels/spk/) |

3. Run everything, or name the stages you want:

```matlab
run_all
run_all({'stage1', 'tests'})
```

## Layout

| Folder | Contents |
|---|---|
| `src/lambert`, `src/flyby`, `src/ephemeris`, `src/dynamics` | basic mechanics |
| `src/design` | search over dates and sequences |
| `src/shooting`, `src/optimal` | n-body optimisation, primer vector, finite burns |
| `src/certified` | interval arithmetic and the certified search |
| `simulink` | flight model, its builder, guidance, navigation, Monte Carlo, replay |
| `validation` | the only code that reads the spacecraft kernel |
| `tests` | unit tests |
| `results` | reference trajectories, figures, tables, replay video |

## Licence

MIT. See [LICENSE](LICENSE).
