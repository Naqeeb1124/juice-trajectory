# JUICE from physics alone

This project rebuilds the cruise of ESA's JUICE spacecraft, from launch in 2023 to Jupiter in 2031, from physics and published mission constraints. It designs the trajectory in MATLAB and then flies it in Simulink with navigation errors and correction manoeuvres.

The spacecraft ephemeris is never an input to the design or the flight. Only the `validation` folder reads it, and a test fails if any other file does.

The full derivations, results and limits are in [docs/report.pdf](docs/report.pdf).

![Trajectory](results/figures/trajectory.png)

## Results

| | FREE: physics and constraints | FIXED: ESA launch day and lunar altitude | Flown |
|---|---|---|---|
| Launch | 21 Aug 2023 | 14 Apr 2023 (given) | 14 Apr 2023 |
| Main burns | 103 and 63 m/s | 218 m/s on 18 Nov 2023 | 197 and 10.5 m/s in Nov 2023 |
| Moon | 19 Aug 2024 12:08 | 19 Aug 2024 20:53 | 19 Aug 2024 21:15 |
| Earth | 20 Aug 2024, 4341 km | 20 Aug 2024, 5905 km | 20 Aug 2024, 6832 km |
| Venus | 31 Aug 2025, 5102 km | 31 Aug 2025, 5106 km | 31 Aug 2025, 5088 km |
| Earth | 29 Sep 2026, 8628 km | 29 Sep 2026, 8627 km | 28 Sep 2026, 8639 km |
| Earth | 18 Jan 2029, 4703 km | 19 Jan 2029, 4732 km | 17 Jan 2029, 4633 km |
| Jupiter | 7 Aug 2031, 5.72 km/s | 19 Aug 2031, 5.71 km/s | 21 Jul 2031, 5.75 km/s |

- In the search, the two best launch dates are 15 August and 7 April 2023. ESA planned 11 August as backup and 5 April as baseline.
- In 120 random flights with all errors, every flight reaches Jupiter. Corrections cost 29.8 m/s on average and 56.4 m/s at 99 percent.
- At every flyby the 99 percent altitude spread is inside ESA's published radial accuracy: 7.2 km at the Moon against 8.1 km. The time of closest approach varies much more than in ESA's analysis.
- Without corrections, a launch error of 1 m/s per axis misses the Moon by 287,000 km and Jupiter by 630 million km.
- An interval search proves that no route in a stated box of dates improves on the best patched-conic solution by more than 0.13 m/s.

- The largest altitude difference is at the Earth in August 2024, one day after the Moon: FIXED passes 927 km lower than JUICE did. The cause is not isolated.
- The FIXED design reaches Jupiter four weeks after JUICE. ESA chose 21 July 2031 for the tour of the moons, which is not in my objective. With that arrival date the design costs 7 m/s more, and every flyby falls within 1.3 hours of the flown one.

A replay of one flight is in [results/juice_flight_replay.mp4](results/juice_flight_replay.mp4). `fly_live` flies the model with a live 3D view.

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
- Tracking noise, manoeuvre errors, correction slots and flyby accuracy limits: ESA navigation papers
- For the FIXED design only: launch day, planned lunar altitude of 750 km and planet sequence

**Assumed**

- Escape declination between -8 and +2 degrees. The centre is published. The width is not.
- Solar pressure from a flat 85 m2 array facing the Sun with coefficient 1.3
- Launch injection error of 1 m/s per axis at perigee
- Corrections smaller than 5 mm/s are skipped
- Signals without light time or media delays, because truth and filter share the same model
- Guidance may move an aim point by at most 20 percent of the published accuracy at the Moon and 40 percent elsewhere
- Capture orbit of 14 by 240 Jupiter radii to price the arrival speed

**Only used for checking**

- pykep: Lambert arcs, flybys and totals of the search
- GMAT: n-body arcs with the same force terms
- TudatPy: n-body arcs, the tracking model and the navigation filter
- CasADi with IPOPT: a second optimiser for the final trajectories
- JUICE spacecraft kernel: comparison of the designs and the Simulink flights with the flown trajectory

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

3. Run everything, or name the stages you want. The report stage needs `pdflatex` for the PDF.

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
| `results` | reference trajectories, all local optima, all random flights, figures, replay video |

## Licence

MIT. See [LICENSE](LICENSE).
