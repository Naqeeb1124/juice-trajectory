# JUICE trajectory reconstruction

Reconstruction of the interplanetary cruise of ESA's JUICE (Jupiter Icy Moons Explorer) with a reduced-order model: Lambert arcs joined by deep-space maneuvers (MGA-1DSM), anchored to the spacecraft's SPICE ephemeris and fitted with `fmincon`.

![Reconstructed JUICE trajectory](docs/trajectory.png)

The full write-up, with every derivation, is in [`docs/juice_reconstruction_report.pdf`](docs/juice_reconstruction_report.pdf).

## What it does

**Phase A, truth extraction (`matlab/phaseA.m`).** Loads the JUICE spacecraft SPK and planetary kernels through MICE, checks the SPK coverage window, and extracts the encounter epochs and the heliocentric states around each one. Sampling times are clamped to the coverage window, which removes the `SPKINSUFFDATA` failures that appear when a state is requested just outside it.

**Phase B, reconstruction (`matlab/phaseB.m`).** Models the cruise as five legs:

| Event | Body | UTC epoch |
|---|---|---|
| Launch | Earth | 2023-04-14 12:45:00 |
| Lunar-Earth gravity assist | Earth | 2024-08-20 21:56:12 |
| Venus gravity assist | Venus | 2025-08-31 05:28:49 |
| Earth gravity assist 2 | Earth | 2026-09-28 11:44:55 |
| Earth gravity assist 3 | Earth | 2029-01-17 18:34:08 |
| Arrival | Jupiter barycenter | 2031-07-21 06:30:37 |

Each leg is two heliocentric Lambert arcs separated by one deep-space maneuver at time fraction `alpha_i` of the leg. The maneuver position is taken from the SPICE ephemeris, so the model error is confined to timing and velocity discontinuities. The five fractions are found with `fmincon` (SQP), minimising the maneuver impulses plus the weighted mismatch in arrival excess velocity.

Parts of the implementation that mattered:

- **Lambert solver.** Universal variables with Stumpff functions. The time-of-flight root is bracketed first and then passed to `fzero`, and invalid geometry returns a failure flag instead of `NaN`.
- **Short way or long way.** Both branches are solved and the one that better matches the reference velocity is kept. A sign test on the cross product only works for near-planar transfers.
- **Guard against corner solutions.** A maneuver closer than 20 days to either end of its leg is rejected, which stops the optimizer from pushing `alpha` to a bound and producing 20 to 30 km/s excess velocities.
- **Flyby check.** For each gravity assist the turning angle between inbound and outbound excess velocity gives the periapsis radius the hyperbola needs, and from it the required flyby altitude.

## Results

Flyby feasibility of the reconstructed trajectory (Table 2 of the report):

| Flyby | V∞ in (km/s) | V∞ out (km/s) | Magnitude mismatch (km/s) | Turning angle (deg) | Required altitude (km) |
|---|---|---|---|---|---|
| Lunar-Earth | 3.805 | 3.312 | 0.493 | 80.24 | 10,996 |
| Venus | 7.135 | 7.117 | 0.018 | 42.79 | 5,088 |
| Earth 2 | 10.919 | 10.912 | 0.008 | 21.00 | 8,633 |
| Earth 3 | 10.887 | 10.968 | 0.080 | 26.53 | 4,831 |

Arrival at Jupiter: V∞ = 8.573 km/s, which is 2.705 km/s away from the reference. One maneuver on the long Earth-to-Jupiter leg is not enough to match the arrival; see "Limitations" below.

## Repository layout

| Path | Contents |
|---|---|
| `matlab/phaseA.m` | Truth extraction from the JUICE SPK |
| `matlab/phaseB.m` | MGA-1DSM reconstruction, optimization, flyby check, plots |
| `matlab/main_juice_esa_truth_final.m` | Plots the reference trajectory straight from the SPK |
| `matlab/main_juice_animation.m` | Animation of the cruise with the planets |
| `matlab/main_juice.m`, `juice_objective.m`, `solve_lambert.m`, `plot_trajectory.m` | Earlier, simpler model: an Earth-Venus-Earth-Earth-Jupiter multiple-gravity-assist search with powered flybys and no deep-space maneuvers |
| `python/tisserand_evemej.py` | Tisserand-graph estimate of an Earth-Venus-Earth-Mars-Earth-Jupiter sequence with circular, coplanar planets |
| `docs/` | Report (PDF) and the trajectory figure |

## Running it

Requirements: MATLAB with the Optimization Toolbox, and [MICE](https://naif.jpl.nasa.gov/naif/toolkit_MATLAB.html) (the MATLAB interface to the SPICE toolkit) on the MATLAB path.

Kernels are not included. Download them into a `kernels/` folder at the root of this repository, sorted into `lsk/`, `pck/` and `spk/` subfolders. To keep them elsewhere, change `root_path` (or `kernel_path`) at the top of each script.

| Kernel | Source |
|---|---|
| `naif0012.tls`, `pck00011.tpc`, `gm_de431.tpc`, `de432s.bsp` | [NAIF generic kernels](https://naif.jpl.nasa.gov/pub/naif/generic_kernels/) |
| `juice_orbc_000100_230414_310721_v01.bsp` | [ESA SPICE Service, JUICE kernels](https://spiftp.esac.esa.int/data/SPICE/JUICE/kernels/spk/) |
| `de440.bsp`, `pck00010.tpc`, `jup365.bsp` (only for `main_juice.m`) | NAIF generic kernels |

Then run `phaseA` followed by `phaseB` in MATLAB. The Python script needs only the standard library: `python python/tisserand_evemej.py`.

## Limitations

- The Jupiter arrival mismatch is large (2.7 km/s). One maneuver on the long Earth-to-Jupiter leg is not enough.
- The Lambert solver handles single-revolution transfers only.
- Flybys are patched conics. The Lunar-Earth gravity assist is treated as one Earth flyby.

## Roadmap

- [ ] Two deep-space maneuvers on the Earth-to-Jupiter leg
- [ ] Let the maneuver position move within a small bound instead of pinning it to the ephemeris
- [ ] Multi-revolution Lambert solver
- [ ] Constrain outbound excess velocity at every flyby inside the optimization, not only in the check afterwards
- [ ] Python port with SpiceyPy, so the pipeline runs without MATLAB
- [ ] Compare the fitted maneuvers with the published mission design

## Context

Individual project, Aerospace Engineering, Zewail City of Science and Technology (January 2026). More of my work: [portfolio](https://naqeeb1124.github.io/abdelrahman-portfolio/).
