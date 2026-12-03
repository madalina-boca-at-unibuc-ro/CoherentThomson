# CoherentThomson

Simulates coherent (nonlinear) Thomson scattering of an intense laser pulse off a relativistic electron beam.

Given a config-driven laser pulse (plane wave or Laguerre-Gauss mode, along a configurable direction) and a detector
screen (rectangular, circular, or spherical), the solver generates an electron beam, integrates each electron's
relativistic trajectory in the laser field, and coherently sums the radiated field (as the antisymmetric Faraday
bivector, per frequency/screen point) across the whole beam, in parallel over electrons. Output is exported as
`.dat` files plus a `run_log.txt` into a per-run folder `~/<output_folder>/YYYYMMDD_HHMMSS/`, alongside Python
scripts for plotting the laser field, electron trajectories, detector geometry, and the resulting radiation.

## Build

Out-of-source build via CMake (>= 3.21), C++20:

```
cmake -B build/ && cmake --build build/
cmake --preset release && cmake --build --preset release   # same, via preset
```

The build is always `Release` (`-O3 -march=native`): `CMakeLists.txt` overrides any other `CMAKE_BUILD_TYPE`.
To build another type, use the `debug` preset (its own `build-debug/` folder) or pass
`-DCOHERENT_THOMSON_ALLOW_NON_RELEASE=ON`; the option stays cached until you pass `=OFF`. A non-Release binary goes
to `bin/<type>/`, so it never replaces the Release one. Because of `-march=native`, build on the machine that runs
the binary.

The binary lands at `bin/coherent_thomson_solver` and requires a config file argument:

```
./bin/coherent_thomson_solver config/config.cfg
```

Or configure, build, and run in one step:

```
python3 py_scripts/compile_and_run.py [config_file]
```

### Reproducibility

Each build records the git commit it was built from, whether there were uncommitted changes (untracked files
included), the compiler, flags and host. Every run writes these to the `Build` section of its `run_log.txt`. If the
build had uncommitted changes, the run folder also gets `source.patch`: check out the recorded commit and
`git apply source.patch` to recover the exact sources. For publication runs, commit, rebuild, and set
`require_clean_build true` in the config so that a build from uncommitted changes refuses to run.

## Visualizing output

Every script plots the most recent run by default; an optional trailing argument selects a run folder instead.
PNGs are written to `<run>/png_folder/<module>/`.

```
python3 py_scripts/laser/plot_field.py
python3 py_scripts/laser/plot_heatmap_z0.py        # only if plot_field_heatmap=true
python3 py_scripts/detector/plot_stereographic.py
python3 py_scripts/detector/plot_scatter.py        # only if plot_detector_scatter=true
python3 py_scripts/particle/plot_trajectory.py
python3 py_scripts/particle/plot_beam_scatter.py   # only if plot_beam_scatter=true
python3 py_scripts/particle/plot_beam_density_z.py # analytic z-density; + histogram if plot_beam_scatter=true
python3 py_scripts/radiation/plot_field.py <long|short|boundary|total> <mu> <nu> [--incident] [run_folder]
python3 py_scripts/radiation/plot_field.py helicity <plus|minus> [run_folder] [--incident] [--local-basis]
          # helicity components E_+- = (E_x -+ iE_y)/sqrt(2) of the total field (spec 13)
python3 py_scripts/radiation/plot_all_components.py [--incident]
python3 py_scripts/radiation/plot_field_carrier_removed.py [<long|short|boundary|total> [<mu> <nu>] | <plus|minus>] [run_folder] [--local-basis]
          # the field times e^{-ik_N(R-Z)} (spherical carrier removed); every component and both helicities by
          # default, or one range, one component or one helicity; flat detectors only
          # (theory/specs/04_radial_phase_removal.md)
python3 py_scripts/radiation/plot_point_spectrum.py <long|short|boundary|total> <mu> <nu>   # dense_frequency_spectrum=true
python3 py_scripts/radiation/plot_point_spectrum_all.py            # every range/component + |F| overviews
python3 py_scripts/radiation/plot_point_spectrum_observables.py    # local spin/energy densities and fluxes vs omega
python3 py_scripts/radiation/plot_spectrum_map.py [run_folder] [--range R]   # dense spectrum on a screen line: (theta, omega) maps
python3 py_scripts/radiation/plot_spherical_components.py <long|short|boundary> <E|B> <r|theta|phi>  # spherical detector
python3 py_scripts/radiation/plot_observables.py [--incident] [run_folder]   # angular momentum / energy observables
```

`--incident` plots the incident laser's analytic field (`incident_field.dat`, rectangular/circular detectors only)
instead of the scattered field. Plotting conventions: [py_scripts/PLOTTING_NOTES.md](py_scripts/PLOTTING_NOTES.md).

## Configuration

Configs are flat `key value [unit]` text files covering detector geometry and direction, laser
frequency/envelope/polarization/mode, beam particle count/geometry, initial momentum distribution, radiation
formula and spectrum settings, and thread count. Provided configs:

- `config/reference/`: one reference config per beam situation (2D random, 2D lattice, 3D random with Gaussian
  ends, the same modulated, uniform and modulated lattice stacks, a one-point dense spectrum and a dense spectrum
  on a screen line), all on the same laser and screen. Don't edit them for a run: copy one to `config/work/` (ignored by git). Index and costs:
  `config/reference/README.md`.
- `config/config.cfg`: the default working config (a copy of `reference/random_2d.cfg`); the plotting scripts read
  `output_folder` from it.
- `config/config_cross_check.cfg`: parameter-matched to the independent Python reference implementation.

Configs of past production runs are kept with the results that used them (e.g. `reports/2026-10-29_progress/configs/`).

`output_folder` is taken relative to `$HOME`, so the same config works on every machine the repo is checked out on.

## Development

See [AGENTS.md](AGENTS.md) (imported by CLAUDE.md) for the architecture map, module/namespace layout, and known physics gaps, and
[theory/](theory/) for the formulas and implementation notes.

Run `clang-format -i` on touched files before committing (Google style, 120 cols, 2-space indent, see
`.clang-format`). There is no test suite yet.

## License

[MIT](LICENSE)
