# hyb_env_model
Hybrid GSF+PN waveform model based on Honet+2025 plus environmental effects

Work in progress, not public. Current stage: vacuum model (quasicircular inspiral into a spinning
black hole) with SF+PN hybrids of the fluxes, binding energy and mode amplitudes, plus an ODE
evolution to the ISCO. The environmental extension is still to do.

Needs Mathematica and `wolframscript`. Regenerating the grids also needs BHPToolkit
(`KerrGeodesics`, `Teukolsky`); the PN notebooks read `~/repos/PNpedia`.

## Contents
- `Mathematica/Fluxes/` - flux grid (`FluxesGrid.nb`, `data/`), interpolation, hybrid fluxes.
- `Mathematica/Modes/` - mode-amplitude grids (`ModesGrid.nb`, `data/`), interpolation, hybrid modes.
- `Mathematica/BindingEnergy/` - geodesic and hybrid binding energy.
- `Mathematica/Hybrids.wl` - generated package with all hybrids (`Mathematica/tools/make_Hybrids_wl.wls`).
- `Mathematica/HybridsDemo.nb` - start here: loads `Hybrids.wl`, forcing functions, ODE solve, h22(t).
- `Mathematica/FullNotebook/` - single all-in-one notebook (lmax=5 flux grid).
- `Mathematica/tuorials/` - Chebyshev and spheroidal-to-spherical tutorials.
- `Mathematica/benchmarks.md`, `findings.md` - timings, and derivation/convention notes.
- `biblio/` - papers and TeX sources (Honet+2025 is the main reference).
