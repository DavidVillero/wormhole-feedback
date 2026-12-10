# wormhole-feedback

[![DOI](https://zenodo.org/badge/1454717806.svg)](https://doi.org/10.5281/zenodo.24150493)

Holding an unstable wormhole open with a feedback controller, in the full Einstein equations.

The Ellis–Bronnikov wormhole is an exact solution of general relativity, held open by a phantom (negative-energy) scalar field, and it is unstable: any perturbation grows as e^(λt) with λ ≈ 1.18 (time in light-crossing times of the throat). This repository contains:

- a validated solver for spherically symmetric Einstein–scalar evolution that reproduces the published instability rate (1.185 vs 1.182);
- a system-identified model of how the throat responds to pulses of phantom field;
- feedback controllers that hold the throat open (225 light-crossing times in the longest run), including an observer-based LQG design with a computed robustness margin;
- the delay bound: a controller at distance d from the throat must know the throat's response to better than e^(−λ(2d − 0.5)), about ten times tighter per throat radius;
- a browser version of the solver and controller that runs live: https://davidvillero.github.io/wormhole-feedback/;
- ordinary matter crossing the controlled wormhole: 86% of a throat-sized shell exits the far mouth, and a controller with only a detector at the mouth holds a traveller of mass 0.01 throat radii (lost at 0.0125), the same as one told the mass and arrival time in advance;
- quantum estimates (Piece 3): if the negative energy must come from one ordinary quantum field (Ford–Roman quantum inequality, flat-space form), the resting throat's radius is capped at about 5, 49 or 543 Planck lengths for a sampling time of 0.3, 0.1 or 0.03 crossing times. If the throat is measured quantum-mechanically (continuous measurement with back-action, Doherty–Jacobs, one mode), the ideal wobble is 8.8 Planck lengths RMS and this controller's is 50–74 (median 54) in the full solver at small noise. In full-solver runs at a ladder of radii the controller lost every throat at 56,000 Planck lengths and below and kept every one open for 100 crossing times at 100,000 and above (lost by 135 in longer runs). With its pulses capped at the quantum allowance it held none. The simulated fuel itself is classical throughout; see NOTEBOOK.md, Stage 4b, for what these runs can and cannot show.

Write-ups (Medium series *Playing with Wormholes (Not the Dirt Kind)*): [Part 1, I tried to design a faster-than-light engine. I ended up holding a wormhole open.](https://medium.com/@david.andres.villero/i-tried-to-design-a-faster-than-light-engine-i-ended-up-holding-a-wormhole-open-cfcef3d62eca); [Part 2, I Sent Matter Through a Simulated Wormhole. Did It Collapse?](https://medium.com/@david.andres.villero/i-sent-matter-through-a-simulated-wormhole-did-it-collapse-869d8ab069b9)
Live simulation: https://davidvillero.github.io/wormhole-feedback/ (the same page is `index.html` and `wormhole-control-room.html` here; open either in a browser to run it offline). It has four tabs: holding the wormhole open; sending a traveller through (https://davidvillero.github.io/wormhole-feedback/#traveller); dropping a probe in, a test particle on a geodesic of the computed spacetime, in a view you can turn (https://davidvillero.github.io/wormhole-feedback/#probe); and measuring it the quantum way, where the throat's starting radius in Planck lengths sets the quantum measurement noise and back-action (https://davidvillero.github.io/wormhole-feedback/#quantum)

This is not a faster-than-light result, and not peer reviewed. Limits: spherical symmetry only, ideal sensors and actuators, and the phantom field may not exist in nature. Corrections are very welcome.

## Layout

| Path | What |
|---|---|
| `wormhole_solver.py`, `derive_check.py`, `run_suite.py`, `analyze.py` | Single-field solver, symbolic check against the Einstein tensor, validation suite |
| `control_solver.py` | Two-field solver (phantom + ordinary scalar) with pulse injection that re-solves the constraints |
| `sysid.py`, `sysid_pair.py` | Pulse-response measurements (the pulse-pair trick that cancels the growing mode) |
| `control_regulator.py`, `control_feedback.py` | Predictor-based regulator |
| `control_lqg.py`, `control_lqg_run.py` | Kalman filter + LQR design and robustness margins |
| `rescheck.py`, `sweep.py` | Resolution check and controller-distance sweep |
| `*_report.py`, `results_*.json`, `*.png` | Reports, results and figures for each step |
| `runs/` | Raw run outputs (JSON, NumPy `.npz`, and Python pickles of long runs) |
| `transit_ff.py`, `transit_gate.py`, `transit_onesided.py`, `transit_sensed.py`, `review_stage3.py` | Matter crossing the throat: symmetric pairs, one traveller from one side, the detector-fed controller, and the review checks |
| `quantum_walls.py`, `quantum_noise_run.py`, `piece3_review_runs.py`, `quantum_noise_summarise.py`, `piece3_figures.py`, `piece3_wobble.py`, `viz_export_quantum.py` | Piece 3: quantum fuel and measurement estimates, full-solver runs with quantum noise (single runs, the ladder of radii and the pulse-capped runs), the script that rebuilds the results files from saved runs, figures, browser export |
| `DELAY_BOUND.md`, `bound_zeros.py`, `delay_bound_check.py` | Statement, proof and numerical check of the delay bound |
| `live/` | JavaScript port: solver, controller, Web Worker, validation scripts; `live/build.py` assembles the single-file page |
| `article/` | Figures used in the write-up |
| `NOTEBOOK.md` | The full lab notebook: every step, check, failure and caveat, in order |

## Running

Python 3 with numpy, matplotlib and sympy.

    python3 derive_check.py      # symbolic verification, ~1 min
    python3 run_suite.py cmfx    # validation runs
    python3 analyze.py           # results.json, validation.png

The commands for each control step are in `NOTEBOOK.md`. The pickles in `runs/` are checkpoints of long runs; as with any pickle, only load them if you trust the source.

## How this was made

The work was done with AI coding agents (Anthropic's Claude for the solver, controllers and browser simulation), directed by the author. Every number in the write-up comes from code in this repository.

## References

- González, Guzmán & Sarbach, linear stability of the Ellis–Bronnikov wormhole: https://arxiv.org/abs/0806.0608
- González, Guzmán & Sarbach, nonlinear evolution: https://arxiv.org/abs/0806.1370
- Shinkai & Hayward, Fate of the first traversible wormhole (2002): https://arxiv.org/abs/gr-qc/0205041
- Xu, Chew & Yeom, Dynamics of the Bronnikov–Ellis wormhole (2025): https://arxiv.org/abs/2503.07610
- Havre & Skogestad, Fundamental limitations for control of unstable plants (1997)

## Citing

If you use this code or its results, please cite it: GitHub's "Cite this repository" button (from `CITATION.cff`) gives the reference. Archived on Zenodo: version v1.1.0 (the version the paper describes) is [10.5281/zenodo.24151208](https://doi.org/10.5281/zenodo.24151208), v1.0.0 is [10.5281/zenodo.24150494](https://doi.org/10.5281/zenodo.24150494); [10.5281/zenodo.24150493](https://doi.org/10.5281/zenodo.24150493) always resolves to the latest version.

## License

MIT, see `LICENSE`.
