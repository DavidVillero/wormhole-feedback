# Gravity step: Einstein–scalar wormhole solver

Lab notebook, kept as written during the work (2026-11-09 to 2026-11-11). Newest results are at the bottom.

This is the first code in the project that evolves spacetime geometry together with its matter source. It reproduces a published result (the instability of the Ellis–Bronnikov wormhole). It contains no new physics and no FTL solution.

## What it solves

Spherical symmetry, conformal gauge, G = c = 1, lengths in units of the throat radius b:

    ds² = e^{2σ(t,x)} (−dt² + dx²) + R(t,x)² dΩ²

Matter is a massless scalar with stress tensor ε[∂φ∂φ − ½g(∂φ)²]. ε = −1 is a phantom (ghost) field, ε = +1 a canonical one. This phantom field is new to the project: the earlier flat-space work used a canonical scalar only.

Evolved: R, σ, φ (three wave equations, all characteristic speeds exactly 1). Monitored but not enforced: Hamiltonian and momentum constraints H, M. Method: second-order centred differences, RK4, Kreiss–Oliger dissipation, grid |x| ≤ 40b with the outer boundary causally disconnected from the analysed region |x| ≤ 10b.

Initial data: time-symmetric, R = √(x² + b²), σ = amp·exp(−x²), and φ′ fixed by solving the Hamiltonian constraint exactly. amp = 0 is the exact static wormhole.

## Checks and results

| Check | Result |
|---|---|
| Equations vs Einstein tensor (`derive_check.py`, sympy) | Every component of G − 8πT is a combination of the solver's residuals; Ellis–Bronnikov satisfies all five exactly |
| Constraint convergence (dx = 0.05 → 0.00625) | H and M fall by 4.00–4.03 per halving |
| Self-convergence of throat radius | Ratios 4.02–4.11 (second order) |
| Unstable-mode growth rate | 1.185 /b measured; published 1/0.846 = 1.182 /b (González, Guzmán & Sarbach 2009). Difference 0.2% |
| amp > 0 | Collapse: trapped surfaces form, areal radius → 0, apparent-horizon radius ≈ 0.65–0.67 b when the run stops |
| amp < 0 | Expansion: throat radius grows without bound for the whole run (to 82 b at t = 120 b) |
| amp = 0 | Stays static only until truncation error seeds the unstable mode; the drift shrinks 4× per halving of dx, as it should |
| Canonical scalar (ε = +1) | No time-symmetric throat data exists: the constraint demands φ′² < 0 |

Numbers are in `results.json`, the figure is `validation.png`.

## Caveats

- The growth-rate fit uses the half-difference of the ±0.0001 runs over 3 ≤ t ≤ 6, which cancels the truncation-seeded part. Other windows and amplitudes give 1.185–1.194.
- Collapse runs stop when R < 0.02 b anywhere. The horizon radius quoted is the last value before that, differs by up to 2.5% between the two finest grids, and is not a settled final black-hole mass. The published collapse runs used different perturbations, so their horizon radii (0.45–0.53) are not directly comparable.
- In the expansion runs the throat's proper time appears to approach a finite value (~7.5 b) while R keeps growing. Constraints stay below 3×10⁻⁵, but this was not checked against the literature or at a second resolution. Treat it as an observation.
- Spherical symmetry only. Minimal coupling only (no ξRφ² term yet). Classical field only.

## Reproduce

    python3 derive_check.py      # symbolic verification, ~1 min
    python3 run_suite.py cmfx    # 28 runs, ~30 s on 4 cores
    python3 analyze.py           # results.json, validation.png

Needs numpy, matplotlib, sympy. `minus_long.json` came from `run(dx=0.025, amp=-0.01, T=120, L=135, out_dt=0.5, snap_dt=20)`. `runs/test.json` is a leftover from the first smoke test (before an initial-data fix) and can be deleted.

## Sources

- González, Guzmán & Sarbach, linear analysis: https://arxiv.org/abs/0806.0608
- González, Guzmán & Sarbach, nonlinear evolution: https://arxiv.org/abs/0806.1370
- Shinkai & Hayward 2002: https://arxiv.org/abs/gr-qc/0205041

---

# Control study, steps 1–3 (added 2026-11-09)

Question: can a controller hold the wormhole open, and at what cost? Open-loop (hand-tuned) pulses are prior art (Shinkai & Hayward 2002; Xu, Chew & Yeom 2025). Closed-loop feedback is the target. These steps build the tools and the open-loop baseline; no feedback controller has been run yet.

## Actuator (`control_solver.py`)

Two scalars: phantom (supports the wormhole) and normal. No source terms are used. A control pulse is written into the scalar fields on a slice and the Hamiltonian and momentum constraints are re-solved outward for (R, R_t), so every slice is valid Einstein data and the constraint monitors stay meaningful.

- Phantom pulses that are odd in x couple linearly to the unstable mode: one sign pushes toward expansion, the other toward collapse. One actuator therefore corrects both directions.
- Normal pulses only push toward collapse.

## Open-loop baseline (`control_steps123.py open`, `balance`)

| Case | Untuned lifetime | Best tuned lifetime | Gain per decade of tuning |
|---|---|---|---|
| Normal "traveller" pulse (amp 0.02 from x = 6) + one phantom pulse from x = 7 | 6.5 b | 37.4 b | 1.67 b |
| Static wormhole, trimmed against grid error | 7.4 b | 37.0 b | 1.92 b |

Both were tuned to double-precision round-off (bracket ~1e-16 relative), so ~37 b is the ceiling for a single tuned parameter at this precision. The predicted gain is ln(10)/1.185 = 1.94 b per decade; the static case matches to 1%. The traveller case is faster because the tuned wormhole is left with a smaller throat (radius ≈ 0.86 b and still shrinking at t = 30), and the instability rate scales inversely with throat radius.

## Unstable mode and actuator gain (`control_steps123.py gain`)

- Mode shape saved in `unstable_mode.npz`; profiles 2 b apart agree to 0.6% within |x| < 3 b.
- Growth rate from pulse responses: 1.181–1.182 /b at all four distances.
- Throat response per unit pulse field amplitude, referred to arrival time: 39, 74, 128, 200 for launch distances 3, 5, 8, 12 b (roughly proportional to distance, from spherical focusing).
- After a pulse arrives, throat readings track the pure growing mode to 2% within about 1–1.6 b.

## Caveats

- One resolution only (dx = 0.025). Critical amplitudes are specific to this grid.
- `pulse_mass_per_unit_amp` in the JSON is an interference term with the background field, linear in amplitude and sign-dependent. It is not a usable control-cost measure; choosing one is open.
- Symmetric (both-sides) pulses only.

Figure: `control_baseline.png`. Numbers: `results_control.json`.

---

# Control study, step 4: closed-loop feedback (2026-11-09) — NOT YET WORKING

`control_feedback.py` implements a delayed, model-based feedback loop: read the throat radius and its rate with light-travel delay d, predict the unstable-mode amplitude at the pulse's arrival (including pulses in flight, from the measured impulse response), launch a phantom pulse to cancel a fraction of it.

## Result

No configuration stabilised the wormhole. Lifetimes in throat radii (`results_step4.json`):

| Run | Lifetime |
|---|---|
| No control, raw wormhole | 7.4 |
| Controller at d = 1, estimator 2, raw wormhole | 23.9 (best from a raw start) |
| Controller at d = 1, estimator 1, raw | 14.4 |
| Controller at d = 2, estimator 2, raw | 16.4 |
| Controller at d = 3, estimator 2, raw | 11.2 |
| Grid-balanced wormhole, no control (step 2) | 37.0 |
| Grid-balanced wormhole + controller at d = 1 | 16.5–25.9 (the controller makes it worse) |

So feedback extends a raw wormhole's life about threefold, but does not beat a single open-loop tuning to round-off, and it destabilises an already-balanced wormhole.

## What was established

- The plant model is right at linear order: a three-pulse train injected mid-run matches the superposed impulse responses to 0.1–1%.
- The control law is stable on the single-mode linear model (offline simulation with the measured impulse response).
- One real bug was found and fixed: the pulse bookkeeping differenced two exponentially growing terms with a small gain mismatch. The hand-over is now continuous.
- Failure pattern (`control_step4_diagnostic.png`): the throat radius is held within ~1% for 10–12 b, while the pulse amplitudes and the conformal factor at the throat both grow exponentially (rate ≈ 0.5–0.6 /b), until the pulses saturate.

## What was not established

The cause. The working hypothesis is that a single growing mode is not the whole plant: pulses also shift the wormhole along its family of static solutions (a neutral mode, seen in step 2 as the throat settling at 0.86 b), and the estimator misreads that. A first attempt to separate the two (slow filter on the neutral part, options `tau_z`, `kz`) did not help, so the hypothesis is unconfirmed. Other candidates not yet tested: drift of the lapse at the throat (the controller's growth rate is per coordinate time, not proper time), and estimator transients during pulse passage.

## Next

System identification before more controller design: fit a small linear state-space model (growing, decaying, neutral, plus the throat lapse) to pulse-response data, check it predicts the closed-loop failure, then design the regulator on that model.

---

# Control study: system identification and redesigned regulator (2026-11-09)

Status: the cause of the step-4 failure is identified and confirmed. The redesigned regulator holds a raw wormhole for 46–51 b (no control: 7.4; step 4: 23.9; open-loop tuning ceiling: 37). It is still not stable indefinitely.

## Identification (`sysid.py`, `control_regulator.py`)

Data: throat response to one phantom pulse pair from d = 1 b (amplitude 1e-9, odd part of a ± pair on the grid-balanced wormhole), sampled every 0.05 b for 13 b. Usable to about 7 b after arrival; beyond that the growing mode's own nonlinearity exceeds the terms being fitted.

Per unit pulse amplitude, the throat radius responds with:

| Term | Value | Comment |
|---|---|---|
| Growing mode | 3.03 · e^{1.1819 s} | rate matches the published 1.182 |
| Neutral shift | ≈ 2.9 at s = 3, still rising slowly | the pulse leaves the wormhole on a neighbouring static solution |
| Transient | measured | gone by s ≈ 2 |

The neutral shift is as large as the growing-mode kick. The step-4 controller assumed it was zero, read it as growing mode, and multiplied it by the loop-delay growth factor e^{2·lam·d} ≈ 10.6 at every step.

An ERA state-space fit (in `sysid.py fit`) recovers the growing rate 1.182 at every model order but does not give stable estimates of the slow modes (they move between −0.1 and +0.2 with order), so the regulator uses the structured model above.

## Confirmation

The step-4 controller run against the two-term model (growing mode + constant shift + measured transient, driven by the recorded uncontrolled baseline) fails the same way as in the full simulation: lifetime 17.2 b vs 16.5 b, with pulse amplitudes within 15% rms up to saturation (`control_sysid.png`, middle panel).

## Redesigned regulator

Same predictor structure, but each launched pulse's known non-growing response (transient, then fitted neutral tail) is subtracted from the estimator reading before extrapolating across the delay. Raw wormhole, controller at d = 1 b:

| Variant | Lifetime |
|---|---|
| Estimator 2 (rejects constant offsets) | 46.2 b |
| Estimator 1 | 27.7 b |
| Estimator 2 + small feedback on measured radius and its rate | 50.9 b |

## Why it still fails

The surviving failure is a slow oscillation of the throat radius (period ≈ 24 b, amplitude growing about 6× per half period). The neutral response has a slow tail that 6–7 b of clean data cannot resolve: the fitted relaxation rate sits at the lower bound of the search (0.05 /b), and its asymptote is an extrapolation. A scan of twelve hand-tuned radius-feedback gains moved the lifetime between 31 and 51 b without stabilising it.

## Limits

- One controller distance (d = 1 b), one resolution (dx = 0.025), symmetric pulses.
- The 15% agreement in the confirmation is sensitive to the fitted gain; an earlier fit of the same model agreed within 1% up to t = 8 b.
- No delay-bound sweep (step 5) yet; it needs a regulator that holds first.

## Next

Measure the neutral response over a long window directly, by cancelling the growing mode physically (a second pulse tuned by section search, as in step 2) and recording 30 b of what remains. Then fit the slow sector and redo the regulator with it.

---

# Control study: long-window tail measurement and a regulator that holds (2026-11-09)

Status: with the slow tail measured and modelled, the regulator holds a raw wormhole for the full 225 b tested (no control: 7.4 b; open-loop ceiling: 37 b; previous regulator: 51 b). Not established: unbounded stability, resolution independence, or robustness to anything but small disturbances.

## Tail measurement (`sysid_pair.py`)

A pulse (amplitude 1e-6) at t = 0 and a cancelling pulse at t = 1, with the second amplitude tuned by section search to round-off, for both signs. Tuned ratios: 3.26142 and 3.26026 (e^lam = 3.26088). The odd part gives 17 b of clean data on the non-growing response.

The neutral throat shift of one pulse is a power law, not an exponential:

    n(s) = 5.79 − 5.51 (s + 2.6)^(−0.375)      per unit pulse amplitude, fit rms 0.0024 over 4 ≤ t ≤ 17

So the shift is 2.9 at s = 3 and is still approaching 5.8 very slowly. This is why the earlier exponential fit sat on its bound. The asymptote 5.79 is an extrapolation.

## Regulator (`control_regulator.py`, `control_long_run.py`)

Same predictor as before with the power-law tail in the pulse bookkeeping, estimator 2, and a small growing-mode set-point proportional to the modelled radius shift (gz = 0.05). Controller at d = 1 b, update every 0.25 b, loop delay 2 b (growth factor 10.6 across the delay).

| | |
|---|---|
| Outcome | alive at t = 225 b (proper time 225.2 b), run ended by choice |
| Largest throat-radius offset | 1.5% |
| Radius drift after t = 100 | +4.5e-5 per b, linear, not levelling off |
| Pulse amplitude | peak 1.3e-4; rms falls from 2e-5 (first 25 b) to 9e-8 (last 25 b) |
| Constraints (rms, \|x\| < 10 b) | H ≤ 3.3e-5, M ≤ 1.3e-5, i.e. truncation level throughout |

Sensitivity to gz: 0 expands at 133 b; 0.05 and 0.1 hold to 150 b; 0.15 collapses at 144 b; 0.2 expands at 92 b. The stable window is narrow.

## Disturbance test

A normal-matter pulse from x = 6 (width 1) on top of the raw wormhole, regulator as above:

| Pulse amplitude | Result |
|---|---|
| 0.0005 | held for the 60 b tested, radius offset ≤ 0.7% |
| 0.002 | lost at 17.5 b |
| 0.005 – 0.02 | lost within 7–11 b |

The controller has no model of an incoming pulse's own non-growing signature, so it misreads it the same way step 4 misread its own pulses.

## Caveats

- The linear radius drift is close to the uncontrolled grid-balanced baseline's drift (~3e-5 per b), which suggests truncation error, but this was not checked at a second resolution. If it is physical the run would eventually leave the linear regime.
- One resolution (dx = 0.025), one controller distance (d = 1 b), symmetric pulses, spherical symmetry. The model and the plant are the same discretisation, so this shows the controller works on this numerical system.
- Phantom pulses of both signs are assumed available on demand. Nothing here makes the exotic matter itself more plausible.
- A 300 b run was attempted in the background and was killed by the environment before finishing; 225 b is the longest completed run.

Figure: `control_regulator.png`. Numbers: `results_regulator.json`.

---

# Resolution check (2026-11-09)

Status: passed. The whole chain (re-balance, single-pulse response, tuned pulse pairs of both signs, refit, 225 b closed-loop run) was repeated at dx = 0.0125. The radius drift, the control effort and the constraint residuals all fall by a factor of 4, as second-order grid error should. The drift seen at dx = 0.025 is numerical.

| Quantity | dx = 0.025 | dx = 0.0125 | Ratio |
|---|---|---|---|
| Outcome at t = 225 b | alive | alive | |
| Throat-radius offset at t = 225 | 1.46% | 0.37% | 3.96 |
| Radius drift after t = 100 (per b) | 4.54e-5 | 1.16e-5 | 3.92 |
| Peak pulse amplitude | 1.28e-4 | 3.19e-5 | 4.01 |
| rms pulse amplitude, last 25 b | 9.0e-8 | 2.5e-8 | 3.6 |
| Max H residual | 3.27e-5 | 8.09e-6 | 4.05 |
| Trim needed to balance the static wormhole | −1.961e-4 | −4.902e-5 | 4.0007 |

Calibration is resolution-independent: growth rate 1.18200 vs 1.18204, growing gain 2.9861 vs 2.9861, cancelling ratio 3.260837 vs 3.260803, and the 17 b pair response differs by at most 0.004 on a typical size of 7.8 (0.05%).

What the check does not settle:

- The power-law tail's exponent and asymptote are poorly determined. The two resolutions give (exponent, asymptote) = (0.375, 5.79) and (0.325, 6.07), yet the fitted curves agree to 0.1% over the measured range. Only the curve inside 3 ≤ s ≤ 16 is established.
- Stability beyond 225 b, other controller distances, disturbance rejection, and non-symmetric pulses are unchanged from the caveats above.
- The same gain (gz = 0.05) was used at both resolutions; the width of its stable window was not re-scanned on the fine grid.

Scripts: `rescheck.py` (resumable stages), `rescheck_report.py`. Numbers: `results_rescheck.json`. Figure: `control_rescheck.png`.

---

# Distance sweep (2026-11-10)

Status: the regulator holds at d = 1 b and fails at every larger distance tried. The failure distance for this design lies between 1 and 1.5 b. Whether that is a property of the wormhole or of this regulator is not established.

Each distance was calibrated from scratch (single-pulse response, cancelling pairs of both signs tuned to round-off, power-law tail fit), with the same pulse width (0.3 b), at dx = 0.025.

Two changes were needed before the sweep was meaningful, and both apply to d = 1 as well:

- Estimator order 3. Order 2 reads the grid's steady radius drift as growing mode; that misreading is multiplied by the delay growth factor, which is harmless at d = 1 (×10.6) and fatal at d = 2 (×113).
- Readings before t = 10 b are ignored. The balanced initial data has its own start-up transient, which every estimator misreads.

Start: grid-balanced wormhole (a raw one collapses at 7.4 b, before a loop with delay ≥ 4 b can act). No radius set-point. `sweep.py`, `sweep_report.py`, `results_sweep.json`, `control_sweep.png`.

| d (b) | Loop delay (b) | Growth across delay | Lifetime, gain 0.5 | Lifetime, gain 0.35 |
|---|---|---|---|---|
| 1 | 2 | 10.6 | open at 150 (run end) | open at 150 (run end) |
| 1.5 | 3 | 34.7 | 127 | 164 |
| 2 | 4 | 113 | 71 | 91 |
| 3 | 6 | 1202 | 32 | 37 |
| no control | | | 20–37 (round-off dependent) | |

Other gains at d = 2: 0.3 → 104 b, 0.4 → 82 b, 0.75 → 54 b; 0.1 and 0.05 → 27–28 b. A gain below about 0.26 cannot work at any distance, because the mode grows by 1.34 per 0.25 b update.

## How it fails

At d ≥ 1.5 the throat is held with pulses near 1e-6 for tens of b, then a fast oscillation in the pulse sign (period about two updates) grows exponentially until the pulses saturate. Its growth rate rises with the gain (d = 2: roughly 0.37 /b at gain 0.35–0.4, 0.46 at 0.5, 0.53 at 0.75) and the onset times are consistent with exponential growth from round-off level. That points to a closed-loop instability of the regulator on its own model error, not to an external disturbance. This reading is inferred from timing; the seed was not measured directly.

## What is and is not shown

- Shown: sensitivity to any non-growing signal the estimator misreads scales with the delay growth factor e^{2·lam·d}; two specific misreadings (steady drift, start-up transient) were identified and removed.
- Not shown: a fundamental delay bound. A perfect model would allow any delay in principle. The limit found here is where this regulator's model error, multiplied by e^{2·lam·d}, exceeds its stability margin. A better model or estimator could move it.
- d = 1 is not shown to be stable. In these order-3 runs the control effort falls until t ≈ 50 b and then rises about tenfold by t = 150 b (still below 1e-6). That is either a very slow instability (rate of order 0.02–0.03 /b) or the loop tracking the grid's radius drift; the runs are too short to tell. The earlier 225 b runs (order 2 with a radius set-point) showed effort still falling at the end.
- The power-law tail fit is poorly conditioned at d = 3 (one parameter on its bound).
- One resolution, one pulse width, symmetric pulses.

## Next options

1. Find the model error that drives the fast oscillation (candidates: the hand-over from measured kernel to analytic tail at 2 b after arrival; sampling of the third-derivative estimator; radius drift moving the plant off its calibration point).
2. Replace the hand-built predictor with a standard observer-based design on the identified model, with an explicit robustness margin.
3. Repeat d = 1.5 and 2 on the fine grid to see whether the oscillation's growth rate depends on resolution.

---

# Hunting the fast oscillation, option 1: model error (2026-11-10)

Status: the leading suspect was a real error but not the cause. The cause is still not identified. `results_option1.json`.

## Suspect 1: hand-over from measured kernel to fitted tail — tested, rejected

The power-law tail was fitted to the throat radius. After the estimator's derivatives it is wrong between s = 2 and 5: the error is 0.38 of the loop margin at d = 2 with estimator 3 (0.06 at d = 1).

Fix: the non-growing kernel is now built from the pair data alone by backward recursion, ng(s − 1) = (ng(s) − q(s))/beta, starting from the tail at s = 13. Errors shrink by 1/beta per step and neither the growth rate nor the growing gain is needed to high precision (`ng_table` in `control_regulator.py`; now the default, `WH_KERNEL=old` restores the previous one).

Result with the corrected kernel, estimator 3, gain 0.5 / 0.35:

| d | Before | After |
|---|---|---|
| 1.5 | 127 / 164 | 130 / open at 150 |
| 2 | 71 / 91 | 74 / 91 |

Unchanged within a few b, so this error was not driving the oscillation.

A dead end worth recording: using the measured single-pulse response out to s = 6 (subtracting k·e^{lam·s}) made things worse (d = 2: 42–48 b). It needs the growth rate to about 1e-6, and the four calibrations give 1.18197–1.18202.

## Suspect 3: radius drift moving the plant off its calibration — suggestive, unconfirmed

Estimator 3 has transient spikes about ten times the growing gain while a pulse passes, so a 0.1% change in the plant's response is a large loop error at d = 2. The grid's radius drift provides such a change. At the onset of the oscillation, (radius offset) × (delay growth) is 0.12–0.15 at d = 1.5 and 0.24–0.33 at d = 2, and at d = 3 it is above 2 before control starts. The ordering fits; the numbers are not a clean threshold. Changing when control starts did not separate this from a fixed-rate instability growing from round-off (starting later is not possible: the balanced wormhole is already failing by t ≈ 20 on this grid).

## Suspect 2: estimator sampling — not tested separately

## What would decide it

The fine grid has four times less drift. If drift is the trigger, the onset at d = 1.5 and 2 moves about four times later there; if not, it stays put. That is option 3, and it now has a sharp prediction.

---

# Option 3: the fast oscillation on the fine grid (2026-11-10)

Status: the oscillation depends on resolution. Halving the grid spacing doubles the time it takes to appear, at both distances. That rules out a fixed-rate instability of the regulator and is what a drift-driven instability with growth rate proportional to the radius offset predicts. It is not yet proof that drift is the cause: that needs a run with the radius held fixed.

Distances 1.5 and 2 were recalibrated from scratch at dx = 0.0125 (drift four times smaller) and rerun with the same regulator (estimator 3, pair-built kernel, no radius set-point). `results_option3.json`, `control_option3.png`.

| d | Gain | Lifetime, dx = 0.025 | Lifetime, dx = 0.0125 | Ratio |
|---|---|---|---|---|
| 2 | 0.5 | 74 | 131 | 1.77 |
| 2 | 0.35 | 91 | 168 | 1.84 |
| 1.5 | 0.5 | 130 | 263 | 2.02 |
| 1.5 | 0.35 | open at 150 | open at 300 | |

Three predictions were on the table: ×4 (oscillation starts at a fixed radius offset), ×1 (drift irrelevant), ×2 (growth rate proportional to the offset, so log-amplitude grows as drift·t²/2 and time scales as drift^(−1/2)). The data pick ×2.

The sharper check: when the fast (sign-flipping) pulse amplitude reaches 1e-5,

| d | Gain | Time, coarse → fine | Radius offset, coarse → fine | drift·t², coarse vs fine |
|---|---|---|---|---|
| 2 | 0.5 | 52 → 102 | 2.33e-3 → 1.16e-3 | 0.122 vs 0.120 |
| 2 | 0.35 | 67 → 127 | 3.15e-3 → 1.50e-3 | 0.202 vs 0.186 |
| 1.5 | 0.5 | 106 → 216 | 4.76e-3 → 2.48e-3 | 0.513 vs 0.542 |

Twice the time at half the offset, with drift·t² matching to 1–8%.

One thing does not fit the simple law. Early on, before any visible growth, the fast amplitude sits about ten times higher on the fine grid than on the coarse one at d = 1.5 (`control_option3.png`, middle panel). With different starting levels, equal drift·t² would imply different proportionality constants on the two grids. So the ×2 in time is solid; the reading "rate proportional to offset, same constant" is not.

Consequences:

- If the drift reading is right, lifetime at these distances scales as 1/dx at fixed gain, and the failures at d = 1.5 and 2 are a grid effect acting on a drift-sensitive regulator, not a delay bound. Two grids cannot establish a scaling law.
- The sensitivity is roughly four times larger at d = 2 than at d = 1.5 (drift·t² of 0.12 vs 0.51), close to the ratio of delay growth factors (3.3).
- By the same scaling d = 1 with estimator 3 should fail too, somewhere beyond the 150 b tested on the coarse grid. Not checked.
- Calibration is again resolution-independent (d = 2 growing gain 6.4479 vs 6.4477).

What this hands to option 2: the regulator has to hold the throat radius at its calibration value (or be made insensitive to it). The current one regulates only the growing mode and lets the radius wander.

Not established: the proportionality constant per distance and gain (direct fits were too noisy to report), and what happens once the radius is held.

---

# Option 2: observer-based regulator with an explicit margin (2026-11-10)

Status: the observer-based design does better than the hand-built predictor at every distance tested, holds the throat radius instead of letting it wander, and comes with a computed robustness margin. It holds at d = 1 and d = 1.5 for the runs made and still fails at d = 2. The margin calculation gives the delay bound in a design-independent form.

`control_lqg.py`, `control_lqg_run.py`, `lqg_report.py`, `results_lqg.json`, `control_lqg.png`.

## Design

- Model (28–44 states, one per 0.25 b update): a delay line holding recent pulses with response taps taken from the pair-data kernel; one unstable state, one neutral state and four slow states (rates 0.012–0.8 /b) approximating the power-law tail; two disturbance states (constant push on the growing mode, steady radius drift). Inputs: pulse amplitude. Outputs: the throat radius offset and its rate as received, i.e. already delayed by d.
- Controller: steady-state Kalman filter plus LQR on the received readings. No estimator derivatives, no hand-over, no separate radius set-point.
- Checks on the model: growing gains in the two channels agree with rate = lam × radius to 1e-4; slow-tail fit rms 5e-4 to 1e-3.
- Tuning was chosen by scanning about 60 weight combinations at d = 1 for the best margin and then used unchanged at all distances. LQG has no guaranteed margin and the result is sensitive to the weights (margins between 0.5% and 4% across the scan).

## Robustness margin

"Tolerated plant error" is 1 / max|T|: the largest fractional error in the plant's response, at any frequency and phase, that the loop is guaranteed to survive. The loop delay is from launch to first response at the controller (2d − 0.5 b for these pulses).

| d | Loop delay | Tolerated plant error, this design | Best possible for that delay |
|---|---|---|---|
| 1 | 1.5 b | 4.0% | 17% |
| 1.5 | 2.5 b | 1.8% | 5.2% |
| 2 | 3.5 b | 0.65% | 1.6% |
| 3 | 5.5 b | 0.07% | 0.15% |

"Best possible" is exp(−lam × delay). It follows from two facts: the complementary sensitivity T must equal 1 at the unstable pole, and a delay is an all-pass factor of T, so by the maximum-modulus principle max|T| ≥ exp(lam × delay) for any stabilising controller. This is a standard result in the fundamental-limitations literature (Havre & Skogestad give the general pole/zero theorem; the delay form is in Skogestad & Postlethwaite's textbook, which I did not retrieve to check the equation number). All four computed peaks respect the bound.

This is the delay bound in usable form: to hold the wormhole from distance d, the controller's model of the throat's response must be right, and must stay right, to better than exp(−lam × (2d − 0.5)). Each extra throat radius of distance costs a factor of 10.6.

## Full simulation (dx = 0.025, grid-balanced start)

| d | Observer-based | Predictor (estimator 3, gain 0.5) |
|---|---|---|
| 1 | open at 150; radius offset peaks at 0.18% and settles near 0.10% | open at 150; radius drifting, 0.67% and rising |
| 1.5 | open at 250; radius offset wanders between 0.1% and 0.77% | fails at 130 |
| 2 | fails at 99 | fails at 74 |

- At d = 1 the radius is now held, which the earlier designs never did.
- At d = 1.5 the radius offset rose to 0.77%, fell to 0.1% by t ≈ 190 and was back at 0.44% and rising at t = 250. That looks like a slow oscillation whose damping is unknown. It is not shown to be stable.
- At d = 2 the failure is slow and smooth (radius offset growing from t ≈ 25), not the fast sign-flipping oscillation of the predictor. The filter's state estimates become inconsistent with the readings, which is what exceeding a 0.65% margin looks like. The radius drift alone reaches that scale.
- A first attempt started the filter from zero and failed within 30 b at d ≥ 1.5 because of the start-up kick; the filter is now initialised from the first reading.

## Not done

- No fine-grid run of this design, and no run longer than 250 b.
- The design is not margin-optimal: it reaches a quarter to a half of the best possible margin. An H-infinity design would close that gap but cannot beat the bound.
- With w_radius reduced to 0.01, lifetimes were worse (d = 1.5: 90 b; d = 2: 74 b).
- Disturbance rejection (the "traveller" pulse) was not retested with this design.

---

# Transit study, Stage 2 gate: symmetric travellers under closed-loop control (2026-11-16 to 17)

Status: passed on the measures set in advance, except "return to static", which is only partly shown. Branch `transit`.

Question: can the regulator let a normal-matter pulse (a "traveller") cross the wormhole, and does closed loop beat the best open-loop pulse? Travellers are symmetric (one from each side, Z2 kept), launched from |x| = 20 b, sized by the Misner–Sharp mass they carry. Controller at d = 1 b, start from the grid-balanced wormhole, runs to t = 90 b.

## Controllers (`transit_gate.py`, `transit_ff.py`)

- **Plain:** the LQG regulator of `control_lqg_run.py`, unchanged.
- **Feedforward:** plus one actuator pulse launched so it reaches the throat with the traveller, sized to cancel the traveller's growing-mode kick.
- **Feedforward + signature:** plus the measured response of throat radius and rate to the traveller together with that pulse, subtracted from the readings before the Kalman filter sees them.

Calibration (`transit_ff.py calib`): open loop, traveller plus one pulse, the pulse amplitude tuned to round-off by section search, at two masses (5e-3 and 2e-2 b). The difference of the two tuned runs gives the traveller's non-growing signature without the balanced wormhole's own drift. The feedforward gain is interpolated in mass between the two.

## Result

| Controller | dx = 0.025 | dx = 0.0125 |
|---|---|---|
| Plain | held 2e-3 b, lost 5e-3 | held 2e-3, lost 5e-3 |
| Feedforward only | held 2e-3, lost 5e-3 | not run |
| Feedforward + signature | held 3e-2 b, lost 4e-2 | held 3e-2, lost 4e-2 |

- Fifteen times the plain limit, the same at both resolutions.
- Convergence: tuned pulse per unit mass 0.3800 vs 0.3795 (5e-3 b) and 0.3287 vs 0.3282 (2e-2 b); signature within 1%; largest throat offset within 5%; constraint residuals fall by 4.0–4.2 as second order requires.
- Feedforward alone does nothing: the regulator still reads the traveller's transient as growing mode, the step-4 failure again. The signature model is what matters.
- The feedforward gain falls with mass (0.404 at 1e-4 b, 0.380 at 5e-3, 0.329 at 2e-2): the transit is already nonlinear at the masses that matter.

## Against the best open-loop pulse (mass 2e-2 b)

| | Held after arrival | Pulse error tolerated |
|---|---|---|
| One pulse tuned to round-off | 12.8 b (25 b on its own tuning grid) | ±1e-6 keeps 12.6–13.1 b; ±1% gives 6–8 b; ±10% gives 4–6 b |
| Closed loop | 70 b, to the end of the run | feedforward gain −3% to +20% held; −5%, −10%, +30% lost |

Closed loop holds over five times longer and tolerates feedforward errors about 10^4 times larger than the open-loop pulse needs.

## Return to static: partly shown

Runs to 180 b (1e-2 and 2e-2 b, coarse): control effort falls to 5–7e-6 (no-traveller level 3e-6), and the throat settles 0.9% and 1.9% from its starting radius with residual drift ~1.6e-4 per b. That looks like a neighbouring static solution, the neutral shift seen in the system identification, but it was not shown to be static and the fine grid was not run that long.

## Problems found and fixed on the way

- `control_steps123.mass` hard-codes dx = 0.025. On the fine grid it mismeasured traveller masses; `transit_ff.mass` uses the real spacing. Earlier coarse results were unaffected.
- The grid-balanced start is balanced only on the domain its trim was tuned on (coarse L = 80, fine L = 62). On another domain size the initial data differ by ~1e-11, which the unstable mode amplifies to ~4e-3 by t ≈ 20 on the fine grid. Open-loop calibration now uses the tuning domain. Closed-loop runs do not depend on this: the regulator is on from t = 10.
- The subtracted traveller-plus-pulse response must use the same gain as the pulse actually launched. A mismatch lost travellers the controller otherwise holds.

## Limits

- Symmetric travellers only; one controller distance (d = 1 b); one pulse width; one launch distance.
- The controller knows each traveller's mass and arrival time in advance. Without that it is the plain regulator.
- Spherical symmetry, phantom pulses of either sign on demand, throat read at x = 0. Stage 3 addresses the last two.

Numbers: `results_transit_gate.json` and the files it lists.

---

# Transit study, Stage 3: one traveller crossing, the throat tracked, no advance notice (2026-11-25)

Status: passed at two resolutions. A single normal-matter traveller crosses from one side to the other under closed-loop control up to 1e-2 b (lost at 1.25e-2 b), and a controller with only a detector at the mouth does exactly as well as one told the mass and arrival time in advance.

Stage 2 used symmetric pairs, so nothing went *through*: the two pulses met at the throat and each went back out its own side. Here one traveller comes in from +20 b (`WH_SIDES=1`) and is followed out of the other mouth.

## Code changes (all behind switches; defaults reproduce earlier results bit for bit)

- `transit_ff.state_with`: one-sided traveller data (constraints re-solved outward from the throat as before).
- `control_feedback.inject_asym`: the actuator re-solves the constraints on each side separately (left side via the index-reversed arrays; the equations are parity-invariant). On symmetric data it equals `inject` exactly (max difference 0). It takes a `center`, so the pulse pair can be launched around a throat that has moved; on a translated static wormhole the constraint change is mirror-symmetric about the throat to 2e-14.
- `control_solver` with `WH_TRACK=1`: the readings are taken at the throat itself (minimum areal radius, parabolic refinement, and R_t there), and the collapse/expand test uses the throat radius. On symmetric data this reproduces the untracked run to 1e-8 relative (round-off in the parabola).
- `transit_ff.launch`: controllers launch around the throat position they last read (delayed by d).

## Light-transmission check: how much of the traveller gets through

`transit_onesided.py testfield`: a linear test field on the fixed static throat (u = R G, potential 1/(1 + x²)²).

| Traveller width (b) | Transmitted | Reflected |
|---|---|---|
| 0.5 | 97.7% | 2.3% |
| 1 | 86.4% | 13.6% |
| 2 | 51.0% | 49.0% |

Same to 4 decimals at dx = 0.025 and 0.0125. Short pulses pass; long ones reflect, so the throat acts as a high-pass filter. In the full Einstein-scalar runs (width 1, every tracked run that held), 86.2–86.4% of the traveller's energy is found on the far side at t = 40 b. The two methods agree.

## The throat drifts in these coordinates; the mouths' masses change

After a one-sided crossing the throat (minimum of R on the slice) moves toward the side the traveller came from, at a steady coordinate speed of 1.26–1.33 × dM per b (dM = 1e-4 to 1e-2; linear in mass). It does not stop: 0.19, 0.47 and 0.88 b at t = 90 for 2e-3, 5e-3 and 1e-2 b, and 1.08 and 1.93 b at t = 180 for 5e-3 and 1e-2 b.

This is a boost of the conformal coordinates, not motion of the throat (`review_stage3.py`, dM = 5e-3, dx = 0.025):

- Near the throat (|x − x_t| < 3), R_t = −β R_x to 1–3% for t ≥ 60, with β = 6.68e-3 from the fit and 6.68e-3 from the drift. The geometry there is static in a frame moving at the drift speed.
- The two trapping horizons (R_v = 0 and R_u = 0) coincide to 5e-4 b for t ≥ 60, as on a static wormhole throat.
- The Misner-Sharp mass at fixed areal radius (R = 1.5, 2, 3) on each side follows the 1.5% wobble of the held throat radius and shows no trend.

What does change, and is gauge-invariant: the two sides stop being mirror images. At the same areal radius the entry side reads a higher Misner-Sharp mass than the exit side by 1.6e-3, 2.9e-3 and 4.6e-3 at R = 1.5, 2 and 3 (0.3–0.9 × dM), steady to about 5% from t = 25 to 90. Before the crossing the two sides agree to 1e-7.

For control: a controller at fixed coordinate x is not at a fixed areal radius after a crossing. Reading at x = 0 confuses the offset (R(0) ≈ 1 + ξ²/2) with a change in the throat's size, and the regulator then squeezes the real throat to hold the wrong number. Tracking keeps the readings and the actuator at fixed areal radius. The first one-sided calibration was contaminated the same way: its non-growing signature kept rising to 1.34 per unit mass at s = 8. With tracking it settles at 0.14 and falls. The feedforward gain itself did not change (0.2451 at 5e-3 b, 0.2223 at 2e-2 b, both ways).

Not tested: the drift check at the fine grid, and at other masses.

## Feedforward gain

Per unit traveller mass, the cancelling pulse is 0.245 for one-sided travellers and 0.380 for symmetric pairs (counted per side), at 5e-3 b. The ratio is 0.65, not the 0.5 that half a symmetric pair would give. The difference is presumably the interference term while a pair overlaps at the throat. Not checked further.

## A traveller the controller is not told about (`transit_sensed.py`)

Detector: the ingoing energy flux of the normal field through the spheres at |x| = 2 b, read locally and relayed to the controller at d = 1 at light speed. Calibrated once (`sensorcal`): mass per unit detected energy 1.0064, 1.0067, 1.0074 for 1e-4, 5e-3, 2e-2 b (linear to 0.1%); timing offset −0.23 b.

Why it can be on time: a slice of the traveller passing the detector at tau reaches the throat at about tau + 1.77. Its reading reaches the controller at tau + 1, and a pulse launched then from d = 1 arrives at tau + 2. So the feedforward is streamed slice by slice, each slice scaled by exp(lam × lateness) for the remaining 0.23 b plus the part of a control step. The streamed pulses assume no pulse shape, but the signature and the timing offset are calibrated for width 1 (see the shape check below). The traveller's signature is subtracted using the mass and arrival estimated so far, and the Kalman filter is re-run from an anchor (placed before any reading the traveller can have touched) whenever the estimates change. The streamed pulses' own responses are subtracted exactly.

Estimates in the runs: mass within 0.2%, arrival within 0.001 b.

## Result (coarse grid, dx = 0.025, d = 1, T = 90, tracked)

| Controller | Held | Lost | Lost at |
|---|---|---|---|
| Plain regulator, reading at x = 0 | 2e-3 | 5e-3 | 85.7 b |
| Plain regulator, tracking the throat | 5e-3 | 1e-2 | 33.1 b |
| Told in advance: feedforward + signature, tracking | 1e-2 | 1.25e-2 | 49.5 b |
| Detector at the mouth, no advance notice, tracking | 1e-2 | 1.25e-2 | 55.4 b |

Symmetric pairs for comparison (Stage 2): plain 2e-3 / 5e-3, feedforward + signature 3e-2 / 4e-2 per side.

- Tracking alone doubles the plain regulator's limit.
- The detector loses nothing against advance notice. The largest throat offset is larger with the detector at 1e-2 (8.8% vs 3.4%).
- The one-sided limit with feedforward is 3.7–4.7 times lower than for symmetric pairs when compared by growing-mode kick (c × dM; the range is the mass-dependent vs constant gain). The failure at 1.25e-2 comes 30 b after arrival, much later than the kick-driven failures (8–15 b), with the throat shifted 0.4 b. That points at the asymmetric (drifting) sector, which the symmetric model and symmetric actuator do not control. Not shown.
- Constraint residuals stay at 4–7e-5 up to 5e-3 b and rise to 4.4e-4 at 1e-2 b on the coarse grid. On the fine grid the same run gives 7.5e-5 (ratio 5.9), so the rise is grid error.

## Resolution check (dx = 0.0125)

Recalibrated from scratch on the fine grid (tracked, one-sided), then the two masses that bracket the limit:

| | dx = 0.025 | dx = 0.0125 |
|---|---|---|
| Feedforward gain per unit mass at 5e-3 / 2e-2 b | 0.24512 / 0.22231 | 0.24493 / 0.22211 |
| Signature at s = 1, 4, 8 (radius) | 0.3854, 0.2168, 0.1396 | 0.3851, 0.2162, 0.1389 |
| Detector: mass per unit energy, timing offset | 1.00668, −0.2300 | 1.00666, −0.2267 |
| Told in advance: 1e-2 b | held, max offset 3.4% | held, max offset 3.5% |
| Told in advance: 1.25e-2 b | lost at 49.5 b | lost at 51.0 b |
| Detector: 1e-2 b | held, max offset 8.8% | held, max offset 5.3% |
| Detector: 1.25e-2 b | lost at 55.4 b | lost at 57.2 b |
| Transmitted energy (1e-2 b) | 86.35% | 86.36% |
| Throat shift at t = 90 (1e-2 b) | 0.884 b | 0.908 b |

Numbers: `results_transit_1side_scan_track_dx0.0125.json`, `results_transit_sensed_scan_1side_track_dx0.0125.json`.

Figure: `article/fig_piece2_limits.png` (`piece2_figures.py`). Numbers: `results_transit_1side_scan_track*.json`, `results_transit_sensed_scan_1side_track*.json`, `results_transit_testfield.json`, `results_piece2_limits.json`.

## Review (2026-11-25, `review_stage3.py`, `results_review_stage3.json`)

- **Filter start, fixed.** `SensedLQG` copied its anchor before the first-reading initialisation, so its filter started from zero. All detector numbers above are from the corrected code. The limit did not change (held 1e-2, lost 1.25e-2, both grids). The offset before arrival fell from 0.41% to 0.06%, and the peak offset at 1e-2 b from 10.2% to 8.8% (coarse) and 5.5% to 5.3% (fine). The peak offset still differs between grids by a factor 1.7, so it is not converged; the bracket is.
- **Shape.** With the width-1 calibration and a 5e-3 b traveller: width 0.6 held, peak offset 5.9%, mass read 0.8% high, arrival 0.13 b early. Width 1.6 held, peak offset 2.8%, mass read 10% low, arrival 0.14 b late. (Width 1: 1.9%.) These two runs predate the filter fix. Not tested: other widths near the limit mass.
- **Duration.** Told in advance, tracked: 5e-3 and 1e-2 b both hold to t = 180 b (peak offsets 1.6% and 3.8%).
- **Causality.** The detector relay and the filter re-run use only readings that have reached the controller. The loop assumes zero processing time.

## Limits

- One controller distance (d = 1), one launch distance, calibration at one traveller width, spherical symmetry, phantom pulses of either sign on demand.
- The detector reads the normal field's flux directly. A detector that only sees geometry would need a different calibration.
- The odd (drifting) sector is tracked, not controlled. A controller that also holds the throat in place would need one-sided actuation.
- The far-side Misner-Sharp mass is not a usable transfer measure here: each actuator pulse re-solves the constraints outward to the boundary, so the far-field mass also records the actuator's own bookkeeping (~0.1 over a run). Energy fractions are used instead.

## Stage 4 (Piece 3): quantum fuel and quantum measurement

Question: if the negative energy must come from quantum fields and the throat must be measured
quantum-mechanically, is there any throat size the controller can still hold?

- `quantum_walls.py`: formula limits. Fuel (Ford–Roman, flat space, Lorentzian sampling f b): b <= 0.49 l_P/f^2,
  5.4 l_P at the pulse width f = 0.3. Measurement (Doherty–Jacobs quantum LQG on the throat mode, M_eff = 0.20,
  dead time 1.25 b): wobble 8.8 l_P whatever the size.
- `quantum_noise_run.py`: the Part 1 LQG controller in the full solver with measurement noise and back-action
  kicks (derivative part of the unstable mode; verified as a pure velocity kick, open-loop response
  sinh(lam t)/lam to 0.2%), each run against a noise-free twin of the same length and grid, at ell = 1e-7.
  Noise starts after the controller's first decision. Steady wobble 50–74 l_P (median 54; 24–36 q0), fast part
  13–19 q0; ideal floor 8.8 l_P. The kick model is the most favourable one, so these are lower bounds.
  Best measurement strength: broad minimum near 0.73, consistent with the formula.
- Nonlinear effect: the controller's pulses inflate the throat in proportion to ell^2 (~5e6 ell^2 per b at the
  stiff tuning). At b = 1e4 l_P runs are lost; at 1e5 l_P the throat drifts 5% in 100 b.
- Retracted after review: the "slow wander" and the ~290 l_P total wobble (start-up artefact: the filter's drift
  estimate was seeded with the first kick, plus a twin of a different length), and the fuel-cap collapse as
  evidence (the noise-free run collapses under the same cap). The fuel-cap scaling argument stands.
- Figure: `article/fig_piece3_walls.png`. Results: `results_quantum_walls.json`, `results_quantum_noise.json`.
- Independent reviews (Fable, twice): agree on both limits and that the window is closed; main caveats are that a classical
  phantom field obeys no quantum inequality (we assume real quantum fuel), the static background is the binding
  fuel constraint, M_eff is approximate, and Shinkai & Hayward (2002) is prior art for tuned ghost-pulse maintenance.

## Stage 4b (Piece 3 review): what the simulation did and did not test

An independent review of the Part 3 draft (Astra, Dec 9 2026) checked the numbers against this repository and
replayed the key runs. Its findings, what changed, and two scenarios the work had not tested.

What the review found
- The wobble result holds (replayed: 53.99 l_P RMS for the plotted pair). The draft overstated two things: that the
  simulation "played by" the fuel rule (the fuel limit was only ever calculated; the simulated phantom field is
  classical), and that the live tab shows collapse into a black hole (see the labelling fault below).
- Sizes are radii, not "across". The 8.8 l_P is an optimised RMS prediction error for one linear mode with an assumed
  mode mass (phantom kinetic term only; the full calculation could change it, or its sign). A mass 3.2 times larger
  closes the ideal 1.8 gap at f = 0.1.
- The fuel ceiling depends on the sampling time: 5.4 / 49 / 543 l_P at f = 0.3 / 0.1 / 0.03. At f = 0.03 the ideal
  10% requirement (88 l_P) fits under it.
- 540–5,400 l_P is an extrapolation of the b = 1e7 l_P wobble, with no run near it. "Drifts 5% at 1e5 l_P" had no
  defined estimator (replays: radii ended 8.1–9.0% above the start, quiet twin 1.2%).
- Repo: runner docstring promised a JSON it never wrote; figure values were typed in; `piece3_wobble.py` read
  uncommitted files; the Quantum tab's labels and inherited help text did not describe what it computes.

Scenario B: runs near the boundary (`piece3_review_runs.py B`, `L`; `results_quantum_boundary.json`)
- Ladder of 14 starting radii, 10 to 1e7 l_P, k = 0.73, T = 100, each run against a noise-free twin of the same T,
  grid and tuning. Stiff tuning (WR = 100): 5 seeds per radius. Default tuning: 3 seeds. Estimators are defined in
  `quantum_noise_summarise.py` (outcome, t_lost, growth, growth vs twin, twin-difference RMS, centred sd, largest
  excursion, 5 b high-passed jitter, fitted drift rate).
- Stiff: 0 of 50 runs alive at T = 100 for b <= 56,234 l_P (47 expand, 3 collapse; lost at t = 13–17 for b <= 3,000,
  18–21 at 1e4, 27–36 at 31,623, 54–95 at 56,234). 20 of 20 alive for b >= 1e5. At 1e5 the radius ends 3.9–9.0% above
  the start (twin 1.2%) and the twin-difference RMS is 2,200–4,100 l_P (2–4% of b); at 3e5, 1.5–2.0% and 710–1,140 l_P;
  at 1e6, 1.25–1.29% and 210–330 l_P; at 1e7, 50–74 l_P (the linear-regime wobble, reproduced).
- Longer runs (T = 300, own twin): all three b = 1e5 runs are lost (expand) at t = 123–135. Both b = 3e5 runs are alive
  at 300 with the radius within 0.5% of the start (largest excursion 3%).
- Default: 0 of 3 alive for b <= 1e4; 1 of 3 at 31,623 (the survivor's radius nearly doubled); 3 of 3 for b >= 56,234
  (grown 10–18% at 56,234, 5.0–5.6% at 1e5 against a twin at 3.2%).
- So the survival boundary of this controller over 100 b lies between about 5.6e4 and 1e5 l_P (stiff), 3e4–5.6e4
  (default), and moves up with run length. That is two orders above the 540 l_P inferred from the small-noise wobble.
  The losses are mostly expansions: the noise-driven pulses carry negative energy that inflates the throat (the ell^2
  effect of Stage 4), and the built-in pulse limit (0.02) saturates near the end. This is a result about this
  controller (classical tuning, radius-only observer, 0.02 limit), not a bound. Below about 1e4 l_P the runs are deep
  in the nonlinear regime and are survival tests only.
- The small-noise wobble was re-run from scratch: 50.5–74.0 l_P over 8 runs (median 57); the first five reported runs
  give median 54, range 50–74 as before. "Fast jitter" is now defined (5 b high-pass): 31–38 l_P stiff, 26–28 default.

Scenario A: the fuel rule on the controller's pulses, inside the simulation (`piece3_review_runs.py A`;
`results_quantum_fuelcap.json`)
- The pulses are capped at the quantum-inequality allowance for each radius: a <= (0.489/f^2)^2 / (12.6 b^2) with b in
  l_P (peak pulse density 12.6 a background densities at w = 0.3, d = 1), for f = 0.3, 0.1, 0.03, at b = 30 … 1e6 l_P
  (sizes where the cap is above the built-in 0.02 are the uncapped runs of Scenario B). Each capped noisy run
  (3 seeds stiff, 2 default) has a capped noise-free twin.
- Capped noise-free twin: holds for b <= 100 l_P (f = 0.3), <= 1,000 (f = 0.1), <= 10,000 (f = 0.03); lost at the next
  ladder size (300; 10,000; 31,623) in both tunings.
- Capped with quantum noise: 0 of 110 runs alive at T = 100, at every size, sampling time and tuning. Where the twin
  holds, the loss is due to the noise (lost at t = 14–27). Where the twin is lost too, the cap has switched the
  controller off and the loss cannot be attributed to the noise (the noisy runs still go earlier, t = 21–25 against
  22–33; two default-tuning twins last to t = 80–89).
- Uncapped runs that were still open at 100 b (b >= 1e5) fire pulses far above the allowance: at 1e5 l_P the RMS pulse
  is 440–600 times the f = 0.03 cap (stiff), 100–110 times (default); 5e4–7e4 and 1.2e4–1.4e4 times at f = 0.1.
- What this shows: within this model the radii where the controller's pulses fit the allowance and the radii where
  the controller can hold a measured throat do not overlap, for any of the three sampling times.
- What it cannot show: (i) the background phantom field is classical and exceeds the same allowance for
  b > 5.4 / 49 / 543 l_P; no run enforces that, so no run here is a wormhole obeying the fuel rule. (ii) The quiet
  twin's need for pulses comes from grid error (start-up pulses up to 4.8e-4, late RMS 1e-6 stiff), which does not
  scale with b, so the "twin holds up to" radii are properties of this grid. (iii) The cap uses the flat-space
  inequality and a peak-density conversion for one pulse shape.

What changed
- `quantum_noise_run.py`: docstring matches behaviour; `QN_F` / `QN_CAP_ELL` pulse cap for any sampling time; run
  parameters saved in each NPZ. `quantum_noise_summarise.py` rebuilds `results_quantum_noise.json`,
  `results_quantum_boundary.json` and `results_quantum_fuelcap.json` from `runs/review/` (not committed).
- `piece3_figures.py` reads every plotted value from the results files and draws the limits figure and the new
  survival figure; `piece3_wobble.py` documents how to regenerate its two runs.
- Quantum tab: relabelled readouts ("Recent radius variation (% of starting radius)", "Background density needed ÷
  quantum allowance (0.30 crossing time)", largest pulse ÷ allowance), the Planck-length number always shown, help
  text for what is and is not tested, original-experiment margins hidden on this tab, no reading noise while control
  is off, optional `?seed=N` for repeatable clips, tab renamed "Measure it the quantum way".
- Labelling fault found while re-recording the clip: a run that broke down after a trapped surface had been seen
  earlier was labelled "Collapsed into a black hole" even when the throat had since grown past twice its radius. The
  clip in the first draft (t = 27.6, radius 3.42 and growing) was such a run. Those runs are now labelled "Blown
  open". In ten seeded replays at 31,623 l_P, eight blow open and two collapse; the Python ladder gives 4 and 1. The
  end card no longer claims a singularity.
- `live/validate_quantum.js`: seeded, with a noise-free twin and a pass/fail check (65 l_P at b = 1e7, allowed 35–110).

Caveats carried forward: one-mode measurement model with kicks confined to that mode (a floor, not a detector
model); M_eff unknown beyond the phantom kinetic term; flat-space quantum inequality for one free field; T = 100–300 b
only; 3–5 seeds per point; the browser replays use their own noise and are not twin-subtracted.

Follow-up (Dec 10): 10 seeds per tuning at the unsettled radii (`piece3_review_runs.py X`). Stiff tuning: 0/10
open at 31,623 (9 blew open, 1 collapsed) and at 56,234 (all blew open); 10/10 open at 100,000, ending 4–14%
larger (median 9%; quiet twin 1.2%). Default tuning: 1/10 open at 31,623; 10/10 at 56,234 (grew 10–19%) and
100,000 (5–6%). Totals, stiff: 65 lost (62 blew open, 3 collapsed), 25 open. All live validators rerun after the
worker's blown-open fix: validate.js, validate2.js, validate_probe.js, validate_transit.js, validate_worker.js and
validate_quantum.js pass and still match Python.
