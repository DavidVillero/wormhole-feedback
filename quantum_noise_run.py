"""Piece 3 simulation: the Part 1 LQG controller in the full Einstein-scalar solver, with quantum
measurement noise and back-action, at a chosen ratio ell = l_P / b.

Quantum model (Doherty & Jacobs 1999), units where the throat mode q = delta R(throat) has
M = M_eff b c^2/G, rate lam_r = lam c/b, hbar = 1:   q0 = sqrt(hbar/(M lam_r)) = ell b / sqrt(M_eff lam).
  * Measurement of q with strength kt (dimensionless): each reading, averaged over the control
    interval dt, has noise std q0 / sqrt(8 kt lam dt).  Only the radius is measured; the rate reading
    is given infinite noise (the filter ignores it).
  * Back-action: momentum diffusion 2 kt in dimensionless units, so every dt the mode velocity
    R_t(throat) receives a random kick of std q0 lam sqrt(2 kt lam dt).  The kick is applied to the
    full field state as the time-derivative part of the measured unstable mode (unstable_mode.npz),
    which is (growing - decaying)/2 and so changes the velocity without the position; it satisfies
    the constraints to linear order.

Noise starts only after the controller's first decision: the filter seeds its drift estimate from the first
reading, and seeding it with a back-action kick leaves a start-up error that takes 70-250 b to decay (found in
review).  Twins must have the same T and grid.  ell = 1e-7 is the linear regime; at larger ell the pulses'
own negative energy inflates the throat in proportion to ell^2.

Because the throat dynamics are linear at these amplitudes, each noisy run is paired with a
noise-free twin and the jitter is their difference, which removes the grid's own steady offset.

  python3 quantum_noise_run.py ELL KT SEED T VR   ->  one file runs/qnoise_<tag>.npz per run, plus a printed line
  ELL = 0 runs the noise-free twin.  VR = filter's assumed radius-noise variance (scaled), swept for tuning.
  This script only saves the run.  The summary numbers (results_quantum_noise.json and the review results) are
  rebuilt from the saved runs by quantum_noise_summarise.py, which also defines every estimator.

Environment:
  WH_WR      radius weight of the regulator (1 = default tuning, 100 = stiff tuning)
  WH_DX      grid spacing (default 0.025)
  QN_DIR     output folder (default runs/)
  QN_ONLY    'sensor' or 'kick': keep only one of the two noise sources
  QN_F       fuel rule on the controller's pulses: cap the pulse amplitude so that the peak pulse density
             (alpha = 12.6 a in units of the background density, at w = 0.3, d = 1) stays inside the flat-space
             quantum-inequality allowance for sampling time f b:  a <= (sqrt(3/(4 pi))/f^2)^2 ell^2 / 12.6.
             The controller's built-in limit (0.02) still applies.  This caps the PULSES only: the background
             phantom field is classical and is not changed (it exceeds the same allowance for b > 0.49 l_P/f^2).
  QN_CAP_ELL the ell used for the cap, for a noise-free twin under the same cap (ELL = 0 QN_CAP_ELL=1e-3)
  QN_CAP     legacy: multiplies the f = 0.3 cap (QN_CAP=1 is QN_F=0.3)
"""
import json
import math
import os
import sys
import numpy as np
from control_lqg import build_model, LQG, dare, DT
from control_lqg_run import TUNE
from control_feedback import OUT_DT, TAG, DX
from control_solver import grid, initial_state, evolve

LAM, MEFF = 1.18, 0.1995


def design2(m, vr, r_u, w_rate, q_g, q_f, q_v, q_z, w_radius):
    """design() from control_lqg.py with separate noise variances on the radius and rate readings."""
    A, B, C, ix = m['A'], m['B'], m['C'], m['idx']
    k = m['k'][0]
    Cs = C/k
    Q = Cs.T @ np.diag([w_radius, w_rate]) @ Cs
    P = dare(A, B, Q, np.array([[r_u]]))
    Kf = np.linalg.solve(np.array([[r_u]]) + B.T @ P @ B, B.T @ P @ A)
    W = np.zeros_like(A)
    W[ix['G'], ix['G']] = q_g; W[ix['F'], ix['F']] = q_f; W[ix['V'], ix['V']] = q_v; W[ix['Z'], ix['Z']] = q_z
    V = np.diag([vr, 1e12])
    S = dare(A.T, Cs.T, W, V)
    Mk = S @ Cs.T @ np.linalg.inv(Cs @ S @ Cs.T + V)/k
    return {'K': Kf, 'Mk': Mk}


def pulse_cap(f, ell):
    """Largest pulse amplitude a whose peak density (12.6 a background densities) fits the quantum-inequality
    allowance at sampling time f b, for a throat of radius b = l_P/ell."""
    return (math.sqrt(3/(4*math.pi))/f**2)**2*ell**2/12.6


class QuantumLQG(LQG):
    def __init__(self, m, g, x, ell, kt, seed):
        super().__init__(m, g)
        self.rng = np.random.default_rng(seed)
        q0 = ell/math.sqrt(MEFF*LAM)
        self.sig_y = q0/math.sqrt(8*kt*LAM*DT) if ell > 0 else 0.0
        self.sig_v = q0*LAM*math.sqrt(2*kt*LAM*DT) if ell > 0 else 0.0
        only = os.environ.get('QN_ONLY', '')
        if only == 'sensor': self.sig_v = 0.0
        if only == 'kick': self.sig_y = 0.0
        mode = np.load('unstable_mode.npz')
        xm, early = mode['x'], mode['early']
        taper = np.clip((10.0 - np.abs(x))/2.0, 0.0, 1.0)
        # derivative part of the mode, normalised to unit R_t at the throat
        self.kick = np.array([np.interp(x, xm, early[j], left=0, right=0)*taper for j in range(4, 8)])
        self.kick /= self.kick[0][len(x)//2]
        self.noise_log = []

    def decide(self, t, hist):
        # noisy radius reading; the rate reading is ignored by the filter (infinite assumed noise)
        tm = t - self.m['d']
        if tm >= self.tm_on and self.launch:   # noise starts after the first decision (clean start)
            i = min(int(round(tm/OUT_DT)), len(hist['t']) - 1)
            key = round(hist['t'][i], 6)
            if not hasattr(self, '_ynoise'):
                self._ynoise = {}
            if key not in self._ynoise:
                self._ynoise[key] = self.rng.normal()*self.sig_y
            saved = hist['R0'][i]
            hist['R0'][i] = saved + self._ynoise[key]
            try:
                return super().decide(t, hist)
            finally:
                hist['R0'][i] = saved
        return super().decide(t, hist)

    def __call__(self, t, x, U, hist):
        if self.sig_v > 0 and self.launch:   # back-action starts after the first decision (clean start)
            dv = self.rng.normal()*self.sig_v
            U[4:8] += dv*self.kick
            self.noise_log.append((t, dv))
        super().__call__(t, x, U, hist)


if __name__ == '__main__':
    ell, kt, seed, T = float(sys.argv[1]), float(sys.argv[2]), int(sys.argv[3]), float(sys.argv[4])
    vr = float(sys.argv[5]) if len(sys.argv) > 5 else 1.0
    tune = {k: v for k, v in TUNE.items()}
    m = build_model(1.0)
    g = design2(m, vr, **tune)
    bal = json.load(open('runs/balance_log%s.json' % TAG))
    x = grid(DX, T + 1.0 + 16.0)
    ctl = QuantumLQG(m, g, x, ell, kt, seed)
    cap_ell = float(os.environ.get('QN_CAP_ELL', ell))
    cap_f = float(os.environ['QN_F']) if 'QN_F' in os.environ else (0.3 if 'QN_CAP' in os.environ else 0.0)
    if cap_f:
        # fuel cap from the quantum inequality: pulse density alpha = 12.6 a (interference term, w = 0.3,
        # d = 1; Fable review) must satisfy alpha <= (sqrt(3/(4 pi))/f^2)^2 ell^2 (2.34 ell^2 on a at f = 0.3),
        # times an optional fudge factor QN_CAP for the uncertain QI constant
        ctl.a_max = min(ctl.a_max, float(os.environ.get('QN_CAP', 1.0))*pulse_cap(cap_f, cap_ell))
    r = evolve(x, initial_state(x, s_amp=0.5*(bal['lo'] + bal['hi'])), T, out_dt=OUT_DT, controller=ctl, ctrl_dt=DT)
    h = r['hist']
    tag = 'ell%g_k%g_s%d_v%g_T%g%s%s%s%s%s' % (ell, kt, seed, vr, T, os.environ.get('QN_ONLY', ''), ('_wr' + os.environ['WH_WR']) if 'WH_WR' in os.environ else '',
                                         ('_cap' + os.environ['QN_CAP']) if 'QN_CAP' in os.environ else '',
                                         ('_f%g_c%g' % (cap_f, cap_ell)) if 'QN_F' in os.environ else '', TAG)
    L = np.array(ctl.launch) if ctl.launch else np.zeros((0, 2))
    np.savez(os.environ.get('QN_DIR', 'runs') + '/qnoise_%s.npz' % tag, t=h['t'], R0=h['R0'], H=h['H'], outcome=r['outcome'], lifetime=r['lifetime'],
             launch_t=L[:, 0], launch_a=L[:, 1], a_max=ctl.a_max, sat=ctl.sat,
             ell=ell, kt=kt, seed=seed, vr=vr, T=T, wr=tune['w_radius'], dx=DX, cap_f=cap_f, cap_ell=cap_ell)
    print(tag, r['outcome'], r['lifetime'], 'saturated', ctl.sat, 'a_max %.2e' % ctl.a_max, 'rms pulse %.2e' % (L[:, 1].std() if len(L) else 0), 'max H %.1e' % np.nanmax(h['H']))
