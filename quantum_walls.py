"""Piece 3: how small can a feedback-held wormhole be?

Two quantum limits on the Ellis-Bronnikov throat held by the Part 1/2 controller, as functions
of the throat radius b in Planck lengths:

  Fuel wall (upper limit on b).  If the phantom field is a quantum field, the Ford-Roman quantum
  inequality (massless minimally coupled scalar, flat space, Lorentzian sampling time tau)
      <rho>_tau >= -3 hbar / (32 pi^2 c^3 tau^4)
  must hold for the negative energy density at the throat, rho = -c^4 / (8 pi G b^2).
  Sampling time tau = f b / c with f << 1 (flat space needs tau well below the curvature radius ~ b):
      b <= sqrt(3/(4 pi)) l_P / f^2.

  Back-action wall (lower limit on b).  The throat's unstable mode is an inverted oscillator,
  q = delta R(throat), growth rate lam c/b, effective mass M = M_eff b c^2/G with M_eff taken from the
  phantom field's kinetic term in the measured mode shape (unstable_mode.npz).  Continuous position
  measurement of strength k adds momentum diffusion 2 hbar^2 k (Doherty & Jacobs 1999).  With the
  loop's dead time tau_d the controller can only cancel the predicted state, so the residual wobble
  is the Kalman prediction error tau_d ahead, minimised over k.  In units hbar/(M lam_r) this depends
  only on lam*tau_d; converting, delta b_rms = l_P sqrt(V/(M_eff lam)), independent of b.
  Control fails once delta b/b exceeds a tolerated fraction eps:  b >= delta b_rms / eps.

Caveats (from the independent review, Dec 2026):
  * A classical phantom field obeys no quantum inequality; the fuel wall assumes the negative energy
    is supplied by ordinary quantum fields in a negative-energy state, as in Ford & Roman.
  * The static background (alpha = 1) is the binding constraint; the controller's pulses add little.
  * The controller's pulses have width w = 0.3 b (sysid_pair.py), so f = 0.3 is the natural case.
  * M_eff counts the phantom kinetic term only; the gauge-invariant quadratic action could change it
    by an order-one factor, or its sign.
  * Prior art for maintaining the throat with tuned ghost radiation: Shinkai & Hayward 2002.

Run: python3 quantum_walls.py  -> results_quantum_walls.json
"""
import json
import numpy as np
from scipy.linalg import solve_continuous_are, expm
from scipy.integrate import quad_vec
from scipy.optimize import minimize_scalar

LAM = 1.18          # growth rate of the throat mode, units c/b (Part 1)
DEAD = 1.25         # loop dead time at d = 1, units b/c (Part 2, DELAY_BOUND.md)


def mode_mass():
    """M_eff in units b c^2/G: (1/2) M qdot^2 = 4 pi int R^2 (1/2) (d phi_t)^2 dx, with q = delta R(0)."""
    d = np.load('unstable_mode.npz')
    x, f = d['x'], list(d['fields'])
    out = {}
    for key in ('early', 'late'):
        m = d[key]
        i0 = len(x)//2
        phit, Rt = m[f.index('phi_t')], m[f.index('R_t')]
        K = 4*np.pi*np.sum((x**2 + 1.0)*phit**2)*(x[1] - x[0])/2
        out[key] = float(2*K/Rt[i0]**2)
    return out


def wobble(lam_tau):
    """Minimum delay-limited variance of q in units hbar/(M lam_r) (M = lam_r = hbar = 1)."""
    A = np.array([[0, 1.0], [1.0, 0]])
    C = np.array([[1.0, 0]])

    def pred(lk):
        k = np.exp(lk)
        Q = np.diag([0, 2*k])
        V = solve_continuous_are(A.T, C.T, Q, np.array([[1/(8*k)]]))
        E = expm(A*lam_tau)
        N = quad_vec(lambda s: expm(A*s) @ Q @ expm(A*s).T, 0, lam_tau)[0]
        return float((E @ V @ E.T + N)[0, 0])

    r = minimize_scalar(pred, bounds=(-12, 12), method='bounded')
    return r.fun, float(np.exp(r.x))


def main():
    M = mode_mass()
    Meff = float(np.mean(list(M.values())))
    V, kopt = wobble(LAM*DEAD)
    db = float(np.sqrt(V/(Meff*LAM)))                       # Planck lengths
    fuel = {str(f): float(np.sqrt(3/(4*np.pi))/f**2) for f in (0.03, 0.1, 0.3)}
    wall = {str(e): db/e for e in (0.01, 0.03, 0.1)}
    res = {'M_eff_units_b_c2_over_G': M, 'lam': LAM, 'dead_time': DEAD,
           'wobble_variance_hbar_over_M_lam': V, 'optimal_measurement_strength': kopt,
           'throat_wobble_rms_planck_lengths': db,
           'fuel_wall_bmax_planck_by_f': fuel, 'backaction_wall_bmin_planck_by_eps': wall,
           'window_exists_iff': 'eps > %.1f f^2' % (db/np.sqrt(3/(4*np.pi))),
           'no_delay_check': {str(t): wobble(t)[0] for t in (0.25, 0.5, 1.0, 2.0)}}
    json.dump(res, open('results_quantum_walls.json', 'w'), indent=1)
    print(json.dumps(res, indent=1))


if __name__ == '__main__':
    main()
