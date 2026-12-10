"""Export the Piece 3 quantum-noise setup for the browser's Quantum tab -> viz_quantum.json

ctrl: the d = 1 observer-based controller redesigned as in quantum_noise_run.py (only the radius is measured,
      stiff radius weight WH_WR = 100), in the format live/solver.js createController reads.
kick: the time-derivative part of the measured unstable mode on x >= 0 (the browser evolves the mirror-symmetric
      half), normalised to unit R_t at the throat: the shape of one back-action kick.
"""
import json
import os
os.environ['WH_WR'] = '100'
import numpy as np
from control_lqg import build_model
from control_lqg_run import TUNE
from quantum_noise_run import design2, MEFF, LAM
def sparse(Mx):
    i, j = np.nonzero(Mx)
    return [[int(a), int(b), float(Mx[a, b])] for a, b in zip(i, j)]

m = build_model(1.0)
g = design2(m, 1.0, **TUNE)
ix = m['idx']
ctrl = {'n': int(m['A'].shape[0]), 'A': sparse(m['A']), 'B': m['B'][:, 0].tolist(), 'C': m['C'].tolist(),
        'K': g['K'][0].tolist(), 'Mk': g['Mk'].tolist(), 'iZ': ix['Z'], 'iV': ix['V'], 'iG': ix['G']}

mode = np.load('unstable_mode.npz')
x, early = mode['x'], mode['early']
keep = (x >= -1e-9) & (x <= 10 + 1e-9)
kick = np.array([early[j][keep] for j in range(4, 8)])
kick *= np.clip((10.0 - x[keep])/2.0, 0.0, 1.0)
kick /= kick[0][0]
out = {'ctrl': ctrl, 'kick': [np.round(k, 7).tolist() for k in kick], 'kick_dx': float(x[1] - x[0]),
       'meff': MEFF, 'lam': LAM, 'k': 0.73, 'dt': 0.25,
       'fuel': {'w': 0.3, 'pulse_alpha_per_amp': 12.6, 'bmax_planck_f03': float(np.sqrt(3/(4*np.pi))/0.3**2)}}
json.dump(out, open('viz_quantum.json', 'w'), separators=(',', ':'))
print('viz_quantum.json', len(json.dumps(out)), 'bytes; kick points', kick.shape[1])
