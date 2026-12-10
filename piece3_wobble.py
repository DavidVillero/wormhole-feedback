"""Piece 3 figure: the measured throat's radius minus its quiet twin, in the full simulation.
  -> article/fig_piece3_wobble.png and article/medium3/wobble.png

Run pair (stiff tuning WH_WR = 100, starting radius b = 1e7 Planck lengths, i.e. ell = 1e-7, seed 1, T = 100):
    WH_WR=100 QN_DIR=runs/review python3 quantum_noise_run.py 0    0.73 0 100 1      # quiet twin
    WH_WR=100 QN_DIR=runs/review python3 quantum_noise_run.py 1e-7 0.73 1 100 1      # with quantum measurement
(about a minute each; `python3 piece3_review_runs.py B` makes both along with the rest of the ladder).
The runs/ folder is not committed.  The plotted line is the signed difference noisy - quiet, in Planck lengths."""
import os
import shutil
import sys
import json
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ELL, DIR = 1e-7, os.environ.get('QN_DIR', 'runs/review')
pa, pb = DIR + '/qnoise_ell0_k0.73_s0_v1_T100_wr100.npz', DIR + '/qnoise_ell1e-07_k0.73_s1_v1_T100_wr100.npz'
if not (os.path.exists(pa) and os.path.exists(pb)):
    sys.exit('missing %s or %s: make them with the two commands at the top of this file' % (pa, pb))
a = np.load(pa); b = np.load(pb)
FLOOR = json.load(open('results_quantum_walls.json'))['throat_wobble_rms_planck_lengths']
n = min(len(a['t']), len(b['t'])); t = a['t'][:n]; d = (b['R0'][:n] - a['R0'][:n])/ELL
w = t >= 10
MEAS, INK, INK2, GRID = '#f47230', '#191919', '#666666', '#e6e6e6'
rms = np.sqrt(np.mean(d[t >= 20]**2))
fig, ax = plt.subplots(figsize=(6.4, 4.6), dpi=200)
ax.axhspan(-FLOOR, FLOOR, color='#e9e9e9', zorder=0)
ax.axhline(0, color=INK2, lw=0.8, zorder=1)
ax.plot(t[w], d[w], color=MEAS, lw=1.6, zorder=2)
ax.annotate('grey band: ±%.1f, the ideal model’s\ntypical error, for scale' % FLOOR, xy=(32, FLOOR), xytext=(12, 212), fontsize=10.5, color=INK2,
            ha='left', va='center', arrowprops=dict(arrowstyle='-', color=INK2, lw=0.8))
ax.text(12, -212, 'this run: typical size (RMS) %d,\nlargest swing %d (after time 20)' % (round(rms), round(np.abs(d[t >= 20]).max())), fontsize=10.5, color=INK2, va='center')
ax.set_xlim(10, 100); ax.set_ylim(-250, 250)
ax.set_xlabel('Elapsed time (light-crossing times of one starting radius)', fontsize=10.5, color=INK)
ax.set_ylabel('Radius difference (Planck lengths)', fontsize=10.5, color=INK)
ax.tick_params(colors=INK2, labelsize=10.5); ax.grid(axis='y', color=GRID, lw=0.8, zorder=0)
for s in ('top', 'right'): ax.spines[s].set_visible(False)
for s in ('left', 'bottom'): ax.spines[s].set_color(GRID)
fig.text(0.03, 0.97, 'Radius of the measured throat minus its quiet twin', fontsize=13.5, color=INK, va='top')
fig.text(0.03, 0.905, 'One simulated run, starting radius 10 million Planck lengths.\nBelow zero: smaller than the twin with no quantum measurement.', fontsize=10.5, color=INK2, va='top')
plt.subplots_adjust(left=0.14, right=0.97, top=0.76, bottom=0.13)
fig.savefig('article/fig_piece3_wobble.png'); shutil.copy('article/fig_piece3_wobble.png', 'article/medium3/wobble.png')
print('rms %.2f  centred sd %.2f  max |difference| %.2f' % (rms, d[t >= 20].std(), np.abs(d[t >= 20]).max()))
