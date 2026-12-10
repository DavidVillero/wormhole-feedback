"""Piece 3 figure: the throat's quantum wobble in the full simulation vs the ideal floor.  -> article/fig_piece3_wobble.png
Run pair: runs/clean (clean start, ell = 1e-7, stiff tuning WR = 100, seed 1); wobble = noisy - noise-free twin, in Planck lengths."""
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
ELL = 1e-7
a = np.load('runs/clean/qnoise_ell0_k0.73_s0_v1_T100_wr100.npz'); b = np.load('runs/clean/qnoise_ell1e-07_k0.73_s1_v1_T100_wr100.npz')
n = min(len(a['t']), len(b['t'])); t = a['t'][:n]; d = (b['R0'][:n] - a['R0'][:n])/ELL
w = t >= 10
MEAS, INK, INK2, GRID = '#f47230', '#191919', '#666666', '#e6e6e6'
fig, ax = plt.subplots(figsize=(9, 3.6), dpi=200)
ax.axhspan(-8.8, 8.8, color='#efefef', zorder=0)
ax.plot(t[w], d[w], color=MEAS, lw=1.2, zorder=2)
rms = np.sqrt(np.mean(d[t >= 20]**2))
ax.text(101, 8.8, 'ideal floor ±8.8', va='center', fontsize=8.5, color=INK2)
ax.text(101, -52, 'our controller:\n≈%d rms' % round(rms), va='center', fontsize=8.5, color=INK2)
ax.set_xlim(10, 100); ax.set_xlabel('Time (light-crossing times of the throat)', fontsize=9.5, color=INK)
ax.set_ylabel('Throat wobble\n(Planck lengths)', fontsize=9.5, color=INK)
ax.tick_params(colors=INK2, labelsize=9); ax.grid(axis='y', color=GRID, lw=0.8, zorder=0)
for s in ('top', 'right'): ax.spines[s].set_visible(False)
for s in ('left', 'bottom'): ax.spines[s].set_color(GRID)
fig.text(0.02, 0.96, 'Measuring the throat the quantum way leaves it shaking, whatever its size.', fontsize=11.5, color=INK, va='top')
fig.text(0.02, 0.89, 'Full simulation: the throat with quantum measurement minus an identical run without it. Grey: the best any controller could do.', fontsize=8.5, color=INK2, va='top')
plt.subplots_adjust(left=0.12, right=0.84, top=0.8, bottom=0.16)
fig.savefig('article/fig_piece3_wobble.png'); print('rms', rms)
