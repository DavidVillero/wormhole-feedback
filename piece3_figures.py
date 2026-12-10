"""Piece 3 figure: which throat sizes each quantum limit allows.  -> article/fig_piece3_walls.png

Numbers (Planck lengths l_P), from results_quantum_walls.json and results_quantum_noise.json:
  fuel, wormhole's own negative energy: b <= 0.49/f^2;  f = 0.3 (pulse width) -> 5.4,  f = 0.1 -> 49
  measurement, formula floor: wobble 8.8 l_P -> b >= 8.8/eps: 880 (1% tolerated wobble) .. 88 (10%)
  measurement, our controller in the full solver (clean start, ell = 1e-7): steady wobble ~54 l_P -> 5,400 .. 540
  The controller's pulses also inflate the throat (in proportion to ell^2): runs at b = 1e4 l_P are lost, and at
  1e5 l_P the throat drifts 5% in 100 b.  Marked on the last row.
"""
import json
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

WOB = json.load(open('results_quantum_noise.json'))['steady_wobble_planck']['median']
FUEL, MEAS = '#257de0', '#f47230'
INK, INK2, GRID = '#191919', '#666666', '#e6e6e6'
LO, HI = 1, 1e6

rows = [  # label, colour, firm edge, loose edge, side
    ("Fuel: the wormhole's own\nnegative energy", FUEL, 5.4, 49, 'below'),
    ("Measurement: ideal\ncontroller (formula)", MEAS, 880, 88, 'above'),
    ("Measurement: our controller\n(full simulation)", MEAS, WOB/0.01, WOB/0.1, 'above'),
]

fig, ax = plt.subplots(figsize=(9, 4.0), dpi=200)
ax.set_xscale('log'); ax.set_xlim(LO, HI); ax.set_ylim(-0.6, len(rows) - 0.1); ax.invert_yaxis()
ax.axvspan(49, 88, color='#efefef', zorder=0)
ax.text(66, -0.55, 'no size\nworks', ha='center', va='top', fontsize=8.5, color=INK2)
h = 0.34
for i, (lab, col, firm, loose, side) in enumerate(rows):
    ax.text(-0.02, i, lab, ha='right', va='center', fontsize=9.5, color=INK, transform=ax.get_yaxis_transform())
    if side == 'below':
        ax.barh(i, firm - LO, left=LO, height=h, color=col, zorder=2)
        ax.barh(i, loose - firm, left=firm, height=h, color=col, alpha=0.3, zorder=2)
        ax.text(loose*1.25, i, 'up to %g–%g' % (firm, loose), va='center', fontsize=8.5, color=INK2)
    else:
        ax.barh(i, HI - firm, left=firm, height=h, color=col, zorder=2)
        ax.barh(i, firm - loose, left=loose, height=h, color=col, alpha=0.3, zorder=2)
        ax.text(loose/1.25, i, 'from %s–%s' % (f'{loose:,.0f}', f'{firm:,.0f}'), va='center', ha='right', fontsize=8.5, color=INK2)
y = len(rows) - 1 + 0.3
for x, txt in ((1e4, 'run lost'), (1e5, 'drifts 5%')):
    ax.plot([x], [y], marker='^', color=INK, ms=6, zorder=3)
    ax.text(x, y + 0.08, txt, ha='center', va='top', fontsize=8, color=INK2)
ax.text(5e3, y + 0.08, 'simulated runs (the pulses\ninflate the throat):', ha='right', va='top', fontsize=8, color=INK2)
ax.set_yticks([])
ax.set_xlabel('Throat radius, in Planck lengths (log scale)', fontsize=9.5, color=INK)
ax.tick_params(colors=INK2, labelsize=9)
ax.grid(axis='x', color=GRID, lw=0.8, zorder=0)
for s in ('top', 'right', 'left'):
    ax.spines[s].set_visible(False)
ax.spines['bottom'].set_color(GRID)
fig.text(0.02, 0.97, 'Each bar shows the throat sizes one quantum limit allows. They never overlap.', fontsize=11.5, color=INK, va='top')
fig.text(0.02, 0.905, 'Blue = fuel, allows small throats (pale: sampling window from 0.3 down to 0.1 of the throat).\n'
         'Orange = measurement, allows large throats (pale: tolerated wobble from 1% up to 10%).', fontsize=8.5, color=INK2, va='top')
plt.subplots_adjust(left=0.26, right=0.98, top=0.77, bottom=0.14)
fig.savefig('article/fig_piece3_walls.png')
print('article/fig_piece3_walls.png', 'wobble', WOB)
