"""Piece 3 figure: which throat sizes each quantum limit allows.  -> article/fig_piece3_walls.png

Numbers (Planck lengths):
  fuel, wormhole's own negative energy: b <= 0.49/f^2, f = 0.3 (pulse width) -> 5.4; f = 0.1 -> 49
  fuel, controller pulses: b <= ~0.01 (quantum_noise_run.py with QN_CAP; needed pulse ~110 ell vs cap 2.3 ell^2)
  measurement, formula floor: wobble 8.8 l_P -> b >= 88 (10% wobble) .. 880 (1%)
  measurement, real controller in the full solver: total wobble ~140 q0 = ~290 l_P -> b >= 2900 .. 29000
"""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

FUEL, MEAS = '#257de0', '#f47230'
INK, INK2, GRID = '#191919', '#666666', '#e6e6e6'
LO, HI = 1, 1e6

rows = [  # label, colour, firm edge, loose edge, side ('below' = allowed below the edge)
    ("Fuel: the wormhole's own\nnegative energy", FUEL, 5.4, 49, 'below'),
    ("Fuel: the controller's\npulses", FUEL, None, None, 'below'),
    ("Measurement: ideal\ncontroller (formula)", MEAS, 880, 88, 'above'),
    ("Measurement: our controller\n(full simulation)", MEAS, 29000, 2900, 'above'),
]

fig, ax = plt.subplots(figsize=(9, 4.6), dpi=200)
ax.set_xscale('log'); ax.set_xlim(LO, HI); ax.set_ylim(-0.6, len(rows) - 0.4); ax.invert_yaxis()
ax.axvspan(49, 88, color='#efefef', zorder=0)
ax.text(66, -0.55, 'no size\nworks', ha='center', va='top', fontsize=8.5, color=INK2)
h = 0.34
for i, (lab, col, firm, loose, side) in enumerate(rows):
    ax.text(-0.02, i, lab, ha='right', va='center', fontsize=9.5, color=INK, transform=ax.get_yaxis_transform())
    if firm is None:
        ax.annotate('allowed only below ~0.01 Planck lengths', xy=(LO, i), xytext=(1.6, i), fontsize=9, color=INK2,
                    va='center', arrowprops=dict(arrowstyle='->', color=col, lw=2))
        continue
    if side == 'below':
        ax.barh(i, firm - LO, left=LO, height=h, color=col, zorder=2)
        ax.barh(i, loose - firm, left=firm, height=h, color=col, alpha=0.3, zorder=2)
        ax.text(loose*1.25, i, 'up to %g–%g' % (firm, loose), va='center', fontsize=8.5, color=INK2)
    else:
        ax.barh(i, HI - firm, left=firm, height=h, color=col, zorder=2)
        ax.barh(i, firm - loose, left=loose, height=h, color=col, alpha=0.3, zorder=2)
        ax.text(loose/1.25, i, 'from %s–%s' % (f'{loose:,}', f'{firm:,}'), va='center', ha='right', fontsize=8.5, color=INK2)
ax.set_yticks([])
ax.set_xlabel('Throat radius, in Planck lengths (log scale)', fontsize=9.5, color=INK)
ax.tick_params(colors=INK2, labelsize=9)
ax.grid(axis='x', color=GRID, lw=0.8, zorder=0)
for s in ('top', 'right', 'left'):
    ax.spines[s].set_visible(False)
ax.spines['bottom'].set_color(GRID)
fig.text(0.02, 0.97, 'Each bar shows the throat sizes one limit allows. None of them overlap.', fontsize=11.5, color=INK, va='top')
fig.text(0.02, 0.915, 'Blue = quantum fuel (allows small throats).  Orange = quantum measurement (allows large ones).  '
         'Pale = range from assumptions.', fontsize=8.5, color=INK2, va='top')
plt.subplots_adjust(left=0.26, right=0.98, top=0.83, bottom=0.13)
fig.savefig('article/fig_piece3_walls.png')
print('article/fig_piece3_walls.png')
