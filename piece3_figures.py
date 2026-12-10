"""Piece 3 figures, drawn from the results files (nothing typed in by hand).

  python3 piece3_figures.py
    -> article/fig_piece3_walls.png      + article/medium3/walls.png      which radii each quantum estimate allows
    -> article/fig_piece3_survival.png   + article/medium3/survival.png   Scenario B: how long each simulated run lasted

Inputs: results_quantum_walls.json (formula limits, quantum_walls.py), results_quantum_noise.json (small-noise wobble)
and results_quantum_boundary.json (ladder of radii), the last two rebuilt by quantum_noise_summarise.py.
All radii are starting throat radii b in Planck lengths.
"""
import json
import shutil
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

W = json.load(open('results_quantum_walls.json'))
N = json.load(open('results_quantum_noise.json'))
B = json.load(open('results_quantum_boundary.json'))
FUEL, MEAS = '#257de0', '#f47230'
INK, INK2, GRID = '#191919', '#666666', '#e6e6e6'
LO, HI = 1, 3e7
STIFF, DEFAULT = 'stiff (WH_WR=100)', 'default (WH_WR=1)'
num = lambda v: f'{float("%.2g" % v):,.0f}' if v >= 10 else f'{v:.1f}'      # two significant figures
num3 = lambda v: f'{float("%.3g" % v):,.0f}'


def radius_axis(ax):
    ax.set_xscale('log'); ax.set_xlim(LO, HI)
    ax.set_xticks([10.0**k for k in range(0, 8)])
    ax.set_xticklabels(['1', '10', '100', '1,000', '10,000', '100,000', '1 million', '10 million'], rotation=35, ha='right', rotation_mode='anchor')
    ax.minorticks_off()
    ax.set_xlabel('Starting throat radius, in Planck lengths (each step is ×10)', fontsize=10.5, color=INK)
    ax.tick_params(colors=INK2, labelsize=9.5)
    ax.grid(axis='x', color=GRID, lw=0.8, zorder=0)
    for s in ('top', 'right', 'left'):
        ax.spines[s].set_visible(False)
    ax.spines['bottom'].set_color(GRID)


def save(fig, name):
    fig.savefig('article/fig_piece3_%s.png' % name); shutil.copy('article/fig_piece3_%s.png' % name, 'article/medium3/%s.png' % name)
    plt.close(fig)


def ladder(tuning):
    rows = B['tunings'][tuning]['by_radius_planck']
    return [(int(b), v['summary'], v['runs']) for b, v in rows.items()]


def walls():
    f = W['fuel_wall_bmax_planck_by_f']; e = W['backaction_wall_bmin_planck_by_eps']
    inf = N['walls_planck']['measurement_inferred_from_simulated_wobble_by_tolerance']
    rows = [  # label, colour, firm edge, loose edge, side
        ('Fuel estimate, one quantum field, throat at rest', FUEL, f['0.3'], f['0.1'], 'below'),
        ('Measurement, ideal one-mode model', MEAS, e['0.01'], e['0.1'], 'above'),
        ('Radius inferred from measured wobble (%d Planck lengths)' % N['steady_wobble_planck']['median'], MEAS, inf['0.01'], inf['0.1'], 'above'),
    ]
    fig, ax = plt.subplots(figsize=(6.4, 5.9), dpi=200)
    radius_axis(ax)
    ax.set_ylim(-0.75, len(rows) + 0.75); ax.invert_yaxis(); ax.set_yticks([])
    h = 0.3
    for i, (lab, col, firm, loose, side) in enumerate(rows):
        ax.text(LO, i - 0.33, lab + (': up to %s–%s' % (num(firm), num(loose)) if side == 'below' else ''), ha='left', va='bottom', fontsize=10.5, color=INK)
        if side == 'below':
            ax.barh(i, firm - LO, left=LO, height=h, color=col, zorder=2)
            ax.barh(i, loose - firm, left=firm, height=h, color=col, alpha=0.3, zorder=2)
            x3 = f['0.03']
            ax.plot([x3, x3], [i - h/2, i + h/2], color=col, lw=2.5, zorder=3)
            ax.text(x3*1.35, i, 'up to %s with a shorter check (0.03)' % num3(x3), va='center', fontsize=10, color=INK2)
        else:
            ax.barh(i, HI - firm, left=firm, height=h, color=col, zorder=2)
            ax.barh(i, firm - loose, left=loose, height=h, color=col, alpha=0.3, zorder=2)
            ax.text(loose/1.3, i, 'from %s–%s' % (num(loose), num(firm)), va='center', ha='right', fontsize=10, color=INK2)
    # simulated runs: one marker per radius of the ladder (stiff tuning)
    y = len(rows)
    L = ladder(STIFF); n = L[0][1]['runs']
    ax.text(LO, y - 0.33, 'Simulated runs, 100 crossing times (%d per radius)' % n, ha='left', va='bottom', fontsize=10.5, color=INK)
    kinds = {'none': [], 'some': [], 'all': []}
    for b, s, _ in L:
        k = 'none' if s['alive_at_100'] == 0 else 'all' if s['alive_at_100'] == s['runs'] else 'some'
        kinds[k].append(b)
        ax.plot([b], [y], marker='o', ms=8, mew=1.6, mec=INK, mfc=INK if k == 'none' else '#ffffff' if k == 'all' else '#9a9a9a', zorder=3, ls='none')
    for k, txt in (('none', 'every run lost'), ('some', 'mixed'), ('all', 'all still open at 100')):
        if kinds[k]:
            ax.text(float(np.sqrt(min(kinds[k])*max(kinds[k]))), y + 0.3, txt, ha='center', va='top', fontsize=9.5, color=INK2)
    fig.text(0.03, 0.975, 'Which throat radii each quantum estimate allows', fontsize=13.5, color=INK, va='top')
    fig.text(0.03, 0.925, 'The estimates miss each other for the settings shown.\n'
             'Pale blue: sampling time from 0.30 to 0.10 of a crossing.\n'
             'Pale orange: allowed typical wobble (RMS) from 1% to 10% of the radius.', fontsize=10, color=INK2, va='top')
    plt.subplots_adjust(left=0.04, right=0.97, top=0.77, bottom=0.2)
    save(fig, 'walls')
    return kinds


def survival():
    """One marker per run: when it was lost, or a ring on the top line if it was still open at the end."""
    T = 100
    fig, ax = plt.subplots(figsize=(6.4, 5.6), dpi=200)
    radius_axis(ax)
    ax.set_xlim(5, HI)
    rng = np.random.default_rng(0)
    for b, s, runs in ladder(STIFF):
        k = 0
        for q in runs:
            if q['outcome'] == 'alive':
                ax.plot([b*10**(0.07*(k - (s['alive_at_100'] - 1)/2))], [T], marker='o', ms=7, mew=1.5, mec=INK, mfc='#ffffff', ls='none', zorder=3, clip_on=False)
                k += 1
            else:
                ax.plot([b*10**float(rng.uniform(-0.06, 0.06))], [q['t_lost']], marker='^' if q['outcome'] == 'expand' else 'v', ms=7, mew=0,
                        mfc=MEAS if q['outcome'] == 'expand' else INK, alpha=0.9, ls='none', zorder=3)
    ax.axhline(11, color=INK2, lw=0.8, ls=(0, (4, 3)), zorder=1)
    ax.text(HI, 12.5, 'measurement starts (time 11)', ha='right', va='bottom', fontsize=9.5, color=INK2)
    ax.set_ylim(0, T + 6); ax.set_yticks([0, 20, 40, 60, 80, 100])
    ax.set_ylabel('Time the run lasted (crossing times)', fontsize=10.5, color=INK)
    ax.grid(axis='y', color=GRID, lw=0.8, zorder=0)
    ax.plot([], [], marker='^', ms=7, mew=0, mfc=MEAS, ls='none', label='lost: throat blew open')
    ax.plot([], [], marker='v', ms=7, mew=0, mfc=INK, ls='none', label='lost: throat collapsed')
    ax.plot([], [], marker='o', ms=7, mew=1.5, mec=INK, mfc='#ffffff', ls='none', label='still open when the run ended (100)')
    leg = ax.legend(loc='center left', bbox_to_anchor=(0.0, 0.62), frameon=False, fontsize=9.5, labelcolor=INK2, handletextpad=0.3, borderaxespad=0.2)
    n = ladder(STIFF)[0][1]['runs']
    fig.text(0.03, 0.975, 'How long each simulated throat lasted under quantum measurement', fontsize=12.5, color=INK, va='top')
    fig.text(0.03, 0.925, '%d runs at each starting radius, same controller (stiff tuning), different noise.\n'
             'Runs stop at 100 crossing times. The simulated fuel has no quantum limit.' % n, fontsize=10, color=INK2, va='top')
    plt.subplots_adjust(left=0.12, right=0.96, top=0.82, bottom=0.2)
    save(fig, 'survival')


if __name__ == '__main__':
    print('walls:', walls())
    survival()
