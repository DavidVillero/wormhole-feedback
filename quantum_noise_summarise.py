"""Rebuild the Piece 3 summary numbers from the saved runs, with every estimator defined here.

  python3 quantum_noise_summarise.py [RUN_DIR]     (default runs/review, made by piece3_review_runs.py)

Writes
  results_quantum_boundary.json   Scenario B: quantum-noise runs at a ladder of throat radii
  results_quantum_fuelcap.json    Scenario A: the same with the controller's pulses capped at the quantum allowance
  results_quantum_noise.json      the small-noise wobble (b = 1e7 l_P), walls, and the earlier notes

Definitions.  b = starting throat radius.  Lengths in Planck lengths l_P; times in light-crossing times of one
starting radius (the solver's unit).  ell = l_P/b.  R(t) = throat radius in units of b (R = 1 at the start).
Each noisy run has a noise-free "twin": same tuning, length T, grid and pulse cap, no noise.
  outcome        alive = the radius stayed inside 0.5..2 for the whole run (T = 100);  collapse = it fell below 0.5;
                 expand = it rose above 2 (control_solver.evolve stops there).  t_lost = when.
                 Noise and control both start at t = 11 (controller at d = 1 ignores the first 10), so a run lost
                 at t_lost lasted t_lost - 11 under quantum measurement.
  growth         R(T) - 1: change of the radius between start and end, as a fraction of the start.  Survivors only.
  growth_twin    the same for the twin.  growth_vs_twin = R(T) - R_twin(T).
  wobble         root-mean-square of the signed difference R(t) - R_twin(t) over 20 <= t <= T.  Survivors only.
                 Quoted in l_P (divide by ell) and as a fraction of b.  It is a time RMS of one run; it includes
                 any mean offset or slow growth relative to the twin.
  wobble_sd      the same with the window's mean difference removed (centred standard deviation).
  max_excursion  largest |R(t) - R_twin(t)| over the same window.
  fast_jitter    standard deviation of the difference after subtracting its 5 b centred moving average.
  drift_rate     least-squares slope of R(t) - R_twin(t) over 20 <= t <= T, per crossing time.
  pulse_rms      root-mean-square pulse amplitude a over t >= 20;  saturated = number of decisions clipped at a_max.
"""
import glob
import json
import math
import os
import sys
import numpy as np

T_ON, T_WOB, Q0 = 11.0, 20.0, 1.0/math.sqrt(0.1995*1.18)      # q0 = 2.06 l_P
C_QI = math.sqrt(3/(4*math.pi))                               # fuel ceiling b <= C_QI l_P / f^2
ALPHA = 12.6                                                  # peak pulse density per unit amplitude, in background densities


def r3(v, n=3):
    return None if v is None or not np.isfinite(v) else float('%.*g' % (n, v))


def load(run_dir):
    runs = []
    for p in sorted(glob.glob(run_dir + '/qnoise_*.npz')):
        d = np.load(p)
        if 'ell' not in d.files:
            continue
        runs.append({'path': p, 't': d['t'], 'R': d['R0'], 'outcome': str(d['outcome']), 'life': float(d['lifetime']),
                     'la_t': d['launch_t'], 'la': d['launch_a'], 'a_max': float(d['a_max']), 'sat': int(d['sat']),
                     'ell': float(d['ell']), 'seed': int(d['seed']), 'T': float(d['T']), 'wr': float(d['wr']), 'dx': float(d['dx']),
                     'f': float(d['cap_f']), 'cap_ell': float(d['cap_ell']) if float(d['cap_f']) else 0.0})
    return runs


def twin_of(runs, r):
    for q in runs:
        if q['ell'] == 0 and (q['wr'], q['T'], q['dx'], q['f']) == (r['wr'], r['T'], r['dx'], r['f']) and \
                (not r['f'] or abs(q['cap_ell'] - r['cap_ell']) < 1e-12*r['cap_ell']):
            return q
    return None


def stats(r, tw):
    ell = r['ell'] if r['ell'] else (r['cap_ell'] or 1.0)
    alive = r['outcome'] == 'alive'
    late = r['la_t'] >= T_WOB
    out = {'seed': r['seed'], 'outcome': r['outcome'], 't_lost': None if alive else r3(r['life'], 4),
           'lasted_under_measurement': None if alive else r3(r['life'] - T_ON, 3),
           'max_radius_change': r3(float(np.max(np.abs(r['R'] - 1)))),
           'pulse_rms': r3(float(np.sqrt(np.mean(r['la'][late]**2)))) if late.any() else None,
           'pulse_max': r3(float(np.max(np.abs(r['la'])))) if len(r['la']) else None,
           'decisions': int(len(r['la'])), 'saturated': r['sat'], 'a_max': r3(r['a_max'])}
    if alive:
        out['growth'] = r3(float(r['R'][-1] - 1))
    if alive and tw is not None and tw['outcome'] == 'alive' and r['ell']:
        n = min(len(r['t']), len(tw['t'])); t = r['t'][:n]; d = r['R'][:n] - tw['R'][:n]
        w = t >= T_WOB
        k = int(round(5.0/(t[1] - t[0]))); sm = np.convolve(d, np.ones(k)/k, 'same'); hp = (d - sm)[w][k:-k]
        out.update({'growth_twin': r3(float(tw['R'][-1] - 1)), 'growth_vs_twin': r3(float(d[-1])),
                    'wobble_frac': r3(float(np.sqrt(np.mean(d[w]**2)))), 'wobble_planck': r3(float(np.sqrt(np.mean(d[w]**2))/ell)),
                    'wobble_sd_planck': r3(float(d[w].std()/ell)), 'max_excursion_planck': r3(float(np.abs(d[w]).max()/ell)),
                    'fast_jitter_planck': r3(float(hp.std()/ell)), 'drift_rate_frac_per_b': r3(float(np.polyfit(t[w], d[w], 1)[0]))})
    return out


def tune(wr):
    return 'stiff (WH_WR=100)' if wr == 100 else 'default (WH_WR=1)' if wr == 1 else 'WH_WR=%g' % wr


def group(rows):
    n = len(rows); al = [q for q in rows if q['outcome'] == 'alive']
    g = {'runs': n, 'alive_at_100': len(al), 'collapsed': sum(q['outcome'] == 'collapse' for q in rows),
         'expanded': sum(q['outcome'] == 'expand' for q in rows)}
    lost = [q['t_lost'] for q in rows if q['t_lost'] is not None]
    if lost:
        g['t_lost_range'] = [min(lost), max(lost)]
    for key in ('growth', 'wobble_planck', 'wobble_frac'):
        v = [q[key] for q in al if q.get(key) is not None]
        if v:
            g[key + '_median'] = r3(float(np.median(v))); g[key + '_range'] = [min(v), max(v)]
    return g


def boundary(runs):
    out = {'what': 'Scenario B. Quantum measurement noise and back-action (k = 0.73) in the full solver at a ladder of starting '
                   'throat radii b, T = 100 crossing times, default grid, each run against a noise-free twin. The fuel is the '
                   'classical phantom field throughout: no fuel limit is applied in these runs.',
           'definitions': __doc__.split('Definitions.')[1].strip(), 'tunings': {}}
    for wr in sorted({r['wr'] for r in runs}, reverse=True):
        sel = [r for r in runs if r['wr'] == wr and not r['f'] and r['T'] == 100]
        tw = next((r for r in sel if r['ell'] == 0), None)
        if tw is None:
            continue
        sizes = {}
        for r in sorted([r for r in sel if r['ell'] > 0], key=lambda r: (1/r['ell'], r['seed'])):
            sizes.setdefault('%d' % round(1/r['ell']), []).append(stats(r, tw))
        tb = {'twin': {'outcome': tw['outcome'], 'growth': r3(float(tw['R'][-1] - 1)), 'pulse_rms': stats(tw, None)['pulse_rms']},
              'by_radius_planck': {b: {'summary': group(rows), 'runs': rows} for b, rows in sizes.items()}}
        full = [int(b) for b, rows in sizes.items() if all(q['outcome'] == 'alive' for q in rows)]
        none = [int(b) for b, rows in sizes.items() if not any(q['outcome'] == 'alive' for q in rows)]
        tb['largest_radius_with_no_survivor'] = max(none) if none else None
        tb['smallest_radius_with_all_surviving'] = min([b for b in full if not none or b > max(none)], default=None)
        long = [r for r in runs if r['wr'] == wr and not r['f'] and r['T'] > 100]
        if long:
            rows = {}
            for r in sorted([r for r in long if r['ell'] > 0], key=lambda r: (1/r['ell'], r['seed'])):
                q = stats(r, twin_of(runs, r))
                q['T'] = r['T']
                q['radius_change_at'] = {'%d' % tc: r3(float(r['R'][np.searchsorted(r['t'], tc - 1e-9)] - 1)) for tc in (100, 200, 300) if r['t'][-1] >= tc - 1e-6}
                rows.setdefault('%d' % round(1/r['ell']), []).append(q)
            ltw = next((r for r in long if r['ell'] == 0), None)
            tb['longer_runs'] = {'note': 'same set-up run for 300 crossing times against a 300-long twin (a different grid from the 100-long runs, '
                                         'so compare each run with its own twin only)',
                                 'twin': None if ltw is None else {'outcome': ltw['outcome'], 't_lost': None if ltw['outcome'] == 'alive' else r3(ltw['life'], 4),
                                          'radius_change_at': {'%d' % tc: r3(float(ltw['R'][np.searchsorted(ltw['t'], tc - 1e-9)] - 1)) for tc in (100, 200, 300) if ltw['t'][-1] >= tc - 1e-6}},
                                 'by_radius_planck': rows}
        out['tunings'][tune(wr)] = tb
    return out


def fuelcap(runs, bnd):
    out = {'what': 'Scenario A. The same runs with the controller\'s pulses capped at the flat-space quantum-inequality allowance '
                   'for each radius and sampling time f b: a <= (0.489/f^2)^2 (l_P/b)^2 / 12.6. Noise-free twins carry the same cap.',
           'cannot_show': 'The background phantom field stays classical. It needs more negative energy than the same allowance for '
                          'b > 0.489/f^2 l_P (5.4, 49, 543 l_P at f = 0.3, 0.1, 0.03), and no simulation of this field can enforce that. '
                          'So a surviving run here would not be a wormhole that obeys the fuel rule; it would only be a controller that does. '
                          'The quiet twin\'s need for pulses is set by the grid\'s own error, which does not shrink with b, so where the cap '
                          'is far below it the twin is lost too and the loss says nothing about quantum noise.',
           'background_ceiling_planck_by_f': {'%g' % f: r3(C_QI/f**2, 4) for f in (0.3, 0.1, 0.03)},
           'cap_formula': 'a_max = min(0.02, (0.489/f^2)^2 / (12.6 b^2)), b in l_P; 0.02 is the controller\'s built-in limit',
           'tunings': {}}
    for wr in sorted({r['wr'] for r in runs}, reverse=True):
        tb = {}
        unc = bnd['tunings'].get(tune(wr), {}).get('by_radius_planck', {})
        for f in (0.3, 0.1, 0.03):
            rows = {}
            sel = [r for r in runs if r['wr'] == wr and r['f'] == f and r['T'] == 100]
            for b in sorted({round(1/r['cap_ell']) for r in sel}):
                grp = [r for r in sel if round(1/r['cap_ell']) == b]
                tw = next((r for r in grp if r['ell'] == 0), None)
                noisy = [stats(r, tw) for r in sorted(grp, key=lambda r: r['seed']) if r['ell'] > 0]
                cap = (C_QI/f**2)**2/b**2/ALPHA
                u = unc.get('%d' % b)
                row = {'pulse_cap': r3(cap), 'cap_in_units_of_ell': r3(cap*b),
                       'background_within_allowance': bool(b <= C_QI/f**2),
                       'quiet_twin': None if tw is None else {k: stats(tw, None)[k] for k in ('outcome', 't_lost', 'saturated', 'decisions', 'pulse_max')},
                       'noisy': {'summary': group(noisy), 'runs': noisy},
                       'uncapped_noisy_alive': None if u is None else '%d of %d' % (u['summary']['alive_at_100'], u['summary']['runs'])}
                q = row['quiet_twin']; a = row['noisy']['summary']['alive_at_100']
                row['verdict'] = ('held' if a == len(noisy) else 'held in %d of %d' % (a, len(noisy))) if a else \
                    ('lost: the cap alone loses the quiet twin' if q and q['outcome'] != 'alive' else
                     'lost with noise; quiet twin held under the same cap')
                rows['%d' % b] = row
            over = {}
            for bk, u in unc.items():      # uncapped runs that were still open at 100: how far their pulses exceed this allowance
                al = [q for q in u['runs'] if q['outcome'] == 'alive' and q['pulse_rms']]
                if al:
                    c0 = (C_QI/f**2)**2/int(bk)**2/ALPHA
                    over[bk] = {'pulse_rms_over_cap': [r3(min(q['pulse_rms'] for q in al)/c0, 2), r3(max(q['pulse_rms'] for q in al)/c0, 2)],
                                'pulse_max_over_cap': [r3(min(q['pulse_max'] for q in al)/c0, 2), r3(max(q['pulse_max'] for q in al)/c0, 2)]}
            held = [int(bk) for bk, row in rows.items() if row['quiet_twin'] and row['quiet_twin']['outcome'] == 'alive']
            tb['f=%g' % f] = {'cap_not_binding_below_planck': r3(C_QI/f**2/math.sqrt(ALPHA*0.02), 3),
                              'largest_radius_where_capped_quiet_twin_held': max(held) if held else None,
                              'capped_noisy_runs': sum(row['noisy']['summary']['runs'] for row in rows.values()),
                              'capped_noisy_runs_held': sum(row['noisy']['summary']['alive_at_100'] for row in rows.values()),
                              'by_radius_planck': rows,
                              'uncapped_runs_still_open_at_100_pulses_over_this_allowance': over}
        if any(v['by_radius_planck'] for v in tb.values()):
            out['tunings'][tune(wr)] = tb
    return out


def noise(bnd):
    walls = json.load(open('results_quantum_walls.json'))
    old = json.load(open('results_quantum_noise.json')) if os.path.exists('results_quantum_noise.json') else {}
    floor = walls['throat_wobble_rms_planck_lengths']
    per, five = {}, []
    for name, tb in bnd['tunings'].items():
        rows = tb['by_radius_planck'].get('10000000', {}).get('runs', [])
        per[name] = {'s%d' % q['seed']: {k: q.get(k) for k in ('wobble_planck', 'wobble_sd_planck', 'max_excursion_planck', 'fast_jitter_planck')} for q in rows}
        five += [q['wobble_planck'] for q in rows if q['seed'] <= (3 if 'stiff' in name else 2) and q.get('wobble_planck')]
    allv = [v['wobble_planck'] for d in per.values() for v in d.values() if v['wobble_planck']]
    res = {'units': 'Planck lengths l_P unless stated; q0 = l_P/sqrt(M_eff lam) = %.2f l_P' % Q0,
           'method': 'clean start (noise after the first decision), matched twins (same T and grid), b = 1e7 l_P (ell = 1e-7, linear regime), '
                     '100 b runs, statistics over 20 <= t <= 100. Rebuilt by quantum_noise_summarise.py from the saved runs.',
           'estimators': 'wobble = time RMS of the signed noisy-minus-twin radius difference; wobble_sd = the same about its mean; '
                         'max_excursion = largest |difference|; fast_jitter = standard deviation after removing a 5 b moving average',
           'formula_floor_planck': r3(floor, 4),
           'small_noise_runs_b_1e7': per,
           'steady_wobble_planck': {'median': round(float(np.median(five))), 'range': [math.floor(min(five)), math.ceil(max(five))],
                                    'runs': 'the five first reported: stiff seeds 1-3, default seeds 1-2',
                                    'all_runs_median': round(float(np.median(allv))), 'all_runs_range': [math.floor(min(allv)), math.ceil(max(allv))],
                                    'all_runs_n': len(allv), 'ratio_to_formula_floor': r3(float(np.median(five))/floor)},
           'walls_planck': {'fuel_background_by_f': {k: r3(v, 4) for k, v in walls['fuel_wall_bmax_planck_by_f'].items()},
                            'measurement_formula_by_tolerance': {k: r3(v, 4) for k, v in walls['backaction_wall_bmin_planck_by_eps'].items()},
                            'measurement_inferred_from_simulated_wobble_by_tolerance': {e: r3(float(np.median(five))/float(e), 3) for e in ('0.01', '0.1')},
                            'note': 'the last row is the b = 1e7 median wobble divided by a tolerated RMS fraction: an extrapolation, not a survival boundary. '
                                    'For survival see results_quantum_boundary.json'}}
    for key in ('best_measurement_strength', 'kick_model', 'fuel_cap', 'retracted'):
        if key in old:
            res.setdefault('earlier_notes_not_rebuilt_here', {})[key] = old[key]
    old_notes = old.get('earlier_notes_not_rebuilt_here', {})
    res.setdefault('earlier_notes_not_rebuilt_here', {}).update(old_notes)
    res['pulse_self_energy'] = 'superseded by results_quantum_boundary.json (defined growth and drift statistics per run)'
    res['review'] = 'Fable 5.2 second review, Dec 3 2026; Astra review of the Part 3 draft, Dec 9 2026 (Stage 4b)'
    return res


if __name__ == '__main__':
    run_dir = sys.argv[1] if len(sys.argv) > 1 else 'runs/review'
    runs = load(run_dir)
    bnd = boundary(runs)
    json.dump(bnd, open('results_quantum_boundary.json', 'w'), indent=1)
    cap = fuelcap(runs, bnd)
    json.dump(cap, open('results_quantum_fuelcap.json', 'w'), indent=1)
    if any('10000000' in tb['by_radius_planck'] for tb in bnd['tunings'].values()):
        json.dump(noise(bnd), open('results_quantum_noise.json', 'w'), indent=1)
    for name, tb in bnd['tunings'].items():
        print(name, '| twin growth', tb['twin']['growth'])
        for b, v in tb['by_radius_planck'].items():
            s = v['summary']
            print('  b = %9s: alive %d/%d, collapse %d, expand %d, lost at %s, growth %s, wobble %s l_P (%s of b)' % (
                b, s['alive_at_100'], s['runs'], s['collapsed'], s['expanded'], s.get('t_lost_range'), s.get('growth_range'),
                s.get('wobble_planck_range'), s.get('wobble_frac_range')))
    for name, tb in cap['tunings'].items():
        for f, v in tb.items():
            for b, row in v['by_radius_planck'].items():
                q = row['quiet_twin']
                print('  cap %s %s b = %8s: cap %.1e, quiet %s (sat %s/%s), noisy alive %d/%d lost %s -> %s' % (
                    name[:5], f, b, row['pulse_cap'], q and (q['outcome'], q['t_lost']), q and q['saturated'], q and q['decisions'],
                    row['noisy']['summary']['alive_at_100'], row['noisy']['summary']['runs'], row['noisy']['summary'].get('t_lost_range'), row['verdict']))
