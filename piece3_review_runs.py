"""Piece 3 review runs (Stage 4b).  Runs the two scenarios the first version never tested, two at a time.

  python3 piece3_review_runs.py B      boundary ladder: quantum-noise runs at a ladder of throat radii
  python3 piece3_review_runs.py A      fuel rule in the loop: the same, with the controller's pulses capped
                                        at the quantum-inequality allowance for each radius
  python3 piece3_review_runs.py X      more seeds (10 per tuning) at the radii between 10,000 and 100,000
  python3 piece3_review_runs.py L      a few 300-crossing-time runs at the radii that were still open at 100
  python3 piece3_review_runs.py list A|B|L   print the commands without running them

Runs go to runs/review/ (not committed: about 60 MB).  quantum_noise_summarise.py turns them into
results_quantum_boundary.json and results_quantum_fuelcap.json.  Finished runs are skipped.

Every run: measurement strength k = 0.73, T = 100 b, default grid, noise after the first decision.
Every noisy run has a noise-free twin of the same T, grid, tuning and (for A) the same pulse cap.
"""
import os
import subprocess
import sys
from concurrent.futures import ThreadPoolExecutor

DIR, KT, T = 'runs/review', 0.73, 100
SIZES_B = [10, 30, 100, 300, 500, 1000, 3000, 10000, 31623, 56234, 100000, 300000, 1000000, 10000000]   # radius b in l_P
LONG = {'T': 300, 'wr': 100, 'seeds': {100000: [1, 2, 3], 300000: [1, 2]}}
SEEDS_B = {100: [1, 2, 3, 4, 5], 1: [1, 2, 3]}                                           # by tuning WH_WR
# extra seeds at the radii where the outcome is not settled (added after review: 10 seeds per tuning there)
SIZES_X = [10000, 31623, 56234, 100000]
SEEDS_X = {100: [6, 7, 8, 9, 10], 1: [4, 5, 6, 7, 8, 9, 10]}
SIZES_A = [10, 30, 100, 300, 1000, 10000, 31623, 56234, 100000, 1000000]
F_A = [0.3, 0.1, 0.03]
SEEDS_A = {100: [1, 2, 3], 1: [1, 2]}
A_BUILTIN = 0.02      # the controller's own pulse limit


def cap(f, b):
    return (0.4886025119029199/f**2)**2/b**2/12.6




def jobs(which):
    out = []
    if which == 'B':
        for wr, seeds in SEEDS_B.items():
            out.append(dict(wr=wr, ell=0.0, seed=0))
            for b in SIZES_B:
                out += [dict(wr=wr, ell=1.0/b, seed=s) for s in seeds]
    elif which == 'X':
        for wr, seeds in SEEDS_X.items():
            for b in SIZES_X:
                out += [dict(wr=wr, ell=1.0/b, seed=s) for s in seeds]
    elif which == 'L':
        out.append(dict(wr=LONG['wr'], ell=0.0, seed=0, T=LONG['T']))
        for b, seeds in LONG['seeds'].items():
            out += [dict(wr=LONG['wr'], ell=1.0/b, seed=s, T=LONG['T']) for s in seeds]
    else:
        for wr, seeds in SEEDS_A.items():
            for f in F_A:
                for b in SIZES_A:
                    if cap(f, b) >= A_BUILTIN:
                        continue          # cap above the controller's own limit: identical to the uncapped B run
                    out.append(dict(wr=wr, ell=0.0, seed=0, f=f, cap_ell=1.0/b))
                    out += [dict(wr=wr, ell=1.0/b, seed=s, f=f, cap_ell=1.0/b) for s in seeds]
    return out


def tag(j):
    return 'ell%g_k%g_s%d_v%g_T%g%s%s' % (j['ell'], KT, j['seed'], 1.0, j.get('T', T), ('_wr%g' % j['wr']) if j['wr'] != 1 else '',
                                         ('_f%g_c%g' % (j['f'], j['cap_ell'])) if 'f' in j else '')


def command(j):
    env = {'QN_DIR': DIR}
    if j['wr'] != 1:
        env['WH_WR'] = '%g' % j['wr']
    if 'f' in j:
        env['QN_F'] = repr(j['f']); env['QN_CAP_ELL'] = repr(j['cap_ell'])
    return env, [sys.executable, 'quantum_noise_run.py', repr(j['ell']), repr(KT), str(j['seed']), str(j.get('T', T)), '1']


def run(j):
    path = '%s/qnoise_%s.npz' % (DIR, tag(j))
    if os.path.exists(path):
        return
    env, cmd = command(j)
    e = dict(os.environ); e.pop('WH_WR', None); e.update(env)
    r = subprocess.run(cmd, env=e, capture_output=True, text=True)
    with open(DIR + '/log.txt', 'a') as fh:
        fh.write((r.stdout.strip() or ('FAILED ' + tag(j) + ' ' + r.stderr[-300:])) + '\n')


if __name__ == '__main__':
    os.makedirs(DIR, exist_ok=True)
    if sys.argv[1] == 'list':
        for j in jobs(sys.argv[2]):
            env, cmd = command(j)
            print(' '.join('%s=%s' % kv for kv in env.items()), ' '.join(cmd[1:]))
    else:
        with ThreadPoolExecutor(int(os.environ.get('JOBS', 2))) as ex:
            list(ex.map(run, jobs(sys.argv[1])))
