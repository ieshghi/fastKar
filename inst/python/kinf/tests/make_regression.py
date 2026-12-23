"""Freeze the selftest numbers -> regression.json (read by test_problem.py and test_optimize.py).

Same wirings, moves and search settings as the tests. Run from a clean checkout of the kinf
modules (uncommitted optimize.py changes would be frozen in); regenerate the selftest first
(scripts/make_kinf_selftest.R) when the model changes.
Usage: python -I tests/make_regression.py"""
import os, sys, json
import numpy as np
import jax
jax.config.update('jax_enable_x64', True)
here = os.path.dirname(os.path.abspath(__file__))
kin = os.path.dirname(here)
sys.path.insert(0, kin)
import problem as pr, optimize as op

folder = os.path.join(kin, 'selftest')
old = json.load(open(os.path.join(here, 'regression.json')))
g = pr.Graph.load(folder)
h = pr.HiC.load(folder, g)
sn, circ = pr.read_gwalks(folder + '/truth_gwalks.json')
out = dict(truth_nll=float(pr.nll(g, h, pr.wiring_from_perms(g, pr.walks_to_perms(g, sn, circ)),
	conserve=False)))
bs = pr.random_wirings(g, jax.random.PRNGKey(0), 10)
kars = []
for b in bs:
	w, c = pr.perms_to_walks(g, pr.perms_from_wiring(g, b))
	kars.append(sorted([list(map(int, k[1])), bool(k[0])] for k in (pr.canonical(a, cc) for a,
		cc in zip(w, c))))
out.update(b=[[int(x) for x in b] for b in bs],
	nll=[float(pr.nll(g, h, b, conserve=False)) for b in bs], canonical=kars)
# moves: the old list (np.random.RandomState(1).randint(0, len(moves), 300)); incremental NLL along
# it from wiring 0
mv = [int(x) for x in np.random.RandomState(1).randint(0, len(g.moves), 300)]
T = pr.nll_term(g, h, conserve=False)
upd = jax.jit(T.update)
b = bs[0]
ko = pr.kar(g, b)
aux = T.init(ko)
init_nll = float(T.value(aux))
seq = []
for k in mv:
	i, j = g.moves[k]
	b = b.at[i].set(b[j]).at[j].set(b[i])
	kn = pr.kar(g, b)
	aux = upd(aux, ko, kn, i, j)
	ko = kn
	seq.append(float(T.value(aux)))
out.update(moves=mv, move_nll=seq, init_nll=init_nll)
# search: as test_optimize.py section 1
r = op.optimize(g, [T], T=1.0, chains=4, steps=200, block=50, seed=1, topk=3,
	log=lambda s: None)
out['search_selftest'] = dict(note='plain MCMC on selftest: T 1, '
	'chains 4, steps 200, block 50, seed 1, topk 3',
	best_nll=float(r['best']['E']),
	best_wiring=[int(x) for x in r['best']['wiring']],
	topk_nll=[float(t['E']) for t in pr.distinct_karyotypes(g, r['top'], 3)])
assert out['moves'] == old['moves'] and out['b'] == old['b'], \
	'wirings or moves differ from the previous freeze'
json.dump(out, open(os.path.join(here, 'regression.json'), 'w'))
print('truth', out['truth_nll'], '(was', old['truth_nll'], ')',
	'search best', out['search_selftest']['best_nll'], 'best wiring same as before',
	out['search_selftest']['best_wiring'] == old['search_selftest']['best_wiring'])
