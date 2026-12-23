"""optimize.py on the selftest problem (frozen search result in regression.json); incremental
NLL; scores; plain-score runs."""
import os, sys
import numpy as np
import jax, jax.numpy as jnp
jax.config.update('jax_enable_x64', True)
here = os.path.dirname(os.path.abspath(__file__))
kin = os.path.dirname(here)
sys.path.insert(0, kin)
import problem as pr, optimize as op, scores as sc

folder = os.path.join(kin, 'selftest')
g = pr.Graph.load(folder)
h = pr.HiC.load(folder, g)
def check(name, ok): print(('PASS ' if ok else 'FAIL ') + name, flush=True)
quiet = lambda s: None

nl = pr.nll_term(g, h, conserve=False)

# 1. frozen in regression.json: same best NLL, wiring and top-3
import json
R = json.load(open(os.path.join(here, 'regression.json')))['search_selftest']
r = op.optimize(g, [nl], T=1.0, chains=4, steps=200, block=50, seed=1, topk=3,
	log=quiet)
top = [t['E'] for t in pr.distinct_karyotypes(g, r['top'], 3)]
check('frozen search: best NLL, best b, top-3',
	np.isclose(r['best']['E'], R['best_nll'], rtol=1e-10, atol=0)
	and (r['best']['wiring'] == np.array(R['best_wiring'])).all() and np.allclose(top, R['topk_nll'],
		rtol=1e-10, atol=0))

# 2. incremental vs full NLL after 300 random moves
b = pr.random_wirings(g, jax.random.PRNGKey(5), 1)[0]
aux = nl.init(op.kar(g, b))
ko = op.kar(g, b)
rng = np.random.default_rng(0)
upd = jax.jit(lambda aux, ko, kn, i, j: nl.update(aux, ko, kn, i, j))
for _ in range(300):
	i, j = g.moves[rng.integers(len(g.moves))]
	b2 = b.at[i].set(b[j]).at[j].set(b[i])
	kn = op.kar(g, b2)
	aux = upd(aux, ko, kn, i, j)
	b, ko = b2, kn
full = float(pr.nll(g, h, b, conserve=False))
inc = float(nl.value(aux))
check(f'incremental NLL after 300 moves (rel {abs(full-inc)/abs(full):.1e})',
	abs(full - inc) <= 1e-8 * abs(full))

# 3. scores
bs = pr.random_wirings(g, jax.random.PRNGKey(7), 10)
fw, fc = jax.jit(sc.n_walks(g)), jax.jit(sc.n_circular(g))
ok1 = ok2 = True
for b in bs:
	wk, circ = pr.perms_to_walks(g, pr.perms_from_wiring(g, b))
	k = op.kar(g, b)
	ok1 &= int(fw(k)) == len(wk)
	ok2 &= int(fc(k)) == int(sum(circ))
check('n_walks', ok1)
check('n_circular', ok2)

# 4. plain scores
r = op.optimize(g, [sc.n_circular(g)], T=0.5, chains=4, steps=100, block=50, seed=2, log=quiet)
check(f'n_circular run (best {r["best"]["E"]})',
	np.isfinite(r['E']).all() and np.isfinite(r['best']['E']))
r = op.optimize(g, [sc.n_circular(g)], energy=lambda v: jnp.abs(v[0] - 3), T=0.3, chains=4,
	steps=200, block=50, seed=3, history_every=25, log=quiet)
check('energy function and history', np.isfinite(r['E']).all() and r['summary']['steps'] == 200
	and r['history']['E'].shape[0] == 4 * (1 + 8))
