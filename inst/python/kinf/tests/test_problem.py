"""problem.py reproduces regression.json (frozen from the old modules); expected map == the dense
references (walk traversal, Floyd-Warshall; tests/reference.py)."""
import os, sys, json, shutil, tempfile
import numpy as np, pandas as pd
import jax, jax.numpy as jnp
jax.config.update('jax_enable_x64', True)
here = os.path.dirname(os.path.abspath(__file__))
kin = os.path.dirname(here)
sys.path.insert(0, kin)
sys.path.insert(0, here)
import problem as pr
import reference as ref

folder = os.path.join(kin, 'selftest')
R = json.load(open(os.path.join(here, 'regression.json')))
res = []
def check(name, ok):
	res.append(bool(ok))
	print(('PASS ' if ok else 'FAIL ') + name)
close = lambda a, b, tol=1e-9: np.allclose(a, b, rtol=tol, atol=0)

g = pr.Graph.load(folder)
h = pr.HiC.load(folder, g)
sn, circ = pr.read_gwalks(folder + '/truth_gwalks.json')
b_of = lambda perms: pr.wiring_from_perms(g, perms)
check('truth NLL',
	close(pr.nll(g, h, b_of(pr.walks_to_perms(g, sn, circ)), conserve=False), R['truth_nll']))
bs = [jnp.asarray(b) for b in R['b']]
check('random wirings valid (check_wiring)', all(
	len(pr.check_wiring(g, b)) == len(g.var_a) for b in bs))
rb = pr.random_wirings(g, jax.random.PRNGKey(0), 10)
check('random_wirings == frozen wirings', (np.asarray(rb) == np.array(R['b'])).all())
check('10 full NLLs', close([float(pr.nll(g, h, b, conserve=False)) for b in bs], R['nll']))
check('perms_from_wiring round trip',
	all((np.asarray(pr.wiring_from_perms(g,
		pr.perms_from_wiring(g, b))) == np.asarray(b)).all() for b in bs))
T = pr.nll_term(g, h, conserve=False)
upd = jax.jit(T.update)
b = bs[0]
ko = pr.kar(g, b)
aux = T.init(ko)
check('init NLL', close(float(T.value(aux)), R['init_nll']))
seq = []
for k in R['moves']:
	i, j = g.moves[k]
	b = b.at[i].set(b[j]).at[j].set(b[i])
	kn = pr.kar(g, b)
	aux = upd(aux, ko, kn, i, j)
	ko = kn
	seq.append(float(T.value(aux)))
check('300 incremental NLLs', close(seq, R['move_nll']))
check('incremental == full at the end',
	close(float(T.value(aux)), float(pr.nll(g, h, b, conserve=False))))
# conserved trans term: exact per move
Tc = pr.nll_term(g, h, conserve=True)
updc = jax.jit(Tc.update)
b = bs[0]
ko = pr.kar(g, b)
aux = Tc.init(ko)
for k in R['moves'][:50]:
	i, j = g.moves[k]
	b = b.at[i].set(b[j]).at[j].set(b[i])
	kn = pr.kar(g, b)
	aux = updc(aux, ko, kn, i, j)
	ko = kn
check('conserve: incremental == full after 50 moves',
	close(float(Tc.value(aux)), float(pr.nll(g, h, b, conserve=True))))
kars = []
for b in bs:
	w, c = pr.perms_to_walks(g, pr.perms_from_wiring(g, b))
	kars.append(sorted([list(map(int, k[1])), bool(k[0])] for k in (pr.canonical(a, cc) for a,
		cc in zip(w, c))))
check('canonical karyotypes', kars == R['canonical'])
w0, c0 = pr.perms_to_walks(g, pr.walks_to_perms(g, sn, circ))
check('truth walks round trip same_karyotype', pr.same_karyotype(w0, c0, sn, circ))
# masked bins (bin_keep): full NLL == manual sum over pixels between kept bins; incremental == full
hm = pr.HiC.load(folder, g)
hm.bin_keep = np.ones(hm.nbin, bool)
hm.bin_keep[[0, hm.nbin // 2]] = False
b = bs[0]
mu = pr.to_bins(hm, pr.expected_map(hm, pr.kar(g, b), conserve=False))
wm = hm.bin_w[:, None] * hm.bin_w[None, :] / np.median(hm.bin_w) ** 2
P = np.triu(np.ones((hm.nbin, hm.nbin), bool), 1) & hm.bin_keep[:, None] & hm.bin_keep[None, :]
man = -float(np.sum(np.where(P, wm * np.asarray(pr.nb_logpmf(jnp.asarray(hm.x_obs), mu, 2.0)),
	0.0)))
check('mask: full NLL == manual kept-pixel sum',
	close(float(pr.nll(g, hm, b, conserve=False)), man))
check('mask: NLL differs from unmasked',
	not close(float(pr.nll(g, hm, b, conserve=False)), float(pr.nll(g, h, b, conserve=False))))
Tm = pr.nll_term(g, hm, conserve=False)
updm = jax.jit(Tm.update)
ko = pr.kar(g, b)
aux = Tm.init(ko)
for k in R['moves'][:50]:
	i, j = g.moves[k]
	b = b.at[i].set(b[j]).at[j].set(b[i])
	kn = pr.kar(g, b)
	aux = updm(aux, ko, kn, i, j)
	ko = kn
check('mask: incremental == full after 50 moves',
	close(float(Tm.value(aux)), float(pr.nll(g, hm, b, conserve=False))))

# (b) walk traversal vs Floyd-Warshall; expected map vs the dense end-distance path
ok = True
for b in bs:
	Dw = ref.walkdist(g, b)
	Df = ref.floyd_warshall(ref.fw_costmat(g, pr.perms_from_wiring(g, b)))
	ok &= bool(jnp.all(jnp.abs(Dw - Df) <= 1e-9 * jnp.maximum(1.0, jnp.abs(Df))))
check('walkdist == Floyd-Warshall (10 wirings)', ok)
_all = jnp.arange(len(h.tc_uid))
check('expected_map == dense reference', all(close(pr.expected_map(h, pr.kar(g, b), conserve=False),
	ref.map_from_enddist(h, ref.walkdist(g, b),
		C=pr.tc_circ(h, pr.kar(g, b), _all[:, None], _all[None, :]))) for b in bs[:3]))

# (c) graph-only folder
with tempfile.TemporaryDirectory() as d:
	for f in ['nodes', 'internal_edges', 'external_edges']:
		shutil.copy(f'{folder}/{f}.csv', d)
	g3 = pr.Graph.load(d)
	check('Graph.load on 3-CSV folder',
		np.array_equal(g3.ext, g.ext) and np.array_equal(g3.var_a, g.var_a))
print(f'{sum(res)} PASS, {len(res) - sum(res)} FAIL')
