"""scores.py topology scores and tracked values against independent references (dense expected map,
scipy, walk traversal), --save-wirings / --init, and cli.py --loss amplicon_rows end to end, on the
selftest problem with made-up amplicon, background and centromere labels."""
import os, sys, json, shutil, subprocess, tempfile
import numpy as np, pandas as pd
import jax, jax.numpy as jnp
from scipy.stats import nbinom
jax.config.update('jax_enable_x64', True)
here = os.path.dirname(os.path.abspath(__file__))
kin = os.path.dirname(here)
sys.path.insert(0, kin)
import problem as pr, optimize as op, scores as sc, cli

folder = os.path.join(kin, 'selftest')
g = pr.Graph.load(folder)
h = pr.HiC.load(folder, g)
res = []
def check(name, ok):
	res.append(bool(ok))
	print(('PASS ' if ok else 'FAIL ') + name, flush=True)
close = lambda a, b, tol=1e-9: np.allclose(a, b, rtol=tol, atol=0)

bs = pr.random_wirings(g, jax.random.PRNGKey(11), 20)
walks = [pr.perms_to_walks(g, pr.perms_from_wiring(g, b)) for b in bs]
width = pd.Series(g.width_uid).groupby(g.node_of_uid)
node_cn = {n: int(((g.node_of_uid == n) & (g.side_of_uid == 0)).sum())
	for n in np.unique(g.node_of_uid)}
node_width = {n: g.width_uid[g.node_of_uid == n].sum() / node_cn[n] for n in node_cn}
gene = max(node_cn, key=node_cn.get)
bin_tc = h.bin_of_tile[h.tc_tile]
copy_bp = np.bincount(bin_tc, weights=h.tc_w, minlength=h.nbin)
gene_tc = g.node_of_uid[np.asarray(h.tc_uid)] == gene
gene_bin = int(np.argmax(np.bincount(bin_tc[gene_tc], weights=h.tc_w[gene_tc],
	minlength=h.nbin)))

# amplicon = three bins from the gene's bin on; the last bin is masked
h.bin_keep = np.ones(h.nbin, bool)
h.bin_keep[-1] = False
A = np.zeros(h.nbin, bool)
A[gene_bin:gene_bin + 3] = True
A &= h.bin_keep
rng = np.random.default_rng(1)
cov = dict(v=copy_bp * 2e-5 * rng.uniform(0.6, 1.4, h.nbin), kcbp=copy_bp, lam=2e-5)
theta = 7.0

# 1. amplicon_nb == v_a v_b M_ab / (lam cn_a lam cn_b) of the dense expected map, scipy's NB
T, d = sc.amplicon_nb(g, h, A, cov, theta, info=True)
rows = np.nonzero(A)[0]
cols = np.nonzero(~A & h.bin_keep & (copy_bp > 0))[0]
check('amplicon_nb: rows and columns', (d['rows'] == rows).all() and (d['cols'] == cols).all())
x = np.triu(h.x_obs) + np.triu(h.x_obs, 1).T
check('amplicon_nb: raw counts', (d['X'] == x[np.ix_(rows, cols)]).all())
def dense_mean(b):
	M = np.asarray(pr.to_bins(h, pr.expected_map(h, pr.kar(g, b), conserve=True)))
	f = cov['v'] / (cov['lam'] * copy_bp)
	return (f[:, None] * f[None, :] * M)[np.ix_(rows, cols)]
def dense_nll(b):
	m = dense_mean(b)
	return -nbinom.logpmf(d['X'], theta, theta / (theta + m)).sum()
value = jax.jit(lambda b: T.value(T.init(pr.kar(g, b))))
finite = [b for b in bs if np.isfinite(float(value(b)))]
check(f'amplicon_nb: finite starts ({len(finite)} of {len(bs)})', len(finite) > 0)
check('amplicon_nb: mean == dense reference',
	all(close(d['mean'](pr.kar(g, b)), dense_mean(b), 1e-8) for b in finite[:5]))
check('amplicon_nb: NLL == dense reference',
	all(close(float(value(b)), dense_nll(b)) for b in finite[:5]))
check('amplicon_nb: NLL depends on the wiring', len({float(value(b)) for b in finite}) > 1)
b = finite[0]
ko = pr.kar(g, b)
aux = T.init(ko)
update = jax.jit(T.update)
for _ in range(100):
	i, j = g.moves[rng.integers(len(g.moves))]
	b = b.at[i].set(b[j]).at[j].set(b[i])
	kn = pr.kar(g, b)
	aux = update(aux, ko, kn, i, j)
	ko = kn
check('amplicon_nb: incremental == full after 100 moves',
	close(float(T.value(aux)), float(value(b)), 1e-8))

# 2. quiet_theta recovers the theta of simulated counts, whatever the levels of the rows
v_rows, v_cols = rng.uniform(50, 200, 8), rng.uniform(0.2, 2, 3000)
level = rng.uniform(0.05, 0.3, 8)
mean = (level * v_rows)[:, None] * v_cols[None, :]
for true in (2.0, 20.0):
	X = rng.negative_binomial(true, true / (true + mean))
	fit = sc.quiet_theta(X, v_rows, v_cols)
	check(f'quiet_theta: {fit:.3g} for {true:g}', abs(np.log(fit / true)) < 0.1)

def error_of(f):
	try:
		f()
	except ValueError as e:
		return str(e)
	return ''
X[2] = 0
check('quiet_theta: error if a row has no counts',
	'1 of 8 amplicon bins' in error_of(lambda: sc.quiet_theta(X, v_rows, v_cols)))
check('focus_weights: error if no variable node is a focus node',
	'focus_weights: 0 of' in error_of(lambda: sc.focus_weights(g, [], 0.75)))
check('focus_weights: error if all variable nodes are focus nodes',
	'some of both' in error_of(lambda: sc.focus_weights(g, list(node_cn), 0.75)))
weights = sc.focus_weights(g, [gene], 0.75)
check('focus_weights: the focus nodes get their share', np.isclose(weights.sum(), 1)
	and np.isclose(weights[weights == weights[g.vnodes.index(gene)]].sum(), 0.75))

# 3. circular_fraction, without and with excluded nodes == the walks' copies of the bin's nodes
bin_node_bp = pd.Series(h.tc_w[bin_tc == gene_bin]).groupby(
	g.node_of_uid[np.asarray(h.tc_uid)[bin_tc == gene_bin]]).sum()
per_copy = {n: bp / node_cn[n] for n, bp in bin_node_bp.items()}
def walk_fraction(wk, circ, flank):
	bp = np.array([sum(per_copy.get(abs(n), 0) for n in w) for w in wk])
	centric = np.array([any(abs(n) in flank for n in w) for w in wk])
	return bp[np.array(circ, bool) & ~centric].sum() / bp.sum()
uniform = all(len(set(np.round(np.bincount(np.asarray(h.tc_uid)[bin_tc == gene_bin],
	weights=h.tc_w[bin_tc == gene_bin], minlength=g.nu)[(g.node_of_uid == n) &
	(g.side_of_uid == s)], 6))) == 1 for n in per_copy for s in (0, 1))
check('reference: the copies of a node are alike in the gene bin', uniform)
circular = jax.jit(sc.circular_fraction(g, h, gene_bin))
total = [float(circular(pr.kar(g, b))) for b in bs]
check('circular_fraction == walk traversal',
	np.allclose(total, [walk_fraction(*w, set()) for w in walks]))
check('circular_fraction varies over the wirings', len(set(np.round(total, 6))) > 1)
differs = False
for flank in node_cn:
	f = jax.jit(sc.circular_fraction(g, h, gene_bin, [flank]))
	without = [float(f(pr.kar(g, b))) for b in bs]
	differs |= not np.allclose(without, total)
	check(f'circular_fraction == walk traversal, without circles holding node {flank}',
		np.allclose(without, [walk_fraction(*w, {flank}) for w in walks]))
check('circular_fraction changes with some excluded node', differs)
f = sc.circular_fraction(g, h, gene_bin, [])
check('circular_fraction: excluding no nodes changes nothing',
	np.allclose([float(f(pr.kar(g, b))) for b in bs], total))

# 4. copy_metrics == copies per walk and pair distances of the walks
window = (1e5, 1e8)
counts, mean_g = sc.copy_metrics(g, [gene], window=window, per_decade=5)
edges = 10 ** np.linspace(5, 8, 16)
def walk_mean_g(wk, circ):
	pairs, expected = np.zeros(15), np.zeros(15)
	for w, c in zip(wk, circ):
		if c: continue
		end = np.cumsum([node_width[abs(n)] for n in w])
		left = [g.width_uid[(g.node_of_uid == abs(n)) & (g.side_of_uid == (n < 0))][0] for n in w]
		start = end - [node_width[abs(n)] for n in w]
		mid = (start + left)[[abs(n) == gene for n in w]]
		n, L = len(mid), end[-1]
		lag = np.abs(mid[:, None] - mid[None, :])[np.triu_indices(n, 1)]
		pairs += np.histogram(lag, edges)[0]
		s = np.minimum(edges, L)
		expected += n * (n - 1) / L ** 2 * np.diff(L * s - s ** 2 / 2)
	some = expected > 0
	return (pairs[some] / expected[some]).mean() if some.any() else np.nan
ranked = jax.jit(lambda b: jnp.stack([t(pr.kar(g, b)) for t in counts]))
def walk_counts(wk):
	n = sorted((sum(abs(k) == gene for k in w) for w in wk), reverse=True)
	return (n + [0] * len(counts))[:len(counts)]
check('copy_metrics: copies per walk',
	all((np.asarray(ranked(b)) == walk_counts(w[0])).all() for b, w in zip(bs, walks)))
got = np.array([float(mean_g(pr.kar(g, b))) for b in bs])
want = np.array([walk_mean_g(*w) for w in walks])
check(f'copy_metrics: mean g ({np.isfinite(want).sum()} wirings with a pair)',
	np.isfinite(want).any() and np.allclose(got, want, equal_nan=True))

# 5. keep_wirings: the wiring after every block; does not change the search
quiet = lambda s: None
run = lambda **k: op.optimize(g, [T], T=1.0, chains=2, steps=100, block=25, seed=3, log=quiet,
	init=[np.asarray(b) for b in finite[:2]], history_every=25, reinit_every=0, **k)
r, r0 = run(keep_wirings=True), run()
trace = r['wiring_trace']
check('keep_wirings: shape', trace.shape == (2, 4, len(g.var_a)) and 'wiring_trace' not in r0)
check('keep_wirings: last block == final wiring', (trace[:, -1] == r['wiring']).all())
check('keep_wirings: same search', (r['wiring'] == r0['wiring']).all()
	and close(r['E'], r0['E']))
E = r['history']['E'].reshape(2, -1)[:, 1:]
check('keep_wirings: NLL of every stored wiring == history',
	close([[float(value(jnp.asarray(b, int))) for b in c] for c in trace], E, 1e-8))

# 6. cli.py --loss amplicon_rows on the same problem; --init from its wirings
tmp = tempfile.mkdtemp()
try:
	p = os.path.join(tmp, 'problem')
	shutil.copytree(folder, p)
	bins = pd.read_csv(p + '/bins.csv', index_col=0, dtype={'seqnames': str})
	bins['keep'] = h.bin_keep
	# the columns count as another chromosome, so that all of them are quiet
	bins['seqnames'] = np.where(A, '1', '2')
	bins.to_csv(p + '/bins.csv')
	pd.DataFrame(dict(bin=range(h.nbin), chr=(~A).astype(int), A=A, B=~A & h.bin_keep)).to_csv(
		p + '/roles.csv', index=False)
	pd.DataFrame(dict(bin=range(h.nbin), v=cov['v'], kcbp=copy_bp, lam=cov['lam'])).to_csv(
		p + '/bin_coverage.csv', index=False)
	pd.DataFrame(dict(chr=bins.seqnames.values, bin=range(h.nbin), near_breakend=False)).to_csv(
		p + '/bin_table.tsv', sep='\t', index=False)
	flank = [n for n in node_cn if n != gene][0]
	pd.DataFrame(dict(node=[flank], chr=['1'])).to_csv(p + '/centromere_nodes.tsv', sep='\t',
		index=False)
	for name, v in (('amplicon_bin', gene_bin), ('amplicon_nodes', gene), ('gene_nodes', gene)):
		open(f'{p}/{name}.txt', 'w').write(f'{v}\n')
	def run_cli(out, *args):
		return subprocess.run([sys.executable, kin + '/cli.py', p, out, '--loss',
			'amplicon_rows', '--method', 'mcmc', '--chains', '2', '--steps', '100', '--block', '50',
			'--save-wirings', '1', *args], capture_output=True, text=True)
	out = tmp + '/out'
	q = run_cli(out)
	check('cli amplicon_rows: exit 0', q.returncode == 0)
	if q.returncode: print(q.stdout[-2000:], q.stderr[-3000:])
	s = json.load(open(out + '/summary.json'))
	best = pd.read_csv(out + '/best_rows.tsv.gz', sep='\t')
	th = s['theta']
	check('cli: best_E == NB NLL of best_rows.tsv.gz',
		close(-nbinom.logpmf(best.x, th, th / (th + best['mean'])).sum(), s['best_E'], 1e-6))
	check('cli: best_E == recomputed NLL', close(s['recomputed'][0], s['best_E'], 1e-8))
	check('cli: theta == quiet_theta of the scored pixels',
		close(th, sc.quiet_theta(d['X'], cov['v'][rows], cov['v'][cols]), 1e-6))
	cold = pd.read_csv(out + '/cold.tsv', sep='\t')
	check('cli: ecdna_frac <= tile_circ, no NA', cold.ecdna_frac.notna().all()
		and (cold.ecdna_frac <= cold.tile_circ + 1e-12).all())
	copies = np.load(out + '/copies_per_walk.npy')
	check('cli: copies per walk sum to the gene CN',
		copies.shape == (2, 100, node_cn[gene]) and (copies.sum(2) == node_cn[gene]).all())
	wirings = np.load(out + '/wirings.npy')
	given = cli.load_init(g, out + '/wirings.npy')
	check('load_init: last wiring of every chain', wirings.shape[:2] == (2, 2)
		and (np.array(given) == wirings[:, -1]).all())
	q = run_cli(tmp + '/out2', '--init', out + '/wirings.npy')
	cold2 = pd.read_csv(tmp + '/out2/cold.tsv', sep='\t') if q.returncode == 0 else None
	check('cli --init: runs from the given wirings', q.returncode == 0
		and 'given starts finite 2 of 2' in q.stdout + q.stderr)
	if q.returncode: print(q.stdout[-2000:], q.stderr[-3000:])
finally:
	shutil.rmtree(tmp)

print(f'{sum(res)} of {len(res)} passed')
sys.exit(0 if all(res) else 1)
