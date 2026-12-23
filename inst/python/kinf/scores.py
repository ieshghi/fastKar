"""Scores for optimize.py: plain ones, f(kar) -> scalar (jittable; static arrays precomputed
outside JAX), and the topology inference score amplicon_nb(), an incremental Term."""
import numpy as np
import jax
import jax.numpy as jnp
import problem as pr


def walk_sum(kar, per_end_values):
	"""sum of per-end values over the ends of each walk: array of length 2*nu indexed by walk id
	(tail state; unused ids are 0)"""
	v = jnp.asarray(per_end_values)
	return jax.ops.segment_sum(v, kar.wid, num_segments=len(v))

def n_walks(g):
	N = 2 * g.nu
	return lambda kar: jnp.zeros(N).at[kar.wid].set(1.0).sum()

def n_circular(g):
	N = 2 * g.nu
	return lambda kar: jnp.zeros(N).at[kar.wid].max(kar.iscyc.astype(float)).sum()

#### topology inference: the amplicon's contacts with the rest of the genome

def load_amplicon_bins(path):
	"""bool per data bin (bins.csv order): is it an amplicon bin? (column A of roles.csv,
	written by R .topology_setup())"""
	import pandas as pd
	return (pd.read_csv(path)['A'].astype(str).str.upper() == 'TRUE').values

def load_bin_coverage(path):
	"""coverage v_i of each data bin (bins.csv order) in the units of the conservation model: v,
	kcbp (kept copy-bp), lam (one value). Written by R .bin_coverage()."""
	import pandas as pd
	t = pd.read_csv(path)
	assert (t['bin'].values == np.arange(len(t))).all(), path
	return dict(v=t['v'].values.astype(float), kcbp=t['kcbp'].values.astype(float),
		lam=float(t['lam'].iloc[0]))

def bin_copy_bp(hic):
	"""copy-bp of every data bin in the model (width x CN)"""
	return np.bincount(np.asarray(hic.bin_of_tile)[np.asarray(hic.tc_tile)],
		weights=np.asarray(hic.tc_w), minlength=hic.nbin)

def scorable_bins(hic, cov):
	"""kept bins with coverage, kept copy-bp and copies in the model"""
	return (np.asarray(hic.bin_keep, bool) & (cov['v'] > 0) & (cov['kcbp'] > 0)
		& (bin_copy_bp(hic) > 0))

def observed_block(hic, rows, cols):
	"""observed counts of bins rows x cols (hic.x_obs holds the upper triangle)"""
	x = np.asarray(hic.x_obs, float)
	return (x + np.triu(x, 1).T)[np.ix_(rows, cols)]

def cis_block(g, hic, rows, cols, caps=(256, 512, 1024, 2048, 4096, 8192, 16384), chunk=256):
	"""(init, update): the cis contacts between the bins rows and the bins cols (index arrays,
	disjoint), without the scale s, kept up to date move by move as in problem.nll_term():
	  init(kar) -> cis block, from scratch
	  update(cis, kar_old, kar_new, i, j) -> cis block after swapping rows i, j of the
	    wiring
	Only copies on the walks through the two swapped rows change their contacts. Those in
	rows and those in cols are put into buffers of fixed size (caps), chosen separately per
	side; the rows are done chunk at a time to bound the memory."""
	K = pr.get_constants()
	assert len(rows) and len(cols) and not np.intersect1d(rows, cols).size
	n_rows, n_cols = len(rows), len(cols)
	bin_of_copy = np.asarray(hic.bin_of_tile)[np.asarray(hic.tc_tile)]
	def side(bins):
		"""the tile copies in bins: index, position of their bin in bins, first end"""
		position = np.full(hic.nbin, -1)
		position[bins] = np.arange(len(bins))
		copies = np.nonzero(position[bin_of_copy] >= 0)[0]
		first_end = 2 * np.asarray(hic.tc_uid)[copies]
		return (len(copies), jnp.asarray(copies),
			jnp.asarray(position[bin_of_copy][copies]), jnp.asarray(first_end))
	n_row_copies, row_copies, row_of, row_end = side(rows)
	n_col_copies, col_copies, col_of, col_end = side(cols)
	width = jnp.asarray(hic.tc_w)
	var_a = jnp.asarray(g.var_a)

	def block(signed_kars, r, r_used, c, c_used):
		"""sum over (kar, sign) of sign x the contacts of row_copies[r] x col_copies[c],
		summed into bins; r_used, c_used: False = padding"""
		size = min(chunk, len(r))
		n_chunks = -(-len(r) // size)
		pad = n_chunks * size - len(r)
		r = jnp.pad(r, (0, pad)).reshape(n_chunks, size)
		r_used = jnp.pad(r_used, (0, pad)).reshape(n_chunks, size)
		J = col_copies[c][None, :]
		def add_chunk(total, one):
			r, used = one
			I = row_copies[r][:, None]
			contacts = sum(sign * pr.pair_contacts(pr.tc_dist(hic, kar, I, J), width[I],
				width[J], pr.tc_circ(hic, kar, I, J), K=K)
				for kar, sign in signed_kars)
			contacts = jnp.where(used[:, None] & c_used[None, :], contacts, 0.0)
			by_col = jax.ops.segment_sum(contacts.T, col_of[c],
				num_segments=n_cols).T
			by_row = jax.ops.segment_sum(by_col, row_of[r], num_segments=n_rows)
			return total + by_row, None
		nothing = jnp.zeros((n_rows, n_cols))
		return jax.lax.scan(add_chunk, nothing, (r, r_used))[0]

	row_caps = [c for c in (64, ) + tuple(caps) if c < n_row_copies] + [n_row_copies]
	col_caps = [c for c in caps if c < n_col_copies] + [n_col_copies]
	def change(row_cap, col_cap):
		def f(args):
			in_rows, in_cols, kar_old, kar_new, cis = args
			r = jnp.nonzero(in_rows, size=row_cap, fill_value=0)[0]
			c = jnp.nonzero(in_cols, size=col_cap, fill_value=0)[0]
			return cis + block([(kar_new, 1.0), (kar_old, -1.0)],
				r, jnp.arange(row_cap) < in_rows.sum(),
				c, jnp.arange(col_cap) < in_cols.sum())
		return f
	versions = [change(r, c) for r in row_caps for c in col_caps]

	def init(kar):
		return block([(kar, 1.0)], jnp.arange(n_row_copies), jnp.ones(n_row_copies, bool),
			jnp.arange(n_col_copies), jnp.ones(n_col_copies, bool))
	def update(cis, kar_old, kar_new, i, j):
		walk_i, walk_j = kar_old.wid[var_a[i]], kar_old.wid[var_a[j]]
		moved = lambda end: (kar_old.wid[end] == walk_i) | (kar_old.wid[end] == walk_j)
		in_rows, in_cols = moved(row_end), moved(col_end)
		version = (jnp.searchsorted(jnp.asarray(row_caps), in_rows.sum()) * len(col_caps)
			+ jnp.searchsorted(jnp.asarray(col_caps), in_cols.sum()))
		return jax.lax.switch(version, versions, (in_rows, in_cols, kar_old, kar_new, cis))
	return init, update

def expected_block(hic, kar, cis, rows, cols):
	"""expected contacts of bins rows x cols: s (cis + background), from their cis block; nan if
	any tile has a negative background (problem.trans_model())"""
	num, Q, s = pr.trans_model(hic, kar)
	bin_num = jax.ops.segment_sum(num, jnp.asarray(hic.bin_of_tile), num_segments=hic.nbin)
	background = bin_num[rows][:, None] * bin_num[cols][None, :] / Q
	return s * (cis + background)

def contact_vector(g, hic, amplicon_bin, cov):
	"""the coverage-normalized contacts of the amplicon bin a with every other scorable bin b,
	observed and predicted (cli.py writes them to best_vec.tsv for R call_integrations()): dict
	of
	  bins  the bins b
	  X     raw counts n_ab
	  Y     observed y_ab = n_ab / (v_a v_b)
	  pred  kar -> predicted y_ab = M_ab / (lam cn_a lam cn_b)
	cov: load_bin_coverage(): v = coverage of a bin in the units of the conservation model, lam
	= observed contact ends per kept copy-bp; cn = copy-bp of a bin. By conservation every
	copy-bp has the same number of contact ends whatever the walks, so neither side's coverage
	depends on the wiring."""
	v, lam, cn = cov['v'], cov['lam'], bin_copy_bp(hic)
	ok = scorable_bins(hic, cov)
	assert ok[amplicon_bin], 'the amplicon bin is masked or has no coverage'
	ok[amplicon_bin] = False
	rows, cols = np.array([amplicon_bin]), np.nonzero(ok)[0]
	cis, _ = cis_block(g, hic, rows, cols)
	x = observed_block(hic, rows, cols)[0]
	model_coverage = lam * cn[amplicon_bin] * lam * jnp.asarray(cn[cols])
	pred = jax.jit(lambda kar:
		expected_block(hic, kar, cis(kar), rows, cols)[0] / model_coverage)
	return dict(bins=cols, X=x, Y=x / (v[amplicon_bin] * v[cols]), pred=pred)

def amplicon_nb(g, hic, amplicon, cov, theta, info=False):
	"""NB score of every amplicon bin a (amplicon: bool per bin) against every scorable bin b
	off the amplicon (the home chromosome included), as an incremental Term: raw counts
	  n_ab ~ NB(mean = v_a v_b M_ab / (lam cn_a lam cn_b), theta),
	M = expected contacts of the wiring; v, lam, cn as in contact_vector(). The coverage
	correction is in the mean, so the noise follows the counts and pixels without counts are
	scored too.
	theta: one value per sample (quiet_theta()). aux = (cis block, NLL): the background and the
	NLL are recomputed every move. +inf if any background is negative or the mean is 0 on a
	pixel with counts.
	info: return (Term, dict(rows, cols, X, mean = jitted kar -> NB mean, rows x cols))."""
	ok = scorable_bins(hic, cov)
	rows, cols = np.nonzero(amplicon & ok)[0], np.nonzero(~amplicon & ok)[0]
	cis_init, cis_update = cis_block(g, hic, rows, cols)
	X = jnp.asarray(observed_block(hic, rows, cols))
	per_copy_bp = cov['v'] / (cov['lam'] * np.maximum(bin_copy_bp(hic), 1))
	scale = jnp.asarray(per_copy_bp[rows][:, None] * per_copy_bp[cols][None, :])
	def mean(cis, kar):
		return scale * expected_block(hic, kar, cis, rows, cols)
	def nll(cis, kar):
		m = mean(cis, kar)
		bad = jnp.any(jnp.isnan(m)) | jnp.any((X > 0) & ~(m > 0))
		total = -jnp.sum(pr.nb_logpmf(X, jnp.maximum(m, 1e-12), theta))
		return jnp.where(bad, jnp.inf, total)
	def init(kar):
		cis = cis_init(kar)
		return cis, nll(cis, kar)
	def update(aux, kar_old, kar_new, i, j):
		cis = cis_update(aux[0], kar_old, kar_new, i, j)
		return cis, nll(cis, kar_new)
	term = pr.Term(init, lambda aux: aux[1], update)
	if not info: return term
	return term, dict(rows=rows, cols=cols, X=np.asarray(X),
		mean=jax.jit(lambda kar: mean(cis_init(kar), kar)))

def quiet_theta(X, v_rows, v_cols):
	"""maximum-likelihood NB theta of the counts X (rows x quiet bins) around the mean
	level_row v_row v_col, one free level per row"""
	from scipy.optimize import minimize_scalar
	from scipy.special import gammaln
	e = np.asarray(v_rows, float)[:, None] * np.asarray(v_cols, float)[None, :]
	def nll(log_theta):
		th = np.exp(log_theta)
		m = e * (X.sum(1) / e.sum(1))[:, None]
		for _ in range(50):
			w = 1 / (1 + m / th)
			m = e * ((w * X).sum(1) / (w * e).sum(1))[:, None]
		ll = (gammaln(X + th) - gammaln(th) - gammaln(X + 1) + th * np.log(th / (th + m))
			+ X * np.log(m / (th + m)))
		return -ll.sum()
	return float(np.exp(minimize_scalar(nll, bounds=(-2, 8), method='bounded').x))

def circular_fraction(g, hic, amplicon_bin):
	"""kar -> share of the copy-bp of the amplicon bin a (amplicon_bin) on circular walks
	(manuscript: circular fraction; tile copies weighted by their bp, tc_w)"""
	N = 2 * g.nu
	w = np.zeros(N)
	q = np.asarray(hic.bin_of_tile)[np.asarray(hic.tc_tile)] == amplicon_bin
	np.add.at(w, 2 * np.asarray(hic.tc_uid)[q], np.asarray(hic.tc_w)[q])
	assert w.sum() > 0, 'circular_fraction: no tile copies in the amplicon bin'
	w = jnp.asarray(w)
	def f(kar):
		cyc = jnp.zeros(N).at[kar.wid].max(kar.iscyc.astype(float))
		per_walk = walk_sum(kar, w)
		return jnp.sum(per_walk * cyc) / per_walk.sum()
	return f

def acentric_fraction(g, hic, amplicon_bin, centromere_nodes):
	"""kar -> share of the copy-bp of the amplicon bin a on circular walks that hold no copy of
	a centromere-flank node (manuscript: predicted ecDNA fraction); circular_fraction() without
	the circles that carry a centromere. centromere_nodes: node ids of all flank nodes"""
	N = 2 * g.nu
	w = np.zeros(N)
	q = np.asarray(hic.bin_of_tile)[np.asarray(hic.tc_tile)] == amplicon_bin
	np.add.at(w, 2 * np.asarray(hic.tc_uid)[q], np.asarray(hic.tc_w)[q])
	assert w.sum() > 0, 'acentric_fraction: no tile copies in the amplicon bin'
	w = jnp.asarray(w)
	side = np.asarray(g.side_of_uid)
	cen = jnp.asarray(2 * np.nonzero((side == 0) &
		np.isin(g.node_of_uid, centromere_nodes))[0])
	def f(kar):
		cyc = jnp.zeros(N).at[kar.wid].max(kar.iscyc.astype(float))
		centric = jnp.zeros(N).at[kar.wid[cen]].max(1.0)
		per_walk = walk_sum(kar, w)
		return jnp.sum(per_walk * cyc * (1 - centric)) / per_walk.sum()
	return f

def centromere_links(g, gene_nodes, centromeres):
	"""one term per chromosome: kar -> copies of the gene nodes on a walk that also holds a copy
	of one of the chromosome's centromere-flank nodes. centromeres: dict chromosome -> node
	ids"""
	side = np.asarray(g.side_of_uid)
	# a node copy = its left half, named by that half's first end
	ends = lambda nodes: jnp.asarray(2 * np.nonzero((side == 0) &
		np.isin(g.node_of_uid, nodes))[0])
	gene = ends(gene_nodes)
	def term(cen):
		return lambda kar: jnp.sum(jnp.any(kar.wid[gene][:, None] == kar.wid[cen][None, :],
			axis=1)).astype(float)
	return [term(ends(nodes)) for nodes in centromeres.values()]

def copy_metrics(g, gene_nodes, window=(1e6, 1e8), per_decade=10):
	"""(counts, mean_g): how the copies of the gene nodes are spread over and along the walks
	counts: list of terms, one per rank: copies on the walk with the most copies, the second
	most, ... (0 past the last walk with a copy); as many ranks as copies
	mean_g: term, the clustering of the copies along the linear walks. For a lag bin,
	  g = pairs of copies on one walk at that distance / the pairs expected with the n copies of
	  each walk (length L) placed at random on it, n (n - 1) / L^2 x integral of (L - s) ds
	with both sums over the linear walks and distances between node midpoints; mean_g = mean of
	g over the lag bins of window (bp, evenly spaced in log lag; bins without expected pairs
	left out). 1 = random, more = clustered; nan if no linear walk has two copies"""
	uid = np.nonzero((np.asarray(g.side_of_uid) == 0) & np.isin(g.node_of_uid, gene_nodes))[0]
	n = len(uid)
	assert n > 1, 'copy_metrics: fewer than two copies of the gene nodes'
	gene = jnp.asarray(2 * uid + 1)  # right end of the left half = node midpoint
	N = 2 * g.nu
	def ranked_count(rank):
		def f(kar):
			per_walk = jnp.zeros(N).at[kar.wid[gene]].add(1.0)
			# each walk's count once: at its first copy, 0 at the others
			first = jnp.full(N, n).at[kar.wid[gene]].min(jnp.arange(n))
			count = jnp.where(first[kar.wid[gene]] == jnp.arange(n),
				per_walk[kar.wid[gene]], 0.0)
			return -jnp.sort(-count)[rank]
		return f
	decades = np.log10(window)
	n_bins = int(round((decades[1] - decades[0]) * per_decade))
	edges = jnp.asarray(10 ** np.linspace(decades[0], decades[1], n_bins + 1))
	one, two = (jnp.asarray(q) for q in np.triu_indices(n, 1))
	def mean_g(kar):
		x, wid, L = kar.coord[gene], kar.wid[gene], kar.L[gene]
		linear = ~kar.iscyc[gene]
		pair = (wid[one] == wid[two]) & linear[one]
		k = jnp.searchsorted(edges, jnp.abs(x[one] - x[two])) - 1
		inside = pair & (k >= 0) & (k < n_bins)
		pairs = jnp.zeros(n_bins).at[jnp.clip(k, 0, n_bins - 1)].add(inside.astype(float))
		others = (wid[:, None] == wid[None, :]).sum(1) - 1
		s = jnp.minimum(edges[None, :], L[:, None])
		overlap = jnp.diff(L[:, None] * s - s ** 2 / 2, axis=1)
		expected = ((linear * others / L ** 2)[:, None] * overlap).sum(0)
		some = expected > 0
		ratio = jnp.where(some, pairs / jnp.where(some, expected, 1.0), 0.0)
		return jnp.where(some.any(), ratio.sum() / jnp.maximum(some.sum(), 1), jnp.nan)
	return [ranked_count(rank) for rank in range(n)], mean_g

def focus_weights(g, nodes, share):
	"""node_weights for optimize(): a share of the proposals on the variable nodes in nodes
	(graph node ids, e.g. the amplicon) or joined to one of them by a junction, the rest uniform
	over the other variable nodes"""
	ends = g.node_of_uid[np.asarray(g.ext).reshape(-1, 2)]
	core = set(int(x) for x in nodes)
	near = core | {int(y) for x, y in ends if int(x) in core}
	near |= {int(x) for x, y in ends if int(y) in core}
	vnode = g.node_of_uid[np.asarray(g.var_a)[np.asarray(g.start)] // 2]
	n_moves = np.bincount(g.move_node, minlength=len(g.vnodes))
	f = np.nonzero(np.isin(vnode, list(near)))[0]
	f = f[n_moves[f] > 0]
	w = np.full(len(g.vnodes), (1 - share) / (len(g.vnodes) - len(f)))
	w[f] = share / len(f)
	return w
