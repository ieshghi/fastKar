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
	"""the negative binomial dispersion theta, by maximum likelihood, from bins where no
	integration is expected (quiet bins).

	X: counts, amplicon bins (rows) x quiet bins (columns); v_rows, v_cols: their coverages.
	Model:
	    X[r, c] ~ NB(mean = level_r v_r v_c, theta)
	with one free level per row, since the amount of background differs between amplicon bins.

	For each theta tried, the best levels solve, with mean m = level_r v_r v_c,
	    level_r = sum_c w X / sum_c w v_r v_c,   w = 1 / (1 + m / theta)
	which is iterated because w depends on the level: 50 rounds, starting from w = 1. theta
	itself is found by a bounded search on log(theta) between -2 and 8 (theta 0.14 to 2981)."""
	from scipy.optimize import minimize_scalar
	from scipy.special import gammaln
	if np.any(X.sum(1) == 0):
		empty = np.sum(X.sum(1) == 0)
		raise ValueError(f'quiet_theta: {empty} of {len(X)} amplicon bins have no '
			f'contacts with the {X.shape[1]} quiet bins, so theta cannot be fitted')
	exposure = np.asarray(v_rows, float)[:, None] * np.asarray(v_cols, float)[None, :]
	def nll(log_theta):
		theta = np.exp(log_theta)
		mean = exposure * (X.sum(1) / exposure.sum(1))[:, None]
		for _ in range(50):
			w = 1 / (1 + mean / theta)
			level = (w * X).sum(1) / (w * exposure).sum(1)
			mean = exposure * level[:, None]
		log_p = (gammaln(X + theta) - gammaln(theta) - gammaln(X + 1)
			+ theta * np.log(theta / (theta + mean))
			+ X * np.log(mean / (theta + mean)))
		return -log_p.sum()
	return float(np.exp(minimize_scalar(nll, bounds=(-2, 8), method='bounded').x))

#### topology inference: what is recorded about the sampled karyotypes (no effect on the search)

def copies_of(g, nodes):
	"""the copies of the given nodes (graph node ids), each named by the first end of its left
	half: kar.wid at these ends says which walk each copy is on"""
	left_half = np.asarray(g.side_of_uid) == 0
	return jnp.asarray(2 * np.nonzero(left_half & np.isin(g.node_of_uid, nodes))[0])

def circular_fraction(g, hic, amplicon_bin, excluded_nodes=()):
	"""kar -> share of the amplicon bin's copy-bp that is on circular walks (manuscript:
	circular fraction).
	excluded_nodes: circles that hold a copy of one of these nodes do not count. With the nodes
	next to the centromeres, this is the share on circles without a centromere (manuscript:
	predicted ecDNA fraction)."""
	n_ends = 2 * g.nu
	# bp of the amplicon bin on every half-node copy, stored at the half's first end
	in_bin = np.asarray(hic.bin_of_tile)[np.asarray(hic.tc_tile)] == amplicon_bin
	bp = np.zeros(n_ends)
	np.add.at(bp, 2 * np.asarray(hic.tc_uid)[in_bin], np.asarray(hic.tc_w)[in_bin])
	assert bp.sum() > 0, 'circular_fraction: no tile copies in the amplicon bin'
	bp = jnp.asarray(bp)
	excluded = copies_of(g, excluded_nodes)
	def f(kar):
		# per walk id: 1 if the walk counts, and its bp of the amplicon bin
		counts = jnp.zeros(n_ends).at[kar.wid].max(kar.iscyc.astype(float))
		counts = counts.at[kar.wid[excluded]].set(0.0)
		walk_bp = walk_sum(kar, bp)
		return jnp.sum(walk_bp * counts) / walk_bp.sum()
	return f

def centromere_links(g, gene_nodes, centromeres):
	"""per chromosome, a score kar -> number of copies of the gene nodes on a walk that also
	holds that chromosome's centromere. centromeres: dict chromosome -> ids of the nodes next to
	its centromere; a walk with a copy of one of them holds the centromere"""
	gene = copies_of(g, gene_nodes)
	def links(nodes):
		centromere = copies_of(g, nodes)
		def f(kar):
			same_walk = kar.wid[gene][:, None] == kar.wid[centromere][None, :]
			return jnp.sum(jnp.any(same_walk, axis=1)).astype(float)
		return f
	return [links(nodes) for nodes in centromeres.values()]

def copy_metrics(g, gene_nodes, window=(1e6, 1e8), per_decade=10):
	"""(counts, mean_g): how the copies of the gene nodes are spread over the walks, and along
	them.

	counts: one score per rank: the number of copies on the walk with the most copies, on the
	walk with the second most, ... (0 when there are no more walks with a copy). There are as
	many ranks as copies.

	mean_g: a score, the clustering of the copies along the linear walks. Take all pairs of
	copies on the same linear walk, and sort them by their distance into bins evenly spaced in
	log(distance) (window in bp, per_decade bins per factor 10). For each bin,
	    g = number of pairs / number expected if the copies were placed at random
	and mean_g is the mean of g over the bins (without those where no pair is expected).
	1 = random, more = clustered; nan if no linear walk has two copies.
	Expected number: n points placed at random on a walk of length L form n (n - 1) / 2 pairs,
	and a pair is at distance s with density 2 (L - s) / L^2. So the bin from s1 to s2 expects
	    n (n - 1) / L^2 x integral from s1 to s2 of (L - s) ds
	pairs on that walk; this is summed over the walks. The position of a copy is the midpoint of
	its node."""
	# the second end of the left half is the middle of the node
	midpoint = copies_of(g, gene_nodes) + 1
	n = len(midpoint)
	assert n > 1, 'copy_metrics: fewer than two copies of the gene nodes'
	n_ends = 2 * g.nu

	def ranked_count(rank):
		def f(kar):
			walk = kar.wid[midpoint]
			on_walk = jnp.zeros(n_ends).at[walk].add(1.0)
			# list each walk once: at its first copy; the other copies get 0
			first_copy = jnp.full(n_ends, n).at[walk].min(jnp.arange(n))
			count = jnp.where(first_copy[walk] == jnp.arange(n), on_walk[walk], 0.0)
			return -jnp.sort(-count)[rank]
		return f

	log_window = np.log10(window)
	n_bins = int(round((log_window[1] - log_window[0]) * per_decade))
	edges = jnp.asarray(10 ** np.linspace(log_window[0], log_window[1], n_bins + 1))
	first, second = (jnp.asarray(index) for index in np.triu_indices(n, 1))  # all pairs

	def mean_g(kar):
		position, walk, L = kar.coord[midpoint], kar.wid[midpoint], kar.L[midpoint]
		linear = ~kar.iscyc[midpoint]
		# observed pairs per distance bin
		distance = jnp.abs(position[first] - position[second])
		k = jnp.searchsorted(edges, distance) - 1
		counted = (walk[first] == walk[second]) & linear[first] & (k >= 0) & (k < n_bins)
		pairs = jnp.zeros(n_bins).at[jnp.clip(k, 0, n_bins - 1)].add(counted.astype(float))
		# expected pairs. Summing over copies instead of walks: each of the n copies of a
		# walk contributes n - 1 (the others on it), together n (n - 1). The integral of
		# (L - s) is L s - s^2 / 2, with s at most L
		others = (walk[:, None] == walk[None, :]).sum(1) - 1
		s = jnp.minimum(edges[None, :], L[:, None])
		integral = jnp.diff(L[:, None] * s - s ** 2 / 2, axis=1)
		expected = ((linear * others / L ** 2)[:, None] * integral).sum(0)
		possible = expected > 0
		g_of_bin = jnp.where(possible, pairs / jnp.where(possible, expected, 1.0), 0.0)
		mean = g_of_bin.sum() / jnp.maximum(possible.sum(), 1)
		return jnp.where(possible.any(), mean, jnp.nan)
	return [ranked_count(rank) for rank in range(n)], mean_g

#### topology inference: where the search proposes its moves

def focus_weights(g, nodes, share):
	"""node_weights for optimize(): how often a move is proposed at each variable node. A share
	of the proposals goes to the focus nodes, evenly: the given nodes (graph node ids, e.g. the
	amplicon) and the nodes joined to one of them by a junction. The rest is spread evenly over
	the other variable nodes."""
	nodes = np.asarray(nodes)
	# the two nodes of every junction copy
	joined = g.node_of_uid[np.asarray(g.ext).reshape(-1, 2)]
	touches = np.isin(joined, nodes).any(axis=1)
	focus_nodes = np.union1d(nodes, joined[touches])
	# node id of every variable node, from the first row of its block in a wiring
	variable_nodes = g.node_of_uid[np.asarray(g.var_a)[np.asarray(g.start)] // 2]
	n_moves = np.bincount(g.move_node, minlength=len(g.vnodes))
	focus = np.isin(variable_nodes, focus_nodes) & (n_moves > 0)
	if focus.all() or not focus.any():
		raise ValueError(f'focus_weights: {focus.sum()} of {len(focus)} variable nodes are '
			'focus nodes; the proposals can only be split if there are some of both')
	return np.where(focus, share / focus.sum(), (1 - share) / (~focus).sum())
