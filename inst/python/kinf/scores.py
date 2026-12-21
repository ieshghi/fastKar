"""Plain scores f(kar) -> scalar (jittable; static arrays precomputed outside JAX) and energy
helpers for optimize.py."""
import numpy as np
import jax
import jax.numpy as jnp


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

#### amplicon x background trans NLL
# DEPRECATED (remove once the amplicon-rows NB score is final): the NLL of
# amp_trans_nll() itself (theta, W, aux[1]); amplicon_nb() uses only its incremental cis map

def load_trans_roles(path):
	"""per-bin roles (one row per data bin, bins.csv order): chr (chromosome index), A (amplicon
	bin), B (background bin). Written by R .amplicon_background_bins()."""
	import pandas as pd
	ro = pd.read_csv(path)
	b = lambda k: (ro[k].astype(str).str.upper() == 'TRUE').values
	return dict(chr=ro['chr'].values, A=b('A'), B=b('B'))

def amp_trans_nll(g, hic, roles, theta=2.0, caps=(256, 512, 1024, 2048, 4096, 8192, 16384),
	chunk=256):
	"""NB NLL (kinf's: theta, pixel weight widthprod / median width^2, rounded counts) of the
	pixels amplicon bin x background bin on different reference chromosomes, as an incremental
	Term. Expected = depth / 2 [cis along the walks + conserved trans num_A num_B / Q], the same
	as expected_map(conserve=True), computed only on A x B: aux = (cis A x B bin map without
	depth / 2, NLL). A move changes cis only for copies on the walks through the two swapped
	rows (A and B copies on them gathered into fixed-capacity buffers, capacity by lax.switch,
	chosen per side; rows in chunks to bound memory); the trans part is rebuilt every move. Bins
	with bin_keep False are dropped. +inf if any tiled bin's trans budget is negative (negative
	trans counts; only A x B is computed, so the budgets stand for the map)."""
	import problem as pr
	K = pr.get_constants()
	am = getattr(hic, 'model', 'ratio') == 'alpha'
	keep = np.asarray(hic.bin_keep, bool)
	Ab = np.nonzero(roles['A'] & keep)[0]
	Bb = np.nonzero(roles['B'] & keep)[0]
	assert len(Ab) and len(Bb) and not np.intersect1d(Ab, Bb).size
	P = roles['chr'][Ab][:, None] != roles['chr'][Bb][None, :]
	w = hic.bin_w
	wp = w[Ab][:, None] * w[Bb][None, :] / np.median(w) ** 2
	X = (hic.x_obs + np.triu(hic.x_obs, 1).T)[np.ix_(Ab, Bb)]
	W = jnp.asarray(np.where(P, wp, 0.0))
	Xj = jnp.asarray(X)
	bin_tc = hic.bin_of_tile[hic.tc_tile]
	pos = lambda bb: np.where(np.isin(np.arange(hic.nbin), bb),
		np.searchsorted(bb, np.arange(hic.nbin)), -1)
	pA, pB = pos(Ab), pos(Bb)
	# tile copies in A / B bins
	cA, cB = np.nonzero(pA[bin_tc] >= 0)[0], np.nonzero(pB[bin_tc] >= 0)[0]
	nA, nB, kA, kB = len(cA), len(cB), len(Ab), len(Bb)
	rA, rB = jnp.asarray(pA[bin_tc][cA]), jnp.asarray(pB[bin_tc][cB])
	cAj, cBj = jnp.asarray(cA), jnp.asarray(cB)
	uA, uB = jnp.asarray(2 * hic.tc_uid[cA]), jnp.asarray(2 * hic.tc_uid[cB])
	tcw = jnp.asarray(hic.tc_w)
	bot = jnp.asarray(hic.bin_of_tile)
	Aj, Bj = jnp.asarray(Ab), jnp.asarray(Bb)
	var_a = jnp.asarray(g.var_a)
	# sum over (kar, sign) of sign x cis contacts of copies cA[sA] x cB[sB], in bins (kA, kB)
	def rect(kars, sA, vA, sB, vB):
		n = len(sA)
		size = min(chunk, n)
		m = -(-n // size)
		pad = m * size - n
		sA, vA = jnp.pad(sA, (0, pad)).reshape(m, size), jnp.pad(vA, (0, pad)).reshape(m, size)
		J = cBj[sB][None, :]
		wB = tcw[cBj[sB]][None, :]
		def body(M, q):
			s, v = q
			I = cAj[s][:, None]
			C = sum(sg * pr.pair_contacts(pr.tc_dist(hic, k, I, J), tcw[I], wB,
				pr.tc_circ(hic, k, I, J), K=K) for k, sg in kars)
			C = jnp.where(v[:, None] & vB[None, :], C, 0.0)
			R = jax.ops.segment_sum(C.T, rB[sB], num_segments=kB).T
			return M + jax.ops.segment_sum(R, rA[s], num_segments=kA), None
		return jax.lax.scan(body, jnp.zeros((kA, kB)), (sA, vA))[0]
	def nll(cis, kar):
		num, Q, s = pr.trans_model(hic, kar, K)
		nb = jax.ops.segment_sum(num, bot, num_segments=hic.nbin)
		mu = s * (cis + nb[Aj][:, None] * nb[Bj][None, :] / Q)
		# model alpha: fastKar's rule (any tile); ratio: any tiled bin's budget
		bad = jnp.isnan(s) if am else jnp.any(nb < 0)
		return jnp.where(bad, jnp.inf, -jnp.sum(W * pr.nb_logpmf(Xj, mu, theta)))
	# capacity per side, chosen independently
	capA = [c for c in (64, ) + tuple(caps) if c < nA] + [nA]
	capB = [c for c in caps if c < nB] + [nB]
	cps = [(a, b) for a in capA for b in capB]
	lA, lB = jnp.asarray(capA), jnp.asarray(capB)
	def branch(ca, cb):
		def f(x):
			mA, mB, ko, kn, cis = x
			sA = jnp.nonzero(mA, size=ca, fill_value=0)[0]
			sB = jnp.nonzero(mB, size=cb, fill_value=0)[0]
			return cis + rect([(kn, 1.0), (ko, -1.0)], sA, jnp.arange(ca) < mA.sum(),
				sB, jnp.arange(cb) < mB.sum())
		return f
	br = [branch(*c) for c in cps]
	def init(kar):
		cis = rect([(kar, 1.0)], jnp.arange(nA), jnp.ones(nA, bool), jnp.arange(nB),
			jnp.ones(nB, bool))
		return cis, nll(cis, kar)
	def update(aux, ko, kn, i, j):
		wi, wj = ko.wid[var_a[i]], ko.wid[var_a[j]]
		mA = (ko.wid[uA] == wi) | (ko.wid[uA] == wj)
		mB = (ko.wid[uB] == wi) | (ko.wid[uB] == wj)
		k = jnp.searchsorted(lA, mA.sum()) * len(capB) + jnp.searchsorted(lB, mB.sum())
		cis = jax.lax.switch(k, br, (mA, mB, ko, kn, aux[0]))
		return cis, nll(cis, kn)
	return pr.Term(init, lambda aux: aux[1], update)

def load_bin_coverage(path):
	"""coverage v_i of each data bin (bins.csv order) in the units of the conservation model: v,
	kcbp (kept copy-bp), lam (one value). Written by R .bin_coverage()."""
	import pandas as pd
	t = pd.read_csv(path)
	assert (t['bin'].values == np.arange(len(t))).all(), path
	return dict(v=t['v'].values.astype(float), kcbp=t['kcbp'].values.astype(float),
		lam=float(t['lam'].iloc[0]))

def amplicon_loss(g, hic, amplicon_bin, cov, bins=None, sigma=None, ref=None,
	caps=(256, 512, 1024, 2048, 4096, 8192, 16384), chunk=256, info=False, cen=None,
	bin_chr=None):
	"""DEPRECATED (remove once the amplicon-rows NB score is final), except the observed
	and predicted contact vector (info: Y, pred), which cli.py writes to best_vec.tsv for
	call_integrations(); the cen rows have no caller.
	Amplicon loss L_amp as an incremental Term: lognormal score of the coverage-normalized contact
	vector of the amplicon bin a (amplicon_bin) over the bins
	j != a (no normalization step, so the vector's level is scored):
	  data   Y_aj = X_aj / (v_a v_j),
	  model  Yhat_aj = M_aj / (lam cn_a  lam cn_j),
	  NLL = sum_j (log Y_aj - log Yhat_aj)^2 / (2 sigma^2)
	over the j with X_aj > 0. cov = load_bin_coverage(bin_coverage.csv) (R .bin_coverage()): v =
	data coverage per bin in conservation units (contacts of the bin's kept 10 kb bins with
	other kept 10 kb bins, own 10 kb pixel left out; the ends estimate.alpha() fits the depth
	on), lam = observed ends per kept copy-bp (genome-wide), cn = w CN per bin (the model's
	copy-bp). By conservation every copy-bp has the same number of contact ends whatever the
	walks, so neither side's coverage depends on the state (a's included) and only the contact
	vector M_aj = s (cis_aj + nb_a nb_j / Q) changes; M = expected_map(conserve=True) binned.
	bins: the j scored (default: kept bins != a with v, kcbp, cn > 0; e.g. the background bins
	of R .amplicon_background_bins(), off the amplicon, keep a move from recomputing amplicon x
	amplicon cis pairs). sigma: given, else 1.4826 MAD of the residuals at the state ref (a b
	vector); one of the two is needed. aux = (cis vector, amp_trans_nll's NLL (unused), value):
	the cis vector is amp_trans_nll's incremental cis (a move recomputes the copies on the two
	walks through the swapped rows), the trans row and the scale s are rebuilt every move
	(O(bins)); s does not cancel. +inf if the trans budget is negative (model alpha: s nan) or
	Yhat_aj <= 0 on a scored bin.
	info: return (Term, dict(sigma, bins = the j (sorted), scored = mask of the j with X_aj > 0,
	X = X_aj, Y = data Y_aj, pred = jitted kar -> Yhat_aj over bins)). cen:
	extra rows c (bins, e.g. R centromere_bins(), the centromere flanks), scored the same way
	(Y_cj = X_cj / (v_c v_j), Yhat_cj = M_cj / (lam cn_c lam cn_j)) over the j of bins on other
	chromosomes than c (bin_chr: reference chromosome per bin) and not in cen; one sigma for all
	rows (MAD over the pooled residuals at ref). Their cis rows come from a second amp_trans_nll
	(A = cen, B = those j): a move recomputes the c and j copies on the two swapped walks. info
	then adds cen = dict(rows, cols, idx (row, col index pairs into rows / cols, the
	cross-chromosome pairs), scored (X_cj > 0), X, Y, pred = jitted kar -> Yhat_cj).
	cen=None: the contact vector of a alone."""
	import problem as pr
	K = pr.get_constants()
	keep = np.asarray(hic.bin_keep, bool)
	v, kc, lam = cov['v'], cov['kcbp'], cov['lam']
	assert len(v) == hic.nbin
	cn = np.bincount(np.asarray(hic.bin_of_tile)[np.asarray(hic.tc_tile)],
		weights=np.asarray(hic.tc_w), minlength=hic.nbin)
	J = np.nonzero(keep & (np.arange(hic.nbin) != amplicon_bin) & (v > 0) & (kc > 0) &
		(cn > 0))[0] if bins is None else np.sort(np.asarray(bins))
	assert (keep[J].all() and not (J == amplicon_bin).any() and (v[J] > 0).all()
		and (kc[J] > 0).all() and (cn[J] > 0).all() and v[amplicon_bin] > 0
		and cn[amplicon_bin] > 0)
	xs = np.asarray(hic.x_obs, float)
	Xa = xs[np.minimum(J, amplicon_bin), np.maximum(J, amplicon_bin)]
	# log Y + log (model coverages)
	ok = np.nonzero(Xa > 0)[0]
	ly = (np.log(Xa[ok] / (v[amplicon_bin] * v[J][ok])) + np.log(lam * cn[amplicon_bin])
		+ np.log(lam * cn[J][ok]))
	# cis[0] = a x J (sorted)
	base = amp_trans_nll(g, hic,
		dict(chr=np.zeros(hic.nbin, int), A=np.arange(hic.nbin) == amplicon_bin,
			B=np.isin(np.arange(hic.nbin), J)), caps=caps, chunk=chunk)
	okj = jnp.asarray(ok)
	lyj = jnp.asarray(ly)
	Jj = jnp.asarray(J)
	bot = jnp.asarray(hic.bin_of_tile)
	am = hic.model == 'alpha'
	def row(cis, kar):  # M_aj over J, and the bad-state flag
		num, Q, s = pr.trans_model(hic, kar, K)
		nb = jax.ops.segment_sum(num, bot, num_segments=hic.nbin)
		return s * (cis[0] +
			nb[amplicon_bin] * nb[Jj] / Q), (jnp.isnan(s) if am else jnp.any(nb < 0))
	def resid0(cis, kar):
		m, bad = row(cis, kar)
		e = m[okj]
		return lyj - jnp.log(jnp.where(e > 0, e, 1.0)), bad | jnp.any(e <= 0)
	bc = None
	if cen is not None:
		C_ = np.sort(np.asarray(cen))
		ch = np.asarray(bin_chr)
		assert len(ch) == hic.nbin and not (C_ == amplicon_bin).any()
		assert (keep[C_].all() and (v[C_] > 0).all() and (kc[C_] > 0).all()
			and (cn[C_] > 0).all())
		# cen rows x their columns (other chromosomes)
		Jc = np.setdiff1d(J, C_)
		P = ch[C_][:, None] != ch[Jc][None, :]
		Xc = (xs + np.triu(xs, 1).T)[np.ix_(C_, Jc)]
		okc = P & (Xc > 0)
		lyc = np.where(okc,
			np.log(np.where(okc, Xc, 1.0) / (v[C_][:, None] * v[Jc][None, :])) +
			np.log(lam * cn[C_])[:, None] + np.log(lam * cn[Jc])[None, :], 0.0)
		# cis[0] = C_ x Jc
		bc = amp_trans_nll(g, hic,
			dict(chr=np.zeros(hic.nbin, int), A=np.isin(np.arange(hic.nbin), C_),
				B=np.isin(np.arange(hic.nbin), Jc)), caps=caps, chunk=chunk)
		okcj = jnp.asarray(okc)
		lycj = jnp.asarray(lyc)
		Cj, Jcj = jnp.asarray(C_), jnp.asarray(Jc)
		oc = np.nonzero(okc)
		def crow(cis, kar):  # M_cj over C_ x Jc
			num, Q, s = pr.trans_model(hic, kar, K)
			nb = jax.ops.segment_sum(num, bot, num_segments=hic.nbin)
			return s * (cis + nb[Cj][:, None] * nb[Jcj][None, :] / Q)
	def resid(a, kar):  # a = (contact vector cis aux, cen rows cis aux or None)
		r0, bad = resid0(a[0], kar)
		if bc is None: return r0, bad
		m = crow(a[1], kar)
		rc = jnp.where(okcj, lycj - jnp.log(jnp.where(m > 0, m, 1.0)), 0.0)
		return jnp.concatenate([r0, rc[oc]]), bad | jnp.any(okcj & ~(m > 0))
	def ini(kar):
		a = base.init(kar)
		return a, (None if bc is None else bc.init(kar))
	if sigma is None:
		assert ref is not None, 'amplicon_loss: give sigma or ref'
		k0 = pr.kar(g, jnp.asarray(ref))
		a0 = ini(k0)
		r0, bad0 = resid((a0[0][0], None if bc is None else a0[1][0]), k0)
		assert not bool(bad0)
		r0 = np.asarray(r0)
		sigma = float(1.4826 * np.median(np.abs(r0 - np.median(r0))))
	sig = float(sigma)
	assert sig > 0
	def value(a, kar):
		r, bad = resid(a, kar)
		return jnp.where(bad, jnp.inf, jnp.sum(r ** 2) / (2 * sig ** 2))
	if bc is None:
		def init(kar):
			a = base.init(kar)
			return a[0], a[1], value((a[0], None), kar)
		def update(aux, ko, kn, i, j):
			a = base.update((aux[0], aux[1]), ko, kn, i, j)
			return a[0], a[1], value((a[0], None), kn)
		T = pr.Term(init, lambda aux: aux[2], update)
	else:  # aux = (contact vector cis, unused, cen rows cis, unused, value)
		def init(kar):
			a, c = ini(kar)
			return a[0], a[1], c[0], c[1], value((a[0], c[0]), kar)
		def update(aux, ko, kn, i, j):
			a = base.update((aux[0], aux[1]), ko, kn, i, j)
			c = bc.update((aux[2], aux[3]), ko, kn, i, j)
			return a[0], a[1], c[0], c[1], value((a[0], c[0]), kn)
		T = pr.Term(init, lambda aux: aux[4], update)
	if not info: return T
	sc_ = np.zeros(len(J), bool)
	sc_[ok] = True
	pred = jax.jit(lambda kar: row(base.init(kar)[0],
		kar)[0] / (lam * cn[amplicon_bin] * lam * jnp.asarray(cn[J])))
	d = dict(sigma=sig, bins=J, scored=sc_, X=Xa, Y=Xa / (v[amplicon_bin] * v[J]), pred=pred)
	if bc is not None:
		rr, cc = np.nonzero(P)
		cpred = jax.jit(lambda kar: (crow(bc.init(kar)[0],
			kar) / (lam * jnp.asarray(cn[C_])[:, None] * lam * jnp.asarray(cn[Jc])[None,
				:]))[rr, cc])
		d['cen'] = dict(rows=C_, cols=Jc, idx=(rr, cc), scored=okc[rr, cc], X=Xc[rr, cc],
			Y=Xc[rr, cc] / (v[C_][rr] * v[Jc][cc]), pred=cpred)
	return T, d

def amplicon_nb(g, hic, roles, cov, theta, info=False):
	"""NB score of every amplicon bin (row a, roles A) against every kept bin off the amplicon
	(column b, the home chromosome included), as an incremental Term: raw counts
	  X_ab ~ NB(mean = v_a v_b M_ab / (lam cn_a lam cn_b), theta),
	the prediction of amplicon_loss() with the coverage correction moved into the mean, so the
	noise follows the counts and pixels with X_ab = 0 are scored. theta: one value per sample
	(quiet_theta()). cov = load_bin_coverage(bin_coverage.csv). +inf if the trans budget is
	negative or the mean is 0 on a pixel with counts.
	info: return (Term, dict(rows, cols, X, mean = jitted kar -> NB mean, rows x cols))."""
	import problem as pr
	K = pr.get_constants()
	v, lam = cov['v'], cov['lam']
	cn = np.bincount(np.asarray(hic.bin_of_tile)[np.asarray(hic.tc_tile)],
		weights=np.asarray(hic.tc_w), minlength=hic.nbin)
	ok = np.asarray(hic.bin_keep, bool) & (v > 0) & (cov['kcbp'] > 0) & (cn > 0)
	A, B = roles['A'] & ok, ~roles['A'] & ok
	base = amp_trans_nll(g, hic, dict(chr=np.zeros(hic.nbin, int), A=A, B=B))
	A, B = np.nonzero(A)[0], np.nonzero(B)[0]
	x = np.asarray(hic.x_obs, float)
	X = jnp.asarray((x + np.triu(x, 1).T)[np.ix_(A, B)])
	f = v / (lam * np.maximum(cn, 1))
	scale = jnp.asarray(f[A][:, None] * f[B][None, :])
	Aj, Bj, bot = jnp.asarray(A), jnp.asarray(B), jnp.asarray(hic.bin_of_tile)
	am = hic.model == 'alpha'
	def mean(cis, kar):
		num, Q, s = pr.trans_model(hic, kar, K)
		nb = jax.ops.segment_sum(num, bot, num_segments=hic.nbin)
		m = scale * s * (cis + nb[Aj][:, None] * nb[Bj][None, :] / Q)
		return m, (jnp.isnan(s) if am else jnp.any(nb < 0))
	def value(cis, kar):
		m, bad = mean(cis, kar)
		bad = bad | jnp.any((X > 0) & ~(m > 0))
		nll = -jnp.sum(pr.nb_logpmf(X, jnp.maximum(m, 1e-12), theta))
		return jnp.where(bad, jnp.inf, nll)
	def init(kar):
		a = base.init(kar)
		return a[0], a[1], value(a[0], kar)
	def update(aux, ko, kn, i, j):
		a = base.update((aux[0], aux[1]), ko, kn, i, j)
		return a[0], a[1], value(a[0], kn)
	T = pr.Term(init, lambda aux: aux[2], update)
	if not info: return T
	return T, dict(rows=A, cols=B, X=np.asarray(X),
		mean=jax.jit(lambda kar: mean(base.init(kar)[0], kar)[0]))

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
	of one of the chromosome's centromere-flank nodes. centromeres: dict chromosome -> node ids"""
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
	with both sums over the linear walks and distances between node midpoints; mean_g = mean of g
	over the lag bins of window (bp, evenly spaced in log lag; bins without expected pairs left
	out). 1 = random, more = clustered; nan if no linear walk has two copies"""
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
			count = jnp.where(first[kar.wid[gene]] == jnp.arange(n), per_walk[kar.wid[gene]], 0.0)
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
