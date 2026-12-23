"""MCMC of kinf: Metropolis chains at a fixed temperature over wirings b of a genome graph.

A score is a Term(init, value, update) or a plain jittable f(kar) -> scalar (problem.py). Every
score sees a Kar (b + walk structure, built once per proposal). See optimize() below.
"""
import time
import numpy as np
import jax
import jax.numpy as jnp
import problem as pr
from problem import Kar, Term, kar  # noqa: F401 (the score API)


def as_term(f):
	if isinstance(f, Term):
		return f
	return Term(init=f, value=lambda aux: aux, update=lambda aux, ko, kn, i, j: f(kn))


def sum_energy(values):
	return sum(values)


# Compiled functions reused across optimize() calls (a new jax.jit per call recompiles every time:
# ~20 s on a 487-bin problem, ~130 s at 2912 bins). Key = identities of g, the terms and energy,
# plus block / topk buffer / vmap / whether params are used; the value keeps those objects alive so
# their ids cannot be reused by other objects.
_JIT = {}


def _compiled(g, terms_in, energy, block, K, vmap, use_p, node_weights=None):
	key = (id(g), tuple(map(id, terms_in)), id(energy), block, K, vmap, use_p, node_weights)
	if key in _JIT:
		return _JIT[key][0]
	terms = [as_term(f) for f in terms_in]
	Ef = energy if use_p else (lambda v, p: energy(v))
	vals_of = lambda aux: tuple(tm.value(a) for tm, a in zip(terms, aux))
	moves = jnp.asarray(g.moves)
	mnode = g.move_node
	n_nodes = len(g.vnodes)
	off = jnp.asarray(np.searchsorted(mnode, np.arange(n_nodes)))
	nmv = jnp.asarray(np.bincount(mnode, minlength=n_nodes))

	logw = None if node_weights is None else jnp.log(jnp.asarray(node_weights))

	def buf_insert(bn, bb, E, b):
		dup = jnp.any(jnp.abs(bn - E) <= 1e-9 * jnp.maximum(1.0, jnp.abs(E)))
		w = jnp.argmax(bn)
		ins = (E < bn[w]) & ~dup
		return bn.at[w].set(jnp.where(ins, E, bn[w])), bb.at[w].set(jnp.where(ins, b,
			bb[w]))

	def block_fn(S, key, T, p):
		ko = kar(g, S['b'])
		def step(c, k):
			ko, aux, bE, bb, bv, acc, bufE, bufb = c
			k1, k2, k3 = jax.random.split(k, 3)
			nd = jax.random.randint(k1, (), 0,
				n_nodes) if logw is None else jax.random.categorical(k1, logw)
			i, j = moves[off[nd] + jax.random.randint(k2, (), 0, nmv[nd])]
			b = ko.b
			kn = kar(g, b.at[i].set(b[j]).at[j].set(b[i]))
			aux2 = tuple(tm.update(a, ko, kn, i, j,
				jax.random.fold_in(k, 1000 + q)) if tm.keyed else tm.update(a, ko,
				kn, i, j)
				# keyed terms: a fresh key per proposal (k1-k3 unchanged)
				for q, (tm, a) in enumerate(zip(terms, aux)))
			vo, vn = vals_of(aux), vals_of(aux2)
			Eo, En = Ef(vo, p), Ef(vn, p)
			dE = En - Eo
			ok = (dE < 0) | (jnp.log(jax.random.uniform(k3)) < -dE / jnp.maximum(T,
				1e-300))
			sel = lambda u, v: jax.tree.map(lambda p_, q: jnp.where(ok, p_, q), u, v)
			ko, aux = sel(kn, ko), sel(aux2, aux)
			E, v = jnp.where(ok, En, Eo), sel(vn, vo)
			better = E < bE
			bE, bb = jnp.where(better, E, bE), jnp.where(better, ko.b, bb)
			bv = tuple(jnp.where(better, x, y) for x, y in zip(v, bv))
			if K:
				bufE, bufb = buf_insert(bufE, bufb, E, ko.b)
			return (ko, aux, bE, bb, bv, acc + ok, bufE, bufb), (E, jnp.stack(v))
		c0 = (ko, S["aux"], S["bE"], S["bb"], S["bv"], jnp.int32(0), S['bufE'], S['bufb'])
		ks = jax.random.split(key, block)
		(ko, aux, bE, bb, bv, acc, bufE, bufb), ys = jax.lax.scan(step, c0, ks)
		S2 = dict(b=ko.b, aux=aux, bE=bE, bb=bb, bv=bv, bufE=bufE, bufb=bufb)
		return S2, acc, ys

	bj = jax.jit(jax.vmap(block_fn, in_axes=(0, 0, None, None)) if vmap else block_fn)

	@jax.jit
	def reinit(S, p):  # drift control: aux from scratch; returns state, energy, values
		aux = tuple(tm.reinit(a,
			kar(g, S['b'])) if tm.reinit is not None else tm.init(kar(g,
				S['b'])) for tm, a in zip(terms, S['aux']))
		v = vals_of(aux)
		return dict(S, aux=aux), Ef(v, p), jnp.stack(v)

	start = jax.jit(lambda b: tuple(tm.init(kar(g, b)) for tm in terms))
	fns = dict(terms=terms, Ef=Ef, vals_of=vals_of, buf_insert=buf_insert, bj=bj, reinit=reinit,
		start=start)
	_JIT[key] = (fns, (g, terms_in, energy))
	return fns


def optimize(g, terms, energy=None, T=1.0, chains=16, steps=20000, block=500, seed=0, init=None,
	init_random=0,
	t0=None, history_every=0, topk=1, vmap=False, log=print, params=None,
	node_weights=None, reinit_every=1, keep_b=False):
	"""Metropolis chains over wirings of g on energy(values); values = tuple of the terms'
	values.
	terms: Term or plain f(kar) -> scalar (jittable), a list of them. energy: values -> scalar,
	jittable; default sum(values). Accept if dE < 0 or log u < -dE / T. Every reinit_every
	blocks (default 1: every block boundary) every term is re-initialised from scratch (drift
	control); reinit_every=0: only once, after the last block (drift was 7e-9 after ~1M
	proposals); the largest |carried - recomputed| energy at a re-initialisation is logged and
	returned as summary['max_drift'].
	T: temperature of all chains; 1 samples exp(-energy), 0 is greedy. Chains are independent.
	init: None (random), list/array of b (round robin; last init_random chains random) or a
	previous Result (continue; use a new seed; t0 defaults to its t_end). Per-chain loop over
	one jitted block function; vmap=True vmaps it over chains.
	Returns a dict (Result): b (chains, n), E, values (nterms, chains), t_end, best (E, b,
	values), top (list of (E, b) sorted: best + the 2*topk lowest-E states per chain, see
	problem.distinct_karyotypes), history (dict of arrays: step, chain, E, values; chain by
	chain, so reshape(chains, -1) gives chains x steps), trace (dict: steps, best, cur (nblk,
	chains)), summary.
	node_weights: None (the node of a proposal is uniform over the variable nodes) or one weight
	per variable node (g.vnodes order), fixed during the run, so proposals stay symmetric; 0 =
	the node is never proposed (frozen).
	keep_b: also return b_trace (chains, blocks, n), the wiring of every chain after each block
	(k-th = step t0 + (k + 1) * block).
	params: None, or a pytree passed to the energy as energy(values, params) and traced (not
	baked into the compiled code), so calls that differ only in params (a new target, mixture
	weights) reuse the compiled block. Compiled functions are cached across calls on the
	identities of g, terms and energy: pass the same objects (not new lambdas) to reuse them."""
	C = chains
	terms_in = list(terms) if isinstance(terms, (list, tuple)) and not isinstance(terms,
		Term) else [terms]
	energy = energy or sum_energy
	T = float(T)
	prev = init if isinstance(init, dict) else None
	if t0 is None:
		t0 = int(prev['t_end']) if prev else 0
	K = 2 * topk if topk > 1 else 0
	nw = None
	if node_weights is not None:
		nw = tuple(float(x) for x in node_weights)
		if (len(nw) != len(g.vnodes) or min(nw) < 0 or not np.isfinite(sum(nw))
				or sum(nw) <= 0):
			raise ValueError('node_weights: one finite weight >= 0 per variable node, '
				'not all 0')
	F = _compiled(g, terms_in, energy, block, K, vmap, params is not None, nw)
	terms, vals_of, start = F['terms'], F['vals_of'], F['start']
	bj, reinit, buf_insert = F['bj'], F['reinit'], F['buf_insert']
	p = params
	energy = lambda v: F['Ef'](v, p)  # host-side evaluations below
	if len(g.vnodes) == 0:
		b = jnp.zeros(0, int)
		v = vals_of(start(b))
		E = float(energy(v))
		summ = dict(chains=C, steps=0, block=block, best_E=E, n_var_nodes=0, n_moves=0,
			wall_s=0.0)
		return dict(b=np.zeros((1, 0), int), E=np.array([E]),
			values=np.array([[float(x)] for x in v]),
			t_end=t0,
			best=dict(E=E, b=np.zeros(0, int),
				values=[float(x) for x in v]),
			top=[(E, np.zeros(0, int))],
			history={}, trace={}, summary=summ)

	nb = max(steps // block, 1)
	n_nodes = len(g.vnodes)

	# initial wirings
	key = jax.random.PRNGKey(seed)
	if t0:  # a continued run must not replay the random numbers of the run it continues
		key = jax.random.fold_in(key, t0)
	b0 = pr.random_b(g, jax.random.fold_in(key, 999), C)
	if prev is not None:
		b0 = jnp.asarray(prev['b'], b0.dtype)
		assert len(b0) == C, 'previous Result has a different number of chains'
		log(f'continuing {C} chains from t = {t0}')
	elif init is not None:
		bi = [pr.check_b(g, b) for b in init]
		n_init = max(C - init_random, 0)
		b0 = jnp.stack([jnp.asarray(bi[c % len(bi)],
			b0.dtype) if c < n_init else b0[c] for c in range(C)])
		log(f'warm start: {min(n_init, C)} chains from {len(bi)} given wirings, '
			f'{C - min(n_init, C)} random')
	nK = max(K, 1)
	def mk(b):
		aux = start(b)
		v = vals_of(aux)
		E = energy(v)
		bufE, bufb = jnp.full(nK, jnp.inf), jnp.zeros((nK, ) + b.shape, b.dtype)
		if K:
			bufE, bufb = buf_insert(bufE, bufb, E, b)
		return dict(b=b, aux=aux, bE=E, bb=b, bv=v, bufE=bufE, bufb=bufb)
	states = [mk(b0[c]) for c in range(C)]
	stack = lambda L: jax.tree.map(lambda *x: jnp.stack(x), *L)
	unstack = lambda S, n: [jax.tree.map(lambda x: x[c], S) for c in range(n)]
	E = np.array([float(energy(vals_of(s['aux']))) for s in states])
	if not np.all(np.isfinite(E)):
		raise ValueError(f'{int(np.sum(~np.isfinite(E)))} of {C} starting wirings have a '
			f'non-finite energy (negative predicted counts: a walk whose cis exceeds K '
			'at this background fraction); give valid starts (init) or a higher alpha')
	hist = history_every > 0
	if hist:  # chains x kept steps (x terms); column 0 = the start
		ix = np.arange(history_every - 1, block, history_every)
		nk = len(ix)
		Hs = np.concatenate([[t0], (t0 + 1 + ix + block * np.arange(nb)[:, None]).ravel()])
		HE = np.empty((C, 1 + nb * nk))
		Hv = np.empty((C, 1 + nb * nk, len(terms)))
		HE[:, 0] = E
		Hv[:, 0] = [[float(x) for x in vals_of(s['aux'])] for s in states]
	tr_steps, tr_best, tr_cur = [], [], []
	if keep_b:
		dtype = np.uint16 if 2 * g.nu <= 65536 else np.int32
		b_trace = np.empty((C, nb, b0.shape[1]), dtype)
	max_drift = 0.0
	acc_tot = np.zeros(C)
	wall0 = time.time()
	for blk in range(nb):
		ks = []
		for c in range(C):
			key, k = jax.random.split(key)
			ks.append(k)
		if vmap:
			S2, acc, ys = bj(stack(states), jnp.stack(ks), T, p)
			states = unstack(S2, C)
			acc = np.asarray(acc)
			ysE = np.asarray(ys[0])
			ysV = np.asarray(ys[1])
			outs = [(acc[c], ysE[c], ysV[c]) for c in range(C)]
		else:
			outs = []
			for c in range(C):
				states[c], a, ys = bj(states[c], ks[c], T, p)
				outs.append((float(a), np.asarray(ys[0]), np.asarray(ys[1])))
		for c in range(C):
			if keep_b:
				b_trace[c, blk] = np.asarray(states[c]['b'])
			acc_tot[c] += float(outs[c][0])
			if hist:
				k = slice(1 + blk * nk, 1 + (blk + 1) * nk)
				HE[c, k], Hv[c, k] = outs[c][1][ix], outs[c][2][ix]
		te = t0 + (blk + 1) * block
		# carried energy at the block end
		Ec = np.array([float(outs[c][1][-1]) for c in range(C)])
		if blk == nb - 1 or (reinit_every > 0 and (blk + 1) % reinit_every == 0):
			rs = [reinit(states[c], p) for c in range(C)]
			states = [r[0] for r in rs]
			E = np.array([float(r[1]) for r in rs])
			with np.errstate(all='ignore'):
				dr = np.abs(Ec - E)
				dr = float(np.max(np.where(np.isfinite(dr), dr, 0.0)))
			max_drift = max(max_drift, dr)
			if reinit_every != 1 and log:
				log(f'reinit at block {blk + 1}/{nb}: max |carried - recomputed| '
					f'energy {dr:.3g}')
		else:
			E = Ec
		bg = min(float(s['bE']) for s in states)
		tr_steps.append(te)
		tr_best.append(bg)
		tr_cur.append(E)
		if log and (blk % 10 == 0 or blk == nb - 1):
			log(f'block {blk + 1}/{nb} best {bg:.1f} current (min/median/max) '
				f'{np.round(np.quantile(E, [0, 0.5, 1]))} '
				f'{time.time() - wall0:.0f}s')
	wall = time.time() - wall0
	ibE = np.array([float(s['bE']) for s in states])
	ib = int(np.argmin(ibE))
	best = dict(E=float(ibE[ib]), b=np.asarray(states[ib]['bb']),
		values=[float(x) for x in states[ib]['bv']])
	top = [(best['E'], best['b'])]
	if K:
		cand = sorted(((float(v), np.asarray(bb)) for s in states for v,
			bb in zip(s['bufE'], s['bufb']) if np.isfinite(v)),
			key=lambda t: t[0])
		top = top + cand
	history = {}
	if hist:
		history = dict(step=np.tile(Hs, C), chain=np.repeat(np.arange(C), len(Hs)),
			E=HE.ravel(), values=Hv.reshape(-1, len(terms)))
	summ = dict(chains=C, steps=nb * block, block=block, seed=seed, best_E=best['E'],
		n_var_nodes=n_nodes, n_moves=len(g.moves),
		acc_rate=(acc_tot / (nb * block)).tolist(),
		wall_s=wall, ms_per_proposal=wall / (nb * block * C) * 1e3,
		reinit_every=reinit_every, max_drift=max_drift,
		T=T)
	extra = dict(b_trace=b_trace) if keep_b else {}
	return dict(extra, b=np.stack([np.asarray(s['b']) for s in states]), E=E,
		values=np.array([[float(x) for x in vals_of(s['aux'])] for s in states]).T,
		t_end=t0 + nb * block,
		best=best, top=top, history=history,
		trace=dict(steps=np.array(tr_steps), best=np.array(tr_best),
			cur=np.array(tr_cur)), summary=summ)
