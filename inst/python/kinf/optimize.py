"""MCMC of kinf: Metropolis chains at a fixed temperature over the wirings of a genome graph.

A score is a Term(init, value, update) or a plain jittable f(kar) -> scalar (problem.py). Every
score sees a Kar (wiring + walk structure, built once per proposal). optimize() below runs the
chains; one_move() in _compiled() is a single proposal: swap, score, accept or reject.
"""
import time
import numpy as np
import jax
import jax.numpy as jnp
import problem as pr
from problem import Kar, Term, kar  # noqa: F401 (the score API)


def as_term(f):
	"""a plain score as a Term that is recomputed at every move"""
	if isinstance(f, Term):
		return f
	return Term(init=f, value=lambda aux: aux,
		update=lambda aux, kar_old, kar_new, i, j: f(kar_new))


def sum_energy(values):
	return sum(values)


# Compiled functions reused across optimize() calls (a new jax.jit per call recompiles every time:
# ~20 s on a 487-bin problem, ~130 s at 2912 bins). Key = identities of g, the terms and energy,
# plus block / top buffer / node weights; the value keeps those objects alive so their ids cannot be
# reused by other objects.
_JIT = {}


def _compiled(g, terms_in, energy, block, n_top, node_weights=None):
	"""the jitted functions of a search, as a dict:
	  start(wiring)       -> aux of every term
	  run_block(S, key, T) -> (S, accepted moves, (energy, values) after every move)
	  recompute(S)        -> (S with aux from scratch, energy, values)
	plus terms, values_of(aux) and buffer_insert().
	State S of a chain: wiring, aux; best_E, best_wiring, best_values (best state so far);
	top_E, top_wirings (the n_top lowest distinct energies so far, unsorted; unused slots +inf)."""
	key = (id(g), tuple(map(id, terms_in)), id(energy), block, n_top, node_weights)
	if key in _JIT:
		return _JIT[key][0]
	terms = [as_term(f) for f in terms_in]
	values_of = lambda aux: tuple(term.value(a) for term, a in zip(terms, aux))
	# moves are sorted by node: those of node k are first_move[k] ... + n_moves[k] - 1
	moves = jnp.asarray(g.moves)
	n_nodes = len(g.vnodes)
	first_move = jnp.asarray(np.searchsorted(g.move_node, np.arange(n_nodes)))
	n_moves = jnp.asarray(np.bincount(g.move_node, minlength=n_nodes))
	log_weights = None if node_weights is None else jnp.log(jnp.asarray(node_weights))

	def buffer_insert(top_E, top_wirings, E, wiring):
		"""put (E, wiring) in the place of the worst entry if it is better and its energy is
		new"""
		known = jnp.any(jnp.abs(top_E - E) <= 1e-9 * jnp.maximum(1.0, jnp.abs(E)))
		worst = jnp.argmax(top_E)
		insert = (E < top_E[worst]) & ~known
		return (top_E.at[worst].set(jnp.where(insert, E, top_E[worst])),
			top_wirings.at[worst].set(jnp.where(insert, wiring, top_wirings[worst])))

	def run_block(S, key, T):
		def one_move(state, key):
			(kar_old, aux_old, best_E, best_wiring, best_values, accepted,
				top_E, top_wirings) = state
			key_node, key_move, key_accept = jax.random.split(key, 3)

			# propose: a node, then two of its rows; swap what they are joined to
			node = (jax.random.randint(key_node, (), 0, n_nodes) if log_weights is None
				else jax.random.categorical(key_node, log_weights))
			nth = jax.random.randint(key_move, (), 0, n_moves[node])
			i, j = moves[first_move[node] + nth]
			wiring = kar_old.wiring
			kar_new = kar(g, wiring.at[i].set(wiring[j]).at[j].set(wiring[i]))

			# score: every term updates its stored aux
			aux_new = tuple(term.update(a, kar_old, kar_new, i, j)
				for term, a in zip(terms, aux_old))
			values_old, values_new = values_of(aux_old), values_of(aux_new)
			E_old, E_new = energy(values_old), energy(values_new)

			# accept if better, else with probability exp(-change / T)
			change = E_new - E_old
			accept = (change < 0) | (jnp.log(jax.random.uniform(key_accept)) <
				-change / jnp.maximum(T, 1e-300))
			pick = lambda new, old: jax.tree.map(
				lambda x, y: jnp.where(accept, x, y), new, old)
			kar_now, aux = pick(kar_new, kar_old), pick(aux_new, aux_old)
			E, values = jnp.where(accept, E_new, E_old), pick(values_new, values_old)

			better = E < best_E
			best_E = jnp.where(better, E, best_E)
			best_wiring = jnp.where(better, kar_now.wiring, best_wiring)
			best_values = tuple(jnp.where(better, x, y)
				for x, y in zip(values, best_values))
			if n_top:
				top_E, top_wirings = buffer_insert(top_E, top_wirings, E,
					kar_now.wiring)
			state = (kar_now, aux, best_E, best_wiring, best_values, accepted + accept,
				top_E, top_wirings)
			return state, (E, jnp.stack(values))
		state = (kar(g, S['wiring']), S['aux'], S['best_E'], S['best_wiring'],
			S['best_values'], jnp.int32(0), S['top_E'], S['top_wirings'])
		state, every_move = jax.lax.scan(one_move, state, jax.random.split(key, block))
		kar_now, aux, best_E, best_wiring, best_values, accepted, top_E, top_wirings = state
		S = dict(wiring=kar_now.wiring, aux=aux, best_E=best_E, best_wiring=best_wiring,
			best_values=best_values, top_E=top_E, top_wirings=top_wirings)
		return S, accepted, every_move

	def start(wiring):
		return tuple(term.init(kar(g, wiring)) for term in terms)

	def recompute(S):
		aux = start(S['wiring'])
		values = values_of(aux)
		return dict(S, aux=aux), energy(values), jnp.stack(values)

	fns = dict(terms=terms, values_of=values_of, buffer_insert=buffer_insert,
		run_block=jax.jit(run_block), recompute=jax.jit(recompute), start=jax.jit(start))
	_JIT[key] = (fns, (g, terms_in, energy))
	return fns


def _starting_wirings(g, key, chains, init, init_random, log):
	"""(chains, length of a wiring): the wirings of init round robin, the last init_random
	chains (without init: all) random"""
	starts = pr.random_wirings(g, jax.random.fold_in(key, 999), chains)
	if init is None:
		return starts
	given = [pr.check_wiring(g, wiring) for wiring in init]
	n_given = max(chains - init_random, 0)
	if log:
		log(f'warm start: {n_given} chains from {len(given)} given wirings, '
			f'{chains - n_given} random')
	return jnp.stack([jnp.asarray(given[c % len(given)], starts.dtype) if c < n_given
		else starts[c] for c in range(chains)])


def _nothing_to_search(fns, energy, chains, block):
	"""optimize()'s result for a graph with a single wiring (no node with CN > 1)"""
	wiring = np.zeros(0, int)
	values = [float(x) for x in fns['values_of'](fns['start'](jnp.zeros(0, int)))]
	E = float(energy(values))
	return dict(wiring=wiring[None, :], E=np.array([E]), values=np.array(values)[:, None],
		best=dict(E=E, wiring=wiring, values=values), top=[(E, wiring)],
		history={}, trace={}, summary=dict(chains=chains, steps=0, block=block, best_E=E,
			n_var_nodes=0, n_moves=0, wall_s=0.0))


def optimize(g, terms, energy=None, T=1.0, chains=16, steps=20000, block=500, seed=0, init=None,
	init_random=0, history_every=0, topk=1, log=print, node_weights=None, reinit_every=1,
	keep_wirings=False):
	"""Independent Metropolis chains over the wirings of g on energy(values), values = tuple of
	the terms' values.
	terms: Term or plain f(kar) -> scalar (jittable), or a list of them.
	energy: values -> scalar, jittable; default sum(values).
	T: temperature; 1 samples exp(-energy), 0 is greedy.
	steps, block: moves per chain, run in compiled blocks of block moves (steps is rounded down
	  to whole blocks).
	init: None (random starts) or a list / array of wirings, given to the chains round robin;
	  the last init_random chains start at random.
	history_every: keep energy and values every so many moves (0: no history).
	topk: > 1: every chain also keeps its 2 * topk lowest-energy states.
	node_weights: None (the node of a move is uniform over the variable nodes) or one weight per
	  variable node (g.vnodes order), fixed during the run, so proposals stay symmetric; 0 = the
	  node is never proposed.
	reinit_every: drift control: adding up changes accumulates rounding error, so every so many
	  blocks every term is recomputed from scratch; 0: only after the last block (drift was 7e-9
	  after ~1M moves). The largest |carried - recomputed| energy is summary['max_drift'].
	keep_wirings: also return wiring_trace (chains, blocks, length of a wiring): every chain's
	  wiring after each block.
	Returns a dict: wiring (chains, n), E, values (terms, chains) = the final states; best (E,
	wiring, values); top (list of (E, wiring): the best and the states kept by topk, see
	problem.distinct_karyotypes); history (dict of arrays step, chain, E, values; chain by
	chain, so reshape(chains, -1) gives chains x steps; step 0 = the start); trace (dict: steps,
	best, cur (blocks, chains)); summary.
	Compiled functions are cached on the identities of g, terms and energy: pass the same
	objects (not new lambdas) to reuse them."""
	terms_in = (list(terms) if isinstance(terms, (list, tuple)) and not isinstance(terms, Term)
		else [terms])
	energy = energy or sum_energy
	T = float(T)
	n_top = 2 * topk if topk > 1 else 0
	if node_weights is not None:
		node_weights = tuple(float(x) for x in node_weights)
		if (len(node_weights) != len(g.vnodes) or min(node_weights) < 0
				or not np.isfinite(sum(node_weights)) or sum(node_weights) <= 0):
			raise ValueError('node_weights: one finite weight >= 0 per variable node, '
				'not all 0')
	fns = _compiled(g, terms_in, energy, block, n_top, node_weights)
	values_of = fns['values_of']
	if len(g.vnodes) == 0:
		return _nothing_to_search(fns, energy, chains, block)
	n_blocks = max(steps // block, 1)

	# starting states
	key = jax.random.PRNGKey(seed)
	starts = _starting_wirings(g, key, chains, init, init_random, log)
	def first_state(wiring):
		aux = fns['start'](wiring)
		values = values_of(aux)
		E = energy(values)
		n = max(n_top, 1)
		top_E = jnp.full(n, jnp.inf)
		top_wirings = jnp.zeros((n, ) + wiring.shape, wiring.dtype)
		if n_top:
			top_E, top_wirings = fns['buffer_insert'](top_E, top_wirings, E, wiring)
		return dict(wiring=wiring, aux=aux, best_E=E, best_wiring=wiring,
			best_values=values, top_E=top_E, top_wirings=top_wirings)
	states = [first_state(starts[c]) for c in range(chains)]
	E = np.array([float(s['best_E']) for s in states])
	if not np.all(np.isfinite(E)):
		raise ValueError(f'{int(np.sum(~np.isfinite(E)))} of {chains} starting wirings '
			f'have a non-finite energy (negative predicted counts: a walk whose cis '
			'exceeds K at this background fraction); give valid starts (init) or a '
			'higher alpha')

	# history: chains x kept steps (x terms); column 0 = the start
	kept = np.arange(history_every - 1, block, history_every) if history_every > 0 else None
	if kept is not None:
		n_kept = len(kept)
		history_step = np.concatenate([[0],
			(1 + kept + block * np.arange(n_blocks)[:, None]).ravel()])
		history_E = np.empty((chains, len(history_step)))
		history_values = np.empty((chains, len(history_step), len(terms_in)))
		history_E[:, 0] = E
		history_values[:, 0] = [[float(x) for x in s['best_values']] for s in states]
	if keep_wirings:
		wiring_trace = np.empty((chains, n_blocks, starts.shape[1]),
			np.uint16 if 2 * g.nu <= 65536 else np.int32)
	trace_steps, trace_best, trace_current = [], [], []
	max_drift = 0.0
	n_accepted = np.zeros(chains)
	started = time.time()
	for blk in range(n_blocks):
		block_keys = []
		for c in range(chains):
			key, block_key = jax.random.split(key)
			block_keys.append(block_key)
		for c in range(chains):
			states[c], accepted, (move_E, move_values) = fns['run_block'](states[c],
				block_keys[c], T)
			n_accepted[c] += float(accepted)
			move_E = np.asarray(move_E)
			E[c] = move_E[-1]
			if keep_wirings:
				wiring_trace[c, blk] = np.asarray(states[c]['wiring'])
			if kept is not None:
				columns = slice(1 + blk * n_kept, 1 + (blk + 1) * n_kept)
				history_E[c, columns] = move_E[kept]
				history_values[c, columns] = np.asarray(move_values)[kept]
		if blk == n_blocks - 1 or (reinit_every > 0 and (blk + 1) % reinit_every == 0):
			carried = E
			fresh = [fns['recompute'](s) for s in states]
			states = [f[0] for f in fresh]
			E = np.array([float(f[1]) for f in fresh])
			with np.errstate(all='ignore'):
				drift = np.abs(carried - E)
			drift = float(np.max(np.where(np.isfinite(drift), drift, 0.0)))
			max_drift = max(max_drift, drift)
			if reinit_every != 1 and log:
				log(f'reinit at block {blk + 1}/{n_blocks}: max |carried - '
					f'recomputed| energy {drift:.3g}')
		best_E = min(float(s['best_E']) for s in states)
		trace_steps.append((blk + 1) * block)
		trace_best.append(best_E)
		trace_current.append(E.copy())
		if log and (blk % 10 == 0 or blk == n_blocks - 1):
			log(f'block {blk + 1}/{n_blocks} best {best_E:.1f} current '
				f'(min/median/max) {np.round(np.quantile(E, [0, 0.5, 1]))} '
				f'{time.time() - started:.0f}s')
	wall = time.time() - started

	winner = states[int(np.argmin([float(s['best_E']) for s in states]))]
	best = dict(E=float(winner['best_E']), wiring=np.asarray(winner['best_wiring']),
		values=[float(x) for x in winner['best_values']])
	top = [(best['E'], best['wiring'])]
	if n_top:
		top += sorted(((float(e), np.asarray(wiring)) for s in states
			for e, wiring in zip(s['top_E'], s['top_wirings']) if np.isfinite(e)),
			key=lambda t: t[0])
	history = {}
	if kept is not None:
		history = dict(step=np.tile(history_step, chains),
			chain=np.repeat(np.arange(chains), len(history_step)),
			E=history_E.ravel(), values=history_values.reshape(-1, len(terms_in)))
	summary = dict(chains=chains, steps=n_blocks * block, block=block, seed=seed,
		best_E=best['E'], n_var_nodes=len(g.vnodes), n_moves=len(g.moves),
		acc_rate=(n_accepted / (n_blocks * block)).tolist(),
		wall_s=wall, ms_per_proposal=wall / (n_blocks * block * chains) * 1e3,
		reinit_every=reinit_every, max_drift=max_drift, T=T)
	result = dict(wiring=np.stack([np.asarray(s['wiring']) for s in states]), E=E,
		values=np.array([[float(x) for x in values_of(s['aux'])] for s in states]).T,
		best=best, top=top, history=history,
		trace=dict(steps=np.array(trace_steps), best=np.array(trace_best),
			cur=np.array(trace_current)), summary=summary)
	return dict(result, wiring_trace=wiring_trace) if keep_wirings else result
