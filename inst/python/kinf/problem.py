"""kinf problem: the graph (wiring space), wirings and walks, the walk structure every score sees
(Kar), the Hi-C data and forward model, and the exact NLL (full, and incremental as a Term for
optimize.py).

Encoding (R/inference.R prep_data_for_py): every copy of every half-node has a unique id (uid,
0-based). A left half has its OUTER end at its genomic left end and its INNER end at the right end;
a right half the opposite. Junction copies (ext) join OUTER ends of two uids; at a node with CN > 1
the free variable is a CN x CN 0/1 permutation joining INNER ends of left copies (rows) to right
copies (cols). End index: 2*uid = genomic left end of the half, 2*uid+1 = right end.

A wiring is one candidate karyotype, as a list of integers: for each entry of Graph.var_a (the inner
ends of the left halves of every node with CN > 1, node after node) the inner end of the right half
it is joined to. Example, one node of CN 3 with left halves 0, 1, 2 and right halves 3, 4, 5:
    var_a  = [1, 3, 5]
    wiring = [6, 8, 10]    half 0 is joined to 3, 1 to 4, 2 to 5
A move swaps two entries of one node, e.g. to [8, 6, 10]: 0 is now joined to 4, and 1 to 3. The
copies of a node are interchangeable, so different wirings can be the same karyotype
(distinct_karyotypes()). perms is the same information as one CN x CN matrix per node.
"""
import json
import os

def cap_cpus(n=None):
	"""narrow CPU affinity to a block of FASTKAR_KINF_CORES CPUs (chosen by pid) so XLA's thread
	pools stay under ulimit -u; an affinity already at or below the cap (taskset,
	infer_karyotype(cores =)) is left alone. Must run before the first JAX computation (the
	backend starts lazily)."""
	n = int(os.environ.get('FASTKAR_KINF_CORES', 8)) if n is None else int(n)
	if n <= 0 or not hasattr(os, 'sched_getaffinity'):
		return
	cur = sorted(os.sched_getaffinity(0))
	if len(cur) > n:
		k = os.getpid() % (len(cur) // n)
		os.sched_setaffinity(0, cur[k * n:(k + 1) * n])
cap_cpus()  # on import: every user of the package (cli.py, scripts, tests) is capped

from collections import defaultdict
from typing import Any, Callable, NamedTuple
import numpy as np
import pandas as pd
import jax
import jax.numpy as jnp
from jax.scipy.special import gammaln

#### graph

def outer_end(side, uid):  # genomic end index at which junctions attach
	return 2 * uid + side

def inner_end(side, uid):  # end joined to the other half of the node
	return 2 * uid + (1 - side)

class Graph:
	"""nu, node_of_uid, side_of_uid (0 left, 1 right), width_uid, ext (junction uid pairs),
	inner_fixed (CN 1 links), var_nodes {node: (left uids, right uids)}, nodes (annotation
	table), and derived: vnodes (sorted variable nodes), cn, start (block offsets in a wiring),
	var_a, var_b {node: right inner ends}, lp0 (fixed link partner per end, -1 none), moves
	(transpositions of rows within a node block of a wiring), move_node."""
	def __init__(self, nodes, ext, inner_fixed, var_nodes):
		self.nodes = nodes
		self.nu = len(nodes)
		self.node_of_uid = nodes['node_id'].values.astype(int)
		self.side_of_uid = (nodes['side'].values == 'right').astype(int)
		self.width_uid = nodes['width'].values.astype(float)
		self.ext, self.inner_fixed, self.var_nodes = ext, inner_fixed, var_nodes
		self.vnodes = sorted(var_nodes)
		self.cn = np.array([len(var_nodes[n][0]) for n in self.vnodes], dtype=int)
		self.start = np.concatenate([[0], np.cumsum(self.cn)])[:-1].astype(int)
		self.var_a = np.concatenate([inner_end(0,
			var_nodes[n][0]) for n in self.vnodes] or [np.zeros(0, int)])
		self.var_b = {n: inner_end(1, var_nodes[n][1]) for n in self.vnodes}
		# every pair of rows of one node: node k has cn[k] rows, from start[k] on
		self.moves = np.array([(first + row1, first + row2)
			for first, cn in zip(self.start, self.cn)
			for row1 in range(cn) for row2 in range(row1 + 1, cn)],
			dtype=int).reshape(-1, 2)
		self.move_node = np.repeat(np.arange(len(self.vnodes)),
			self.cn * (self.cn - 1) // 2)
		N = 2 * self.nu
		side = self.side_of_uid
		lp0 = np.full(N, -1)
		def link(a, b):
			assert a != b and lp0[a] < 0 and lp0[b] < 0, 'end with more than one link'
			lp0[a] = b
			lp0[b] = a
		for n1, n2 in ext:
			link(outer_end(side[n1], n1), outer_end(side[n2], n2))
		for l, r in inner_fixed:
			link(inner_end(side[l], l), inner_end(side[r], r))
		self.lp0 = lp0

	@classmethod
	def _from_parts(cls, nodes, ext, ie):
		ext = np.asarray(ext).reshape(-1, 2).astype(int)
		inner_fixed = ie[ie['copies'] == 1][['left', 'right']].values.astype(int)
		var_nodes = {int(n): (g['left'].values.astype(int), g['right'].values.astype(int))
					 for n, g in ie[ie['copies'] > 1].groupby('node_id')}
		return cls(nodes, ext, inner_fixed, var_nodes)

	@classmethod
	def load(cls, folder):
		"""needs only nodes.csv, internal_edges.csv, external_edges.csv of the problem
		folder"""
		folder = folder.rstrip('/') + '/'
		rd = lambda n: pd.read_csv(folder + n + '.csv', index_col=0)
		nodes = rd('nodes').sort_values('unique.id')
		assert (nodes['unique.id'].values - 1 == np.arange(len(nodes))).all()
		ie = rd('internal_edges')
		ee = rd('external_edges')
		ie = ie.assign(left=ie['left'] - 1, right=ie['right'] - 1)
		return cls._from_parts(nodes, ee[['n1', 'n2']].values.astype(int) - 1, ie)

#### wirings

def wiring_from_perms(g, perms):
	return jnp.concatenate([jnp.asarray(g.var_b[n])[jnp.argmax(jnp.asarray(perms[n]),
		axis=1)] for n in g.vnodes]) \
		if g.vnodes else jnp.zeros(0, int)

def perms_from_wiring(g, wiring):
	wiring = np.asarray(wiring)
	out = {}
	for n, s, k in zip(g.vnodes, g.start, g.cn):
		pos = {e: c for c, e in enumerate(g.var_b[n])}
		M = np.zeros((k, k))
		M[np.arange(k), [pos[e] for e in wiring[s:s + k]]] = 1
		out[n] = M
	return out

def check_wiring(g, wiring):
	"""wiring as a numpy int array, or ValueError if it is not a wiring of g"""
	wiring = np.asarray(wiring)
	if wiring.ndim != 1 or len(wiring) != g.cn.sum():
		raise ValueError(f'init wiring has shape {wiring.shape}; this problem needs '
			f'{g.cn.sum()} entries '
			f'({len(g.vnodes)} variable nodes): was it made for the same graph and '
			f'target region?')
	for n, s, k in zip(g.vnodes, g.start, g.cn):
		if not np.array_equal(np.sort(wiring[s:s + k]), np.sort(g.var_b[n])):
			raise ValueError(f'init wiring is not a permutation at node {n}: same '
				f'graph and target region?')
	return wiring

def random_wirings(g, key, k):
	"""k uniformly random wirings, (k, len(var_a))"""
	keys = jax.random.split(key, len(g.vnodes))
	blocks = [jnp.asarray(g.var_b[n])[jax.vmap(lambda q: jax.random.permutation(q,
		c))(jax.random.split(kk, k))]
		for kk, n, c in zip(keys, g.vnodes, g.cn)]
	return jnp.concatenate(blocks, axis=1) if blocks else jnp.zeros((k, 0), int)

#### walks

def read_gwalks(path):
	d = json.load(open(path))
	# jsonlite writes length-one vectors as numbers
	sn = [[w] if isinstance(w, int) else list(w) for w in d['snode.ids']]
	circ = d['circular']
	circ = [circ] if isinstance(circ, bool) else list(circ)
	return sn, circ

def write_gwalks(path, walks, circular):
	with open(path, 'w') as f:
		json.dump({'snode.ids': [[int(x) for x in w] for w in walks],
			'circular': [bool(c) for c in circular]}, f)

def walks_to_perms(g, snode_ids, circular):
	"""hard permutation matrices {node: (CN,CN) 0/1, rows = left copies, cols = right copies}
	(only nodes with CN>1). Copies of a junction (and of a node) are exchangeable; unused copies
	are assigned greedily in walk order."""
	side = g.side_of_uid
	node = g.node_of_uid
	pool = defaultdict(list)  # junction type -> list of (n1, n2) uid pairs still unused
	for n1, n2 in g.ext:
		key = tuple(sorted([(int(node[n1]), int(side[n1])),
			(int(node[n2]), int(side[n2]))]))
		pool[key].append((int(n1), int(n2)))
	used = set()
	# [node, sign, entry_uid, exit_uid]
	visits = [[[abs(int(s)), 1 if s > 0 else -1, None, None] for s in w] for w in snode_ids]
	def junction(va, vb):
		# exit through the right (+) / left (-) outer end
		a_side = 1 if va[1] > 0 else 0
		# enter through the left (+) / right (-) outer end
		b_side = 0 if vb[1] > 0 else 1
		la, lb = (va[0], a_side), (vb[0], b_side)
		key = tuple(sorted([la, lb]))
		if not pool[key]:
			raise ValueError(f'no unused junction copy of type {key}')
		n1, n2 = pool[key].pop()
		if (int(node[n1]), int(side[n1])) != la:
			n1, n2 = n2, n1
		assert (int(node[n1]), int(side[n1])) == la and (int(node[n2]), int(side[n2])) == lb
		va[3] = n1
		vb[2] = n2
		used.add(n1)
		used.add(n2)
	for vs, c in zip(visits, circular):
		for k in range(len(vs) - 1):
			junction(vs[k], vs[k + 1])
		if c:
			junction(vs[-1], vs[0])
	left_over = sum(len(v) for v in pool.values())
	if left_over:
		raise ValueError(f'{left_over} junction copies unused by the karyotype')
	free = defaultdict(list)  # (node, side) -> uids with no junction
	for u in range(g.nu):
		if u not in used:
			free[(int(node[u]), int(side[u]))].append(u)
	ext_uids = set(int(x) for x in g.ext.ravel())
	free = {k: [u for u in v if u not in ext_uids] for k, v in free.items()}
	link = defaultdict(list)  # node -> list of (left_uid, right_uid)
	for vs in visits:
		for v in vs:
			n, s = v[0], v[1]
			for idx, sd in ((2, 0 if s > 0 else 1), (3, 1 if s > 0 else 0)):
				if v[idx] is None:
					v[idx] = free[(n, sd)].pop()
					used.add(v[idx])
			lu, ru = (v[2], v[3]) if s > 0 else (v[3], v[2])
			assert side[lu] == 0 and side[ru] == 1 and node[lu] == n and node[ru] == n
			link[n].append((lu, ru))
	assert len(used) == g.nu, 'not every half-node copy is used by the karyotype'
	perms = {}
	for n, (lefts, rights) in g.var_nodes.items():
		M = np.zeros((len(lefts), len(lefts)))
		li = {int(u): i for i, u in enumerate(lefts)}
		ri = {int(u): i for i, u in enumerate(rights)}
		assert len(link[n]) == len(lefts)
		for lu, ru in link[n]:
			M[li[lu], ri[ru]] += 1
		assert (M.sum(0) == 1).all() and (M.sum(1) == 1).all()
		perms[n] = M
	for l, r in g.inner_fixed:  # CN 1 nodes: only one possible link
		assert (int(l), int(r)) in set(link[int(node[l])])
	return perms

def perms_to_walks(g, perms):
	"""walks (lists of signed node ids) and circular flags from hard permutations; linear walks
	start at an open end"""
	side = g.side_of_uid
	node = g.node_of_uid
	outer = {}
	for n1, n2 in g.ext:
		outer[int(n1)] = int(n2)
		outer[int(n2)] = int(n1)
	inner = {}
	for l, r in g.inner_fixed:
		inner[int(l)] = int(r)
		inner[int(r)] = int(l)
	for n, (lefts, rights) in g.var_nodes.items():
		M = np.asarray(perms[n])
		for i, j in zip(*np.nonzero(M > 0.5)):
			inner[int(lefts[i])] = int(rights[j])
			inner[int(rights[j])] = int(lefts[i])
	visited = set()
	walks, circ = [], []
	def trace(u0):
		out = []
		u = u0
		while True:
			out.append(int(node[u]) * (1 if side[u] == 0 else -1))
			visited.add(u)
			x = inner[u]
			visited.add(x)
			if x not in outer: return out, False
			u = outer[x]
			if u == u0: return out, True
	for u in range(g.nu):
		if u not in outer and u not in visited:
			w, c = trace(u)
			walks.append(w)
			circ.append(c)
	for u in range(g.nu):
		if u not in visited:
			w, c = trace(u)
			walks.append(w)
			circ.append(c)
	return walks, circ

def canonical(walk, circular):
	"""one fixed way of writing a walk, as (circular, nodes): the smallest of the walk and its
	reverse complement; for a cycle, the smallest of all rotations of both. All rotations are
	tried (~n^2); R sort_snodes() finds the same one with Booth's algorithm (~n). Not used during
	the search, only to compare finished karyotypes."""
	rev = [-s for s in reversed(walk)]
	if not circular:
		return (False, min(tuple(walk), tuple(rev)))
	cands = []
	for w in (walk, rev):
		for k in range(len(w)):
			cands.append(tuple(w[k:] + w[:k]))
	return (True, min(cands))

def same_karyotype(w1, c1, w2, c2):
	return sorted(canonical(w, c) for w, c in zip(w1, c1)) == sorted(canonical(w, c) for w,
		c in zip(w2, c2))

#### walk structure: what every score sees

def walkinfo(g, wiring):
	"""exact walk structure of a wiring: which walk every end is on, and where.

	Returns, per end (index 2*uid or 2*uid+1):
	  coord  position along its walk (bp)
	  wid    walk id (equal for two ends exactly when they are on the same walk)
	  L      length of the walk if it is a cycle, else the bp from the walk's head to its tail
	  iscyc  is the walk a cycle?

	The doubling trick (pointer jumping, jump() below). Following a walk one half at a time takes
	as many steps as the walk has halves. Instead all halves work at once. Each starts with its
	own width and a pointer to the next half; in every round it
	  - adds the sum held by the half it points to,
	  - then points to where that half was pointing.
	Example, a walk of four halves h0-h1-h2-h3 of widths 10, 10, 20, 20:
	             h0   h1   h2   h3    each points
	    start    10   10   20   20    1 ahead
	    round 1  20   30   40   20    2 ahead
	    round 2  60   50   40   20    past the end
	In round 2, h0 adds its 20 (h0 + h1) to the 40 of h2 (h2 + h3). The reach doubles every
	round, so 1000 halves take about 10 rounds. The result is the bp from each half to the end
	of its walk, which is its position; a distance is the difference of two positions. The same
	rounds with a minimum instead of a sum give the lowest state of a cycle.

	In the code:
	  - A state is a half and the direction it is read in, given by the end where it is
	    entered: state a enters at end a and leaves at the other end, a ^ 1. The next state is
	    the end that a ^ 1 is joined to.
	  - The last half of a walk points to an extra state, the sink, which has width 0 and points
	    to itself, so extra rounds change nothing.
	  - Pass 1 finds the cycles: their states never reach the sink. Each cycle is cut open at
	    one place and is then treated as a linear walk.
	  - Pass 2 finds the positions, and the last state of each walk, which serves as its id.
	  - Every walk is found twice, once per reading direction; one of the two is kept (either
	    gives the same distances).
	Jittable and vmappable."""
	nu = g.nu
	n_ends = 2 * nu
	sink = n_ends
	# width of the half-copy crossed in each state; 0 for the sink
	width = jnp.asarray(np.append(np.repeat(g.width_uid, 2), 0.0))
	n_rounds = int(np.ceil(np.log2(n_ends + 1))) + 1
	state = jnp.arange(n_ends + 1)

	def jump(pointer, value, combine):
		"""n_rounds of doubling: value <- combine(value, value at the pointer), pointer <-
		pointer of the pointer"""
		def one_round(_, carry):
			pointer, value = carry
			value_ahead = jax.tree.map(lambda x: x[pointer], value)
			return pointer[pointer], combine(value, value_ahead)
		return jax.lax.fori_loop(0, n_rounds, one_round, (pointer, value))

	# the end every end is linked to: fixed links (lp0) plus those of the wiring; -1 = none
	partner = jnp.asarray(g.lp0)
	var_a = jnp.asarray(g.var_a)
	partner = partner.at[var_a].set(wiring).at[wiring].set(var_a) if g.vnodes else partner
	next_state = partner[jnp.arange(n_ends) ^ 1]
	successor = jnp.append(jnp.where(next_state >= 0, next_state, sink), sink)

	# pass 1: find the cycles, and the lowest state of each
	reached, lowest = jump(successor, jnp.where(state < sink, state, sink + 1), jnp.minimum)
	is_cycle = reached != sink
	# cut each cycle in front of its lowest state: now every state is on a path
	successor = jnp.where(is_cycle & (successor == lowest), sink, successor)

	# pass 2: bp from each state to the end of its path (both included), and the path's last
	# state
	def add_ahead(here, ahead):
		bp, tail = here
		bp_ahead, tail_ahead = ahead
		return bp + bp_ahead, jnp.where(tail_ahead == sink, tail, tail_ahead)
	_, (bp_to_tail, tail) = jump(successor, (width, state), add_ahead)
	bp_to_tail, tail, is_cycle = bp_to_tail[:sink], tail[:sink], is_cycle[:sink]
	# the largest value on a path is that of its head: the length of the walk
	length = jax.ops.segment_max(bp_to_tail, tail, num_segments=n_ends)[tail]

	# keep one reading direction per walk, the one whose last state is lower
	left = 2 * jnp.arange(nu)
	entry = jnp.where(tail[left] <= tail[left + 1], left, left + 1)
	leave = entry ^ 1
	coord = jnp.zeros(n_ends).at[entry].set(bp_to_tail[entry]).at[leave].set(
		bp_to_tail[entry] - width[entry])
	wid = jnp.zeros(n_ends, int).at[entry].set(tail[entry]).at[leave].set(tail[entry])
	L = jnp.zeros(n_ends).at[entry].set(length[entry]).at[leave].set(length[entry])
	iscyc = jnp.zeros(n_ends, bool).at[entry].set(is_cycle[entry]).at[leave].set(
		is_cycle[entry])
	return coord, wid, L, iscyc

class Kar(NamedTuple):
	"""a wiring and its walk structure (per end: coord, wid, L, iscyc; see walkinfo)"""
	wiring: Any
	coord: Any
	wid: Any
	L: Any
	iscyc: Any

def kar(g, wiring):
	return Kar(wiring, *walkinfo(g, wiring))

class Term(NamedTuple):
	"""a score with an incremental form (optimize.py): init(kar) -> aux; value(aux) -> scalar;
	update(aux, kar_old, kar_new, i, j) -> aux after swapping rows i, j of the wiring."""
	init: Callable
	value: Callable
	update: Callable

#### Hi-C forward model (port of fastKar R/forward.R + src/forward_kernel.cpp; constants from
#### data/fastkar_model.json)

_MODEL_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data', 'fastkar_model.json')
_CACHE = {}

def get_constants(path=_MODEL_PATH):
	if path not in _CACHE:
		m = json.load(open(path))
		s = m['distance_spline']
		assert s['method'] == 3, 'only R fmm splines are supported'
		_CACHE[path] = dict(
			x=np.asarray(s['x'], dtype=np.float64),
			y=np.asarray(s['y'], dtype=np.float64),
			b=np.asarray(s['b'], dtype=np.float64),
			c=np.asarray(s['c'], dtype=np.float64),
			d=np.asarray(s['d'], dtype=np.float64),
			lmin=float(m['lmin']), slope=float(m['slope']), maxval=float(m['maxval']),
			diag_a=float(m['diag_spline']['a']), diag_b=float(m['diag_spline']['b']),
			rho=float(m['interchrom_density']),
			conserve_E=float(m.get('conserve_E', 'nan')),
			contact_ends_per_bp_1x=float(m.get('contact_ends_per_bp_1x', 'nan')), raw=m)
		# knots at log(step * k) for integer k (the fastKar spline is fitted on a bp grid):
		# a table from floor(d / step) to the knot index replaces the binary search
		x = _CACHE[path]['x']
		step = np.exp(x[0])
		k = np.exp(x) / step
		if np.allclose(k, np.round(k), rtol=1e-9, atol=0):
			with np.errstate(divide='ignore'):
				grid = np.log(step * np.arange(int(np.round(k[-1])) + 1))
			_CACHE[path]['knot_step'] = float(step)
			_CACHE[path]['knot_table'] = np.searchsorted(x, grid, side='right') - 1
		_CACHE[path].update(_pixint_table(_CACHE[path]))
	return _CACHE[path]

_GL_X = np.array([-0.9061798459386640, -0.5384693101056831, 0.0, 0.5384693101056831,
	0.9061798459386640])
_GL_W = np.array([0.2369268850561891, 0.4786286704993665, 0.5688888888888889, 0.4786286704993665,
	0.2369268850561891])

def _spline_np(u, K):
	"""numpy R fmm spline evaluation (as _spline, float64 regardless of the JAX x64 setting)"""
	x = K['x']
	i = np.clip(np.searchsorted(x, u, side='right') - 1, 0, len(x) - 1)
	dx = u - x[i]
	return K['y'][i] + dx * (K['b'][i] + dx * (K['c'][i] + dx * K['d'][i]))

def _pixint_table(K):
	"""tables of the pixel-integrated kernel, as DistModel::build_pixint() in
	src/forward_kernel.cpp: F = int rho and G = int F from s0 = exp(lmin), at the ends of a log
	grid (step <= 0.002) up to maxval, by 5-point Gauss-Legendre per interval"""
	lmin, maxval = K['lmin'], K['maxval']
	a1, a2 = K['slope'] + 1, K['slope'] + 2
	assert a2 > 0 and abs(a1) > 1e-12, \
		'pixel integral: power-law slope below the first knot must be > -2 and != -1'
	s0 = np.exp(lmin)
	rho0 = np.exp(_spline_np(np.array([lmin]), K))[0]
	umax = np.log(maxval)
	N = int(np.ceil((umax - lmin) / 0.002))
	gh = (umax - lmin) / N
	k = np.arange(N)
	ua = lmin + k * gh
	ub = lmin + (k + 1) * gh
	sa = np.exp(ua)
	sb = np.exp(ub)
	sb[-1] = maxval
	u = 0.5 * (ub - ua)[:, None] * _GL_X[None, :] + 0.5 * (ua + ub)[:, None]
	t = np.exp(u)
	r = np.exp(_spline_np(u, K)) * t * 0.5 * (ub - ua)[:, None] * _GL_W[None, :]   # rho(t) dt
	gF = np.concatenate([[0.0], np.cumsum(r.sum(1))])
	# int_sa^sb F
	dG = gF[:-1] * (sb - sa) + ((sb[:, None] - t) * r).sum(1)
	gG = np.concatenate([[0.0], np.cumsum(dG)])
	return dict(pi_s0=float(s0), pi_rho0=float(rho0), pi_gu0=float(lmin), pi_gh=float(gh),
		pi_gs=np.concatenate([[s0], sb]), pi_gF=gF, pi_gG=gG,
		pi_Fmax=float(gF[-1]), pi_Gmax=float(gG[-1]),
		pi_M=float(np.exp(_spline_np(np.array([np.log(maxval)]),
			K))[0] * maxval))

def _table_k(s, K):
	gs = jnp.asarray(K['pi_gs'])
	N = gs.shape[0] - 1
	ls = jnp.log(jnp.clip(s, K['pi_s0'], K['maxval']))
	k = jnp.clip(jnp.floor((ls - K['pi_gu0']) / K['pi_gh']), 0, N - 1).astype(jnp.int64)
	D = gs[k + 1] - gs[k]
	return k, D, (jnp.clip(s, K['pi_s0'], K['maxval']) - gs[k]) / D

def Gfun(s, K):
	"""G(s) = int_{s0}^{s} F, F(s) = int_{s0}^{s} rho (power law below s0, Hermite table, 1/d
	tail above maxval); as DistModel::Gfun"""
	s = jnp.maximum(s, 0.0)
	s0, a1, a2, cc = K['pi_s0'], K['slope'] + 1, K['slope'] + 2, K['pi_rho0'] * K['pi_s0']
	r = jnp.minimum(s, s0) / s0
	Gp = cc / a1 * (s0 / a2 * (r ** a2 - 1) - (jnp.minimum(s, s0) - s0))
	st = jnp.maximum(s, K['maxval'])
	Gt = K['pi_Gmax'] + K['pi_Fmax'] * (st -
		K['maxval']) + K['pi_M'] * (st * jnp.log(st / K['maxval']) - st + K['maxval'])
	k, D, t = _table_k(s, K)
	gF = jnp.asarray(K['pi_gF'])
	gG = jnp.asarray(K['pi_gG'])
	t2 = t * t
	t3 = t2 * t
	Gh = (2 * t3 - 3 * t2 + 1) * gG[k] + (t3 - 2 * t2 + t) * D * gF[k] + (-2 * t3 +
		3 * t2) * gG[k + 1] + (t3 - t2) * D * gF[k + 1]
	return jnp.where(s < s0, Gp, jnp.where(s > K['maxval'], Gt, Gh))

def Ffun(s, K):
	"""F(s) = G'(s), the same pieces as Gfun; as DistModel::Ffun"""
	s = jnp.maximum(s, 0.0)
	s0, a1, cc = K['pi_s0'], K['slope'] + 1, K['pi_rho0'] * K['pi_s0']
	Fp = cc / a1 * ((jnp.minimum(s, s0) / s0) ** a1 - 1)
	st = jnp.maximum(s, K['maxval'])
	Ft = K['pi_Fmax'] + K['pi_M'] * jnp.log(st / K['maxval'])
	k, D, t = _table_k(s, K)
	gF = jnp.asarray(K['pi_gF'])
	gG = jnp.asarray(K['pi_gG'])
	t2 = t * t
	Fh = (6 * t2 - 6 * t) / D * gG[k] + (3 * t2 - 4 * t + 1) * gF[k] + (-6 * t2 +
		6 * t) / D * gG[k + 1] + (3 * t2 - 2 * t) * gF[k + 1]
	return jnp.where(s < s0, Fp, jnp.where(s > K['maxval'], Ft, Fh))

# exact (G-difference) pixel integral for d < PIX_NEAR * max(wa, wb), midpoint beyond (as the C++)
PIX_NEAR = 20.0

def pixel_contacts(d, wa, wb, C=None, K=None):
	"""pixel-integrated Hi-C kernel between tile copies of widths wa, wb at midpoint distance d
	> 0, as DistModel::pixel(): exact G(d+A) - G(d+B) - G(d-B) + G(d-A) (A, B = half sum / half
	difference of the widths) for d < PIX_NEAR * max width, midpoint wa wb rho(d) beyond. C:
	circle length where the two copies lie on one cycle (0 / None: linear); there d is the
	shorter-way distance and the pixel uses the folded antiderivative Gc(s) = 2 F(C/2) (s - C/2)
	+ G(C - s) above C/2, exactly whenever the pixel reaches past C/2."""
	K = K or get_constants()
	A = 0.5 * (wa + wb)
	B = 0.5 * jnp.abs(wa - wb)
	wmax = jnp.maximum(wa, wb)
	C = jnp.zeros_like(d) if C is None else C
	h = 0.5 * C
	fold = (C > 0) & (d + A > h)
	Fh = Ffun(h, K)
	def G(s):  # one Gfun call: G(s), or G(C - s) + 2 F(h) (s - h) on the folded half
		up = fold & (s > h)
		return Gfun(jnp.where(up, C - s, s), K) + jnp.where(up, 2 * Fh * (s - h), 0.0)
	ex = G(d + A) - G(d + B) - G(d - B) + G(jnp.maximum(d - A, 0.0))
	mid = wa * wb * distance_density(d, K)
	return jnp.where(fold | (d < PIX_NEAR * wmax), ex, mid)

def _spline(u, K):
	"""R splinefun (fmm) evaluation at u; outside the knots the first/last cubic is extended (as
	R does)."""
	x = jnp.asarray(K['x'])
	n = x.shape[0]
	if 'knot_step' in K:  # = searchsorted(x, u, 'right') - 1, without the binary search
		tab = jnp.asarray(K['knot_table'])
		q = jnp.clip(jnp.floor(jnp.exp(jnp.minimum(u, 100.0)) / K['knot_step']), 0,
			tab.shape[0] - 1).astype(jnp.int64)
		i = jnp.clip(tab[q], 0, n - 1)
		for _ in range(2):  # fix rounding at knots (floor and table can each be one off)
			i = i - (x[i] > u) + ((i + 1 < n) & (x[jnp.minimum(i + 1, n - 1)] <= u))
			i = jnp.clip(i, 0, n - 1)
	else:
		i = jnp.clip(jnp.searchsorted(x, u, side='right') - 1, 0, n - 1)
	dx = u - x[i]
	return jnp.asarray(K['y'])[i] + dx * (jnp.asarray(K['b'])[i] +
		dx * (jnp.asarray(K['c'])[i] + dx * jnp.asarray(K['d'])[i]))

def distance_density(d, K=None):
	"""contact density per bp^2 at distance d > 0 (bp): spline above exp(lmin), power law below,
	1/d tail above maxval"""
	K = K or get_constants()
	d = jnp.asarray(d)
	ld = jnp.log(d)
	lmin = K['lmin']
	out = _spline(jnp.maximum(ld, lmin), K) + K['slope'] * jnp.minimum(ld - lmin, 0.0)
	dens = jnp.exp(out)
	dmax = K['maxval']
	dens_max = jnp.exp(_spline(jnp.log(dmax), K))
	return jnp.where(d > dmax, dens_max * dmax / d, dens)

def diag_contacts(widthprod, K=None):
	"""contacts in the diagonal pixel of a tile: exp(diag_spline(log(widthprod)))"""
	K = K or get_constants()
	return jnp.exp(K['diag_a'] + K['diag_b'] * jnp.log(widthprod))

# distance between copies on different walks, and the cut above which a distance counts as that
OTHER_WALK = 1e12
MAX_DIST = 1e10

def pair_contacts(d, wa, wb, C=None, dfloor=1e-3, K=None):
	"""pixel_contacts(d, wa, wb, C); 0 for pairs on different walks (d = OTHER_WALK). Hard
	cut: a smooth gate 1 / (1 + (d / MAX_DIST)^4) lowers cis at 268 Mb by 5e-7 against R"""
	d = jnp.maximum(d, dfloor)
	return jnp.where(d < MAX_DIST, pixel_contacts(d, wa, wb, C, K), 0.0)

def contact_matrix(D, w, K=None, C=None):
	"""per tile-copy pair contacts M[u,v] (symmetric, no mult/depth). D: (ntc,ntc) distances in
	bp, w: (ntc,) widths, C: (ntc,ntc) circle length of pairs on one cycle (0 otherwise; None:
	all linear), see tc_circ()."""
	wp = w[:, None] * w[None, :]
	eye = jnp.eye(w.shape[0], dtype=bool)
	Ds = jnp.where(eye, 1.0, D)  # keep the unused branch finite
	off = pair_contacts(Ds, w[:, None], w[None, :], C, K=K)
	return jnp.where(eye, diag_contacts(wp, K), off)

def contact_model(D, w, tile_of_copy, w_tile, cn_tile, depth, K=None, C=None,
	trans=None):
	"""expected counts per reference tile pair (full symmetric ntile x ntile; the R map is its
	upper triangle): value(p,q) = depth/2 * [ sum_{u in p, v in q} M[u,v] + bg_pq ]. bg_pq =
	w_p w_q rho cn_p cn_q (constant background), or num_p num_q / Q with trans = (num, Q)
	(conserved background, trans_model())"""
	K = K or get_constants()
	M = contact_matrix(D, w, K, C)
	ntile = w_tile.shape[0]
	seg = lambda X: jax.ops.segment_sum(X, tile_of_copy, num_segments=ntile)
	R = seg(seg(M).T).T
	if trans is None:
		bg = w_tile[:, None] * w_tile[None,
			:] * K['rho'] * (cn_tile[:, None] * cn_tile[None, :])
	else:
		num, Q = trans
		bg = num[:, None] * num[None, :] / Q
	return 0.5 * depth * (R + bg)

#### conserved background (port of R/conserve.R): every copy-bp has the same total number of
#### contacts, the background takes what cis leaves, and alpha = the background fraction

# contacts below 10 kb are left out of F and G (.cis_integrals()) and added as conserve_E
CONSERVE_X0 = 1e4

def cis_F(d, K):
	x0 = CONSERVE_X0
	return Ffun(jnp.maximum(d, x0), K) - Ffun(x0, K)

def cis_G(x, K):
	x0 = CONSERVE_X0
	x = jnp.maximum(x, x0)
	return Gfun(x, K) - Gfun(x0, K) - Ffun(x0, K) * (x - x0)

def _seg_cis(x1, x2, L, cyc, K):
	"""cis contacts (>= 10 kb) of the segment [x1, x2] of a walk of length L: G(x2) - G(x1) +
	G(L - x1) - G(L - x2), on a cycle (x2 - x1) 2 F(L / 2)"""
	lin = cis_G(x2, K) - cis_G(x1, K) + cis_G(L - x1, K) - cis_G(L - x2, K)
	return jnp.where(cyc, (x2 - x1) * 2 * cis_F(L / 2, K), lin)

def trans_model(hic, kar, K=None):
	"""the conserved background of a wiring, as (num, Q, s): the expected tile map is
	    s * (C_IJ + num_I num_J / Q),   C = cis contacts between the copies of tiles I and J.

	Every copy-bp of the genome has the same total number of contacts, and a fraction alpha of
	all contacts is background. Tiles with fewer cis contacts therefore get more background
	(port of R/conserve.R; derivation and notation ~/public_html/reports/balanced_trans_model):
	    M_IJ = N_ends [(1 - alpha) c_IJ + alpha p_I p_J],
	    alpha p_I = w_I / G - (1 - alpha) f_I
	  G     copy-bp of the genome: the walks plus 2 reference copies outside the graph
	  Gc    all cis ends of the genome: kernel cis >= 10 kb, plus E per copy-bp below 10 kb
	  w_I   copy-bp of tile I
	  f_I   cis ends of the copies of tile I / Gc
	  c_IJ  C_IJ / Gc
	  N_ends  all contact ends of the genome: contact_ends_per_bp_1x * depth * G
	The returned values are num_I = alpha p_I, Q = alpha (1 - alpha) / Gc, s = N_ends
	(1 - alpha) / Gc. G does not depend on the wiring but Gc and f_I do, so a move changes every
	pixel of the map.

	s = nan if any tile has alpha p_I < 0 (fastKar: error negative_trans), so the state scores
	+inf."""
	if not np.isfinite(hic.alpha):
		raise ValueError('the problem folder has no background fraction (conserve.csv): '
			're-export with fastKar::prep_data_for_py(), or use conserve=False')
	K = K or get_constants()
	alpha = hic.alpha
	E = K['conserve_E']
	# every half-node copy as a segment [x1, x2] of its walk
	left, right = kar.coord[0::2], kar.coord[1::2]
	x1, x2 = jnp.minimum(left, right), jnp.maximum(left, right)
	G = jnp.sum(x2 - x1) + hic.G_out
	Gc = jnp.sum(_seg_cis(x1, x2, kar.L[0::2], kar.iscyc[0::2], K)) + hic.cis_out + E * G
	# every tile copy: its centre along the walk, and its cis ends / Gc
	left_end = 2 * jnp.asarray(hic.tc_uid)
	width = jnp.asarray(hic.tc_w)
	left, right = kar.coord[left_end], kar.coord[left_end + 1]
	centre = left + jnp.sign(right - left) * jnp.asarray(hic.offL)
	f_copy = (_seg_cis(centre - width / 2, centre + width / 2, kar.L[left_end],
		kar.iscyc[left_end], K) + E * width) / Gc
	alpha_p = jax.ops.segment_sum(width / G - (1 - alpha) * f_copy, jnp.asarray(hic.tc_tile),
		num_segments=hic.ntile)
	w_tile = jnp.asarray(hic.tile_cn * hic.tile_w)
	s = K['contact_ends_per_bp_1x'] * hic.depth * G * (1 - alpha) / Gc
	s = jnp.where(jnp.any(alpha_p < -1e-9 * w_tile / G), jnp.nan, s)
	return alpha_p, alpha * (1 - alpha) / Gc, s

def full_bins(hic, mu, kar, K=None):
	"""expected bin map from the unscaled cis bin map mu (nll_term(conserve=True)'s aux[0])
	plus the conserved background"""
	num, Q, s = trans_model(hic, kar, K)
	return s * (mu + trans_bins(hic, num, Q))

def trans_bins(hic, num, Q):
	"""the background num_I num_J / Q summed into bins: to_bins() of that tile map (without the
	scale s), but from sums per bin, without building the tile map"""
	bin_of_tile = jnp.asarray(hic.bin_of_tile)
	bin_sum = jax.ops.segment_sum(num, bin_of_tile, num_segments=hic.nbin)
	bin_sum_sq = jax.ops.segment_sum(num ** 2, bin_of_tile, num_segments=hic.nbin)
	B = bin_sum[:, None] * bin_sum[None, :]
	# a diagonal bin counts each of its tile pairs once
	return B.at[jnp.arange(hic.nbin), jnp.arange(hic.nbin)].set(
		(jnp.diag(B) + bin_sum_sq) / 2) / Q

#### Hi-C data + likelihood

class HiC:
	"""tiles (ntile, tc_uid/tc_tile/tc_w/offL/offR per tile copy, tile_w, tile_cn), data bins
	(nbin, bin_w, bin_of_tile), observed counts x_obs (upper triangle), depth, purity"""
	@classmethod
	def load(cls, folder, graph):
		h = cls()
		folder = folder.rstrip('/') + '/'
		rd = lambda n: pd.read_csv(folder + n + '.csv', index_col=0)
		tt = rd('tiled_target')
		dt = rd('dedup_tiles')
		h.ntile = len(tt)
		h.tc_uid = dt['unique.id'].values.astype(int) - 1
		h.tc_tile = dt['tile.id'].values.astype(int) - 1
		h.tc_w = dt['width'].values.astype(float)
		h.offL = dt['leftdist'].values.astype(float)
		h.offR = dt['rightdist'].values.astype(float)
		h.tile_w = tt['width'].values.astype(float)
		# graph CN of the tile = number of copies
		h.tile_cn = np.bincount(h.tc_tile, minlength=h.ntile).astype(float)
		# scoring is on the data bins: every tile lies in one bin, the tile map is summed
		# into bins (to_bins)
		if not os.path.exists(folder + 'bins.csv') or 'bin.id' not in tt.columns:
			raise ValueError(f'{folder}: no bins.csv / bin.id '
				'(an old export that kinf scored on tiles): '
				're-export with fastKar::prep_data_for_py()')
		bins = rd('bins')
		h.nbin = len(bins)
		h.bin_w = bins['width'].values.astype(float)
		# bins kept for scoring (less than half in the reference mask; prep_data_for_py(mask
		# =)); older exports: all kept
		h.bin_keep = ((bins['keep'].astype(str).str.upper() == 'TRUE').values
			if 'keep' in bins.columns else np.ones(h.nbin, bool))
		h.bin_of_tile = tt['bin.id'].values.astype(int) - 1
		gm = rd('gm_dat')
		assert (gm['i'].values <= gm['j'].values).all()
		h.x_obs = np.zeros((h.nbin, h.nbin))
		# upper triangle; compdats rounds too
		h.x_obs[gm['i'].values - 1, gm['j'].values - 1] = np.round(gm['value'].values)
		h.depth = float(pd.read_csv(folder + 'depth.csv')['x'].iloc[0])
		h.purity = float(pd.read_csv(folder + 'purity.csv')['x'].iloc[0])
		# conserved background: alpha, and the genome outside the graph's nodes; nan
		# (conserve=False only) without conserve.csv or in exports of the removed
		# trans.ratio model
		cv = rd('conserve') if os.path.exists(folder + 'conserve.csv') else {}
		h.alpha, h.cis_out, h.G_out = (float(cv[k].iloc[0]) if k in cv else float('nan')
			for k in ('alpha', 'cis_out', 'G_out'))
		assert h.purity == 1.0, 'purity < 1 not ported'
		return h

def nb_logpmf(x, mu, theta):
	"""log probability of count x under a negative binomial with mean mu and dispersion theta; 0
	where mu <= 0, as R compdats()"""
	mu_safe = jnp.where(mu > 0, mu, 1.0)
	p = theta / (theta + mu_safe)
	logp = gammaln(x + theta) - gammaln(theta) - gammaln(x +
		1) + theta * jnp.log(p) + x * jnp.log1p(-p)
	return jnp.where(mu > 0, logp, 0.0)

def to_bins(hic, Y):
	"""tile map Y (full symmetric ntile x ntile, R map = upper triangle) -> full symmetric nbin
	x nbin map whose upper triangle is rebin_matrix() of Y's: off-diagonal bin pairs sum all
	tile pairs (p in A, q in B); a diagonal bin sums its tile pairs p <= q once (= (sum_{p,q in
	A} Y + trace_A) / 2)."""
	bin_of_tile = jnp.asarray(hic.bin_of_tile)
	nbin = hic.nbin
	sum_rows = lambda X: jax.ops.segment_sum(X, bin_of_tile, num_segments=nbin)
	B = sum_rows(sum_rows(Y).T).T
	diagonal = (jnp.diag(B) + sum_rows(jnp.diag(Y))) / 2
	return B.at[jnp.arange(nbin), jnp.arange(nbin)].set(diagonal)

def tc_dist(hic, kar, I, J):
	"""distances (bp) between tile copies I and J (index arrays, broadcast) on the wiring kar.

	The distance from a tile copy to the two ends of its half-copy is fixed (offL, offR). So the
	way from I to J is: I to an end of its half, along the walk to an end of J's half, then to
	J. Of the 4 choices of ends the shortest is the real one, the others run through a tile
	twice. On a cycle the shorter way round counts; OTHER_WALK between walks. Two copies on the
	same half: difference of their offsets. I == J: 0."""
	uid = jnp.asarray(hic.tc_uid)
	to_left = jnp.asarray(hic.offL)
	to_right = jnp.asarray(hic.offR)
	def end_dist(e1, e2):
		d = jnp.abs(kar.coord[e1] - kar.coord[e2])
		d = jnp.where(kar.iscyc[e1], jnp.minimum(d, kar.L[e1] - d), d)
		d = jnp.where(kar.wid[e1] == kar.wid[e2], d, OTHER_WALK)
		return jnp.where(e1 == e2, 0.0, d)
	left_I, right_I, left_J, right_J = (2 * uid[I], 2 * uid[I] + 1, 2 * uid[J],
		2 * uid[J] + 1)
	shortest = jnp.minimum(
		jnp.minimum(end_dist(left_I, left_J) + to_left[I] + to_left[J],
			end_dist(right_I, right_J) + to_right[I] + to_right[J]),
		jnp.minimum(end_dist(left_I, right_J) + to_left[I] + to_right[J],
			end_dist(right_I, left_J) + to_right[I] + to_left[J]))
	d = jnp.where(uid[I] == uid[J], jnp.abs(to_left[I] - to_left[J]), shortest)
	return jnp.where(I == J, 0.0, d)

def tc_circ(hic, kar, I, J):
	"""circle length for tile copies I, J (index arrays, broadcast) on one cycle of the wiring
	kar, else 0 (pixel_contacts)"""
	e = 2 * jnp.asarray(hic.tc_uid)
	ei, ej = e[I], e[J]
	return jnp.where(kar.iscyc[ei] & (kar.wid[ei] == kar.wid[ej]), kar.L[ei], 0.0)

def expected_map(hic, kar, conserve=True):
	"""expected counts, full symmetric tile x tile map (R map = upper triangle), for the wiring
	kar; conserve: conserved background, else constant (as forward_simulate(conserve =))"""
	a = jnp.arange(len(hic.tc_uid))
	I, J = a[:, None], a[None, :]
	depth, trans = hic.depth, None
	if conserve:
		num, Q, s = trans_model(hic, kar)
		depth, trans = 2 * s, (num, Q)
	return contact_model(tc_dist(hic, kar, I, J), jnp.asarray(hic.tc_w),
		jnp.asarray(hic.tc_tile), jnp.asarray(hic.tile_w), jnp.asarray(hic.tile_cn),
		depth, C=tc_circ(hic, kar, I, J), trans=trans)

def score_pixels(hic, diag=False):
	"""upper-triangle pixels that are scored: both bins kept (hic.bin_keep), diagonal only if
	diag"""
	k = np.asarray(hic.bin_keep, bool)
	upper = np.triu(np.ones((hic.nbin, hic.nbin), bool), 0 if diag else 1)
	return upper & k[:, None] & k[None, :]

def nll_of_bins(hic, mu, theta=2.0, weighted=True, diag=False):
	"""NLL of the observed counts under the expected bin map mu, as compmaps(): negative
	binomial, upper triangle, pixels between kept bins (hic.bin_keep), pixel weight = its area /
	area0 (area0 = median(bin width)^2; weighted=False: 1), observed counts rounded (HiC.load).
	diag: also score the diagonal pixels (compmaps(if.diag = TRUE)).
	+inf if any bin pair of the map (scored or not) has a negative or nan expected count
	(negative background, trans_model()): the search then rejects the state. nb_logpmf alone
	would give such pixels log p = 0, a perfect score."""
	width = hic.bin_w
	n = hic.nbin
	weight = (jnp.asarray(width[:, None] * width[None, :]) / np.median(width) ** 2
		if weighted else jnp.ones((n, n)))
	scored = jnp.asarray(score_pixels(hic, diag))
	total = -jnp.sum(jnp.where(scored, weight * nb_logpmf(jnp.asarray(hic.x_obs), mu, theta),
		0.0))
	return jnp.where(jnp.any(mu < 0) | jnp.any(jnp.isnan(mu)), jnp.inf, total)

def nll(g, hic, wiring, theta=2.0, weighted=True, conserve=True, diag=False):
	"""full NLL of a wiring on the data bins"""
	return nll_of_bins(hic, to_bins(hic, expected_map(hic, kar(g, wiring), conserve=conserve)),
		theta, weighted, diag)

def nll_term(g, hic, theta=2.0, weighted=True,
	caps=(64, 128, 256, 512, 1024, 2048, 4096), conserve=True, diag=False):
	"""the exact NLL as an incremental Term: how a move is scored without recomputing the map.

	A move swaps wiring[i] and wiring[j], two rows of one node.
	  1. Only the one or two walks through these rows change. They exchange pieces, so the set S
	     of tile copies on them is the same before and after.
	  2. Copies on different walks have no cis contacts. So cis contacts change only between
	     copies that are both in S: |S|^2 pairs instead of all pairs of tile copies.
	  3. These pairs are computed on the old and on the new wiring (contacts_change()), and the
	     difference is summed into tiles, then bins, and added to the stored map.
	  4. The NLL. conserve=False (constant background): only the changed pixels are rescored.
	     conserve=True: the background of every tile depends on the cis contacts of the whole
	     genome (trans_model()), so every pixel changes. The stored map is then the cis part
	     alone, and each move rebuilds the background and rescores all pixels. Still exact, and
	     steps 1-3 still avoid the costly part.

	aux = (stored map, NLL). Stored map: full symmetric bin map (diagonal = the bin's
	upper-triangle sum); conserve=False: the expected counts, conserve=True: cis only, without
	the scale s.
	caps: compiled code needs arrays of fixed size, so S is put into the smallest of these sizes
	that holds it, padded; one version of the code is compiled per size, and lax.switch picks
	one (so the update cannot be vmapped efficiently).
	diag: score the diagonal pixels too (default False, as nll_of_bins)."""
	K = get_constants()
	var_a = jnp.asarray(g.var_a)
	n_copies = len(hic.tc_uid)
	ntile = hic.ntile
	nbin = hic.nbin
	map_scale = 1.0 if conserve else 0.5 * hic.depth
	left_end = jnp.asarray(2 * hic.tc_uid)
	copy_width = jnp.asarray(hic.tc_w)
	tile_of_copy = jnp.asarray(hic.tc_tile)
	bin_width = hic.bin_w
	weight = (jnp.asarray(bin_width[:, None] * bin_width[None, :] / np.median(bin_width) ** 2)
		if weighted else jnp.ones((nbin, nbin)))
	observed = jnp.asarray(hic.x_obs)
	scored = jnp.asarray(score_pixels(hic, diag))
	# padding: unused slots hold tile ntile and bin nbin, which do not exist and are dropped
	bin_of_tile = jnp.asarray(np.append(hic.bin_of_tile, nbin))
	caps = [c for c in sorted(caps) if c < n_copies] + [n_copies]
	caps_arr = jnp.asarray(caps)

	def contacts_change(size):
		"""steps 2-4 for up to `size` affected tile copies"""
		def f(args):
			affected, n_affected, kar_old, kar_new, stored = args
			S = jnp.nonzero(affected, size=size, fill_value=0)[0]
			used = jnp.arange(size) < n_affected  # the rest is padding
			I, J = S[:, None], S[None, :]
			widths = copy_width[S]
			change = (contact_matrix(tc_dist(hic, kar_new, I, J), widths, K,
				tc_circ(hic, kar_new, I, J))
				-
				contact_matrix(tc_dist(hic, kar_old, I, J), widths, K,
					tc_circ(hic, kar_old, I, J)))
			change = jnp.where(used[:, None] & used[None, :], change, 0.0)

			# copies -> tiles: a small map over the tiles that occur in S
			tile = jnp.where(used, tile_of_copy[S], ntile)
			tiles = jnp.unique(tile, size=size, fill_value=ntile)
			row = jnp.searchsorted(tiles, tile)
			tile_change = map_scale * jnp.zeros((size, size)).at[row[:, None],
				row[None, :]].add(change, mode='drop')

			# tiles -> bins, as to_bins(): a diagonal bin counts its tile pairs once
			bin_ = bin_of_tile[tiles]
			bins = jnp.unique(bin_, size=size, fill_value=nbin)
			row = jnp.searchsorted(bins, bin_)
			bin_change = jnp.zeros((size, size)).at[row[:, None],
				row[None, :]].add(tile_change, mode='drop')
			diagonal = (jnp.diag(bin_change) +
				jnp.zeros(size).at[row].add(jnp.diag(tile_change), mode='drop')) / 2
			bin_change = bin_change.at[jnp.arange(size), jnp.arange(size)].set(diagonal)

			# the changed pixels p, q; p_in, q_in: padding moved inside the map
			p, q = bins[:, None], bins[None, :]
			p_in, q_in = jnp.minimum(p, nbin - 1), jnp.minimum(q, nbin - 1)
			rescore = (p < nbin) & (q < nbin) & scored[p_in, q_in]
			if conserve:  # update() computes the NLL
				return 0.0, stored.at[p, q].add(bin_change, mode='drop')
			before = stored[p_in, q_in]
			counts = observed[p_in, q_in]
			nll_change = -jnp.sum(jnp.where(rescore,
				weight[p_in,
					q_in] * (nb_logpmf(counts, before + bin_change, theta) -
					nb_logpmf(counts, before, theta)), 0.0))
			return nll_change, stored.at[p, q].add(bin_change, mode='drop')
		return f
	versions = [contacts_change(size) for size in caps]

	def full_nll(cis, kar):
		return nll_of_bins(hic, full_bins(hic, cis, kar, K), theta, weighted, diag)

	def init(kar):
		if not conserve:
			mu = to_bins(hic, expected_map(hic, kar, conserve))
			return mu, nll_of_bins(hic, mu, theta, weighted, diag)
		a = jnp.arange(n_copies)
		I, J = a[:, None], a[None, :]
		# depth 2 and no background: contact_model() then returns the plain cis sums
		cis = to_bins(hic,
			contact_model(tc_dist(hic, kar, I, J), copy_width, tile_of_copy,
				jnp.asarray(hic.tile_w), jnp.asarray(hic.tile_cn), 2.0, K=K,
				C=tc_circ(hic, kar, I, J), trans=(jnp.zeros(ntile), 1.0)))
		return cis, full_nll(cis, kar)

	def update(aux, kar_old, kar_new, i, j):
		# step 1: the tile copies on the walks through rows i and j
		walk_of_copy = kar_old.wid[left_end]
		affected = ((walk_of_copy == kar_old.wid[var_a[i]]) |
			(walk_of_copy == kar_old.wid[var_a[j]]))
		n_affected = affected.sum()
		version = jnp.searchsorted(caps_arr, n_affected)
		nll_change, stored = jax.lax.switch(version, versions,
			(affected, n_affected, kar_old, kar_new, aux[0]))
		if conserve:
			return stored, full_nll(stored, kar_new)
		return stored, aux[1] + nll_change
	return Term(init, lambda aux: aux[1], update)

def distinct_karyotypes(g, top, k):
	"""the k lowest-E entries of top (pairs (E, wiring)) that are distinct karyotypes: list of
	dict(E, wiring, walks, circular)"""
	out, seen = [], set()
	for E, wiring in sorted(top, key=lambda t: t[0]):
		wk, circ = perms_to_walks(g, perms_from_wiring(g, wiring))
		key = tuple(sorted(canonical(w, x) for w, x in zip(wk, circ)))
		if key in seen:
			continue
		seen.add(key)
		out.append(dict(E=float(E), wiring=np.asarray(wiring), walks=wk, circular=circ))
		if len(out) == k:
			break
	return out
