"""kinf problem: the graph (wiring space), wirings and walks, the walk structure every score sees (Kar), the Hi-C data and
forward model, and the exact NLL (full, and incremental as a Term for optimize.py).

Encoding (R/backwards.R prep_data_for_py): every copy of every half-node has a unique id (uid, 0-based). A left half has its
OUTER end at its genomic left end and its INNER end at the right end; a right half the opposite. Junction copies (ext)
join OUTER ends of two uids; at a node with CN > 1 the free variable is a CN x CN 0/1 permutation joining INNER ends of left
copies (rows) to right copies (cols). End index: 2*uid = genomic left end of the half, 2*uid+1 = right end.
A wiring is b: for each row of var_a (left inner end of every variable node, concatenated), the right inner end it is joined to.
"""
import json
import os

def cap_cpus(n=None):
    """narrow CPU affinity to a block of FASTKAR_KINF_CORES CPUs (chosen by pid) so XLA's thread pools stay under ulimit -u;
    an affinity already at or below the cap (taskset, infer_karyotype(cores =)) is left alone. Must run before the first JAX
    computation (the backend starts lazily)."""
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
    """nu, node_of_uid, side_of_uid (0 left, 1 right), width_uid, ext (junction uid pairs), inner_fixed (CN 1 links),
    var_nodes {node: (left uids, right uids)}, nodes (annotation table), and derived: vnodes (sorted variable nodes),
    cn, start (block offsets in b), var_a, var_b {node: right inner ends}, lp0 (fixed link partner per end, -1 none),
    moves (transpositions of rows within a node block of b), move_node."""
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
        self.var_a = np.concatenate([inner_end(0, var_nodes[n][0]) for n in self.vnodes] or [np.zeros(0, int)])
        self.var_b = {n: inner_end(1, var_nodes[n][1]) for n in self.vnodes}
        self.moves = np.array([(s + a, s + c) for s, k in zip(self.start, self.cn) for a in range(k)
                               for c in range(a + 1, k)], dtype=int).reshape(-1, 2)
        self.move_node = np.repeat(np.arange(len(self.vnodes)), self.cn * (self.cn - 1) // 2)
        N = 2 * self.nu; side = self.side_of_uid
        lp0 = np.full(N, -1)
        def link(a, b):
            assert a != b and lp0[a] < 0 and lp0[b] < 0, 'end with more than one link'
            lp0[a] = b; lp0[b] = a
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
        """needs only nodes.csv, internal_edges.csv, external_edges.csv of the problem folder"""
        folder = folder.rstrip('/') + '/'
        rd = lambda n: pd.read_csv(folder + n + '.csv', index_col=0)
        nodes = rd('nodes').sort_values('unique.id')
        assert (nodes['unique.id'].values - 1 == np.arange(len(nodes))).all()
        ie = rd('internal_edges'); ee = rd('external_edges')
        ie = ie.assign(left=ie['left'] - 1, right=ie['right'] - 1)
        return cls._from_parts(nodes, ee[['n1', 'n2']].values.astype(int) - 1, ie)

    @classmethod
    def from_tables(cls, nodes, junctions):
        """nodes: DataFrame node_id, cn, width (+ optional seqnames, start, end); junctions: DataFrame n1, side1, n2, side2, cn
        (side = 'left'/'right' of the node the junction attaches to). Same uid / junction-copy assignment as prep_data_for_py:
        node by node, left copies then right copies (width: left floor(w/2), right the rest); junction rows repeated cn times,
        the k-th use of (node, side) takes its k-th copy, all n1 ends of all rows before all n2 ends."""
        rows = []
        for _, r in nodes.iterrows():
            wl = int(r['width']) // 2
            for side, w in (('left', wl), ('right', int(r['width']) - wl)):
                for _ in range(int(r['cn'])):
                    d = dict(node_id=int(r['node_id']), side=side, width=float(w))
                    if 'seqnames' in r and 'start' in r and 'end' in r:
                        d.update(seqnames=r['seqnames'], start=r['start'] if side == 'left' else r['end'] - w + 1,
                                 end=r['start'] + w - 1 if side == 'left' else r['end'])
                    rows.append(d)
        nd = pd.DataFrame(rows); nd['unique.id'] = np.arange(1, len(nd) + 1)
        uids = defaultdict(list)
        for u, (n, s) in enumerate(zip(nd['node_id'], nd['side'])):
            uids[(n, s)].append(u)
        jr = junctions.loc[junctions.index.repeat(junctions['cn'].astype(int))]
        occ = defaultdict(int); ends = {}
        for role in ('1', '2'):
            for e, (n, s) in enumerate(zip(jr['n' + role], jr['side' + role])):
                k = (int(n), s)
                assert occ[k] < len(uids[k]), f'more junction copies than half-node copies at {k}'
                ends[(role, e)] = uids[k][occ[k]]; occ[k] += 1
        ext = np.array([(ends[('1', e)], ends[('2', e)]) for e in range(len(jr))], dtype=int)
        left = nd[nd['side'] == 'left']['node_id']; l_u = np.nonzero(nd['side'].values == 'left')[0]
        r_u = np.nonzero(nd['side'].values == 'right')[0]
        ie = pd.DataFrame(dict(node_id=left.values, left=l_u, right=r_u))
        ie['copies'] = ie.groupby('node_id')['node_id'].transform('size')
        return cls._from_parts(nd, ext, ie)

#### wirings

def b_from_perms(g, perms):
    return jnp.concatenate([jnp.asarray(g.var_b[n])[jnp.argmax(jnp.asarray(perms[n]), axis=1)] for n in g.vnodes]) \
        if g.vnodes else jnp.zeros(0, int)

def perms_from_b(g, b):
    b = np.asarray(b); out = {}
    for n, s, k in zip(g.vnodes, g.start, g.cn):
        pos = {e: c for c, e in enumerate(g.var_b[n])}
        M = np.zeros((k, k)); M[np.arange(k), [pos[e] for e in b[s:s + k]]] = 1
        out[n] = M
    return out

def check_b(g, b):
    """b as a numpy int array, or ValueError if it is not a wiring of g"""
    b = np.asarray(b)
    if b.ndim != 1 or len(b) != g.cn.sum():
        raise ValueError(f'init wiring has shape {b.shape}; this problem needs {g.cn.sum()} entries '
                         f'({len(g.vnodes)} variable nodes): was it made for the same graph and target region?')
    for n, s, k in zip(g.vnodes, g.start, g.cn):
        if not np.array_equal(np.sort(b[s:s + k]), np.sort(g.var_b[n])):
            raise ValueError(f'init wiring is not a permutation at node {n}: same graph and target region?')
    return b

def random_b(g, key, k):
    """k uniformly random wirings, (k, len(var_a))"""
    keys = jax.random.split(key, len(g.vnodes))
    blocks = [jnp.asarray(g.var_b[n])[jax.vmap(lambda q: jax.random.permutation(q, c))(jax.random.split(kk, k))]
              for kk, n, c in zip(keys, g.vnodes, g.cn)]
    return jnp.concatenate(blocks, axis=1) if blocks else jnp.zeros((k, 0), int)

#### walks

def read_gwalks(path):
    d = json.load(open(path))
    sn = [[w] if isinstance(w, int) else list(w) for w in d['snode.ids']]  # jsonlite writes length-one vectors as numbers
    circ = d['circular']
    circ = [circ] if isinstance(circ, bool) else list(circ)
    return sn, circ

def write_gwalks(path, walks, circular):
    with open(path, 'w') as f:
        json.dump({'snode.ids': [[int(x) for x in w] for w in walks], 'circular': [bool(c) for c in circular]}, f)

def walks_to_perms(g, snode_ids, circular):
    """hard permutation matrices {node: (CN,CN) 0/1, rows = left copies, cols = right copies} (only nodes with CN>1).
    Copies of a junction (and of a node) are exchangeable; unused copies are assigned greedily in walk order."""
    side = g.side_of_uid; node = g.node_of_uid
    pool = defaultdict(list)  # junction type -> list of (n1, n2) uid pairs still unused
    for n1, n2 in g.ext:
        key = tuple(sorted([(int(node[n1]), int(side[n1])), (int(node[n2]), int(side[n2]))]))
        pool[key].append((int(n1), int(n2)))
    used = set()
    visits = [[[abs(int(s)), 1 if s > 0 else -1, None, None] for s in w] for w in snode_ids]  # [node, sign, entry_uid, exit_uid]
    def junction(va, vb):
        a_side = 1 if va[1] > 0 else 0       # exit through the right (+) / left (-) outer end
        b_side = 0 if vb[1] > 0 else 1       # enter through the left (+) / right (-) outer end
        la, lb = (va[0], a_side), (vb[0], b_side)
        key = tuple(sorted([la, lb]))
        if not pool[key]:
            raise ValueError(f'no unused junction copy of type {key}')
        n1, n2 = pool[key].pop()
        if (int(node[n1]), int(side[n1])) != la:
            n1, n2 = n2, n1
        assert (int(node[n1]), int(side[n1])) == la and (int(node[n2]), int(side[n2])) == lb
        va[3] = n1; vb[2] = n2
        used.add(n1); used.add(n2)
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
        li = {int(u): i for i, u in enumerate(lefts)}; ri = {int(u): i for i, u in enumerate(rights)}
        assert len(link[n]) == len(lefts)
        for lu, ru in link[n]:
            M[li[lu], ri[ru]] += 1
        assert (M.sum(0) == 1).all() and (M.sum(1) == 1).all()
        perms[n] = M
    for l, r in g.inner_fixed:  # CN 1 nodes: only one possible link
        assert (int(l), int(r)) in set(link[int(node[l])])
    return perms

def perms_to_walks(g, perms):
    """walks (lists of signed node ids) and circular flags from hard permutations; linear walks start at an open end"""
    side = g.side_of_uid; node = g.node_of_uid
    outer = {}
    for n1, n2 in g.ext:
        outer[int(n1)] = int(n2); outer[int(n2)] = int(n1)
    inner = {}
    for l, r in g.inner_fixed:
        inner[int(l)] = int(r); inner[int(r)] = int(l)
    for n, (lefts, rights) in g.var_nodes.items():
        M = np.asarray(perms[n])
        for i, j in zip(*np.nonzero(M > 0.5)):
            inner[int(lefts[i])] = int(rights[j]); inner[int(rights[j])] = int(lefts[i])
    visited = set()
    walks, circ = [], []
    def trace(u0):
        out = []; u = u0
        while True:
            out.append(int(node[u]) * (1 if side[u] == 0 else -1))
            visited.add(u); x = inner[u]; visited.add(x)
            if x not in outer: return out, False
            u = outer[x]
            if u == u0: return out, True
    for u in range(g.nu):
        if u not in outer and u not in visited:
            w, c = trace(u); walks.append(w); circ.append(c)
    for u in range(g.nu):
        if u not in visited:
            w, c = trace(u); walks.append(w); circ.append(c)
    return walks, circ

def canonical(walk, circular):
    rev = [-s for s in reversed(walk)]
    if not circular:
        return (False, min(tuple(walk), tuple(rev)))
    cands = []
    for w in (walk, rev):
        for k in range(len(w)):
            cands.append(tuple(w[k:] + w[:k]))
    return (True, min(cands))

def same_karyotype(w1, c1, w2, c2):
    return sorted(canonical(w, c) for w, c in zip(w1, c1)) == sorted(canonical(w, c) for w, c in zip(w2, c2))

#### walk structure: what every score sees

def walkinfo(g, b):
    """exact walk structure of a hard wiring b, without Floyd-Warshall: every end has at most one link partner, so the genome
    is a set of disjoint walks (paths and cycles), found by pointer jumping (log2 N gather rounds; jittable, vmappable).
    State a = 'enter half-copy a//2 at end a, leave at end a^1'; succ(a) = link partner of a^1 (or sink N).
    Returns per end: coord (bp along its walk), wid (walk id), L (cycle length), iscyc."""
    nu = g.nu; N = 2 * nu
    w = jnp.asarray(np.append(np.repeat(g.width_uid, 2), 0.0))  # width of the half crossed in state a; sink 0
    K = int(np.ceil(np.log2(N + 1))) + 1
    idx = jnp.arange(N + 1)
    def jump(s, val, comb):  # K rounds of pointer doubling: val(a) <- comb(val(a), val(s(a))), s <- s(s)
        def body(_, c):
            s, v = c
            return s[s], comb(v, jax.tree.map(lambda x: x[s], v))
        return jax.lax.fori_loop(0, K, body, (s, val))
    lp0 = jnp.asarray(g.lp0); var_a = jnp.asarray(g.var_a)
    lp = lp0.at[var_a].set(b).at[b].set(var_a) if g.vnodes else lp0
    nxt = lp[jnp.arange(N) ^ 1]
    succ = jnp.append(jnp.where(nxt >= 0, nxt, N), N)
    # pass 1: cycle detection and the minimum state of each cycle
    sK, mn = jump(succ, jnp.where(idx < N, idx, N + 1), jnp.minimum)
    cyc = sK != N
    # break each cycle in front of its minimum state, then every state lies on a path
    succ2 = jnp.where(cyc & (succ == mn), N, succ)
    # pass 2: R(a) = width from state a to the tail inclusive; T(a) = tail state of a's path (T(sink) = N)
    _, (R, T) = jump(succ2, (w, idx), lambda v, vs: (v[0] + vs[0], jnp.where(vs[1] == N, v[1], vs[1])))
    R, T, cyc = R[:N], T[:N], cyc[:N]
    circ = jax.ops.segment_max(R, T, num_segments=N)[T]  # cycle length (= R at the head)
    # per half-copy pick the direction with the smaller tail (consistent along each walk)
    s0 = 2 * jnp.arange(nu)
    c = jnp.where(T[s0] <= T[s0 + 1], s0, s0 + 1)  # canonical state per uid
    ce = c ^ 1
    coord = jnp.zeros(N).at[c].set(R[c]).at[ce].set(R[c] - w[c])  # entry end at R, exit end at R - width
    wid = jnp.zeros(N, int).at[c].set(T[c]).at[ce].set(T[c])
    L = jnp.zeros(N).at[c].set(circ[c]).at[ce].set(circ[c])
    iscyc = jnp.zeros(N, bool).at[c].set(cyc[c]).at[ce].set(cyc[c])
    return coord, wid, L, iscyc

class Kar(NamedTuple):
    """a wiring b and its walk structure (per end: coord, wid, L, iscyc; see walkinfo)"""
    b: Any; coord: Any; wid: Any; L: Any; iscyc: Any

def kar(g, b):
    return Kar(b, *walkinfo(g, b))

class Term(NamedTuple):
    """a score with an incremental form (optimize.py): init(kar) -> aux; value(aux) -> scalar;
    update(aux, kar_old, kar_new, i, j) -> aux after swapping rows i, j of b.
    keyed: update takes a 6th argument, a per-proposal random key (stochastic terms, e.g. scores.ecdna_score_noisy).
    reinit: optional reinit(aux_old, kar) -> aux used at block boundaries instead of init(kar) (e.g. to keep a stored random draw)."""
    init: Callable; value: Callable; update: Callable; keyed: bool = False; reinit: Any = None

#### Hi-C forward model (port of fastKar R/forward.R + src/forward_kernel.cpp; constants from data/fastkar_model.json)

_MODEL_PATH = os.path.join(os.path.dirname(os.path.abspath(__file__)), 'data', 'fastkar_model.json')
_CACHE = {}

def get_constants(path=_MODEL_PATH):
    if path not in _CACHE:
        m = json.load(open(path))
        s = m['distance_spline']
        assert s['method'] == 3, 'only R fmm splines are supported'
        _CACHE[path] = dict(
            x=np.asarray(s['x'], dtype=np.float64), y=np.asarray(s['y'], dtype=np.float64),
            b=np.asarray(s['b'], dtype=np.float64), c=np.asarray(s['c'], dtype=np.float64),
            d=np.asarray(s['d'], dtype=np.float64),
            lmin=float(m['lmin']), slope=float(m['slope']), maxval=float(m['maxval']),
            diag_a=float(m['diag_spline']['a']), diag_b=float(m['diag_spline']['b']),
            rho=float(m['interchrom_density']), conserve_K=float(m.get('conserve_K', 'nan')),
            conserve_E=float(m.get('conserve_E', 'nan')), contact_ends_per_bp_1x=float(m.get('contact_ends_per_bp_1x', 'nan')), raw=m)
        # knots at log(step * k) for integer k (the fastKar spline is fitted on a bp grid): a table from
        # floor(d / step) to the knot index replaces the binary search
        x = _CACHE[path]['x']; step = np.exp(x[0]); k = np.exp(x) / step
        if np.allclose(k, np.round(k), rtol=1e-9, atol=0):
            with np.errstate(divide='ignore'):
                grid = np.log(step * np.arange(int(np.round(k[-1])) + 1))
            _CACHE[path]['knot_step'] = float(step)
            _CACHE[path]['knot_table'] = np.searchsorted(x, grid, side='right') - 1
        _CACHE[path].update(_pixint_table(_CACHE[path]))
    return _CACHE[path]

_GL_X = np.array([-0.9061798459386640, -0.5384693101056831, 0.0, 0.5384693101056831, 0.9061798459386640])
_GL_W = np.array([0.2369268850561891, 0.4786286704993665, 0.5688888888888889, 0.4786286704993665, 0.2369268850561891])

def _spline_np(u, K):
    """numpy R fmm spline evaluation (as _spline, float64 regardless of the JAX x64 setting)"""
    x = K['x']; i = np.clip(np.searchsorted(x, u, side='right') - 1, 0, len(x) - 1); dx = u - x[i]
    return K['y'][i] + dx * (K['b'][i] + dx * (K['c'][i] + dx * K['d'][i]))

def _pixint_table(K):
    """tables of the pixel-integrated kernel, as DistModel::build_pixint() in src/forward_kernel.cpp: F = int rho and G = int F
    from s0 = exp(lmin), at the ends of a log grid (step <= 0.002) up to maxval, by 5-point Gauss-Legendre per interval"""
    lmin, maxval = K['lmin'], K['maxval']
    a1, a2 = K['slope'] + 1, K['slope'] + 2
    assert a2 > 0 and abs(a1) > 1e-12, 'pixel integral: power-law slope below the first knot must be > -2 and != -1'
    s0 = np.exp(lmin); rho0 = np.exp(_spline_np(np.array([lmin]), K))[0]
    umax = np.log(maxval); N = int(np.ceil((umax - lmin) / 0.002)); gh = (umax - lmin) / N
    k = np.arange(N); ua = lmin + k * gh; ub = lmin + (k + 1) * gh
    sa = np.exp(ua); sb = np.exp(ub); sb[-1] = maxval
    u = 0.5 * (ub - ua)[:, None] * _GL_X[None, :] + 0.5 * (ua + ub)[:, None]; t = np.exp(u)
    r = np.exp(_spline_np(u, K)) * t * 0.5 * (ub - ua)[:, None] * _GL_W[None, :]   # rho(t) dt
    gF = np.concatenate([[0.0], np.cumsum(r.sum(1))])
    dG = gF[:-1] * (sb - sa) + ((sb[:, None] - t) * r).sum(1)                         # int_sa^sb F
    gG = np.concatenate([[0.0], np.cumsum(dG)])
    return dict(pi_s0=float(s0), pi_rho0=float(rho0), pi_gu0=float(lmin), pi_gh=float(gh),
                pi_gs=np.concatenate([[s0], sb]), pi_gF=gF, pi_gG=gG, pi_Fmax=float(gF[-1]), pi_Gmax=float(gG[-1]),
                pi_M=float(np.exp(_spline_np(np.array([np.log(maxval)]), K))[0] * maxval))

def _table_k(s, K):
    gs = jnp.asarray(K['pi_gs']); N = gs.shape[0] - 1
    ls = jnp.log(jnp.clip(s, K['pi_s0'], K['maxval']))
    k = jnp.clip(jnp.floor((ls - K['pi_gu0']) / K['pi_gh']), 0, N - 1).astype(jnp.int64)
    D = gs[k + 1] - gs[k]
    return k, D, (jnp.clip(s, K['pi_s0'], K['maxval']) - gs[k]) / D

def Gfun(s, K):
    """G(s) = int_{s0}^{s} F, F(s) = int_{s0}^{s} rho (power law below s0, Hermite table, 1/d tail above maxval);
    as DistModel::Gfun"""
    s = jnp.maximum(s, 0.0)
    s0, a1, a2, cc = K['pi_s0'], K['slope'] + 1, K['slope'] + 2, K['pi_rho0'] * K['pi_s0']
    r = jnp.minimum(s, s0) / s0
    Gp = cc / a1 * (s0 / a2 * (r ** a2 - 1) - (jnp.minimum(s, s0) - s0))
    st = jnp.maximum(s, K['maxval'])
    Gt = K['pi_Gmax'] + K['pi_Fmax'] * (st - K['maxval']) + K['pi_M'] * (st * jnp.log(st / K['maxval']) - st + K['maxval'])
    k, D, t = _table_k(s, K); gF = jnp.asarray(K['pi_gF']); gG = jnp.asarray(K['pi_gG'])
    t2 = t * t; t3 = t2 * t
    Gh = (2 * t3 - 3 * t2 + 1) * gG[k] + (t3 - 2 * t2 + t) * D * gF[k] + (-2 * t3 + 3 * t2) * gG[k + 1] + (t3 - t2) * D * gF[k + 1]
    return jnp.where(s < s0, Gp, jnp.where(s > K['maxval'], Gt, Gh))

def Ffun(s, K):
    """F(s) = G'(s), the same pieces as Gfun; as DistModel::Ffun"""
    s = jnp.maximum(s, 0.0)
    s0, a1, cc = K['pi_s0'], K['slope'] + 1, K['pi_rho0'] * K['pi_s0']
    Fp = cc / a1 * ((jnp.minimum(s, s0) / s0) ** a1 - 1)
    st = jnp.maximum(s, K['maxval'])
    Ft = K['pi_Fmax'] + K['pi_M'] * jnp.log(st / K['maxval'])
    k, D, t = _table_k(s, K); gF = jnp.asarray(K['pi_gF']); gG = jnp.asarray(K['pi_gG'])
    t2 = t * t
    Fh = (6 * t2 - 6 * t) / D * gG[k] + (3 * t2 - 4 * t + 1) * gF[k] + (-6 * t2 + 6 * t) / D * gG[k + 1] + (3 * t2 - 2 * t) * gF[k + 1]
    return jnp.where(s < s0, Fp, jnp.where(s > K['maxval'], Ft, Fh))

PIX_NEAR = 20.0  # exact (G-difference) pixel integral for d < PIX_NEAR * max(wa, wb), midpoint beyond (as the C++)

def pixel_contacts(d, wa, wb, C=None, K=None):
    """pixel-integrated Hi-C kernel between tile copies of widths wa, wb at midpoint distance d > 0, as DistModel::pixel():
    exact G(d+A) - G(d+B) - G(d-B) + G(d-A) (A, B = half sum / half difference of the widths) for d < PIX_NEAR * max width,
    midpoint wa wb rho(d) beyond. C: circle length where the two copies lie on one cycle (0 / None: linear); there d is the
    shorter-way distance and the pixel uses the folded antiderivative Gc(s) = 2 F(C/2) (s - C/2) + G(C - s) above C/2,
    exactly whenever the pixel reaches past C/2."""
    K = K or get_constants()
    A = 0.5 * (wa + wb); B = 0.5 * jnp.abs(wa - wb); wmax = jnp.maximum(wa, wb)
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
    """R splinefun (fmm) evaluation at u; outside the knots the first/last cubic is extended (as R does)."""
    x = jnp.asarray(K['x'])
    n = x.shape[0]
    if 'knot_step' in K:  # = searchsorted(x, u, 'right') - 1, without the binary search
        tab = jnp.asarray(K['knot_table'])
        q = jnp.clip(jnp.floor(jnp.exp(jnp.minimum(u, 100.0)) / K['knot_step']), 0, tab.shape[0] - 1).astype(jnp.int64)
        i = jnp.clip(tab[q], 0, n - 1)
        for _ in range(2):  # fix rounding at knots (floor and table can each be one off)
            i = i - (x[i] > u) + ((i + 1 < n) & (x[jnp.minimum(i + 1, n - 1)] <= u))
            i = jnp.clip(i, 0, n - 1)
    else:
        i = jnp.clip(jnp.searchsorted(x, u, side='right') - 1, 0, n - 1)
    dx = u - x[i]
    return jnp.asarray(K['y'])[i] + dx * (jnp.asarray(K['b'])[i] + dx * (jnp.asarray(K['c'])[i] + dx * jnp.asarray(K['d'])[i]))

def distance_density(d, K=None):
    """contact density per bp^2 at distance d > 0 (bp): spline above exp(lmin), power law below, 1/d tail above maxval"""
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

def pair_contacts(d, wa, wb, C=None, dcut=1e10, dfloor=1e-3, K=None):
    """pixel_contacts(d, wa, wb, C); 0 for pairs on different walks (d = bigdist > dcut). Hard cut: the smooth gate 1 / (1 + (d / dcut)^4)
    used before 2026-11-24 lowered cis at 268 Mb by 5e-7 against R"""
    d = jnp.maximum(d, dfloor)
    return jnp.where(d < dcut, pixel_contacts(d, wa, wb, C, K), 0.0)

def contact_matrix(D, w, dcut=1e10, K=None, C=None):
    """per tile-copy pair contacts M[u,v] (symmetric, no mult/depth). D: (ntc,ntc) distances in bp, w: (ntc,) widths,
    C: (ntc,ntc) circle length of pairs on one cycle (0 otherwise; None: all linear), see tc_circ()."""
    wp = w[:, None] * w[None, :]
    eye = jnp.eye(w.shape[0], dtype=bool)
    Ds = jnp.where(eye, 1.0, D)  # keep the unused branch finite
    off = pair_contacts(Ds, w[:, None], w[None, :], C, dcut, K=K)
    return jnp.where(eye, diag_contacts(wp, K), off)

def contact_model(D, w, tile_of_copy, w_tile, cn_tile, depth, dcut=1e10, K=None, C=None, trans=None):
    """expected counts per reference tile pair (full symmetric ntile x ntile; the R map is its upper triangle):
    value(p,q) = depth/2 * [ sum_{u in p, v in q} M[u,v] + w_p w_q rho cn_p cn_q ]; with trans = (num, Q) (conserved
    trans term, conserve_trans()) the trans part is num_p num_q / Q instead."""
    K = K or get_constants()
    M = contact_matrix(D, w, dcut, K, C)
    ntile = w_tile.shape[0]
    seg = lambda X: jax.ops.segment_sum(X, tile_of_copy, num_segments=ntile)
    R = seg(seg(M).T).T
    if trans is None:
        bg = w_tile[:, None] * w_tile[None, :] * K['rho'] * (cn_tile[:, None] * cn_tile[None, :])
    else:
        num, Q = trans
        bg = num[:, None] * num[None, :] / Q
    return 0.5 * depth * (R + bg)

#### conserved ("balanced") trans term (port of R/conserve.R): every copy-bp has the same total contacts K; trans takes
#### what cis leaves. Per tile p, num_p = sum over its tile copies of (K w - I) (I = cis contacts >= 10 kb of the copy along
#### its walk); Q = D S^2 = sum over every half-node copy of (K w - I) + Q_out (genome outside the graph, conserve.csv);
#### trans pixel = num_p num_q / Q (= w_p w_q D B_p B_q of R's trans_weights()).

CONSERVE_X0 = 1e4  # contacts below 10 kb are outside the conserved budget (conserve_model())

def _Fc(d, K):
    x0 = CONSERVE_X0
    return Ffun(jnp.maximum(d, x0), K) - Ffun(x0, K)

def _Gc(x, K):
    x0 = CONSERVE_X0; x = jnp.maximum(x, x0)
    return Gfun(x, K) - Gfun(x0, K) - Ffun(x0, K) * (x - x0)

def _seg_cis(x1, x2, L, cyc, K):
    """cis contacts (>= 10 kb) of the segment [x1, x2] of a walk of length L: G(x2) - G(x1) + G(L - x1) - G(L - x2), on a
    cycle (x2 - x1) 2 F(L / 2)"""
    lin = _Gc(x2, K) - _Gc(x1, K) + _Gc(L - x1, K) - _Gc(L - x2, K)
    return jnp.where(cyc, (x2 - x1) * 2 * _Fc(L / 2, K), lin)

def conserve_trans(hic, kar, K=None):
    """(num per tile, Q) of the conserved trans term for the wiring kar (contact_model(trans=))"""
    K = K or get_constants(); Kb = hic.K  # K of the problem's trans ratio, not the JSON's
    e0 = 2 * jnp.asarray(hic.tc_uid); w = jnp.asarray(hic.tc_w)
    c0, c1 = kar.coord[e0], kar.coord[e0 + 1]
    xc = c0 + jnp.sign(c1 - c0) * jnp.asarray(hic.offL)  # tile-copy centre along its walk
    num_tc = Kb * w - _seg_cis(xc - w / 2, xc + w / 2, kar.L[e0], kar.iscyc[e0], K)
    num = jax.ops.segment_sum(num_tc, jnp.asarray(hic.tc_tile), num_segments=hic.ntile)
    a, z = kar.coord[0::2], kar.coord[1::2]  # the two ends of every half-node copy
    x1, x2 = jnp.minimum(a, z), jnp.maximum(a, z)
    Q = jnp.sum(Kb * (x2 - x1) - _seg_cis(x1, x2, kar.L[0::2], kar.iscyc[0::2], K)) + hic.Q_out
    return num, Q

def _alpha_trans(hic, kar, K):
    """fixed background fraction model (R/conserve.R; derivation and notation ~/public_html/reports/balanced_trans_model):
    M_IJ = K [(1 - alpha) c_IJ + alpha p_I p_J], alpha p_I = w_I / G - (1 - alpha) f_I. G = copy-bp of the genome (walks + 2 reference copies
    outside the graph), Gc = all cis ends of the genome (kernel cis >= 10 kb + E per copy-bp below), f_I = cis ends of the copies of
    tile I / Gc, c_IJ = C_IJ / Gc (C = the kernel's walk contacts, the cis part of the tile map). Returns (num, Q, s) of trans_model(), the map
    being s [C + num_p num_q / Q]: num = alpha p_I, s = K (1 - alpha) / Gc and Q = alpha (1 - alpha) / Gc, so that s C = K (1 - alpha) c and
    s num_p num_q / Q = K alpha p_p p_q (K = contact_ends_per_bp_1x x depth x G). s = nan if any tile has alpha p_I < 0 (fastKar: error
    negative_trans), so the state scores +inf."""
    al = hic.alpha; E = K['conserve_E']
    a, z = kar.coord[0::2], kar.coord[1::2]
    x1, x2 = jnp.minimum(a, z), jnp.maximum(a, z)
    G = jnp.sum(x2 - x1) + hic.G_out
    Gc = jnp.sum(_seg_cis(x1, x2, kar.L[0::2], kar.iscyc[0::2], K)) + hic.cis_out + E * G
    e0 = 2 * jnp.asarray(hic.tc_uid); w = jnp.asarray(hic.tc_w)
    c0, c1 = kar.coord[e0], kar.coord[e0 + 1]
    xc = c0 + jnp.sign(c1 - c0) * jnp.asarray(hic.offL)  # tile-copy centre along its walk
    f = (_seg_cis(xc - w / 2, xc + w / 2, kar.L[e0], kar.iscyc[e0], K) + E * w) / Gc  # f_i of every tile copy
    ap = jax.ops.segment_sum(w / G - (1 - al) * f, jnp.asarray(hic.tc_tile), num_segments=hic.ntile)  # alpha p_I
    wI = jnp.asarray(hic.tile_cn * hic.tile_w)  # w_I = copy-bp of tile I
    s = K['contact_ends_per_bp_1x'] * hic.depth * G * (1 - al) / Gc
    s = jnp.where(jnp.any(ap < -1e-9 * wI / G), jnp.nan, s)
    return ap, al * (1 - al) / Gc, s

def trans_model(hic, kar, K=None):
    """(num per tile, Q, s) of the export's trans model: expected tile map = s [cis + num_p num_q / Q], cis = the kernel's walk contacts.
    model 'ratio' (previous model): conserve_trans(), s = depth / 2. model 'alpha' (fixed background fraction): _alpha_trans()."""
    K = K or get_constants()
    if hic.model == 'alpha':
        return _alpha_trans(hic, kar, K)
    num, Q = conserve_trans(hic, kar, K)
    return num, Q, 0.5 * hic.depth

def full_bins(hic, mu, kar, K=None):
    """expected bin map from a cis bin map mu in the convention of nll_term(conserve=True)'s aux[0] (model 'ratio': scaled by depth / 2;
    'alpha': unscaled) plus the trans term"""
    num, Q, s = trans_model(hic, kar, K)
    return s * (mu + trans_bins(hic, num, Q)) if hic.model == 'alpha' else mu + s * trans_bins(hic, num, Q)

def trans_bins(hic, num, Q):
    """to_bins() of the conserved trans tile map num_p num_q / Q (without the depth / 2 factor), directly on the bins"""
    nb = jax.ops.segment_sum(num, jnp.asarray(hic.bin_of_tile), num_segments=hic.nbin)
    dg = jax.ops.segment_sum(num ** 2, jnp.asarray(hic.bin_of_tile), num_segments=hic.nbin)
    B = nb[:, None] * nb[None, :]
    return B.at[jnp.arange(hic.nbin), jnp.arange(hic.nbin)].set((jnp.diag(B) + dg) / 2) / Q

#### Hi-C data + likelihood

class HiC:
    """tiles (ntile, tc_uid/tc_tile/tc_w/offL/offR per tile copy, tile_w, tile_cn), data bins (nbin, bin_w, bin_of_tile),
    observed counts x_obs (upper triangle), depth, purity"""
    @classmethod
    def load(cls, folder, graph):
        h = cls(); folder = folder.rstrip('/') + '/'
        rd = lambda n: pd.read_csv(folder + n + '.csv', index_col=0)
        tt = rd('tiled_target'); dt = rd('dedup_tiles')
        h.ntile = len(tt)
        h.tc_uid = dt['unique.id'].values.astype(int) - 1
        h.tc_tile = dt['tile.id'].values.astype(int) - 1
        h.tc_w = dt['width'].values.astype(float)
        h.offL = dt['leftdist'].values.astype(float)
        h.offR = dt['rightdist'].values.astype(float)
        h.tile_w = tt['width'].values.astype(float)
        h.tile_cn = np.bincount(h.tc_tile, minlength=h.ntile).astype(float)  # graph CN of the tile = number of copies
        # scoring is on the data bins: every tile lies in one bin, the tile map is summed into bins (to_bins)
        if not os.path.exists(folder + 'bins.csv') or 'bin.id' not in tt.columns:
            raise ValueError(f'{folder}: no bins.csv / bin.id (exported before 2026-11-11, when kinf scored on tiles): '
                             're-export with fastKar::prep_data_for_py()')
        bins = rd('bins')
        h.nbin = len(bins)
        h.bin_w = bins['width'].values.astype(float)
        # bins kept for scoring (less than half in the reference mask; prep_data_for_py(mask =)); exports before 2026-11-18: all kept
        h.bin_keep = (bins['keep'].astype(str).str.upper() == 'TRUE').values if 'keep' in bins.columns else np.ones(h.nbin, bool)
        h.bin_of_tile = tt['bin.id'].values.astype(int) - 1
        gm = rd('gm_dat')
        assert (gm['i'].values <= gm['j'].values).all()
        h.x_obs = np.zeros((h.nbin, h.nbin))
        h.x_obs[gm['i'].values - 1, gm['j'].values - 1] = np.round(gm['value'].values)  # upper triangle; compdats rounds too
        h.depth = float(pd.read_csv(folder + 'depth.csv')['x'].iloc[0])
        h.purity = float(pd.read_csv(folder + 'purity.csv')['x'].iloc[0])
        # genome outside the graph's nodes, for the conserved trans term (folders exported before 2026-11-14 have none)
        h.Q_out = float(rd('conserve')['Q_out'].iloc[0]) if os.path.exists(folder + 'conserve.csv') else float('nan')
        # library trans ratio and its per copy-bp budget K (folders exported before 2026-11-24: ratio 1, K of the model JSON)
        cv = rd('conserve') if os.path.exists(folder + 'conserve.csv') else None
        new = cv is not None and 'trans_ratio' in cv.columns
        h.trans_ratio = float(cv['trans_ratio'].iloc[0]) if new else 1.0
        h.K = float(cv['K'].iloc[0]) if new else get_constants()['conserve_K']
        # trans model of the export: 'alpha' (fixed background fraction, fastKar default since 2026-11-25) or 'ratio' (previous; folders without a model column)
        h.model = str(cv['model'].iloc[0]) if cv is not None and 'model' in cv.columns else 'ratio'
        if h.model == 'alpha':
            h.alpha = float(cv['alpha'].iloc[0]); h.cis_out = float(cv['cis_out'].iloc[0]); h.G_out = float(cv['G_out'].iloc[0])
            assert np.isfinite(get_constants()['conserve_E']), 'model JSON without conserve_E: rerun scripts/export_kinf_model.R'
        assert h.purity == 1.0, 'purity < 1 not ported'
        return h

def nb_logpmf(x, mu, theta):
    mu_s = jnp.where(mu > 0, mu, 1.0)
    p = theta / (theta + mu_s)
    lp = gammaln(x + theta) - gammaln(theta) - gammaln(x + 1) + theta * jnp.log(p) + x * jnp.log1p(-p)
    return jnp.where(mu > 0, lp, 0.0)  # R compdats: logprob[y == 0] = 0

def to_bins(hic, Y):
    """tile map Y (full symmetric ntile x ntile, R map = upper triangle) -> full symmetric nbin x nbin map whose upper triangle
    is rebin_matrix() of Y's: off-diagonal bin pairs sum all tile pairs (p in A, q in B); a diagonal bin sums its tile pairs
    p <= q once (= (sum_{p,q in A} Y + trace_A) / 2)."""
    bot = jnp.asarray(hic.bin_of_tile); nb = hic.nbin
    seg = lambda X: jax.ops.segment_sum(X, bot, num_segments=nb)
    B = seg(seg(Y).T).T
    d = (jnp.diag(B) + seg(jnp.diag(Y))) / 2
    return B.at[jnp.arange(nb), jnp.arange(nb)].set(d)

def tc_dist(hic, kar, I, J, bigdist=1e12):
    """distances between tile copies I and J (index arrays, broadcast) on the wiring kar: min over the 4 end pairings of offset +
    end-end distance along the shared walk (shorter way round a cycle; bigdist between walks); |difference of offsets| within
    one half copy; 0 for I == J"""
    uid = jnp.asarray(hic.tc_uid); oL = jnp.asarray(hic.offL); oR = jnp.asarray(hic.offR)
    def ed(e1, e2):
        d = jnp.abs(kar.coord[e1] - kar.coord[e2])
        d = jnp.where(kar.iscyc[e1], jnp.minimum(d, kar.L[e1] - d), d)
        d = jnp.where(kar.wid[e1] == kar.wid[e2], d, bigdist)
        return jnp.where(e1 == e2, 0.0, d)
    Li, Ri, Lj, Rj = 2 * uid[I], 2 * uid[I] + 1, 2 * uid[J], 2 * uid[J] + 1
    m = jnp.minimum(jnp.minimum(ed(Li, Lj) + oL[I] + oL[J], ed(Ri, Rj) + oR[I] + oR[J]),
                    jnp.minimum(ed(Li, Rj) + oL[I] + oR[J], ed(Ri, Lj) + oR[I] + oL[J]))
    d = jnp.where(uid[I] == uid[J], jnp.abs(oL[I] - oL[J]), m)
    return jnp.where(I == J, 0.0, d)

def tc_circ(hic, kar, I, J):
    """circle length for tile copies I, J (index arrays, broadcast) on one cycle of the wiring kar, else 0 (pixel_contacts)"""
    e = 2 * jnp.asarray(hic.tc_uid)
    ei, ej = e[I], e[J]
    return jnp.where(kar.iscyc[ei] & (kar.wid[ei] == kar.wid[ej]), kar.L[ei], 0.0)

def expected_map(hic, kar, dcut=1e10, conserve=False):
    """expected counts, full symmetric tile x tile map (R map = upper triangle), for the wiring kar; conserve: the conserved
    trans term (as forward_simulate(conserve = TRUE))"""
    a = jnp.arange(len(hic.tc_uid)); I, J = a[:, None], a[None, :]
    if getattr(hic, 'model', 'ratio') == 'alpha':
        if not conserve: raise ValueError('a fixed background fraction export (model alpha) needs conserve = True')
        num, Q, s = trans_model(hic, kar)
        return contact_model(tc_dist(hic, kar, I, J), jnp.asarray(hic.tc_w), jnp.asarray(hic.tc_tile), jnp.asarray(hic.tile_w),
                             jnp.asarray(hic.tile_cn), 2 * s, dcut, K=get_constants(), C=tc_circ(hic, kar, I, J), trans=(num, Q))
    return contact_model(tc_dist(hic, kar, I, J), jnp.asarray(hic.tc_w), jnp.asarray(hic.tc_tile),
                         jnp.asarray(hic.tile_w), jnp.asarray(hic.tile_cn), hic.depth, dcut,
                         K=dict(get_constants(), rho=get_constants()['rho'] * hic.trans_ratio), C=tc_circ(hic, kar, I, J),
                         trans=conserve_trans(hic, kar) if conserve else None)

def score_pixels(hic, diag=False):
    """upper-triangle pixels that are scored (and counted in rescale totals): both bins kept (hic.bin_keep), diagonal only if diag;
    if hic.pix_mask is set (nbin x nbin bool, symmetric; e.g. amplicon x off-amplicon bins, user 2026-11-23), only pixels where it is True"""
    k = np.asarray(hic.bin_keep, bool)
    P = np.triu(np.ones((hic.nbin, hic.nbin), bool), 0 if diag else 1) & k[:, None] & k[None, :]
    pm = getattr(hic, 'pix_mask', None)
    return P if pm is None else P & np.asarray(pm, bool)

def nll_of_bins(hic, mu, theta=2.0, weighted=True, diag=False):
    """compmaps conventions: NB NLL of the bin map mu over the upper triangle, pixel weight widthprod / area0
    (area0 = median(bin width)^2; weighted=False: 1), observed counts rounded (HiC.load). diag: include the diagonal (self-)pixels
    (compmaps(if.diag = TRUE)); default False since 2026-11-18 (= compmaps(if.diag = FALSE)). Only pixels between kept bins
    (hic.bin_keep; = compmaps(mask = keep)). +inf if any bin pair of the map (scored or not) has a negative expected count: possible
    at a low trans ratio, when a long walk's cis exceeds K; the search rejects such states (nb_logpmf gives them log p = 0)"""
    w = hic.bin_w; n = hic.nbin
    wp = jnp.asarray(w[:, None] * w[None, :]) / np.median(w) ** 2 if weighted else jnp.ones((n, n))
    tri = jnp.asarray(score_pixels(hic, diag))
    L = -jnp.sum(jnp.where(tri, wp * nb_logpmf(jnp.asarray(hic.x_obs), mu, theta), 0.0))
    return jnp.where(jnp.any(mu < 0) | jnp.any(jnp.isnan(mu)), jnp.inf, L)  # nan: negative trans in the alpha model

def nll(g, hic, b, theta=2.0, weighted=True, conserve=False, diag=False):
    """full NLL of the wiring b on the data bins"""
    return nll_of_bins(hic, to_bins(hic, expected_map(hic, kar(g, b), conserve=conserve)), theta, weighted, diag)

def rescale_depth(g, hic, n, seed, batch=8, conserve=False, diag=False):  # was 64: a batch of 64 whole-genome 1 Mb maps (HG008) needed ~92 GB in calibrate.py
    """multiply hic.depth (in place) by sum(observed) / median(sum(expected)) over n uniformly random wirings, both over the
    scored pixels of the data-bin map (score_pixels: kept bins, diagonal only if diag); returns the ratio. The expected map is linear in depth."""
    P = score_pixels(hic, diag); Pj = jnp.asarray(P)
    if len(g.vnodes) == 0:
        n = 1
    tot = jax.jit(jax.vmap(lambda b: jnp.sum(jnp.where(Pj, to_bins(hic, expected_map(hic, kar(g, b), conserve=conserve)), 0.0))))
    r = random_b(g, jax.random.PRNGKey(seed + 7919), n)
    totals = np.concatenate([np.asarray(tot(r[i:i + batch])) for i in range(0, n, batch)])
    ratio = float(np.sum(np.where(P, hic.x_obs, 0.0)) / np.median(totals))
    hic.depth *= ratio
    return ratio

def nll_term(g, hic, dcut=1e10, theta=2.0, weighted=True, caps=(64, 128, 256, 512, 1024, 2048, 4096), conserve=False, diag=False):
    """the exact NLL as an incremental Term; aux = (mu = full symmetric expected BIN map (diagonal = the bin's upper-triangle
    sum), nll). A move swaps b[i], b[j] for two rows of one node. Only the walks through those rows change, and the set S of
    tile copies on them is the same before and after. Copies on different walks have no contacts (beyond the constant
    interchromosomal background), so only copy pairs in S x S change, hence only tile pairs within tiles(S): the update costs
    O(|S|^2) instead of O(ntc^2). S is gathered into a fixed-capacity buffer chosen by lax.switch over a ladder of capacities
    (so the update cannot be vmapped efficiently); the change of the tile map is summed into the bins of tiles(S) (to_bins).
    conserve: the conserved trans term (expected_map(conserve=True)). Every move changes Q, hence every trans pixel, so aux[0]
    is the CIS bin map (updated as above) and each update rebuilds the trans bin map (trans_bins) and the full NLL (exact).
    diag: score the diagonal (self-)pixels too (default False, as nll_of_bins)."""
    K = get_constants()
    var_a = jnp.asarray(g.var_a)
    ntc = len(hic.tc_uid); ntile = hic.ntile; nbin = hic.nbin
    am = getattr(hic, 'model', 'ratio') == 'alpha'
    if am and not conserve: raise ValueError('a fixed background fraction export (model alpha) needs conserve = True')
    hd = 1.0 if am else 0.5 * hic.depth  # model alpha: the cis map is kept unscaled (the scale depends on the wiring)
    Lu = jnp.asarray(2 * hic.tc_uid); tc_w = jnp.asarray(hic.tc_w); tile_of = jnp.asarray(hic.tc_tile)
    w = hic.bin_w
    wp = jnp.asarray(w[:, None] * w[None, :] / np.median(w) ** 2) if weighted else jnp.ones((nbin, nbin))
    x = jnp.asarray(hic.x_obs)
    P = jnp.asarray(score_pixels(hic, diag))  # scored pixels (kept bins; diagonal only if diag)
    bin_ext = jnp.asarray(np.append(hic.bin_of_tile, nbin))  # padded tile index ntile -> padded bin nbin
    caps = [c for c in sorted(caps) if c < ntc] + [ntc]
    caps_arr = jnp.asarray(caps)

    def branch(c):
        def f(args):
            mask, cnt, ko, kn, mu = args
            S = jnp.nonzero(mask, size=c, fill_value=0)[0]
            valid = jnp.arange(c) < cnt
            I, J = S[:, None], S[None, :]
            wS = tc_w[S]
            dM = (contact_matrix(tc_dist(hic, kn, I, J), wS, dcut, K, tc_circ(hic, kn, I, J))
                  - contact_matrix(tc_dist(hic, ko, I, J), wS, dcut, K, tc_circ(hic, ko, I, J)))
            dM = jnp.where(valid[:, None] & valid[None, :], dM, 0.0)
            tS = jnp.where(valid, tile_of[S], ntile)
            T = jnp.unique(tS, size=c, fill_value=ntile)
            loc = jnp.searchsorted(T, tS)
            dmu = hd * jnp.zeros((c, c)).at[loc[:, None], loc[None, :]].add(dM, mode='drop')  # tile map change on T x T
            # sum into bins: off-diagonal bin pairs take every tile pair, a diagonal bin its pairs p <= q once
            tb = bin_ext[T]
            U = jnp.unique(tb, size=c, fill_value=nbin)
            lb = jnp.searchsorted(U, tb)
            dB = jnp.zeros((c, c)).at[lb[:, None], lb[None, :]].add(dmu, mode='drop')
            dd = (jnp.diag(dB) + jnp.zeros(c).at[lb].add(jnp.diag(dmu), mode='drop')) / 2
            dB = dB.at[jnp.arange(c), jnp.arange(c)].set(dd)
            p, q = U[:, None], U[None, :]
            pc, qc = jnp.minimum(p, nbin - 1), jnp.minimum(q, nbin - 1)
            ok = (p < nbin) & (q < nbin) & P[pc, qc]
            if conserve:  # NLL recomputed in full in update()
                return 0.0, mu.at[p, q].add(dB, mode='drop')
            mo = mu[pc, qc]; xx = x[pc, qc]
            dnll = -jnp.sum(jnp.where(ok, wp[pc, qc] * (nb_logpmf(xx, mo + dB, theta) - nb_logpmf(xx, mo, theta)), 0.0))
            return dnll, mu.at[p, q].add(dB, mode='drop')
        return f
    branches = [branch(c) for c in caps]

    full = lambda mu_cis, kar: full_bins(hic, mu_cis, kar, K)
    def init(kar):
        if am:  # aux[0] = unscaled cis map
            a = jnp.arange(ntc); I, J = a[:, None], a[None, :]
            mu = to_bins(hic, contact_model(tc_dist(hic, kar, I, J), tc_w, tile_of, jnp.asarray(hic.tile_w), jnp.asarray(hic.tile_cn), 2.0, dcut,
                                            K=K, C=tc_circ(hic, kar, I, J), trans=(jnp.zeros(ntile), 1.0)))
            return mu, nll_of_bins(hic, full(mu, kar), theta, weighted, diag)
        mu = to_bins(hic, expected_map(hic, kar, dcut, conserve))
        if conserve:  # aux[0] = cis map
            mu = mu - hd * trans_bins(hic, *conserve_trans(hic, kar, K))
            return mu, nll_of_bins(hic, full(mu, kar), theta, weighted, diag)
        return mu, nll_of_bins(hic, mu, theta, weighted, diag)
    def update(aux, ko, kn, i, j):
        tcw = ko.wid[Lu]
        mask = (tcw == ko.wid[var_a[i]]) | (tcw == ko.wid[var_a[j]])
        cnt = mask.sum()
        dnll, mu2 = jax.lax.switch(jnp.searchsorted(caps_arr, cnt), branches, (mask, cnt, ko, kn, aux[0]))
        if conserve:
            return mu2, nll_of_bins(hic, full(mu2, kn), theta, weighted, diag)
        return mu2, aux[1] + dnll
    return Term(init, lambda aux: aux[1], update)


def distinct_karyotypes(g, top, k):
    """the k lowest-E entries of top (pairs (E, b)) that are distinct karyotypes: list of dict(E, b, walks, circular)"""
    out, seen = [], set()
    for E, b in sorted(top, key=lambda t: t[0]):
        wk, circ = perms_to_walks(g, perms_from_b(g, b))
        key = tuple(sorted(canonical(w, x) for w, x in zip(wk, circ)))
        if key in seen:
            continue
        seen.add(key)
        out.append(dict(E=float(E), b=np.asarray(b), walks=wk, circular=circ))
        if len(out) == k:
            break
    return out
