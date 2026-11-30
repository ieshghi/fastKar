"""Plain scores f(kar) -> scalar (jittable; static arrays precomputed outside JAX) and energy helpers for optimize.py."""
import numpy as np
import jax
import jax.numpy as jnp


def walk_sum(kar, per_end_values):
    """sum of per-end values over the ends of each walk: array of length 2*nu indexed by walk id (tail state; unused ids are 0)"""
    v = jnp.asarray(per_end_values)
    return jax.ops.segment_sum(v, kar.wid, num_segments=len(v))

def n_walks(g):
    N = 2 * g.nu
    return lambda kar: jnp.zeros(N).at[kar.wid].set(1.0).sum()

def n_circular(g):
    N = 2 * g.nu
    return lambda kar: jnp.zeros(N).at[kar.wid].max(kar.iscyc.astype(float)).sum()

def amp_entropy(g, amp_nodes):
    """entropy of the distribution of amplicon node visits over walks (a visit = left + right half copy, 1/2 each)"""
    N = 2 * g.nu
    w = np.zeros(N); w[0::2] = np.where(np.isin(g.node_of_uid, np.asarray(amp_nodes)), 0.5, 0.0)  # one end per half copy
    w = jnp.asarray(w)
    def f(kar):
        c = walk_sum(kar, w)
        p = c / c.sum()
        return -jnp.sum(jnp.where(p > 0, p * jnp.log(jnp.where(p > 0, p, 1.0)), 0.0))
    return f

def amp_site_fraction(g, amp_nodes, site_nodes):
    """share of the amplicon on the same walk as an integration site (blog amp_site_fraction): copy-weighted amplicon bp on
    walks that visit a site node / amplicon bp on all walks. Site nodes that are also amplicon nodes are dropped. A half
    copy counts its own width, so a node visit counts the node width. site_nodes: graph node ids, e.g. the nodes overlapping
    a locus called by fastKar_integration_tiles()."""
    N = 2 * g.nu
    amp = np.isin(g.node_of_uid, np.asarray(amp_nodes))
    site = np.isin(g.node_of_uid, np.setdiff1d(np.asarray(site_nodes), np.asarray(amp_nodes)))
    assert amp.any(), 'no amplicon node in the graph'
    assert site.any(), 'no site node (outside the amplicon) in the graph'
    wa = np.zeros(N); wa[0::2] = np.where(amp, g.width_uid, 0.0)  # one end per half copy
    ws = np.zeros(N); ws[0::2] = site.astype(float)
    wa, ws = jnp.asarray(wa), jnp.asarray(ws)
    def f(kar):
        a = walk_sum(kar, wa); s = walk_sum(kar, ws)
        return jnp.sum(jnp.where(s > 0, a, 0.0)) / a.sum()
    return f

def schedule(ts, vs):
    """piecewise-linear t -> value, constant outside [ts[0], ts[-1]]"""
    ts, vs = jnp.asarray(ts, float), jnp.asarray(vs, float)
    return lambda t: jnp.interp(t, ts, vs)

def target(k, sched):
    """energy(values, t) = |values[k] - sched(t)|"""
    return lambda values, t: jnp.abs(values[k] - sched(t))


#### ecDNA caller statistic (fastKar_ecdna / scripts/ecdna_calling.R violin metric) on the expected map of a wiring

def load_ecdna_roles(path):
    """per-bin roles of the ecDNA statistic (one row per data bin, in bins.csv order): chr (0-based chromosome index), A (amplicon tile),
    G (genome tile), EA, EG (expected amplicon / genome trans contacts from graph CN.bp, as fastKar_ecdna). Written by R."""
    import pandas as pd
    ro = pd.read_csv(path)
    return dict(chr=ro['chr'].values, A=ro['A'].values.astype(bool), G=ro['G'].values.astype(bool), EA=ro['EA'].values.astype(float),
                EG=ro['EG'].values.astype(float))

def _ecdna_parts(roles):
    """tiles of the statistic (genome tiles with EA > 0) and the trans masks amplicon bins x tiles, genome bins x tiles"""
    chr_, A, G, EA, EG = roles['chr'], roles['A'], roles['G'], roles['EA'], roles['EG']
    T = (G & (EA > 0)).nonzero()[0]
    tr = chr_[:, None] != chr_[None, :]
    return T, (A[:, None] & tr)[:, T].astype(float), (G[:, None] & tr)[:, T].astype(float), EA[T], EG[T]

def _ecdna_r(M, T, MA, MG, EA, EG, xp):
    """per-tile r_g = log2[(OA / EA) / (OG / EG)] of the full symmetric bin map M; OA / OG = trans contacts with amplicon / genome bins"""
    OA = (M[:, T] * MA).sum(0); OG = (M[:, T] * MG).sum(0)
    with np.errstate(divide='ignore', invalid='ignore'):
        return xp.log2((OA / EA) / (OG / EG)), OG

def ecdna_score_observed(hic, roles):
    """the ecDNA score (median tile r_g) of the observed map hic.x_obs; tiles with OG = 0 dropped, OA = 0 tiles count as -Inf (as fastKar_ecdna)"""
    T, MA, MG, EA, EG = _ecdna_parts(roles)
    X = hic.x_obs + hic.x_obs.T - np.diag(np.diag(hic.x_obs))
    r, OG = _ecdna_r(X, T, MA, MG, EA, EG, np)
    return float(np.median(r[OG > 0]))

def ecdna_score(g, hic, roles, conserve=True):
    """the ecDNA score (median tile r_g) of the noise-free expected bin map (cis + trans; conserve: balanced trans term) as an
    incremental Term. Reuses nll_term's incremental bin map (its aux[0], the cis map when conserve) and adds the trans map each move."""
    import problem as pr
    T, MA, MG, EA, EG = _ecdna_parts(roles)
    T, MA, MG, EA, EG = jnp.asarray(T), jnp.asarray(MA), jnp.asarray(MG), jnp.asarray(EA), jnp.asarray(EG)
    base = pr.nll_term(g, hic, conserve=conserve)
    def score(mu, kar):
        M = pr.full_bins(hic, mu, kar) if conserve else mu
        return jnp.median(_ecdna_r(M, T, MA, MG, EA, EG, jnp)[0])
    def init(kar):
        aux = base.init(kar); return aux[0], aux[1], score(aux[0], kar)
    def update(aux, ko, kn, i, j):
        a2 = base.update((aux[0], aux[1]), ko, kn, i, j); return a2[0], a2[1], score(a2[0], kn)
    return pr.Term(init, lambda aux: aux[2], update)

def amp_circular_fraction(g, amp_nodes):
    """copy-weighted amplicon bp on circular walks / amplicon bp on all walks (a node visit counts the node width)"""
    N = 2 * g.nu
    isamp = np.isin(g.node_of_uid, np.asarray(amp_nodes)); assert isamp.any(), 'no amplicon node in the graph'
    wa = np.zeros(N); wa[0::2] = np.where(isamp, g.width_uid, 0.0); wa = jnp.asarray(wa)
    def f(kar):
        a = walk_sum(kar, wa); cy = jnp.zeros(N).at[kar.wid].max(kar.iscyc.astype(float))
        return jnp.sum(a * cy) / a.sum()
    return f

def ecdna_score_noisy(g, hic, roles, theta=2.0, conserve=True, seed=0):
    """the ecDNA score of ONE noisy Hi-C sample of the state's expected map, as a pseudo-marginal Term (keyed): each proposal draws a
    fresh sample, the accepted state's draw is kept (also across block boundaries, via reinit), so Metropolis on a kernel of
    |S - S_obs| targets the ABC posterior. Cheap sampler (user, 2026-11-18): per tile, O^A = the amplicon trans pixels summed and O^G
    = the genome trans pixels summed, each drawn from an NB moment-matched to the sum of independent NB(theta, mu) pixels
    (mean sum mu, size theta (sum mu)^2 / sum mu^2; exact for a single pixel); ignores the correlation between tiles from shared pixels.
    aux = (cis bin map, NLL, score draw)."""
    import problem as pr
    T, MA, MG, EA, EG = _ecdna_parts(roles)
    T, MA, MG, EA, EG = jnp.asarray(T), jnp.asarray(MA), jnp.asarray(MG), jnp.asarray(EA), jnp.asarray(EG)
    base = pr.nll_term(g, hic, conserve=conserve)
    def nbsum(key, M, W):  # NB draw moment-matched to sum over rows (weights W in {0, 1}) of independent NB(theta, M) pixels, per tile
        mu = (M * W).sum(0); s2 = (M ** 2 * W).sum(0)
        size = jnp.where(s2 > 0, theta * mu ** 2 / jnp.where(s2 > 0, s2, 1.0), 1.0)
        k1, k2 = jax.random.split(key)
        return jax.random.poisson(k2, jax.random.gamma(k1, size) * mu / size).astype(float)
    def draw(mu_cis, kar, key):
        M = (pr.full_bins(hic, mu_cis, kar) if conserve else mu_cis)[:, T]
        ka, kg = jax.random.split(key)
        OA = nbsum(ka, M, MA); OG = nbsum(kg, M, MG)
        r = jnp.log2((OA / EA) / (OG / EG))
        return jnp.nanmedian(jnp.where(OG > 0, r, jnp.nan))
    def init(kar):
        aux = base.init(kar)
        return aux[0], aux[1], draw(aux[0], kar, jax.random.fold_in(jax.random.PRNGKey(seed), jnp.sum(kar.b)))
    def update(aux, ko, kn, i, j, key):
        a2 = base.update((aux[0], aux[1]), ko, kn, i, j); return a2[0], a2[1], draw(a2[0], kn, key)
    def reinit(aux, kar):  # recompute the map from scratch (drift control) but keep the stored draw
        a = base.init(kar); return a[0], a[1], aux[2]
    return pr.Term(init, lambda aux: aux[2], update, keyed=True, reinit=reinit)

def ecdna_score_expected(g, hic, roles, theta=2.0, conserve=True, n=64, seed=0):
    """the expected ecDNA score under Hi-C noise, E[S_noisy] (user, 2026-11-19), as a deterministic incremental Term: the mean over n
    draws of the cheap sampler of ecdna_score_noisy (per tile, O^A and O^G each from an NB moment-matched to the sum of independent
    NB(theta, mu) pixels). The n random keys are fixed (common random numbers), so the value is a fixed function of the wiring
    (no pseudo-marginal stickiness); Monte Carlo sd ~ sd(S_noisy) / sqrt(n). aux = (cis bin map, NLL, score)."""
    import problem as pr
    T, MA, MG, EA, EG = _ecdna_parts(roles)
    T, MA, MG, EA, EG = jnp.asarray(T), jnp.asarray(MA), jnp.asarray(MG), jnp.asarray(EA), jnp.asarray(EG)
    base = pr.nll_term(g, hic, conserve=conserve)
    keys = jax.random.split(jax.random.PRNGKey(seed), n)
    def nbsum(key, mu, s2):
        size = jnp.where(s2 > 0, theta * mu ** 2 / jnp.where(s2 > 0, s2, 1.0), 1.0)
        k1, k2 = jax.random.split(key)
        return jax.random.poisson(k2, jax.random.gamma(k1, size) * mu / size).astype(float)
    def score(mu_cis, kar):
        M = (pr.full_bins(hic, mu_cis, kar) if conserve else mu_cis)[:, T]
        muA, s2A = (M * MA).sum(0), (M ** 2 * MA).sum(0); muG, s2G = (M * MG).sum(0), (M ** 2 * MG).sum(0)
        def one(key):
            ka, kg = jax.random.split(key); OA = nbsum(ka, muA, s2A); OG = nbsum(kg, muG, s2G)
            return jnp.nanmedian(jnp.where(OG > 0, jnp.log2((OA / EA) / (OG / EG)), jnp.nan))
        return jnp.mean(jax.vmap(one)(keys))
    def init(kar):
        aux = base.init(kar); return aux[0], aux[1], score(aux[0], kar)
    def update(aux, ko, kn, i, j):
        a2 = base.update((aux[0], aux[1]), ko, kn, i, j); return a2[0], a2[1], score(a2[0], kn)
    return pr.Term(init, lambda aux: aux[2], update)



#### amplicon x background trans NLL (user, 2026-11-24)

def load_trans_roles(path):
    """per-bin roles (one row per data bin, bins.csv order): chr (chromosome index), A (amplicon bin), B (background bin). Written by R amp_trans_roles()."""
    import pandas as pd
    ro = pd.read_csv(path); b = lambda k: (ro[k].astype(str).str.upper() == 'TRUE').values
    return dict(chr=ro['chr'].values, A=b('A'), B=b('B'))

def amp_trans_nll(g, hic, roles, theta=2.0, caps=(256, 1024, 4096), chunk=256):
    """NB NLL (kinf's: theta, pixel weight widthprod / median width^2, rounded counts) of the pixels amplicon bin x background bin on
    different reference chromosomes, as an incremental Term. Expected = depth / 2 [cis along the walks + conserved trans num_A num_B / Q],
    the same as expected_map(conserve=True), computed only on A x B: aux = (cis A x B bin map without depth / 2, NLL). A move changes cis only
    for copies on the walks through the two swapped rows (A and B copies on them gathered into fixed-capacity buffers, capacity by
    lax.switch; rows in chunks to bound memory); the trans part is rebuilt every move. Bins with bin_keep False are dropped.
    +inf if any tiled bin's trans budget is negative (negative trans counts; only A x B is computed, so the budgets stand for the map)."""
    import problem as pr
    K = pr.get_constants(); am = getattr(hic, 'model', 'ratio') == 'alpha'
    keep = np.asarray(hic.bin_keep, bool)
    Ab = np.nonzero(roles['A'] & keep)[0]; Bb = np.nonzero(roles['B'] & keep)[0]
    assert len(Ab) and len(Bb) and not np.intersect1d(Ab, Bb).size
    P = roles['chr'][Ab][:, None] != roles['chr'][Bb][None, :]
    w = hic.bin_w; wp = w[Ab][:, None] * w[Bb][None, :] / np.median(w) ** 2
    X = (hic.x_obs + np.triu(hic.x_obs, 1).T)[np.ix_(Ab, Bb)]
    W = jnp.asarray(np.where(P, wp, 0.0)); Xj = jnp.asarray(X)
    bin_tc = hic.bin_of_tile[hic.tc_tile]
    pos = lambda bb: np.where(np.isin(np.arange(hic.nbin), bb), np.searchsorted(bb, np.arange(hic.nbin)), -1)
    pA, pB = pos(Ab), pos(Bb)
    cA, cB = np.nonzero(pA[bin_tc] >= 0)[0], np.nonzero(pB[bin_tc] >= 0)[0]  # tile copies in A / B bins
    nA, nB, kA, kB = len(cA), len(cB), len(Ab), len(Bb)
    rA, rB = jnp.asarray(pA[bin_tc][cA]), jnp.asarray(pB[bin_tc][cB])
    cAj, cBj = jnp.asarray(cA), jnp.asarray(cB); uA, uB = jnp.asarray(2 * hic.tc_uid[cA]), jnp.asarray(2 * hic.tc_uid[cB]); tcw = jnp.asarray(hic.tc_w)
    bot = jnp.asarray(hic.bin_of_tile); Aj, Bj = jnp.asarray(Ab), jnp.asarray(Bb); var_a = jnp.asarray(g.var_a)
    def rect(kars, sA, vA, sB, vB):  # sum over (kar, sign) of sign x cis contacts of copies cA[sA] x cB[sB], in bins (kA, kB)
        n = len(sA); m = -(-n // chunk); pad = m * chunk - n
        sA, vA = jnp.pad(sA, (0, pad)).reshape(m, chunk), jnp.pad(vA, (0, pad)).reshape(m, chunk)
        J = cBj[sB][None, :]; wB = tcw[cBj[sB]][None, :]
        def body(M, q):
            s, v = q; I = cAj[s][:, None]
            C = sum(sg * pr.pair_contacts(pr.tc_dist(hic, k, I, J), tcw[I], wB, pr.tc_circ(hic, k, I, J), K=K) for k, sg in kars)
            C = jnp.where(v[:, None] & vB[None, :], C, 0.0)
            R = jax.ops.segment_sum(C.T, rB[sB], num_segments=kB).T
            return M + jax.ops.segment_sum(R, rA[s], num_segments=kA), None
        return jax.lax.scan(body, jnp.zeros((kA, kB)), (sA, vA))[0]
    def nll(cis, kar):
        num, Q, s = pr.trans_model(hic, kar, K); nb = jax.ops.segment_sum(num, bot, num_segments=hic.nbin)
        mu = s * (cis + nb[Aj][:, None] * nb[Bj][None, :] / Q)
        bad = jnp.isnan(s) if am else jnp.any(nb < 0)  # model alpha: fastKar's rule (any tile); ratio: any tiled bin's budget
        return jnp.where(bad, jnp.inf, -jnp.sum(W * pr.nb_logpmf(Xj, mu, theta)))
    cps = [(min(c, nA), min(c, nB)) for c in caps if c < max(nA, nB)] + [(nA, nB)]
    lA, lB = jnp.asarray([c[0] for c in cps]), jnp.asarray([c[1] for c in cps])
    def branch(ca, cb):
        def f(x):
            mA, mB, ko, kn, cis = x
            sA = jnp.nonzero(mA, size=ca, fill_value=0)[0]; sB = jnp.nonzero(mB, size=cb, fill_value=0)[0]
            return cis + rect([(kn, 1.0), (ko, -1.0)], sA, jnp.arange(ca) < mA.sum(), sB, jnp.arange(cb) < mB.sum())
        return f
    br = [branch(*c) for c in cps]
    def init(kar):
        cis = rect([(kar, 1.0)], jnp.arange(nA), jnp.ones(nA, bool), jnp.arange(nB), jnp.ones(nB, bool))
        return cis, nll(cis, kar)
    def update(aux, ko, kn, i, j):
        wi, wj = ko.wid[var_a[i]], ko.wid[var_a[j]]
        mA = (ko.wid[uA] == wi) | (ko.wid[uA] == wj); mB = (ko.wid[uB] == wi) | (ko.wid[uB] == wj)
        k = jnp.maximum(jnp.searchsorted(lA, mA.sum()), jnp.searchsorted(lB, mB.sum()))
        cis = jax.lax.switch(k, br, (mA, mB, ko, kn, aux[0]))
        return cis, nll(cis, kn)
    return pr.Term(init, lambda aux: aux[1], update)

def trans_excess_nll(g, hic, roles, tile, obs, theta=2.0, caps=(256, 1024, 4096), chunk=256, extra=None):
    """trans-excess vector NLL (user, 2026-11-25) as an incremental Term: x_g ~ NB(E_g R_g, theta) over the scored bins g on other reference
    chromosomes than the FISH tile `tile` (bin index); obs = (bin index of g, x_g, E_g = v_a O_g / V_g) as arrays. R_g = [M_ag / (w_a CN_a)] /
    [sum_h M_gh / sum_h w_h CN_h], h = background bins (roles B, bin_keep) on other chromosomes than g, M = expected_map(conserve=True) (cis along the
    walks + conserved trans, all contacts; depth cancels). Scored bins = background bins, plus `extra` (bin indices, e.g. bins near junctions to the
    amplicon; user 2026-11-30): they are scored like background bins but are never reference bins h. aux = (cis tile x scored row, its NLL (unused),
    cis sums S_g over h, value): the tile row reuses amp_trans_nll's incremental cis, S_g is updated over the scored / background copies on the two
    walks through the swapped rows. +inf if any tiled bin's trans budget is negative."""
    import problem as pr
    K = pr.get_constants(); ch = np.asarray(roles['chr']); keep = np.asarray(hic.bin_keep, bool); Bb = np.nonzero(roles['B'] & keep)[0]
    ex = np.setdiff1d(np.asarray([] if extra is None else extra, int), Bb); assert keep[ex].all() and not (ex == tile).any()
    Gb = np.union1d(Bb, ex); isG = np.isin(np.arange(hic.nbin), Gb)  # scored bins (rows); Bb = reference bins (columns)
    base = amp_trans_nll(g, hic, dict(chr=ch, A=np.arange(len(ch)) == tile, B=isG), theta=theta, caps=caps, chunk=chunk)  # cis[0] = tile x Gb
    bin_tc = hic.bin_of_tile[hic.tc_tile]; pos = lambda bb: np.where(np.isin(np.arange(hic.nbin), bb), np.searchsorted(bb, np.arange(hic.nbin)), -1)
    pG, pB = pos(Gb), pos(Bb)
    cG = np.nonzero(pG[bin_tc] >= 0)[0]; cB = np.nonzero(pB[bin_tc] >= 0)[0]; nG, nB, kG = len(cG), len(cB), len(Gb)
    rG = jnp.asarray(pG[bin_tc][cG]); chG = jnp.asarray(ch[bin_tc][cG]); chB = jnp.asarray(ch[bin_tc][cB])
    cGj, cBj = jnp.asarray(cG), jnp.asarray(cB); uG, uB = jnp.asarray(2 * hic.tc_uid[cG]), jnp.asarray(2 * hic.tc_uid[cB])
    tcw = jnp.asarray(hic.tc_w); var_a = jnp.asarray(g.var_a); bot = jnp.asarray(hic.bin_of_tile); Bj, Gj = jnp.asarray(Bb), jnp.asarray(Gb)
    cn = np.bincount(np.asarray(hic.bin_of_tile)[np.asarray(hic.tc_tile)], weights=np.asarray(hic.tc_w), minlength=hic.nbin)  # w CN per bin
    nchr = int(ch.max()) + 1; cBb, cGb = ch[Bb], ch[Gb]; W = np.bincount(cBb, weights=cn[Bb], minlength=nchr); Wh = jnp.asarray(W.sum() - W[cGb]); wa = float(cn[tile])
    cBbj, cGbj = jnp.asarray(cBb), jnp.asarray(cGb)
    gi, x, E = np.asarray(obs[0]), jnp.asarray(obs[1], float), jnp.asarray(obs[2], float); assert np.isin(gi, Gb).all() and (ch[gi] != ch[tile]).all()
    iG = jnp.asarray(pG[gi])
    def gsum(kars, sI, vI, sJ, vJ):  # sum over (kar, sign) of sign x cis contacts of scored copies cG[sI] with background copies cB[sJ] on other chromosomes, per scored bin
        n = len(sI); m = -(-n // chunk); pad = m * chunk - n
        sI, vI = jnp.pad(sI, (0, pad)).reshape(m, chunk), jnp.pad(vI, (0, pad)).reshape(m, chunk); J = cBj[sJ][None, :]; wJ = tcw[cBj[sJ]][None, :]; cJ = chB[sJ][None, :]
        def body(S, q):
            t, u = q; I = cGj[t][:, None]
            C = sum(sg * pr.pair_contacts(pr.tc_dist(hic, k, I, J), tcw[I], wJ, pr.tc_circ(hic, k, I, J), K=K) for k, sg in kars)
            C = jnp.where(u[:, None] & vJ[None, :] & (chG[t][:, None] != cJ), C, 0.0)
            return S + jax.ops.segment_sum(C.sum(1), rG[t], num_segments=kG), None
        return jax.lax.scan(body, jnp.zeros(kG), (sI, vI))[0]
    def value(cis, S, kar):
        num, Q, s = pr.trans_model(hic, kar, K); nb = jax.ops.segment_sum(num, bot, num_segments=hic.nbin); n = nb[Bj]; nG_ = nb[Gj]
        d = n.sum() - jax.ops.segment_sum(n, cBbj, num_segments=nchr)[cGbj]  # trans budget of the background bins on other chromosomes than each scored bin
        R = ((cis[0] + nb[tile] * nG_ / Q) / wa) / ((S + nG_ * d / Q) / Wh); mu = E * R[iG]
        bad = jnp.isnan(s) if hic.model == 'alpha' else jnp.any(nb < 0)  # the scale s cancels in R_g
        return jnp.where(bad, jnp.inf, -jnp.sum(pr.nb_logpmf(x, mu, theta)))
    cps = [(min(c, nG), min(c, nB)) for c in caps if c < max(nG, nB)] + [(nG, nB)]
    lI, lJ = jnp.asarray([c[0] for c in cps]), jnp.asarray([c[1] for c in cps])
    def branch(ci, cj):
        def f(a):
            mI, mJ, ko, kn = a; sI = jnp.nonzero(mI, size=ci, fill_value=0)[0]; sJ = jnp.nonzero(mJ, size=cj, fill_value=0)[0]
            return gsum([(kn, 1.0), (ko, -1.0)], sI, jnp.arange(ci) < mI.sum(), sJ, jnp.arange(cj) < mJ.sum())
        return f
    br = [branch(*c) for c in cps]
    def init(kar):
        a = base.init(kar); S = gsum([(kar, 1.0)], jnp.arange(nG), jnp.ones(nG, bool), jnp.arange(nB), jnp.ones(nB, bool)); return a[0], a[1], S, value(a[0], S, kar)
    def update(aux, ko, kn, i, j):
        a = base.update((aux[0], aux[1]), ko, kn, i, j); wi, wj = ko.wid[var_a[i]], ko.wid[var_a[j]]
        mI = (ko.wid[uG] == wi) | (ko.wid[uG] == wj); mJ = (ko.wid[uB] == wi) | (ko.wid[uB] == wj)
        k = jnp.maximum(jnp.searchsorted(lI, mI.sum()), jnp.searchsorted(lJ, mJ.sum()))
        S = aux[2] + jax.lax.switch(k, br, (mI, mJ, ko, kn)); return a[0], a[1], S, value(a[0], S, kn)
    return pr.Term(init, lambda aux: aux[3], update)
