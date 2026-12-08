"""Temperature scale for the kinf search (fastKar temp.calibrate()): n uniformly random wirings, and from each one random local
move as the search proposes it (a random variable node, then a random transposition of two of its copies); writes the NLL of
the start, of the moved wiring and the change. Scored as cli.py scores (nll(): weighted NB, scored pixels of score_pixels()).

usage: python calibrate.py PROBLEM OUT.tsv N SEED CONSERVE(0/1) DIAG(0/1)
"""
import os, sys
os.environ.setdefault('XLA_PYTHON_CLIENT_PREALLOCATE', 'false')
os.environ.setdefault('XLA_PYTHON_CLIENT_MEM_FRACTION', '0.8')  # JAX caps at 75% of the card even unpreallocated; 0.95 left CUDA too little (CUBIN load OOM)
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import problem as pr  # caps the CPUs on import, before the JAX backend starts
import jax; jax.config.update('jax_enable_x64', True)
import numpy as np
import pandas as pd


def sample_moves(g, f, n, seed, batch=8):
    """n random wirings and one random search move from each, scored by f(b): data frame (node, cn, nll, nll_moved, dnll)"""
    nv = len(g.vnodes)
    B0 = np.asarray(pr.random_b(g, jax.random.PRNGKey(seed), n))
    rng = np.random.default_rng(seed)
    off = np.searchsorted(g.move_node, np.arange(nv)); nmv = np.bincount(g.move_node, minlength=nv)
    nd = rng.integers(0, nv, n)
    i, j = g.moves[off[nd] + rng.integers(0, nmv[nd])].T
    B1 = B0.copy(); r = np.arange(n)
    B1[r, i], B1[r, j] = B0[r, j], B0[r, i]
    F = jax.jit(jax.vmap(f))
    E = lambda B: np.concatenate([np.asarray(F(B[k:k + batch])) for k in range(0, n, batch)])
    E0, E1 = E(B0), E(B1)
    return pd.DataFrame(dict(node=np.asarray(g.vnodes)[nd], cn=np.asarray(g.cn)[nd], nll=E0, nll_moved=E1, dnll=E1 - E0))

def main(folder, out, n, seed, conserve, diag, batch=8):  # ~1.4 GB of GPU memory per wiring at 1 Mb whole genome (HG008)
    g = pr.Graph.load(folder); hic = pr.HiC.load(folder, g)
    nv = len(g.vnodes)
    if nv == 0:
        sys.exit('error: the graph has no variable nodes (no wiring choice to score)')
    print(f'devices: {jax.devices()}; {nv} variable nodes, {hic.nbin} data bins, depth {hic.depth:.4g}', flush=True)
    sample_moves(g, lambda b: pr.nll(g, hic, b, conserve=conserve, diag=diag), n, seed, batch).to_csv(out, sep='\t', index=False)


if __name__ == '__main__':
    a = sys.argv[1:]
    main(a[0], a[1], int(a[2]), int(a[3]), bool(int(a[4])), bool(int(a[5])))
