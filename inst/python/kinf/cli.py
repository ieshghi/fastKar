"""Command-line entry point: infer a karyotype (wiring of a genome graph) from Hi-C by search on the
exact NLL.

Input: a problem folder written by prep_data_for_py() in R/inference.R (or from R, use
infer_karyotype() in the same file, which writes the folder, calls this script and reads the result
back as a gWalk). Output (OUT): gwalks.json (best karyotype: signed snode ids on the gGraph passed
to prep_data_for_py, circular flags; read in R with read_kinf_gwalks()), summary.json, trace.tsv
(best and every chain's NLL per block), best_wiring.npy; with --topk K > 1 also topk.json (the K
best distinct
karyotypes visited: list of {nll, snode.ids, circular}); with --history N > 0 also history.tsv (NLL
of every chain every N proposals: steps, chain, nll; minus the truth NLL with --truth), for
convergence plots.

Usage: python cli.py PROBLEM OUT [--method mcmc|greedy] [--chains 16] [--steps 20000] [--block 500]
	   [--seed 0] [--device auto|gpu|cpu] [--truth] [--topk 1]
	   [--history 0]
	   [--init FILE] [--init-random 0] [--conserve 0] [--diag 0]
--loss amplicon_rows: topology inference (R infer_topology()): the NB score of every amplicon bin
against every bin off the amplicon (scores.amplicon_nb), read from the problem folder: roles.csv,
bin_coverage.csv, amplicon_bin.txt, amplicon_nodes.txt; option --focus-share; see run_amplicon()
for the search and its outputs.
CPU use is capped to FASTKAR_KINF_CORES CPUs (default 8; 0 = no cap) when problem.py is imported,
before JAX starts.
Run with PYTHONPATH unset (env -u PYTHONPATH); entries from PYTHONPATH are dropped from sys.path
here as well.
"""
import os, sys
_pp = [os.path.abspath(p) for p in os.environ.get('PYTHONPATH', '').split(os.pathsep) if p]
# foreign PYTHONPATH breaks numpy
sys.path[:] = [p for p in sys.path if os.path.abspath(p or '.') not in _pp]
sys.path.insert(0, os.path.dirname(os.path.abspath(__file__)))
import argparse, json

def parse():
	ap = argparse.ArgumentParser(
		description='Karyotype inference from Hi-C (exact-NLL search).')
	ap.add_argument('problem', help='problem folder from prep_data_for_py()')
	ap.add_argument('out', help='output folder (created)')
	ap.add_argument('--method', default='mcmc', choices=['mcmc', 'greedy'],
		help='mcmc: independent chains at T = 1 (default); greedy: T = 0')
	ap.add_argument('--chains', type=int, default=16, help='number of chains [16]')
	ap.add_argument('--steps', type=int, default=20000,
		help='proposals per chain, rounded down to whole blocks [20000]')
	ap.add_argument('--block', type=int, default=500,
		help='proposals per chain per compiled block (log, trace) [500]')
	ap.add_argument('--seed', type=int, default=0)
	ap.add_argument('--device', default='auto', choices=['auto', 'gpu', 'cpu'],
		help='auto: GPU if available, else CPU with a warning; '
		'gpu: fail without a GPU [auto]')
	ap.add_argument('--topk', type=int, default=1,
		help='also write the K best distinct karyotypes visited by any chain '
		'to topk.json [1: off]')
	ap.add_argument('--init', metavar='FILE',
		help='warm start: best_wiring.npy (or a stack of wirings, .npy) or a gwalks.json / '
		'topk.json from a previous run on the same graph and target region '
		'(any pix.size); chains take the given wirings in order, round robin')
	ap.add_argument('--init-random', type=int, default=0, metavar='N',
		help='with --init: leave the last N chains on random starts (control) [0]')
	ap.add_argument('--history', type=int, default=0, metavar='N',
		help='write the NLL of every chain every N proposals to history.tsv [0: off]')
	ap.add_argument('--diag', type=int, default=0, choices=[0, 1],
		help='1: also score the diagonal (self-)pixels [0]')
	ap.add_argument('--conserve', type=int, default=1, choices=[0, 1],
		help='1: contact-conserving background with the alpha of conserve.csv; 0: constant '
		'background rate x CN x CN (as fastKar forward_simulate(conserve =)) [1]')
	ap.add_argument('--loss', default='nll', choices=['nll', 'amplicon_rows'],
		help='nll: Hi-C NLL of the whole map (default); amplicon_rows: NB score of every '
		'amplicon bin x every bin off the amplicon (needs the files of R infer_topology())')
	ap.add_argument('--focus-share', type=float, default=0.75, metavar='F',
		help='topology inference: share of proposals on amplicon nodes and nodes joined to '
		'them [0.75]')
	ap.add_argument('--save-wirings', type=int, default=0, choices=[0, 1],
		help='topology inference: 1: write the wiring of every chain after each block to '
		'wirings.npy [0]')
	ap.add_argument('--truth', action='store_true',
		help='also score PROBLEM/truth_gwalks.json (simulations): NLL gap and exact '
		'recovery')
	return ap.parse_args()

def main():
	a = parse()
	if a.loss != 'nll' and (a.truth or a.method != 'mcmc' or not a.conserve or a.diag):
		sys.exit('error: --loss amplicon_rows needs --method mcmc, --conserve 1 and no '
			'--truth or --diag')
	if a.device == 'cpu':
		os.environ['JAX_PLATFORMS'] = 'cpu'
	# don't grab 75% of a shared GPU
	os.environ.setdefault('XLA_PYTHON_CLIENT_PREALLOCATE', 'false')
	# JAX caps at 75% of the card even unpreallocated; 0.95 left CUDA too little (CUBIN load
	# OOM)
	os.environ.setdefault('XLA_PYTHON_CLIENT_MEM_FRACTION', '0.8')
	# problem caps the CPUs on import, before the JAX backend starts
	import problem as pr, optimize as opt
	import jax
	jax.config.update('jax_enable_x64', True)
	import numpy as np
	log = lambda s: print(s, flush=True)

	devs = jax.devices()
	log(f'devices: {devs}')
	if a.device != 'cpu' and devs[0].platform != 'gpu':
		if a.device == 'gpu':
			sys.exit('error: --device gpu but JAX found no GPU (CUDA init failed or '
				'CUDA_VISIBLE_DEVICES empty)')
		log('WARNING: no GPU found, running on CPU (~20x slower)')

	folder = a.problem.rstrip('/')
	g = pr.Graph.load(folder)
	hic = pr.HiC.load(folder, g)
	log(f'problem {folder}: {len(g.nodes)} node ends, {len(g.vnodes)} variable nodes' +
		f', {hic.nbin} data bins (scored), {hic.ntile} tiles, '
		f'{len(hic.tc_uid)} tile copies')
	if a.loss != 'nll':
		return run_amplicon(a, g, hic, folder, log)
	cons = bool(a.conserve)
	dg = bool(a.diag)
	if cons and not np.isfinite(hic.alpha):
		sys.exit(f'error: --conserve 1 but {folder} has no background fraction '
			f'(conserve.csv): re-export with fastKar::prep_data_for_py()')
	nll_truth = None
	if a.truth:
		sn, circ = pr.read_gwalks(folder + '/truth_gwalks.json')
		nll_truth = float(pr.nll(g, hic,
			pr.wiring_from_perms(g, pr.walks_to_perms(g, sn, circ)),
			conserve=cons, diag=dg))
		log(f'truth NLL {nll_truth:.6g} (reported values below are gaps to it)')
	ref = nll_truth or 0.0

	init = load_init(g, a.init) if a.init else None
	if init:
		try:
			init = [pr.check_wiring(g, wiring) for wiring in init]
		except ValueError as e:
			sys.exit(f'error: --init {a.init}: {e}')
	os.makedirs(a.out, exist_ok=True)
	T = 0.0 if a.method == 'greedy' else 1.0
	res = opt.optimize(g, pr.nll_term(g, hic, conserve=cons, diag=dg), T=T, chains=a.chains,
		steps=a.steps, block=a.block,
		seed=a.seed, init=init, init_random=a.init_random,
		history_every=a.history, topk=a.topk, log=log)
	best, tr, H = res['best'], res['trace'], res['history']
	with open(os.path.join(a.out, 'trace.tsv'), 'w') as f:
		f.write('steps\tbest\t' + '\t'.join(f'chain{c}' for c in range(a.chains)) + '\n')
		if tr:
			for s, lowest, cur in zip(tr['steps'], tr['best'], tr['cur']):
				f.write(f'{s}\t{lowest - ref:.6g}\t' +
					'\t'.join(f'{x - ref:.6g}' for x in cur) + '\n')
	if a.history > 0:
		with open(os.path.join(a.out, 'history.tsv'), 'w') as f:
			f.write('steps\tchain\tnll\n')
			if H:
				f.write(''.join(f'{s}\t{c}\t{e - ref:.10g}\n' for s, c, e in
					zip(H['step'], H['chain'], H['E'])))

	wk, circular = pr.perms_to_walks(g, pr.perms_from_wiring(g, best['wiring']))
	pr.write_gwalks(os.path.join(a.out, 'gwalks.json'), wk, circular)
	np.save(os.path.join(a.out, 'best_wiring.npy'), best['wiring'])
	if a.topk > 1:
		top = pr.distinct_karyotypes(g, res['top'], a.topk)
		with open(os.path.join(a.out, 'topk.json'), 'w') as f:
			json.dump([{'nll': t['E'],
				'snode.ids': [[int(x) for x in w] for w in t['walks']],
				'circular': [bool(c) for c in t['circular']]}
				for t in top], f)
		log(f'top {len(top)} karyotypes, NLL - best: ' +
			' '.join(f"{t['E'] - best['E']:.3g}" for t in top))
	r = res['summary']
	summ = dict(problem=os.path.abspath(folder), device=str(devs[0].platform),
		depth=hic.depth,
		alpha=hic.alpha if cons else None,
		n_walks=len(wk),
		n_circular=int(sum(circular)),
		conserve=bool(a.conserve), diag=dg, method=a.method, seed=a.seed,
		chains=r['chains'], steps=r['steps'], block=r['block'],
		T=T, best_nll=best['E'],
		best_rel=best['E'] - ref,
		n_var_nodes=r['n_var_nodes'], n_moves=r['n_moves'])
	summ.update({k: r[k] for k in ('acc_rate', 'wall_s',
		'ms_per_proposal') if k in r})
	if nll_truth is not None:
		summ.update(nll_truth=nll_truth, gap_to_truth=best['E'] - nll_truth,
			exact_recovery=bool(pr.same_karyotype(wk, circular, sn,
				circ)))
	json.dump(summ, open(os.path.join(a.out, 'summary.json'), 'w'), indent=1)
	log('done: ' + json.dumps({k: v for k, v in summ.items() if k in
		('best_nll', 'gap_to_truth', 'exact_recovery', 'n_walks', 'n_circular', 'wall_s',
			'ms_per_proposal')}))

def run_amplicon(a, g, hic, folder, log):
	"""Topology inference. --loss amplicon_rows: search on the NB score of every amplicon bin
	against every kept bin off the amplicon (scores.amplicon_nb), theta fitted once on the quiet
	bins: not near_breakend (bin_table.tsv) and off the amplicon's chromosomes.
	Starts: the first --chains of 8 x --chains uniformly random wirings with a finite loss, or
	the wirings of --init. Proposals: --focus-share on amplicon nodes and nodes joined to them
	(scores.focus_weights). Search: independent chains at T = 1 for --steps steps.
	Outputs (OUT):
	  cold.tsv          every chain and step: step, chain, T (1), E, nll, tile_circ (circular
	                    fraction of the amplicon bin), ecdna_frac (the same for
	                    circles without a centromere-flank node)
	  all.tsv           the same, every 50th step
	  nll.npy, circular_fraction.npy, acentric_fraction.npy
	                    chains x steps (float)
	  centromere_links.npy
	                    chains x steps x centromeres (int): gene-node copies on a walk that
	                    holds that centromere's flank node; order: centromeres.txt
	  copies_per_walk.npy
	                    chains x steps x gene copies (uint16): gene copies on each walk, from
	                    most to fewest, then 0
	  mean_g.npy        chains x steps (float): clustering of the gene copies along the linear
	                    walks, 1-100 Mb; 1 = random (scores.copy_metrics)
	  wirings.npy       --save-wirings 1: chains x blocks x wiring length; block k (from 0) =
	                    the state after step (k + 1) x --block (problem.perms_from_wiring(),
	                    perms_to_walks() give its walks)
	  best_gwalks.json  best state (read_kinf_gwalks())
	  best_vec.tsv      the amplicon bin a against every scored bin b: chr, start, end, x =
	                    n_ab, v = v_b, obs = y_ab, pred = predicted y_ab of the best state
	  best_rows.tsv.gz  per scored pixel of the best state: row, col
	                    (bins.csv rows, from 0), x = n_ab, mean = NB mean
	  summary.json      theta, amplicon bin, best_E, recomputed terms, optimize
	                    summary"""
	import numpy as np, pandas as pd, jax, jax.numpy as jnp
	import problem as pr, optimize as op, scores as sc
	C, seed = a.chains, a.seed
	amp = np.loadtxt(folder + '/amplicon_nodes.txt', dtype=int, ndmin=1)
	amplicon = sc.load_amplicon_bins(folder + '/roles.csv')
	ab = int(open(folder + '/amplicon_bin.txt').read())
	cov = sc.load_bin_coverage(folder + '/bin_coverage.csv')
	vector = sc.contact_vector(g, hic, ab, cov)
	# theta: fitted on the columns away from junctions and off the amplicon's chromosomes
	score = lambda theta: sc.amplicon_nb(g, hic, amplicon, cov, theta, info=True)
	_, scored = score(1.0)
	chrom = pd.read_csv(folder + '/bins.csv', dtype={'seqnames': str}).seqnames.values
	tab = pd.read_csv(folder + '/bin_table.tsv', sep='\t', dtype={'chr': str})
	tab = tab[tab.bin.notna()].sort_values('bin')
	assert np.array_equal(tab.bin.values, np.arange(hic.nbin))
	near = (tab.near_breakend.astype(str).str.upper() == 'TRUE').values
	quiet = ~near[scored['cols']] & ~np.isin(chrom[scored['cols']], chrom[scored['rows']])
	theta = sc.quiet_theta(scored['X'][:, quiet], cov['v'][scored['rows']],
		cov['v'][scored['cols']][quiet])
	loss, scored = score(theta)
	log(f'amplicon rows: {len(scored["rows"])} x {len(scored["cols"])} bins, theta {theta} '
		f'({int(quiet.sum())} quiet bins)')
	gene = np.loadtxt(folder + '/gene_nodes.txt', dtype=int, ndmin=1)
	cen = pd.read_csv(folder + '/centromere_nodes.tsv', sep='\t', dtype={'chr': str})
	terms = [loss, sc.circular_fraction(g, hic, ab),
		sc.circular_fraction(g, hic, ab, excluded_nodes=cen.node.values)]
	cols = ['nll', 'tile_circ', 'ecdna_frac']
	cen = {c: x.node.values for c, x in cen.groupby('chr', sort=False)}
	terms += sc.centromere_links(g, gene, cen)
	counts, mean_g = sc.copy_metrics(g, gene)
	terms += counts + [mean_g]
	def energy(v): return v[0]
	os.makedirs(a.out, exist_ok=True)
	tt = [op.as_term(t) for t in terms]
	values = jax.jit(lambda wiring: [t.value(t.init(pr.kar(g, wiring))) for t in tt])
	nw = sc.focus_weights(g, amp, a.focus_share)
	f1 = jax.jit(lambda wiring: loss.value(loss.init(pr.kar(g, wiring))))
	rb = (load_init(g, a.init) if a.init else
		np.asarray(pr.random_wirings(g, jax.random.PRNGKey(seed), 8 * C)))
	ok = [i for i in range(len(rb)) if np.isfinite(f1(jnp.asarray(rb[i])))]
	log(f'{"given" if a.init else "random"} starts finite {len(ok)} of {len(rb)}')
	if len(ok) < C:
		sys.exit(f'error: only {len(ok)} of {len(rb)} starts have a finite loss')
	init = [rb[i] for i in ok[:C]]
	r = op.optimize(g, terms, energy=energy, T=1.0, chains=C, steps=a.steps, block=a.block,
		seed=seed, init=init, history_every=1, log=log, node_weights=nw, reinit_every=0,
		keep_wirings=bool(a.save_wirings))
	H = r['history']
	# chains x steps (x centromeres), without the start; column-major, so R reads them directly
	n = H['values'].shape[1]
	V = H['values'].reshape(C, -1, n)[:, 1:]
	save = lambda f, x: np.save(a.out + '/' + f + '.npy', np.asfortranarray(x))
	save('nll', V[:, :, 0])
	save('circular_fraction', V[:, :, 1])
	save('acentric_fraction', V[:, :, 2])
	save('centromere_links', V[:, :, 3:3 + len(cen)].astype(np.int32))
	q = 3 + len(cen)
	save('copies_per_walk', V[:, :, q:q + len(counts)].astype(np.uint16))
	save('mean_g', V[:, :, q + len(counts)])
	if a.save_wirings:
		np.save(a.out + '/wirings.npy', r['wiring_trace'])
	open(a.out + '/centromeres.txt', 'w').write('\n'.join(cen) + '\n')
	def rows(q):
		v = {c: H['values'][q, i] for i, c in enumerate(cols)}
		return pd.DataFrame(dict(step=H['step'][q], chain=H['chain'][q], T=1.0,
			E=H['E'][q], **v))
	rows(slice(None)).to_csv(a.out + '/cold.tsv', sep='\t', index=False)
	rows(H['step'] % 50 == 0).to_csv(a.out + '/all.tsv', sep='\t', index=False)
	best = r['best']
	wk, cy = pr.perms_to_walks(g, pr.perms_from_wiring(g, best['wiring']))
	pr.write_gwalks(a.out + '/best_gwalks.json', wk, cy)
	kar = pr.kar(g, jnp.asarray(best['wiring']))
	bins = pd.read_csv(folder + '/bins.csv', dtype={'seqnames': str}).iloc[vector['bins']]
	pd.DataFrame(dict(chr=bins.seqnames.values, start=bins.start.values, end=bins.end.values,
		x=vector['X'], v=cov['v'][vector['bins']], obs=vector['Y'],
		pred=np.asarray(vector['pred'](kar)))).to_csv(a.out + '/best_vec.tsv', sep='\t',
		index=False)
	x = scored['X']
	i, j = np.indices(x.shape).reshape(2, -1)
	pd.DataFrame(dict(row=scored['rows'][i], col=scored['cols'][j], x=x.ravel().astype(int),
		mean=np.asarray(scored['mean'](kar)).ravel())).to_csv(
		a.out + '/best_rows.tsv.gz', sep='\t', index=False)
	finite = lambda x: x if np.isfinite(x) else None
	plain = (int, float, str, list, dict, type(None))
	summ = dict(mode='mcmc', loss=a.loss, theta=theta, tile=ab,
		n_scored=int(scored['X'].size),
		best_E=float(best['E']),
		recomputed=[finite(float(x)) for x in values(jnp.asarray(best['wiring']))],
		steps=r['summary']['steps'],
		summary={k: (v if isinstance(v, plain) else str(v))
			for k, v in r['summary'].items()})
	json.dump(summ, open(a.out + '/summary.json', 'w'), indent=1)
	log(f'done: best {best["E"]:.6g}')

def load_init(g, path):
	"""warm-start wirings from a file: .npy = one wiring (1-D), a stack (2-D) or a run's
	wirings.npy (3-D, chains x blocks x n: the last wiring of every chain); .json = gwalks.json
	({snode.ids, circular}) or topk.json (a list of them), converted with
	problem.walks_to_perms."""
	import numpy as np
	import problem as pr
	if path.endswith('.npy'):
		wiring = np.load(path, mmap_mode='r')
		if wiring.ndim == 3:
			wiring = wiring[:, -1]
		wiring = np.array(wiring, int)
		return [wiring] if wiring.ndim == 1 else list(wiring)
	x = json.load(open(path))
	out = []
	for k in (x if isinstance(x, list) else [x]):
		try:
			out.append(pr.wiring_from_perms(g,
				pr.walks_to_perms(g, [[int(v) for v in w] for w in k['snode.ids']],
					[bool(c) for c in k['circular']])))
		except (ValueError, AssertionError, KeyError) as e:
			sys.exit(f'error: --init {path}: walks do not fit this problem ({e}); same '
				f'graph and target region?')
	return out

if __name__ == '__main__':
	main()
