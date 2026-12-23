## ---- Topology inference: amplicon loss and integration calls ----

#' Topology inference of an amplicon from Hi-C (manuscript: Topological inference with Hi-C
#' fastKar).
#'
#' Searches on the NB score of every amplicon bin a against every kept bin b off the amplicon (the
#' gene's chromosome included), raw counts with the coverage correction in the mean:
#'   n_ab ~ NB(v_a v_b M_ab / (lam cn_a lam cn_b), theta),
#' theta fitted once per sample on the bins away from junctions and off the amplicon's
#' chromosomes. Amplicon bins: kept bins overlapping a node of footprint with CN >= amplicon_cn.
#' Kept: chrs, less than half in the reference mask, coverage > 0 and CN > 0. v_b: contacts of
#' the bin's kept 10 kb bins with other kept 10 kb bins (.bin_coverage()). Background bins (for
#' call_integrations()): kept bins off footprint and off the gene's chromosome.
#'
#' The problem is written to workdir (problem/, bin_table.tsv, centromere_nodes.tsv,
#' inputs.rds) and reused when workdir already holds one built from the same inputs. The search
#' (cli.py --loss amplicon_rows, see its run_amplicon()) is plain MCMC: independent chains at T = 1
#' from random wirings; the second half of all chains pooled is the posterior.
#' @param gg gGraph with integer node and junction CN.
#' @param hic .mcool path (raw counts, 1 Mb and 10 kb resolutions).
#' @param gene GRanges of the gene that marks the amplicon (e.g. the FISH probe's gene).
#' @param footprint GRanges of the amplification event (e.g. a gGnome event footprint).
#' @param workdir folder for the problem; out defaults to workdir/out.
#' @param out folder of the search output.
#' @param amplicon_cn minimum CN of an amplicon node.
#' @param pad junction breakends within pad of a bin make it an integration candidate
#'   (near_breakend, used by call_integrations()).
#' @param chrs chromosomes kept.
#' @param mask reference mask (NULL: the shipped mask of the graph's build).
#' @param chains,steps,block,seed search: chains, proposals per chain, proposals per compiled
#'   block, seed.
#' @param focus_share share of proposals on amplicon nodes and nodes joined to them.
#' @param save_wirings TRUE: write the wiring of every chain after each block to
#'   out/wirings.npy.
#' @param init .npy of starting wirings, e.g. out/wirings.npy of an earlier run on the same graph
#'   (each chain starts from that chain's last wiring); NULL: uniformly random wirings.
#' @param score_bins DEPRECATED, used by rows = 'gene' only: bins b of the contact vector y_ab:
#'   'background' or 'all' (every kept bin with CN > 0 but the amplicon bin).
#' @param rows 'amplicon': the NB score above. 'gene': DEPRECATED, a lognormal loss on the
#'   coverage-normalized contact vector y_ab = n_ab / (v_a v_b) of the gene's bin alone;
#'   call_integrations() does not take its fits.
#' @param run FALSE: write the problem only.
#' @param device,gpu,cores,python,verbose as infer_karyotype() (local backend only).
#' @return list(walks = best gWalk, trace = every chain and step (step, chain, nll,
#'   circular_fraction, ecdna_frac = acentric circular fraction), contacts = the gene bin's
#'   contacts per kept bin (rows = 'gene': per scored bin) (chr, start, end, x = n_ab, v =
#'   v_b, obs = y_ab, pred = predicted y_ab of the best state), summary, bins = bin_table,
#'   workdir, out); run = FALSE: list(bins, workdir).
infer_topology = function(gg, hic, gene, footprint, workdir, out = file.path(workdir, 'out'),
	amplicon_cn = 8, pad = 1e6, chrs = c(1:22, 'X'), mask = NULL, chains = 16, steps = 2e5,
	block = 100, focus_share = 0.75, seed = 0, save_wirings = FALSE,
	init = NULL, score_bins = c('background', 'all'), rows = c('amplicon', 'gene'), run = TRUE,
	device = c('auto', 'gpu', 'cpu'), gpu = NULL, cores = NULL, python = NULL,
	verbose = TRUE){
	device = match.arg(device)
	rows = match.arg(rows)
	# DEPRECATED (remove once the amplicon-rows NB score is final): rows = 'gene' and score_bins
	score_bins = if (rows == 'amplicon') 'all' else match.arg(score_bins)
	.kinf_check_graph(gg)
	workdir = normalizePath(workdir, mustWork = FALSE)
	out = normalizePath(out, mustWork = FALSE)
	dir.create(workdir, recursive = TRUE, showWarnings = FALSE)
	key = list(hic = normalizePath(hic), gene = .bare_gr(gene), footprint = .bare_gr(footprint),
		amplicon_cn = amplicon_cn, pad = pad, chrs = as.character(chrs), mask = mask,
		nodes = as.data.table(gg$nodes$dt)[, .(seqnames, start, end, cn)],
		edges = as.data.table(gg$edges$dt)[, .(n1, n2, n1.side, n2.side, cn, type)])
	# only 'all' enters the key, so problems built without it stay valid
	if (score_bins == 'all') key$score_bins = score_bins
	f_in = file.path(workdir, 'inputs.rds')
	old = if (file.exists(f_in)) readRDS(f_in)
	# data.tables read back from disk differ from new ones in their internal attributes
	plain = function(k) lapply(k, function(x) if (is.data.table(x)) as.data.frame(x) else x)
	if (is.null(old) || !identical(plain(old$key), plain(key))){
		.topology_setup(gg, key, workdir, verbose)
	} else if (verbose) message('reusing the problem in ', workdir)
	bins = fread(file.path(workdir, 'bin_table.tsv'), colClasses = list(character = 'chr'))
	if (!run) return(list(bins = bins, workdir = workdir))
	py = kinf_python(python)
	pdir = file.path(workdir, 'problem')
	# for the per-step centromere links (cli.py)
	writeLines(as.character(readRDS(f_in)$gene_nodes), file.path(pdir, 'gene_nodes.txt'))
	file.copy(file.path(workdir, 'centromere_nodes.tsv'), pdir, overwrite = TRUE)
	file.copy(file.path(workdir, 'bin_table.tsv'), pdir, overwrite = TRUE)
	.kinf_launch(problem = pdir, workdir = workdir, python = py, out = out,
		args = list(loss = if (rows == 'amplicon') 'amplicon_rows' else 'amplicon',
			method = 'mcmc', chains = chains, steps = steps, block = block, seed = seed,
			`focus-share` = focus_share, `save-wirings` = as.integer(save_wirings),
			`score-bins` = score_bins, init = init, device = device),
		gpu = gpu, cores = cores, verbose = verbose)
	.read_topology(out, gg, bins, workdir)
}

# GRanges without the chr prefix, no metadata or strand
.bare_gr = function(g){
	GRanges(sub('^chr', '', as.character(seqnames(g))), ranges(g))
}

# Write the topology problem to workdir: problem/ (prep_data_for_py() on the amplicon and
# background bins, plus roles.csv, bin_coverage.csv, amplicon_bin.txt, amplicon_nodes.txt),
# bin_table.tsv (per problem bin), centromere_nodes.tsv, inputs.rds.
.topology_setup = function(gg, key, workdir, verbose){
	pdir = file.path(workdir, 'problem')
	dir.create(pdir, recursive = TRUE, showWarnings = FALSE)
	unlink(list.files(pdir, full.names = TRUE))
	nodes = .bare_gr(gg$nodes$gr)
	cn = gg$nodes$dt$cn
	id = gg$nodes$dt$node.id
	gene = key$gene
	mid = GRanges(seqnames(gene), IRanges(round((start(gene) + end(gene))/2), width = 1))
	gene_nodes = id[overlapsAny(nodes, mid)]
	is_amp = overlapsAny(nodes, key$footprint) & cn >= key$amplicon_cn
	if (!any(is_amp[overlapsAny(nodes, mid)]))
		stop('the gene midpoint lies on no node of footprint with CN >= ', key$amplicon_cn)
	bins = .amplicon_background_bins(gg, key$hic, nodes[is_amp], key$footprint, mid,
		key$mask, key$pad, key$chrs)
	used = bins$A | bins$B
	if (identical(key$score_bins, 'all'))
		used = used | (bins$kept & bins$v > 0 & bins$max_cn > 0)
	target = reduce(GRanges(bins$chr, IRanges(bins$start, bins$end))[used])
	h = .kinf_read_hic(key$hic, gg, 1e6, target, verbose = verbose,
		conserve = TRUE)
	invisible(prep_data_for_py(gg, h$hic, depth = h$depth, purity = 1, pix.size = 1e6,
		target_region = target, write.to.folder = paste0(pdir, '/'), mask = key$mask,
		conserve = TRUE, alpha = h$alpha))
	pb = fread(file.path(pdir, 'bins.csv'), colClasses = list(character = 'seqnames'))
	pb = pb[, .(chr = sub('^chr', '', seqnames), start, end, keep = as.logical(keep))]
	tab = bins[pb, on = .(chr, start)]
	stopifnot(!anyNA(tab$v))
	tab[, `:=`(bin = .I - 1L, chr_index = match(chr, unique(chr)) - 1L, i.end = NULL)]
	tab[, B := B & keep]
	a = tab[chr == as.character(seqnames(mid)) & start <= start(mid) & end >= start(mid), bin]
	stopifnot(length(a) == 1, tab$A[a + 1], tab$keep[a + 1])
	fwrite(tab[, .(bin, chr = chr_index, A, B)], file.path(pdir, 'roles.csv'))
	fwrite(tab[, .(bin, v, kcbp, lam)], file.path(pdir, 'bin_coverage.csv'))
	writeLines(as.character(a), file.path(pdir, 'amplicon_bin.txt'))
	writeLines(as.character(id[is_amp]), file.path(pdir, 'amplicon_nodes.txt'))
	tab[, amplicon_bin := bin == a]
	fwrite(tab, file.path(workdir, 'bin_table.tsv'), sep = '\t')
	fwrite(.centromere_nodes(gg, .graph_build(gg), gap = 1e6),
		file.path(workdir, 'centromere_nodes.tsv'), sep = '\t')
	saveRDS(list(key = key, depth = h$depth, alpha = h$alpha, amplicon_bin = a,
		amplicon_nodes = id[is_amp], gene_nodes = gene_nodes),
		file.path(workdir, 'inputs.rds'))
	if (verbose) message('problem in ', pdir, ': amplicon bins ', sum(tab$A),
		', background bins ', sum(tab$B), ', amplicon bin ', a)
}

# Per 1 Mb bin of hic (the mcool's own grid):
#   kept           chrs, less than half in the reference mask (kept_bins())
#   max_cn         maximum CN of the graph nodes in the bin
#   near_breakend  within pad of a junction (ALT) breakend
#   v, kcbp, lam   coverage (.bin_coverage())
#   A              amplicon bin: kept, overlaps one of amp (amplicon nodes)
#   B              background bin: kept, v > 0, max_cn > 0, off footprint, off the chromosome of
#                  mid (the gene midpoint)
.amplicon_background_bins = function(gg, hic, amp, footprint, mid, mask, pad, chrs){
	b = .map_bins(hic, mask, chrs, res = 1e6)
	gr = GRanges(b$chr, IRanges(b$start, b$end))
	nodes = .bare_gr(gg$nodes$gr)
	o = findOverlaps(gr, nodes)
	s = tapply(gg$nodes$dt$cn[subjectHits(o)], queryHits(o), max)
	max_cn = numeric(length(gr))
	max_cn[as.integer(names(s))] = s
	be = .bare_gr(unlist(gg$edges[gg$edges$dt$type == 'ALT']$grl))
	cv = .bin_coverage(gg, hic, gr, mask, chrs)
	tab = data.table(chr = b$chr, start = b$start, end = b$end, kept = b$keep,
		max_cn = max_cn, near_breakend = overlapsAny(gr, be + pad), v = cv$v,
		kcbp = cv$kcbp, lam = cv$lam)
	tab[, A := kept & overlapsAny(gr, amp)]
	tab[, B := kept & v > 0 & max_cn > 0 & !overlapsAny(gr, footprint) &
		chr != as.character(seqnames(mid))]
	tab
}

# numeric array of a column-major .npy file (as cli.py run_amplicon() writes them)
.read_npy = function(f){
	con = file(f, 'rb')
	on.exit(close(con))
	readBin(con, 'raw', 8)  # magic, version 1.0
	h = readChar(con, readBin(con, 'integer', 1, size = 2, signed = FALSE, endian = 'little'))
	stopifnot(grepl("'fortran_order': True", h))
	d = as.integer(strsplit(gsub('.*\\(|\\).*', '', h), ', *')[[1]])
	type = sub(".*'descr': '<([a-z][0-9]).*", '\\1', h)
	what = c(f8 = 'double', i4 = 'integer')[[type]]
	array(readBin(con, what, prod(d), endian = 'little'), d)
}

# infer_topology() result from its output folder
.read_topology = function(out, gg, bins, workdir){
	trace = fread(file.path(out, 'cold.tsv'))
	trace[, c('E', 'T') := NULL]
	setnames(trace, 'tile_circ', 'circular_fraction')
	contacts = fread(file.path(out, 'best_vec.tsv'), colClasses = list(character = 'chr'))
	summary = jsonlite::read_json(file.path(out, 'summary.json'), simplifyVector = TRUE)
	list(walks = read_kinf_gwalks(file.path(out, 'best_gwalks.json'), gg), trace = trace,
		contacts = contacts, summary = summary, bins = bins, workdir = workdir, out = out)
}

#' Integration calls of an infer_topology() fit (manuscript Methods: Integration calls).
#'
#' Data peaks: n_ab ~ NB(mu = level v_b, theta), theta = the run's fitted NB score theta
#' (summary.json), level = sum n_ab / sum v_b over the background bins b (bin_table.tsv B: off
#' the footprint and off the gene's chromosome) of the amplicon bin's row; candidates = the
#' background bins near a junction breakend (near_breakend); one-sided
#' p = P(N >= n_ab), Bonferroni over the candidates at alpha;
#' adjacent passing bins merged into sites. Simulated peaks: the same test (same level and
#' theta) on the best state's predicted counts round(pred_b v_a v_b) (v_a = median n_ab /
#' (y_ab v_b) over n_ab > 0). A data site remains in the simulated data if a simulated site
#' overlaps it. Centromere filter: in more than min_share of the sampled karyotypes (all
#' chains, second half of the run) some walk carries both a copy of the gene and a
#' centromere-flank node of the site's chromosome (centromere_links.npy).
#' @param fit infer_topology() result, or list(workdir, out).
#' @param alpha family-wise level of the Bonferroni correction.
#' @param min_share share of the sampled karyotypes that the centromere filter must exceed.
#' @return list(sites = data sites (site, n_bins, p_adj, fit: overlapped by a simulated site),
#'   predicted = simulated sites, surviving = data sites with a simulated site (data_site,
#'   data_p_adj, fit_site, fit_p_adj, cen_share = share of the sampled karyotypes joining the
#'   gene to the site chromosome's centromere), integration = per chromosome the surviving sites
#'   passing the centromere filter (centromere, cen_share, sites)).
call_integrations = function(fit, alpha = 0.05, min_share = 0.5){
	b = fread(file.path(fit$out, 'best_vec.tsv'), colClasses = list(character = 'chr'))
	tab = fread(file.path(fit$workdir, 'bin_table.tsv'), colClasses = list(character = 'chr'))
	d = tab[, .(chr, start, near_breakend, B)][b, on = .(chr, start)]
	stopifnot(!anyNA(d$near_breakend))
	d = d[B == TRUE][, B := NULL]
	nc = sum(d$near_breakend)
	theta = jsonlite::read_json(file.path(fit$out, 'summary.json'))$theta
	if (is.null(theta)) stop('no NB theta in ', fit$out,
		"/summary.json: run infer_topology() with rows = 'amplicon'")
	nf = c(level = sum(d$x)/sum(d$v), theta = theta)
	va = d[x > 0, median(x/(obs*v))]
	test = function(d){
		d[, p := pnbinom(x - 1, size = nf[['theta']], mu = nf[['level']]*v,
			lower.tail = FALSE)]
		d[, p_adj := ifelse(near_breakend, pmin(1, p*nc), NA_real_)]
		d[, sig := near_breakend & p_adj < alpha]
		.merge_sites(d)
	}
	sites = test(copy(d))
	pred = test(copy(d)[, x := round(pred*va*v)])
	sites[, fit := nzchar(.overlapping_sites(site, pred$site))]
	sv = sites[fit == TRUE]
	k = lapply(sv$site, function(x) pred[nzchar(.overlapping_sites(pred$site, x))])
	sv = data.table(data_site = sv$site, data_p_adj = signif(sv$p_adj, 2),
		fit_site = vapply(k, function(z) paste(z$site, collapse = ', '), ''),
		fit_p_adj = vapply(k, function(z) paste(signif(z$p_adj, 2), collapse = ', '), ''))
	share = .centromere_share(fit$out)
	sv[, chr := sub(':.*', '', data_site)]
	sv[, cen_share := share[chr]]
	stopifnot(!anyNA(sv$cen_share))
	integration = sv[cen_share > min_share, .(centromere = paste0('chr', chr[1]),
		cen_share = cen_share[1], sites = paste(data_site, collapse = ', ')),
		by = chr][, chr := NULL]
	list(sites = sites, predicted = pred, surviving = sv[, chr := NULL],
		integration = integration)
}

# per centromere (named by chromosome): share of the sampled karyotypes (all chains, second half of
# the run) with a gene copy on a walk holding it
.centromere_share = function(out){
	f = file.path(out, 'centromere_links.npy')
	if (!file.exists(f)) stop('no centromere_links.npy in ', out, ': rerun infer_topology()')
	links = .read_npy(f)
	second_half = seq_len(ncol(links)) > ncol(links)/2
	share = vapply(seq_len(dim(links)[3]), function(k) mean(links[, second_half, k] > 0), 0)
	setNames(share, readLines(file.path(out, 'centromeres.txt')))
}

# passing bins (sig) of d merged into sites of adjacent 1 Mb bins: site ('chr:s-e', Mb),
# n_bins, p_adj (smallest)
.merge_sites = function(d){
	d = d[sig == TRUE][order(chr, start)]
	if (!nrow(d))
		return(data.table(site = character(), n_bins = integer(), p_adj = numeric()))
	d[, run := cumsum(c(TRUE, !(chr[-1] == chr[-.N] & diff(start) == 1e6)))]
	d = d[, .(site = sprintf('%s:%g-%g', chr[1], (start[1] - 1)/1e6,
		(max(start) + 1e6 - 1)/1e6), n_bins = .N, p_adj = min(p_adj)), by = run]
	d[, run := NULL][]
}

# for each site of a ('chr:s-e'), the sites of b overlapping it (comma-separated)
.overlapping_sites = function(a, b){
	if (!length(a) || !length(b)) return(rep('', length(a)))
	iv = function(x){
		m = tstrsplit(x, '[:-]')
		data.table(chr = m[[1]], s = as.numeric(m[[2]]), e = as.numeric(m[[3]]))
	}
	A = iv(a)
	B = iv(b)
	vapply(seq_along(a), function(i){
		paste(b[B$chr == A$chr[i] & B$s <= A$e[i] & B$e >= A$s[i]], collapse = ', ')
	}, '')
}
