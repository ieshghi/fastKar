# topology.R: is an amplicon on circles (ecDNA) or inside chromosomes, and where is it integrated?
#
#   1. infer_topology()     samples karyotypes of the whole genome graph, scored on the contacts
#                           between the amplicon and the rest of the genome. The search itself is
#                           in Python (inst/python/kinf: run_amplicon() in cli.py, amplicon_nb() in
#                           scores.py)
#   2. call_integrations()  finds the places in the genome that contact the amplicon more than
#                           expected, and keeps those that the sampled karyotypes explain
#
# Bins are the 1 Mb bins of the Hi-C map. Each has one of three roles:
#   amplicon bin (A)    overlaps an amplified node of the event
#   background bin (B)  off the event and off the gene's chromosome: gives the contact level
#                       expected without any integration
#   other               scored in the search, not used as background
# "The amplicon bin" (singular) is the one amplicon bin that holds the gene.

## -----------------------------------------------------------------------------
## 1. Inference
## -----------------------------------------------------------------------------

#' Topology inference of an amplicon from Hi-C (manuscript: Topological inference with Hi-C
#' fastKar).
#'
#' Samples karyotypes by how well they predict the contacts between the amplicon and the rest of
#' the genome. For an amplicon bin a and a kept bin b off the amplicon (the gene's chromosome
#' included), the observed count n_ab is negative binomial:
#'   n_ab ~ NB(mean = M_ab (v_a / (lam cn_a)) (v_b / (lam cn_b)), dispersion = theta)
#'   M_ab   contacts expected from the karyotype
#'   v_b    coverage of bin b: contacts of its kept 10 kb bins with all other kept 10 kb bins
#'   cn_b   copy-bp of bin b (bp x copy number)
#'   lam    coverage per copy-bp, genome-wide; lam cn_b is the coverage the model expects of b
#'   theta  fitted once per sample, on the bins away from junctions and off the amplicon's
#'          chromosomes
#' So the two factors correct M_ab for bins with more or less coverage than their copy number
#' predicts.
#'
#' Amplicon bins: kept bins overlapping a node of footprint with CN >= amplicon_cn. Kept bins: on
#' chrs, less than half in the reference mask, coverage > 0 and CN > 0. Background bins (for
#' call_integrations()): kept bins off footprint and off the gene's chromosome.
#'
#' The problem is written to workdir (problem/, bin_table.tsv, centromere_nodes.tsv, inputs.rds)
#' and reused when workdir already holds one built from the same inputs. The search is plain MCMC:
#' independent chains at T = 1 from random wirings; the second half of all chains pooled is the
#' posterior.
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
#' @param run FALSE: write the problem only.
#' @param device,gpu,cores,python,verbose as infer_karyotype() (local backend only).
#' @return list(walks = best gWalk, trace = every chain and step (step, chain, nll,
#'   circular_fraction, ecdna_frac = share of the amplicon on circles without a centromere),
#'   contacts = the amplicon bin's contacts per kept bin (chr, start, end, x = count n_ab, v =
#'   coverage v_b, obs = n_ab / (v_a v_b), pred = the same predicted by the best state), summary,
#'   bins = bin_table, workdir, out); run = FALSE: list(bins, workdir).
infer_topology = function(gg, hic, gene, footprint, workdir, out = file.path(workdir, 'out'),
	amplicon_cn = 8, pad = 1e6, chrs = c(1:22, 'X'), mask = NULL, chains = 16, steps = 2e5,
	block = 100, focus_share = 0.75, seed = 0, save_wirings = FALSE,
	init = NULL, run = TRUE,
	device = c('auto', 'gpu', 'cpu'), gpu = NULL, cores = NULL, python = NULL,
	verbose = TRUE){
	device = match.arg(device)
	.kinf_check_graph(gg)
	workdir = normalizePath(workdir, mustWork = FALSE)
	out = normalizePath(out, mustWork = FALSE)
	dir.create(workdir, recursive = TRUE, showWarnings = FALSE)

	# the inputs that define the problem; score_bins is constant and only there so that problems
	# stored earlier are recognised
	key = list(hic = normalizePath(hic), gene = .bare_gr(gene), footprint = .bare_gr(footprint),
		amplicon_cn = amplicon_cn, pad = pad, chrs = as.character(chrs), mask = mask,
		nodes = as.data.table(gg$nodes$dt)[, .(seqnames, start, end, cn)],
		edges = as.data.table(gg$edges$dt)[, .(n1, n2, n1.side, n2.side, cn, type)],
		score_bins = 'all')
	if (!.same_inputs(workdir, key))
		.topology_setup(gg, key, workdir, verbose)
	else if (verbose)
		message('reusing the problem in ', workdir)
	bins = fread(file.path(workdir, 'bin_table.tsv'), colClasses = list(character = 'chr'))
	if (!run)
		return(list(bins = bins, workdir = workdir))

	# cli.py reads these from the problem folder, to follow the gene copies during the search
	problem = file.path(workdir, 'problem')
	gene_nodes = readRDS(file.path(workdir, 'inputs.rds'))$gene_nodes
	writeLines(as.character(gene_nodes), file.path(problem, 'gene_nodes.txt'))
	file.copy(file.path(workdir, 'centromere_nodes.tsv'), problem, overwrite = TRUE)
	file.copy(file.path(workdir, 'bin_table.tsv'), problem, overwrite = TRUE)

	args = list(loss = 'amplicon_rows', method = 'mcmc', chains = chains, steps = steps,
		block = block, seed = seed, `focus-share` = focus_share,
		`save-wirings` = as.integer(save_wirings), init = init, device = device)
	.kinf_launch(problem = problem, workdir = workdir, python = kinf_python(python), out = out,
		args = args, gpu = gpu, cores = cores, verbose = verbose)
	.read_topology(out, gg, bins, workdir)
}

# does workdir hold a problem built from the inputs key?
.same_inputs = function(workdir, key){
	file = file.path(workdir, 'inputs.rds')
	if (!file.exists(file))
		return(FALSE)
	# data.tables read back from disk differ from new ones in their internal attributes
	plain = function(inputs)
		lapply(inputs, function(x) if (is.data.table(x)) as.data.frame(x) else x)
	identical(plain(readRDS(file)$key), plain(key))
}

# GRanges without the chr prefix, no metadata or strand
.bare_gr = function(gr){
	GRanges(sub('^chr', '', as.character(seqnames(gr))), ranges(gr))
}

## -----------------------------------------------------------------------------
## 2. The problem folder
## -----------------------------------------------------------------------------

# Writes the problem of infer_topology() to workdir; key = its inputs. Files:
#   problem/              prep_data_for_py() on every kept bin with coverage and CN > 0, plus
#     roles.csv           per bin: chromosome index, amplicon bin (A), background bin (B)
#     bin_coverage.csv    per bin: v, kcbp, lam (.bin_coverage())
#     amplicon_bin.txt    index of the amplicon bin that holds the gene
#     amplicon_nodes.txt  ids of the amplicon nodes
#   bin_table.tsv         all of the above per bin (.topology_bins())
#   centromere_nodes.tsv  nodes next to each centromere (.centromere_nodes())
#   inputs.rds            key, depth, alpha, amplicon bin, amplicon and gene nodes
# Bin indices start at 0, as Python counts.
.topology_setup = function(gg, key, workdir, verbose){
	problem = file.path(workdir, 'problem')
	dir.create(problem, recursive = TRUE, showWarnings = FALSE)
	# inputs.rds marks a complete problem: it is deleted first and written last, so that an
	# interrupted setup is not reused
	unlink(file.path(workdir, 'inputs.rds'))
	unlink(list.files(problem, full.names = TRUE))

	# amplicon nodes, and the node that holds the middle of the gene
	nodes = .bare_gr(gg$nodes$gr)
	node_id = gg$nodes$dt$node.id
	gene_chr = as.character(seqnames(key$gene))
	gene_middle = round((start(key$gene) + end(key$gene)) / 2)
	has_gene = overlapsAny(nodes, GRanges(gene_chr, IRanges(gene_middle, width = 1)))
	is_amplicon = overlapsAny(nodes, key$footprint) & gg$nodes$dt$cn >= key$amplicon_cn
	if (!any(is_amplicon[has_gene]))
		stop('the gene midpoint lies on no node of footprint with CN >= ', key$amplicon_cn)

	# the bins in the problem, and the Hi-C counts, depth and background fraction on them
	bins = .topology_bins(gg, key, nodes[is_amplicon], gene_chr)
	used = bins[A | B | (kept & v > 0 & max_cn > 0)]
	target = reduce(.as_gr(used))
	map = .kinf_read_hic(key$hic, gg, 1e6, target, verbose = verbose, conserve = TRUE)
	prep_data_for_py(gg, map$hic, depth = map$depth, pix.size = 1e6, target_region = target,
		write.to.folder = problem, mask = key$mask, conserve = TRUE, alpha = map$alpha)

	# the bin table in the order of the exported bins
	exported = fread(file.path(problem, 'bins.csv'), colClasses = list(character = 'seqnames'))
	exported = exported[, .(chr = sub('^chr', '', seqnames), start, keep = as.logical(keep))]
	table = bins[exported, on = .(chr, start)]
	stopifnot(!anyNA(table$v))
	table[, bin := .I - 1L]
	table[, chr_index := match(chr, unique(chr)) - 1L]
	table[, B := B & keep]
	gene_bin = table[chr == gene_chr & start <= gene_middle & end >= gene_middle, bin]
	stopifnot(length(gene_bin) == 1)
	stopifnot(table[bin == gene_bin, A & keep])
	table[, amplicon_bin := bin == gene_bin]

	fwrite(table[, .(bin, chr = chr_index, A, B)], file.path(problem, 'roles.csv'))
	fwrite(table[, .(bin, v, kcbp, lam)], file.path(problem, 'bin_coverage.csv'))
	writeLines(as.character(gene_bin), file.path(problem, 'amplicon_bin.txt'))
	writeLines(as.character(node_id[is_amplicon]), file.path(problem, 'amplicon_nodes.txt'))
	fwrite(table, file.path(workdir, 'bin_table.tsv'), sep = '\t')
	centromeres = .centromere_nodes(gg, .graph_build(gg), gap = 1e6)
	fwrite(centromeres, file.path(workdir, 'centromere_nodes.tsv'), sep = '\t')
	inputs = list(key = key, depth = map$depth, alpha = map$alpha, amplicon_bin = gene_bin,
		amplicon_nodes = node_id[is_amplicon], gene_nodes = node_id[has_gene])
	saveRDS(inputs, file.path(workdir, 'inputs.rds'))
	if (verbose)
		message('problem in ', problem, ': amplicon bins ', sum(table$A),
			', background bins ', sum(table$B), ', amplicon bin ', gene_bin)
}

# The 1 Mb bins of the Hi-C map (the map's own grid) and their roles, as a data.table:
#   chr, start, end
#   kept           on the chromosomes used, less than half in the reference mask
#   max_cn         highest CN of the graph nodes in the bin
#   near_breakend  within pad of the end of a junction (ALT edge)
#   v, kcbp, lam   coverage (.bin_coverage())
#   A              amplicon bin: kept, and overlaps a node of amplicon_nodes (GRanges)
#   B              background bin: kept, v > 0, max_cn > 0, off footprint, off gene_chr
# key: the inputs of infer_topology() (hic, footprint, mask, pad, chrs).
.topology_bins = function(gg, key, amplicon_nodes, gene_chr){
	bins = .map_bins(key$hic, key$mask, key$chrs, res = 1e6)[, .(chr, start, end, kept = keep)]
	bin_gr = .as_gr(bins)

	hits = findOverlaps(bin_gr, .bare_gr(gg$nodes$gr))
	highest = tapply(gg$nodes$dt$cn[subjectHits(hits)], queryHits(hits), max)
	bins[, max_cn := 0]
	bins[as.integer(names(highest)), max_cn := as.numeric(highest)]

	junctions = gg$edges[gg$edges$dt$type == 'ALT']
	breakends = .bare_gr(unlist(junctions$grl))
	bins[, near_breakend := overlapsAny(bin_gr, breakends + key$pad)]

	coverage = .bin_coverage(gg, key$hic, bin_gr, key$mask, key$chrs)
	bins[, `:=`(v = coverage$v, kcbp = coverage$kcbp, lam = coverage$lam)]

	off_event = !overlapsAny(bin_gr, key$footprint) & bins$chr != gene_chr
	bins[, A := kept & overlapsAny(bin_gr, amplicon_nodes)]
	bins[, B := kept & v > 0 & max_cn > 0 & off_event]
	bins[]
}

# Coverage of each range of bin_gr (manuscript: coverage-normalized contact map), measured on the
# map's 10 kb bins, as estimate.alpha() does for the depth. Kept 10 kb bins: on chrs, less than half
# in the mask. The contact ends of a 10 kb bin are its contacts with all other kept 10 kb bins
# (its own pixel is left out: hic holds raw counts, and that pixel depends on the library).
# Returns a data.table with one row per range:
#   v     contact ends of the kept 10 kb bins whose midpoint lies in the range
#   kcbp  copy-bp of the same 10 kb bins: bp x CN of the graph's nodes (0 outside the nodes)
#   lam   contact ends per copy-bp over the whole genome (the same value in every row)
# In the conserved model every copy-bp has the same number of contact ends whatever the karyotype,
# so the coverage it expects of a range is lam x its copy-bp.
.bin_coverage = function(gg, hic, bin_gr, mask, chrs){
	small = .map_bins(hic, mask, chrs)
	small[, quiet := FALSE]  # needed by .map_ends(), only for a total not used here
	small[, ends := .map_ends(hic, small, chrs, per_bin = TRUE)$E]
	node_cn = as.numeric(gg$nodes$dt$cn)
	node_cn[is.na(node_cn)] = 0
	small[, copy_bp := .overlap_bp(.as_gr(small), .bare_gr(gg$nodes$gr), weight = node_cn)]

	small = small[keep == TRUE]
	# midpoints are 1 bp wide, so .overlap_bp() returns the sum of their weights
	middle = GRanges(small$chr, IRanges((small$start + small$end) %/% 2, width = 1))
	data.table(v = .overlap_bp(bin_gr, middle, weight = small$ends),
		kcbp = .overlap_bp(bin_gr, middle, weight = small$copy_bp),
		lam = sum(small$ends) / sum(small$copy_bp))
}

# The nodes next to each centromere. A walk that holds one of them is taken to hold the centromere.
# Per chromosome, the nodes covering the point gap bp before the centromere (side p) and gap bp
# after it (side q); every chromosome gets them, masked or not. Centromeres:
# inst/extdata/centromeres_<build>.tsv. Returns data.table(node = node id, chr, side, cn).
.centromere_nodes = function(gg, build, gap = 1e6, chrs = c(1:22, 'X')){
	file = system.file('extdata', paste0('centromeres_', build, '.tsv'), package = 'fastKar')
	centromeres = fread(file, skip = 'seqnames', colClasses = list(character = 'seqnames'))
	centromeres = centromeres[seqnames %in% as.character(chrs)]
	flanks = rbind(
		centromeres[, .(chr = seqnames, position = start - gap, side = 'p')],
		centromeres[, .(chr = seqnames, position = end + gap, side = 'q')])
	points = GRanges(flanks$chr, IRanges(flanks$position, width = 1))
	hits = findOverlaps(points, .bare_gr(gg$nodes$gr))
	flank = queryHits(hits)
	node = subjectHits(hits)
	found = data.table(node = gg$nodes$dt$node.id[node], chr = flanks$chr[flank],
		side = flanks$side[flank], cn = gg$nodes$dt$cn[node])
	found[order(factor(chr, as.character(chrs)), side)]
}

## -----------------------------------------------------------------------------
## 3. Reading the search output
## -----------------------------------------------------------------------------

# infer_topology() result from its output folder
.read_topology = function(out, gg, bins, workdir){
	trace = fread(file.path(out, 'cold.tsv'))
	trace[, c('E', 'T') := NULL]
	setnames(trace, 'tile_circ', 'circular_fraction')
	contacts = fread(file.path(out, 'best_vec.tsv'), colClasses = list(character = 'chr'))
	summary = jsonlite::read_json(file.path(out, 'summary.json'), simplifyVector = TRUE)
	list(walks = read_kinf_gwalks(file.path(out, 'best_gwalks.json'), gg), trace = trace,
		contacts = contacts, summary = summary,
		bins = bins, workdir = workdir, out = out)
}

# Numeric array from a .npy file of numpy, as cli.py run_amplicon() writes them (column-major,
# 8-byte float or 4-byte integer). The file is: 8 bytes (magic string and version), the length of
# the header (2 bytes), the header (text with the number type, the order and the dimensions), the
# values.
.read_npy = function(file){
	con = file(file, 'rb')
	on.exit(close(con))
	readBin(con, 'raw', 8)
	header_length = readBin(con, 'integer', 1, size = 2, signed = FALSE, endian = 'little')
	header = readChar(con, header_length)
	stopifnot(grepl("'fortran_order': True", header))
	dims = gsub('.*\\(|\\).*', '', header)
	dims = as.integer(strsplit(dims, ', *')[[1]])
	type = sub(".*'descr': '<([a-z][0-9]).*", '\\1', header)
	type = c(f8 = 'double', i4 = 'integer')[[type]]
	array(readBin(con, type, prod(dims), endian = 'little'), dims)
}

## -----------------------------------------------------------------------------
## 4. Integration calls
## -----------------------------------------------------------------------------

#' Integration calls of an infer_topology() fit (manuscript Methods: Integration calls).
#'
#' Uses one row of the map: the counts n_ab of the amplicon bin a that holds the gene with the
#' background bins b (off the footprint and off the gene's chromosome).
#'   1. Data sites. Without an integration near b, n_ab ~ NB(mean = level v_b, theta), with v_b the
#'      coverage of b, level = sum n_ab / sum v_b over the background bins, and theta the
#'      dispersion fitted by the run (summary.json). Candidates are the background bins near a
#'      junction breakend (near_breakend). One-sided p = P(N >= n_ab), Bonferroni-corrected for
#'      the number of candidates; adjacent significant bins are merged into sites.
#'   2. Predicted sites. The same test, with the same level and theta, on the counts predicted by
#'      the best karyotype. A data site survives if a predicted site overlaps it.
#'   3. Centromere filter. A surviving site counts as an integration if, in more than min_share of
#'      the sampled karyotypes (all chains, second half of the run), some walk carries both a copy
#'      of the gene and the centromere of the site's chromosome (centromere_links.npy).
#' @param fit infer_topology() result, or list(workdir, out).
#' @param alpha family-wise level of the Bonferroni correction.
#' @param min_share share of the sampled karyotypes that the centromere filter must exceed.
#' @return list(sites = data sites (site, n_bins, p_adj, fit: overlapped by a predicted site),
#'   predicted = predicted sites, surviving = data sites with a predicted site (data_site,
#'   data_p_adj, fit_site, fit_p_adj, cen_share = share of the sampled karyotypes joining the
#'   gene to the site chromosome's centromere), integration = per chromosome the surviving sites
#'   passing the centromere filter (centromere, cen_share, sites)).
call_integrations = function(fit, alpha = 0.05, min_share = 0.5){
	theta = jsonlite::read_json(file.path(fit$out, 'summary.json'))$theta
	if (is.null(theta))
		stop('no NB theta in ', fit$out, '/summary.json: rerun infer_topology()')
	contacts = fread(file.path(fit$out, 'best_vec.tsv'), colClasses = list(character = 'chr'))
	bins = fread(file.path(fit$workdir, 'bin_table.tsv'), colClasses = list(character = 'chr'))
	row = bins[, .(chr, start, near_breakend, B)][contacts, on = .(chr, start)]
	stopifnot(!anyNA(row$near_breakend))
	row = row[B == TRUE]

	# data sites, and the same test on the counts predicted by the best karyotype. obs = x /
	# (v_a v), so v_a (the coverage of the amplicon bin) turns predictions back into counts
	level = sum(row$x) / sum(row$v)
	sites = .contact_sites(row, level, theta, alpha)
	v_a = row[x > 0, median(x / (obs * v))]
	predicted_row = copy(row)[, x := round(pred * v_a * v)]
	predicted = .contact_sites(predicted_row, level, theta, alpha)

	# data sites that the karyotype explains
	sites[, fit := nzchar(.overlapping_sites(site, predicted$site))]
	explained = sites[fit == TRUE]
	matches = lapply(explained$site, function(data_site)
		predicted[nzchar(.overlapping_sites(predicted$site, data_site))])
	paste_all = function(x) paste(x, collapse = ', ')
	surviving = data.table(data_site = explained$site,
		data_p_adj = signif(explained$p_adj, 2),
		fit_site = vapply(matches, function(m) paste_all(m$site), ''),
		fit_p_adj = vapply(matches, function(m) paste_all(signif(m$p_adj, 2)), ''))

	# of these, the ones on a chromosome whose centromere the gene is joined to
	share = .centromere_share(fit$out)
	site_chr = sub(':.*', '', surviving$data_site)
	surviving[, cen_share := share[site_chr]]
	stopifnot(!anyNA(surviving$cen_share))
	joined = surviving$cen_share > min_share
	integration = surviving[joined, .(cen_share = cen_share[1], sites = paste_all(data_site)),
		by = .(centromere = sub('^', 'chr', site_chr[joined]))]
	list(sites = sites, predicted = predicted, surviving = surviving, integration = integration)
}

# Sites with more contacts than the background level: the test of call_integrations() on the counts
# x of row (one row per background bin: chr, start, x, v, near_breakend). Adjacent significant 1 Mb
# bins are merged. Returns data.table(site = 'chr:start-end' in Mb, n_bins, p_adj = the smallest).
.contact_sites = function(row, level, theta, alpha){
	candidates = row[near_breakend == TRUE]
	p = pnbinom(candidates$x - 1, size = theta, mu = level * candidates$v, lower.tail = FALSE)
	candidates[, p_adj := pmin(1, p * .N)]
	peaks = candidates[p_adj < alpha][order(chr, start)]
	if (!nrow(peaks))
		return(data.table(site = character(), n_bins = integer(), p_adj = numeric()))
	follows = peaks$chr == shift(peaks$chr) & peaks$start - shift(peaks$start) == 1e6
	follows[1] = FALSE
	peaks[, group := cumsum(!follows)]
	sites = peaks[, .(first = (start[1] - 1) / 1e6, last = (start[.N] - 1) / 1e6 + 1,
		n_bins = .N, p_adj = min(p_adj)), by = .(group, chr)]
	sites[, .(site = sprintf('%s:%g-%g', chr, first, last), n_bins, p_adj)]
}

# For each site of a ('chr:start-end'), the sites of b that overlap it, comma-separated ('' = none).
# Sites that only share an end (1:5-6 and 1:6-7) count as overlapping: a tolerance of one bin.
.overlapping_sites = function(a, b){
	if (!length(a) || !length(b))
		return(rep('', length(a)))
	parse_sites = function(site){
		parts = tstrsplit(site, '[:-]')
		data.table(chr = parts[[1]], start = as.numeric(parts[[2]]),
			end = as.numeric(parts[[3]]))
	}
	a = parse_sites(a)
	b_sites = parse_sites(b)
	vapply(seq_len(nrow(a)), function(k){
		same_chr = b_sites$chr == a$chr[k]
		overlap = b_sites$start <= a$end[k] & b_sites$end >= a$start[k]
		paste(b[same_chr & overlap], collapse = ', ')
	}, '')
}

# Per centromere (named by chromosome), the share of the sampled karyotypes in which a copy of the
# gene is on a walk that holds it. Sampled karyotypes: all chains, second half of the run.
.centromere_share = function(out){
	file = file.path(out, 'centromere_links.npy')
	if (!file.exists(file))
		stop('no centromere_links.npy in ', out, ': rerun infer_topology()')
	links = .read_npy(file)  # gene copies linked: chains x steps x centromeres
	steps = ncol(links)
	sampled = seq_len(steps) > steps / 2
	share = vapply(seq_len(dim(links)[3]), function(k) mean(links[, sampled, k] > 0), 0)
	setNames(share, readLines(file.path(out, 'centromeres.txt')))
}

## -----------------------------------------------------------------------------
## 5. Hi-C files and chromosome lengths (also used by inference.R and identifiability.R)
## -----------------------------------------------------------------------------

# resolutions (bp) of a .hic or .mcool file, in increasing order
hic_res = function(path){
	path = normalizePath(path)
	if (tools::file_ext(path) == 'hic')
		return(signif(sort(strawr::readHicBpResolutions(path)), digits = 5))
	# the groups of an .mcool named by a number are its resolutions
	names = rhdf5::h5ls(path)$name
	sort(suppressWarnings(as.integer(names)))
}

# does an .mcool name its chromosomes chr1, chr2, ...? (FALSE for a .hic file)
hic_is_chr = function(path){
	if (tools::file_ext(path) != 'mcool')
		return(FALSE)
	group = paste0('/resolutions/', hic_res(path)[1], '/chroms/name')
	any(grepl('^chr', rhdf5::h5read(path, group)))
}

# gr with the chromosome lengths of graph gg, so that padding it (gr + x, then streduce) stops at
# the chromosome ends. parse.gr() takes them from DEFAULT_GENOME / DEFAULT_BSGENOME, and without
# either it ends each chromosome at gr's own last base, which cuts any padding on the right.
# Chromosomes the graph has no length for get its last node end; chromosomes not in the graph are
# left as they are.
graph_seqlengths = function(gr, gg){
	nodes = gg$nodes$gr
	graph_lengths = GenomeInfoDb::seqlengths(nodes)
	last_end = tapply(end(nodes), as.character(seqnames(nodes)), max)
	unknown = is.na(graph_lengths)
	graph_lengths[unknown] = last_end[names(graph_lengths)[unknown]]
	known = names(graph_lengths)[!is.na(graph_lengths)]
	shared = intersect(GenomeInfoDb::seqlevels(gr), known)
	lengths = GenomeInfoDb::seqlengths(gr)
	lengths[shared] = graph_lengths[shared]
	GenomeInfoDb::seqlengths(gr) = lengths
	gr
}
