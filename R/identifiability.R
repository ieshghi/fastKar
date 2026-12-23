# identifiability.R: local identifiability of karyotypes (manuscript Fig. 4)
#
# For one event of a genome graph: if a random karyotype were the truth, how often would noisy Hi-C
# or long reads single it out among the karyotypes most like it? run_graph_local_identifiability():
#   1. defines the region the assays observe: the event plus a buffer (identifiability_context());
#   2. draws a truth and collects the karyotypes nearest to it (sample_local_candidates());
#   3. simulates n_obs noisy observations of the truth and scores every candidate on each of them
#      (local_hic_nll_matrix(), local_longread_nll_matrix());
#   4. counts how often the truth has the best score, P(MLE = truth) (.local_pick_summary()).
# The pieces come from elsewhere: sampling.R (local.sampling()), distance.R (region_signature(),
# edit_dist_cpp()), forward.R (forward_simulate()), comparisons.R (make_noisydat(), compdats()) and
# longreads.R (longread_probdist()).

## The region of an event and the settings that follow from it. The region (target_region) is the
## footprint plus a buffer on each side of every interval: footprint_buffer_fraction of the
## footprint's total size, at least footprint_buffer_min. Hi-C pixels are sized for about
## hic_binsperft bins across the region.
identifiability_context = function(graph, footprint = NULL, wholegenome = NULL,
	hic_binsperft = 300, footprint_buffer_fraction = 1/5, footprint_buffer_min = 1e4){
	if (is.null(footprint)) footprint = graph$footprint
	if (!is.null(wholegenome)) footprint = footprint %&% wholegenome
	stopifnot(is.finite(footprint_buffer_fraction), footprint_buffer_fraction >= 0,
		is.finite(footprint_buffer_min), footprint_buffer_min >= 0)
	# with the graph's chromosome lengths, so that the buffer is not cut on the right
	footprint = streduce(graph_seqlengths(footprint, graph))
	buffer = max(sum(width(footprint)) * footprint_buffer_fraction, footprint_buffer_min)
	target_region = streduce(footprint + buffer)
	target_width = sum(width(target_region))
	region = region_nodes(graph, target_region)
	nodes = graph$nodes$dt
	list(
		graph = graph,
		target_region = target_region,
		target_width = target_width,
		pix.size = 1e3 * ceiling(target_width / (1e3 * hic_binsperft)),
		region = region,
		use.nodes = which(region$weight > 0),
		# bp x copy number in the region: the edit distance to a karyotype without the event
		event_size = sum(region$weight[nodes$node.id] * nodes$cn, na.rm = TRUE),
		footprint0 = footprint,
		footprint_buffer = buffer
	)
}

## A random truth and up to n_neighbors karyotypes near it.
##
## local.sampling() draws a random karyotype of the graph, the truth, and starts n_walkers chains
## from it. Each makes n_swaps random swaps, only at nodes inside the region. Every karyotype
## visited is a candidate, except those that are the same as the truth or as another candidate
## inside the region (region_signature()). The n_neighbors nearest to the truth by edit distance
## are kept, ties broken at random. Nearest, not a random subset: in a large pool that would rarely
## include the hardest alternatives, so P(MLE = truth) would depend on the size of the pool. A
## candidate with a circle inside the region can look farther than it is and be left out (see
## distance.R).
##
## truth: optional walks to use as the truth (shared_truth.R).
## Returns lists with the truth first: kars (gWalks), edit (distance to the truth), swaps (fewest
## swaps at which it was reached) and hap (signature without h1/h2 labels; see
## .local_pick_summary()).
sample_local_candidates = function(ctx, n_neighbors = 99, n_walkers = 200, n_swaps = 3,
	truth = NULL, mc.cores = 1){
	wiring = gg.to.wiring(ctx$graph)
	starter_edges = if (!is.null(truth)) .walks_to_wiring(truth, wiring$internal.edges)
	outside = setdiff(ctx$graph$nodes$dt$node.id, ctx$use.nodes)
	chains = local.sampling(ctx$graph, nsteps = n_swaps + 1, nwalk = n_walkers,
		frozen.nodes = outside, starter_edges = starter_edges, wiring = wiring)

	# all karyotypes visited, fewest swaps first: the truth (0 swaps) leads, and of several
	# equal karyotypes the first is kept
	swaps = rep(0:n_swaps, n_walkers)
	visited = unlist(chains, recursive = FALSE)[order(swaps)]
	swaps = sort(swaps)
	new = !duplicated(vapply(visited, function(walks) walks$hash, ''))
	visited = visited[new]
	swaps = swaps[new]
	new = !duplicated(vapply(visited, region_signature, '', region = ctx$region))
	visited = visited[new]
	swaps = swaps[new]
	if (!is.null(truth)){
		truth_hash = hash_karyotype_cpp(truth$snode.id, truth$circular)
		if (visited[[1]]$hash != truth_hash)
			stop('fixed truth not reproduced on this graph')
	}

	# the slow step on highly amplified graphs (many long pieces to align)
	edit = mclapply(visited, edit_dist_cpp, gwy = visited[[1]], region = ctx$region,
		mc.cores = mc.cores)
	edit = vapply(edit, identity, 0)  # stops if a worker failed and returned no distance
	others = seq_along(visited)[-1]
	nearest = others[order(edit[others], runif(length(others)))]
	keep = c(1, head(nearest, n_neighbors))
	visited = visited[keep]
	as_gwalk = function(walks){
		gW(graph = ctx$graph, snode.id = walks$snode.id, circular = walks$circular)
	}
	list(
		kars = lapply(visited, as_gwalk),
		edit = edit[keep],
		swaps = swaps[keep],
		hap = vapply(visited, region_signature, '', region = ctx$region,
			locus = haploid_locus(ctx$graph))
	)
}

## Hi-C: NLL of n_obs noisy maps of the truth (kars[[1]]) under every candidate, as an
## n_obs x length(kars) matrix. depth and theta: Hi-C depth and dispersion of the noise.
local_hic_nll_matrix = function(kars, ctx, n_obs = 100, depth = 10, theta = 2, mc.cores = 1){
	# all candidates share one tiling, so it is made once
	tiling = prep_for_sim(kars[[1]], ctx$target_region, ctx$pix.size)
	simulate = function(walks){
		map = forward_simulate(walks, target_region = ctx$target_region,
			pix.size = ctx$pix.size, depth = depth, prepped = tiling)
		rebin_matrix(map, map$gr)  # list every pixel
	}
	truth_map = simulate(kars[[1]])
	# on allelic graphs the tiles of the h1 and h2 copies of a node are summed into one bin,
	# which needs them to have the same coordinates
	n_loci = uniqueN(tiling$tiled.target, by = c('seqnames', 'start', 'end'))
	if (n_loci != length(truth_map$gr))
		stop('tiles overlap without matching coordinates ',
			'(do h1/h2 nodes have different boundaries?)')

	observed = make_noisydat(truth_map, nsamp = n_obs, theta = theta)
	score = function(walks){
		expected = .pixel_table(simulate(walks))
		vapply(observed, compdats, 0, dat_true = expected, theta = theta,
			area0 = ctx$pix.size^2)
	}
	nll = mclapply(kars, score, mc.cores = mc.cores)
	# vapply() stops if a worker failed (e.g. out of memory) and returned no scores
	matrix(vapply(nll, identity, numeric(n_obs)), nrow = n_obs)
}

## Long reads: NLL of n_obs sets of reads of length readL from the truth (kars[[1]]) under every
## candidate, as an n_obs x length(kars) matrix. A read is the "word" of region nodes it covers;
## reads that cover none (the empty word) say nothing about the event and are left out. Each
## candidate's probabilities add up to 1 over the reads that do cover some. The number of reads per
## set (attribute n_reads) gives the requested depth over the region.
local_longread_nll_matrix = function(kars, ctx, readL, n_obs = 100, depth = 10, background = 1e-10){
	word_prob = do.call(cbind, longread_probdist(kars, readL, background = background,
		use.nodes = ctx$use.nodes))
	word_prob = word_prob[rownames(word_prob) != '', , drop = FALSE]
	log_prob = log(word_prob)
	n_reads = max(1L, as.integer(round(depth * (ctx$target_width + 2*readL) / readL)))
	nll = vapply(seq_len(n_obs), function(k){
		reads = sample.int(nrow(word_prob), n_reads, replace = TRUE, prob = word_prob[, 1])
		-colSums(log_prob[reads, , drop = FALSE])
	}, numeric(length(kars)))
	nll = matrix(nll, nrow = n_obs, byrow = TRUE)
	attr(nll, 'n_reads') = n_reads
	nll
}

## Per observation: the truth's (column 1) NLL rank, the number of candidates
## tied for the best NLL, and p_pick = P(MLE = truth) with ties broken
## uniformly (1/k if the truth ties k-way for best, else 0). With class (one
## label per column, e.g. haploid signatures), candidates of one class are
## first collapsed into one solution scored by its best member's NLL, so ranks,
## ties and p_pick count solutions (the truth's class first).
.local_pick_summary = function(nll, tol = 1e-8, class = NULL) {
	if (!is.null(class)) {
		cl = factor(class, levels = unique(class))
		nll = do.call(cbind, lapply(split(seq_len(ncol(nll)), cl), function(j)
			apply(nll[, j, drop = FALSE], 1, min)))
	}
	rbindlist(lapply(seq_len(nrow(nll)), function(m) {
		x = nll[m, ]
		best = x <= min(x) + tol * max(abs(min(x)), 1)
		data.table(obs_id = m,
			truth_rank = 1L + sum(x[-1] < x[1] - tol * max(abs(x[1]), 1)),
			n_best = sum(best),
			p_pick = best[1] / sum(best))
	}))
}

## Local identifiability of one event. graph: the full genome graph; footprint: the event's
## intervals; event: optional one-row table of labels copied to the results; seed: makes the result
## reproducible; truth_graph_dir: see shared_truth.R (folder of phased graphs, <pair>.rds);
## mc.cores: cores for the edit distances and the Hi-C scoring.
## Returns picks (one row per assay and observation: truth_rank, n_best, p_pick), meta (one row for
## the event), the candidates' edit, swaps and hap, and the nll matrices.
run_graph_local_identifiability = function(graph, footprint = NULL, event = NULL, seed = NULL,
	n_neighbors = 99, n_walkers = 200, n_swaps = 3, n_obs = 100,
	modalities = c('hic', 'longread'), longread_lengths = c(1e5, 1e7),
	depth = 10, theta = 2, hic_binsperft = 300,
	footprint_buffer_fraction = 1/5, footprint_buffer_min = 1e4,
	longread_background = 1e-10, wholegenome = NULL, truth_graph_dir = NULL, mc.cores = 1){
	modalities = match.arg(modalities, several.ok = TRUE)
	ctx = identifiability_context(graph, footprint = footprint, wholegenome = wholegenome,
		hic_binsperft = hic_binsperft,
		footprint_buffer_fraction = footprint_buffer_fraction,
		footprint_buffer_min = footprint_buffer_min)
	if (!is.null(seed)) set.seed(seed)
	truth = NULL
	if (!is.null(truth_graph_dir)){
		phased = readRDS(file.path(truth_graph_dir, paste0(event$pair, '.rds')))
		if (!is.null(phased$copy)) phased = phased$copy
		truth = draw_shared_truth(phased, graph)
	}
	cand = sample_local_candidates(ctx, n_neighbors = n_neighbors, n_walkers = n_walkers,
		n_swaps = n_swaps, truth = truth, mc.cores = mc.cores)
	n_hap = uniqueN(cand$hap)

	# the assays: Hi-C, and long reads of each length
	assays = data.table(modality = c('hic', rep('longread', length(longread_lengths))),
		readL = c(NA, longread_lengths))
	assays = assays[modality %in% modalities]
	assays[, name := ifelse(modality == 'hic', 'hic', paste0('longread_', readL))]

	nll = list()
	if (length(cand$kars) > 1){
		nll = lapply(seq_len(nrow(assays)), function(a){
			if (assays$modality[a] == 'hic')
				return(local_hic_nll_matrix(cand$kars, ctx, n_obs = n_obs,
					depth = depth, theta = theta, mc.cores = mc.cores))
			local_longread_nll_matrix(cand$kars, ctx, assays$readL[a], n_obs = n_obs,
				depth = depth, background = longread_background)
		})
		names(nll) = assays$name
	}
	picks = rbindlist(lapply(seq_len(nrow(assays)), function(a){
		# one possible karyotype inside the region (up to h1/h2 labels): always found
		if (n_hap == 1)
			summary = data.table(obs_id = NA_integer_, truth_rank = 1L, n_best = 1L,
				p_pick = 1)
		else
			summary = .local_pick_summary(nll[[a]], class = cand$hap)
		n_reads = if (n_hap > 1) attr(nll[[a]], 'n_reads')
		summary[, `:=`(modality = assays$modality[a], readL = assays$readL[a],
			n_reads = if (is.null(n_reads)) NA_integer_ else n_reads)]
	}))
	meta = data.table(n_cand = length(cand$kars), n_hap = n_hap, unique_walk = n_hap == 1,
		event_size = ctx$event_size, target_width = ctx$target_width)
	if (!is.null(event)) meta = cbind(as.data.table(event), meta)
	list(picks = cbind(meta[rep(1L, nrow(picks))], picks), meta = meta, edit = cand$edit,
		swaps = cand$swaps, hap = cand$hap, nll = nll)
}
