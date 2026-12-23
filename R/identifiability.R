# Identifiability analysis utilities
#
# Local identifiability (manuscript Fig. 4): for one event, sample a truth
# karyotype and nearby candidates (local swaps at footprint nodes), simulate
# noisy assay observations of the truth, and record P(MLE = truth) per assay
# (run_graph_local_identifiability()). identifiability_context() sets up the
# buffered footprint, Hi-C resolution and edit-distance settings it uses.
#

identifiability_context <- function(graph,
	footprint = NULL,
	wholegenome = NULL,
	hic_binsperft = 100,
	footprint_buffer_fraction = 1/5,
	footprint_buffer_min = 1e4,
	edit_mode = c('fragment', 'footprint', 'node')) {
	edit_mode = match.arg(edit_mode)
	if (is.null(footprint)) {
		footprint = graph$footprint
	}
	if (!is.null(wholegenome)) {
		footprint = footprint %&% wholegenome
	}
	## the graph's chromosome lengths, so the buffer is not cut on the right (see
	## graph_seqlengths())
	ft0 = streduce(graph_seqlengths(footprint, graph))
	if (!is.numeric(footprint_buffer_fraction) || length(footprint_buffer_fraction) != 1 ||
		!is.finite(footprint_buffer_fraction) || footprint_buffer_fraction < 0) {
		stop('footprint_buffer_fraction must be a non-negative finite scalar')
	}
	if (!is.numeric(footprint_buffer_min) || length(footprint_buffer_min) != 1 ||
		!is.finite(footprint_buffer_min) || footprint_buffer_min < 0) {
		stop('footprint_buffer_min must be a non-negative finite scalar')
	}
	buffer = max(sum(width(ft0)) * footprint_buffer_fraction, footprint_buffer_min)
	ft = streduce(ft0 + buffer)
	target_width = sum(width(ft))
	hic_resolution = 1e3 * ceiling(target_width / (1e3 * hic_binsperft))
	use.nodes = unique((graph$gr %&% ft)$node.id)
	## How candidates are compared to the truth (edit_dist_cpp on use.nodes):
	## 'node': whole walks, each node weighted by its full width (original).
	## 'footprint': whole walks, each node weighted by its bp inside the
	##   buffered footprint, the region the assays observe.
	## 'fragment': as 'footprint', but walks are cut wherever they leave the
	##   buffered footprint and compared as in-region fragments, so karyotypes
	##   that differ only in how in-region pieces are linked through sequence
	##   outside it (e.g. which copies share a chromosome) count as identical.
	edit_widths = if (edit_mode != 'node') .identifiability_edit_widths(graph, ft) else NULL
	split_ends = if (edit_mode == 'fragment') .identifiability_split_ends(graph, ft) else NULL
	list(
		graph = graph,
		target_region = ft,
		pix.size = hic_resolution,
		use.nodes = use.nodes,
		edit_mode = edit_mode,
		edit_widths = edit_widths,
		split_ends = split_ends,
		event_size = .identifiability_event_size(graph, use.nodes, edit_widths),
		footprint0 = ft0,
		target_width = target_width,
		footprint_buffer = buffer,
		footprint_buffer_fraction = footprint_buffer_fraction,
		footprint_buffer_min = footprint_buffer_min
	)
}

## bp of each node inside region `ft`, named by node.id (nodes outside omitted).
.identifiability_edit_widths <- function(graph, ft) {
	ngr = graph$nodes$gr
	ov = gr.findoverlaps(ngr, ft)
	w = data.table(node.id = ngr$node.id[ov$query.id], w = as.numeric(width(ov)))[
		, .(w = sum(w)), by = node.id]
	setNames(w$w, w$node.id)
}

## Whether each node's left and right end lies in region `ft`, as logicals
## named by node.id (nodes not overlapping ft omitted).
.identifiability_split_ends <- function(graph, ft) {
	ngr = graph$nodes$gr
	ngr = ngr[ngr %^% ft]
	left = gr.start(ngr, ignore.strand = TRUE) %^% ft
	right = gr.end(ngr, ignore.strand = TRUE) %^% ft
	list(left = setNames(left, ngr$node.id), right = setNames(right, ngr$node.id))
}

## Copy-number-weighted size (bp) of the event nodes, sum(width * cn), using the
## edit-distance widths when given. This is the edit distance from a karyotype
## to one with the event deleted, so it puts edit distances on a per-event scale.
.identifiability_event_size <- function(graph, use.nodes, edit_widths = NULL) {
	## Row filter computed outside `[`: an `%in%` inside i can be optimised
	## through a stale data.table index on graphs read back from .rds and
	## silently return no rows.
	nd = graph$nodes$dt
	keep = nd$node.id %in% use.nodes
	nd = nd[keep, .(node.id, width = as.numeric(width), cn)]
	if (!is.null(edit_widths)) {
		nd[, width := edit_widths[as.character(node.id)]]
		nd[is.na(width), width := 0]
	}
	sum(nd$width * nd$cn, na.rm = TRUE)
}

## -----------------------------------------------------------------------------
## Comparing two karyotypes inside the region
##
## The region (target_region of the context) is the event footprint plus a buffer on each side of
## every interval: footprint_buffer_fraction of the footprint's total size, at least
## footprint_buffer_min. It is what the simulated assays observe, so how pieces are connected
## outside it must not count as a difference. Two questions are asked about a pair of karyotypes:
##   - are they the same inside the region? .local_footprint_signature() (equal hashes);
##   - if not, how far apart are they?      edit_dist_cpp() (bp).
## Both first turn a karyotype into pieces:
##   1. canonicalize every walk (sort_snodes()): fixed orientation, and circles rotated to a fixed
##      start (Booth's algorithm), so one walk is always written the same way;
##   2. cut the walks wherever they leave the region (split_walk_fragments(); edit_mode =
##      'fragment', the default).
## The edit distance is the bp to delete and insert to turn the pieces of one karyotype into those
## of the other:
##   3. align every piece of one with every piece of the other, in both orientations
##      (compute_cost_matrix_cpp()); a node costs its bp inside the region;
##   4. pair the pieces up so that the total is lowest (.edit_pair()).
##
## Do not use distance 0 to decide that two karyotypes are the same: the distance ignores which
## pieces are circular, the signature does not.
##
## KNOWN LIMITATION: distances involving circles can be too large, never too small. A circle is
## aligned from its canonical start, which depends only on its own nodes. Identical circles start at
## the same node (distance 0), but similar ones may not: with node ids A = 1, B = 2, C = 3, circle
## A-C-B is read as C-A-B and circle A-B as B-A, so losing C (10 kb) costs C plus twice the
## smaller of A and B. The exact distance is the minimum over all rotations of one circle; it is not
## computed because it multiplies the cost by the number of nodes. This concerns only circles that
## lie wholly inside the region (others are cut into linear pieces).
## -----------------------------------------------------------------------------

## Canonical form of each walk (step 1 above)
sort_snodes = function(nodelist, circ=NULL) {
	# Fast C++ canonicalization using the same Booth-rotation implementation
	# and lexicographic ordering as hash_karyotype_cpp().
	if (is.null(circ)) {
		return(sort_snodes_cpp(nodelist, rep(FALSE, length(nodelist))))
	}
	return(sort_snodes_cpp(nodelist, circ))
}

## Cut canonical walks into the fragments that lie inside the region (step 2 above).
## penalty, left.in and right.in are indexed by node id: penalty is 0 for a node entirely outside
## the region; left.in / right.in say whether the node's left / right end is inside it. Two nodes
## that follow each other in a walk stay in one fragment only if the walk leaves the first and
## enters the second through ends inside the region. So a walk that runs out of the far end of a
## partly covered node is cut there, even if its next node is back inside. A circle that is cut
## somewhere becomes linear fragments, and the piece spanning its arbitrary start is rejoined.
## A circle that is never cut comes out as one fragment, no longer marked as circular.
split_walk_fragments = function(nodelist, circ, penalty, left.in, right.in){
	exit.in = function(s) ifelse(s > 0, right.in[abs(s)], left.in[abs(s)])
	entry.in = function(s) ifelse(s > 0, left.in[abs(s)], right.in[abs(s)])
	res = vector('list', length(nodelist))
	for (k in seq_along(nodelist)){
		v = nodelist[[k]]
		idx = which(penalty[abs(v)] != 0)
		if (!length(idx)) next
		kv = v[idx]
		nk = length(kv)
		joined = if (nk > 1) diff(idx) == 1 & exit.in(kv[-nk]) &
			entry.in(kv[-1]) else logical(0)
		pieces = unname(split(kv, cumsum(c(TRUE, !joined))))
		np = length(pieces)
		if (isTRUE(circ[k]) && np > 1 && idx[1] == 1 && idx[nk] == length(v) &&
			exit.in(kv[nk]) && entry.in(kv[1])){
			pieces[[1]] = c(pieces[[np]], pieces[[1]])
			pieces = pieces[-np]
		}
		res[[k]] = pieces
	}
	out = unlist(res, recursive = FALSE, use.names = FALSE)
	if (is.null(out)) list() else out
}

## Edit distance (bp) between two karyotypes (anything with $snode.id and $circular).
## use.nodes: node ids that count; all others get weight 0.
## node.widths: weight (bp) of each node, named by node.id, instead of its full width; nodes not
## named get 0. identifiability_context() gives the bp inside the region (edit_widths).
## split.ends: list(left = , right = ), logicals named by node.id: is that end of the node inside
## the region (split_ends of the context)? If given, walks are cut into fragments; if NULL, whole
## walks are compared. With all three NULL, whole walks at full node widths.
## return_all: list(pairing, cost of each pair) instead of the total.
edit_dist_cpp = function(gwx, gwy, graph=NULL, return_all = F, use.nodes=NULL, node.widths=NULL,
	split.ends=NULL){
	if (is.null(graph)){
		graph = gwx$graph
		if (is.null(graph)){
			stop('Must provide a graph object or have a graph as an element of gwx')
		}
	}
	penalty = .edit_penalty(graph, use.nodes=use.nodes, node.widths=node.widths)
	sx = sort_snodes(gwx$snode.id, gwx$circular)
	sy = sort_snodes(gwy$snode.id, gwy$circular)
	.edit_pair(.edit_pieces(sx, penalty, split.ends), .edit_pieces(sy, penalty, split.ends),
		penalty, return_all)
}

## Weight of each node, as minus its cost in bp, indexed by node id
.edit_penalty = function(graph, use.nodes=NULL, node.widths=NULL){
	nodedt = graph$nodes$dt[, .(width, node.id)]
	if (!is.null(node.widths)){
		w = node.widths[as.character(nodedt$node.id)]
		w[is.na(w)] = 0
		nodedt$width = as.numeric(w)
	}
	if (!is.null(use.nodes)){
		nodedt[!(node.id %in% use.nodes)]$width=0
	}
	widthvec = setNames(nodedt$width, nodedt$node.id)
	ids = as.integer(names(widthvec))
	max_id = max(abs(ids))
	penalty = numeric(max_id)
	penalty[abs(ids)] = -widthvec
	penalty
}

## Canonical walks (sort_snodes() output) -> the pieces that are aligned
.edit_pieces = function(sx, penalty, split.ends=NULL){
	if (!is.null(split.ends)){
		max_id = length(penalty)
		left.in = right.in = logical(max_id)
		left.in[as.integer(names(split.ends$left))] = split.ends$left
		right.in[as.integer(names(split.ends$right))] = split.ends$right
		split_walk_fragments(sx$nodelist, sx$circ, penalty, left.in, right.in)
	}else{
		## Nodes with zero edit penalty cannot affect alignment scores.  In
		## footprint-local comparisons on full graphs, most nodes are often outside
		## use.nodes and have zero penalty, so strip them before the pairwise DP cost
		## matrix calculation.
		lapply(sx$nodelist, function(x){x[penalty[abs(x)]!=0]})
	}
}

## Pair the pieces of two karyotypes so that the total cost is lowest. The shorter list is padded
## with empty pieces, so a piece left without a partner costs its full length.
.edit_pair = function(sn_x, sn_y, penalty, return_all=F){
	n = length(sn_x)
	m = length(sn_y)
	if (n<m){
		sn_x = c(sn_x, rep(list(integer(0)), m-n))
	}else if (m<n){
		sn_y = c(sn_y, rep(list(integer(0)), n-m))
	}
	n = max(n, m)
	costmat = compute_cost_matrix_cpp(sn_x, sn_y, penalty)
	assignment = clue::solve_LSAP(pmax(costmat, 0), maximum=F)
	optscores = costmat[cbind(seq_along(assignment), assignment)]
	if (return_all){return(list(assignment, optscores))}else{return(sum(optscores))}
}

## Footprint signature of a walk set (anything with $snode.id and $circular):
## the in-footprint pieces edit_dist_cpp() compares (fragments for
## edit_mode = 'fragment', else walks stripped to footprint nodes), hashed with
## hash_karyotype_cpp(). Equal signatures imply edit distance 0, so candidates
## sharing one would tie on every assay.
## In fragment mode, a circular walk lying wholly inside the footprint (every node
## kept, every step joined, wrap-around included) is kept whole as a circular piece:
## it hashes the same whatever its rotation or orientation, and differently from a
## linear fragment with the same nodes. All other pieces are linear.
## With locus (from .haploid_locus()), node ids are mapped to loci after the
## split, so karyotypes differing only in h1/h2 labels on allelic graphs share
## a (haploid) signature.
.local_footprint_signature <- function(walk, ctx, locus = NULL) {
	ids = ctx$graph$nodes$dt$node.id
	max_id = max(abs(ids))
	penalty = numeric(max_id)
	w = if (!is.null(ctx$edit_widths))
		ctx$edit_widths[as.character(ids)]
	else
		ctx$graph$nodes$dt$width
	w[is.na(w) | !(ids %in% ctx$use.nodes)] = 0
	penalty[abs(ids)] = -w
	s = sort_snodes(walk$snode.id, walk$circular)
	## Only the fragment branch keeps closed cycles circular; the other branch (walks stripped
	## to footprint nodes) hashes every piece as linear, as before.
	if (!is.null(ctx$split_ends)) {
		left.in = right.in = logical(max_id)
		left.in[as.integer(names(ctx$split_ends$left))] = ctx$split_ends$left
		right.in[as.integer(names(ctx$split_ends$right))] = ctx$split_ends$right
		closed = vapply(seq_along(s$nodelist), function(k) {
			v = s$nodelist[[k]]
			nx = c(v[-1], v[1])
			isTRUE(s$circ[k]) && all(penalty[abs(v)] != 0) &&
				all(ifelse(v > 0, right.in[abs(v)], left.in[abs(v)])) &&
				all(ifelse(nx > 0, left.in[abs(nx)], right.in[abs(nx)]))
		}, logical(1))
		frags = split_walk_fragments(s$nodelist[!closed], s$circ[!closed], penalty, left.in,
			right.in)
		pieces = c(frags, s$nodelist[closed])
		circ = c(rep(FALSE, length(frags)), rep(TRUE, sum(closed)))
	} else {
		pieces = lapply(s$nodelist, function(x) x[penalty[abs(x)] != 0])
		circ = rep(FALSE, length(pieces))
	}
	if (!is.null(locus)) pieces = lapply(pieces, function(v) sign(v) * locus[abs(v)])
	keep = lengths(pieces) > 0
	hash_karyotype_cpp(lapply(pieces[keep], as.integer), circ[keep])
}

## Haploid locus of each node id (indexed by node id): nodes with the same
## coordinates (the h1/h2 copies of a locus on allelic graphs) share a locus.
## On non-allelic graphs every node is its own locus.
.haploid_locus <- function(graph) {
	nd = graph$nodes$dt
	loc = paste(nd$seqnames, nd$start, nd$end)
	out = integer(max(abs(nd$node.id)))
	out[abs(nd$node.id)] = match(loc, unique(loc))
	out
}

## mclapply() turns a worker that dies (e.g. OOM-killed) into a NULL element
## and a worker error into a try-error, with only a warning; unlist() then
## silently drops or stringifies them. Fail loudly instead.
.mclapply_strict <- function(X, FUN, mc.cores = 1) {
	out = mclapply(X, FUN, mc.cores = mc.cores)
	bad = vapply(out, function(x) is.null(x) || inherits(x, 'try-error'), logical(1))
	if (length(out) != length(X) || any(bad)) {
		errs = out[vapply(out, inherits, logical(1), 'try-error')]
		stop(sum(bad), ' of ', length(X), ' parallel tasks failed',
			if (length(errs)) paste0(': ',
				conditionMessage(attr(errs[[1]], 'condition')))
			else ' (worker killed, likely out of memory)')
	}
	out
}

## Progress line for batch logs: time, step and the parent's resident memory.
.identifiability_log <- function(label, ...) {
	rss = tryCatch(as.numeric(gsub('[^0-9]', '',
		grep('^VmRSS', readLines('/proc/self/status'), value = TRUE))) / 2^20,
		error = function(e) NA_real_)
	message(format(Sys.time(), '%H:%M:%S'), ' [', label, '] ', paste0(...),
		sprintf(' (RSS %.1f GB)', rss))
}

## Long-read word table restricted to reads touching the event (non-empty
## words). Walks that contain no event node only produce the empty word, so they
## are skipped before reads_fromwalk(); in full-graph mode that is most of the
## genome.
.identifiability_event_reads <- function(gw, readL, use.nodes = NULL) {
	walks = list(graph = gw$graph, snode.id = gw$snode.id, circular = gw$circular)
	if (!is.null(use.nodes)) {
		hit = vapply(walks$snode.id, function(w) any(abs(w) %in% use.nodes), logical(1))
		if (!any(hit)) {
			return(data.table(words = character(), nums = numeric()))
		}
		walks$snode.id = walks$snode.id[hit]
		walks$circular = walks$circular[hit]
	}
	reads_fromwalk(walks, readL, use.nodes = use.nodes)[words != '']
}

## -----------------------------------------------------------------------------
## Local identifiability: P(MLE = truth) for one truth karyotype among up to
## n_neighbors other sampled karyotypes, estimated from n_obs noisy
## observations of the truth per assay. Candidate expectations (Hi-C maps,
## long-read word tables) are computed once and reused for every observation.
## -----------------------------------------------------------------------------

## Fixed truth across phasing versions (Nov 7 2026): the truth is drawn once on the
## phased graph and mapped onto the partially phased / unphased graph.
## .map_truth_walks(): walks on `from` -> walks on `to`, by node coordinates. A node of
## `to` with allele major/minor takes the `from` node with the same coordinates and
## allele; an unphased (or allele-less) node takes both alleles.
.map_truth_walks <- function(walks, from, to) {
	loc = function(nd) paste(nd$seqnames, nd$start, nd$end)
	f = from$nodes$dt
	t = to$nodes$dt
	t.al = if ('allele' %in% names(t)) as.character(t$allele) else rep('unphased', nrow(t))
	t.key = ifelse(t.al == 'unphased', loc(t), paste(loc(t), t.al))
	f.key = ifelse(loc(f) %in% loc(t)[t.al != 'unphased'], paste(loc(f), f$allele), loc(f))
	map = integer(max(f$node.id))
	map[f$node.id] = t$node.id[match(f.key, t.key)]
	if (anyNA(map[f$node.id])) stop('phased truth has nodes missing from this graph')
	list(snode.id = lapply(walks$snode.id, function(x) sign(x) * map[abs(x)]),
		circular = walks$circular)
}

## .walks_to_wiring(): re-pair `right` in w (gg.to.wiring()$internal.edges) so that
## traverse_graph_cpp() returns `walks`. Each step a -> b takes a free edge copy joining a's
## exit end to b's entry end; a linear walk starts and ends on free loose-end copies. Errors
## if the walks don't fit the graph's edges or copy numbers.
.walks_to_wiring <- function(walks, w) {
	ends = rbind(w[, .(sub = left, end = paste0(n, 'l'))],
		w[, .(sub = right, end = paste0(n, 'r'))])
	ends = ends[, .(k = paste(sort(end), collapse = '|')), by = sub]   # one end = loose copy
	pool = split(ends$sub, ends$k)
	take = function(k) {
		s = pool[[k]]
		if (!length(s)) stop('fixed truth needs an edge copy the graph lacks: ', k)
		pool[[k]] <<- s[-1]
		s[1]
	}
	ex = function(v) paste0(abs(v), ifelse(v > 0, 'r', 'l'))   # end a walk leaves v by
	en = function(v) paste0(abs(v), ifelse(v > 0, 'l', 'r'))   # end a walk enters v by
	pk = function(a, b) paste(sort(c(a, b)), collapse = '|')
	vis = rbindlist(Map(function(x, circ) {
		m = length(x)
		mid = vapply(seq_len(m - 1), function(i) take(pk(ex(x[i]), en(x[i + 1]))),
			integer(1))
		if (circ) {
			cl = take(pk(ex(x[m]), en(x[1])))
			inn = c(cl, mid)
			out = c(mid, cl)
		} else {
			inn = c(take(en(x[1])), mid)
			out = c(mid, take(ex(x[m])))
		}
		data.table(n = abs(x), left = ifelse(x > 0, inn, out),
			right = ifelse(x > 0, out, inn))
	}, walks$snode.id, walks$circular))
	w = data.table::copy(w)
	vis[, r := rowid(n, left)]
	w[, r := rowid(n, left)]
	w[, right := NA_integer_][vis, right := i.right, on = .(n, left, r)]
	if (nrow(vis) != nrow(w) || anyNA(w$right))
		stop('fixed truth does not match graph copy numbers')
	w[, r := NULL][]
}

## A random truth plus up to n_neighbors karyotypes near it. The truth is a
## uniformly random wiring (as in sample.gwalks()); n_walkers independent
## local.sampling() chains each make n_swaps swaps from it, only at nodes inside
## the footprint (use.nodes). Every karyotype visited is a candidate; those
## identical to the truth inside the footprint (same .local_footprint_signature())
## are dropped, as are all but one of each set identical to each other. Identity is
## decided by the signature, not by edit distance 0: the edit distance ignores which
## pieces are circular, so linear A-X-B + circle A-Y-B is at distance 0 from
## linear A-Y-B + circle A-X-B although they are different karyotypes. The
## n_neighbors nearest to the truth (edit distance) are kept; a candidate with a circle inside the
## footprint can look farther than it is and be left out (see edit_dist_cpp()). Events with few
## swappable nodes give fewer candidates: then every distinct local karyotype is compared.
## kars[[1]] is the truth; swaps is the fewest swaps at which each was reached;
## hap is each karyotype's haploid signature (h1/h2 labels dropped), used to
## collapse label-only differences after scoring (.local_pick_summary()).
sample_local_candidates <- function(ctx, n_neighbors = 99, n_walkers = 200, n_swaps = 3,
	mc.cores = 1, truth = NULL) {
	wiring = gg.to.wiring(ctx$graph)
	w = wiring$internal.edges
	if (is.null(truth)) {
		w[, right := if (.N > 1) sample(right) else right, by = n]
	} else {
		## fixed truth (walks on ctx$graph, e.g. mapped from the phased graph): wire w to
		## reproduce it
		w = .walks_to_wiring(truth, w)
	}
	truth_raw = traverse_graph_cpp(w, wiring$loose.ends)
	if (!is.null(truth) && hash_karyotype_cpp(truth_raw$snode.id, truth_raw$circular) !=
		hash_karyotype_cpp(truth$snode.id,
			truth$circular)) stop('fixed truth not reproduced on this graph')
	as_gw = function(x) gW(graph = ctx$graph, snode.id = x$snode.id, circular = x$circular)
	truth = as_gw(truth_raw)
	frozen = setdiff(unique(w$n), ctx$use.nodes)
	if (!nrow(w[cn > 1 & !(n %in% frozen)])) {
		return(list(kars = list(truth), edit = 0, swaps = 0L, hap = 'truth'))
	}
	walks = .mclapply_strict(seq_len(n_walkers), function(i) {
		local.sampling(ctx$graph, nsteps = n_swaps + 1, nwalk = 1, frozen.nodes = frozen,
			starter_edges = data.table::copy(w), return.gw = FALSE)[[1]][-1]
	}, mc.cores = mc.cores)
	walks = unlist(walks, recursive = FALSE)
	swaps = rep(seq_len(n_swaps), n_walkers)
	hash = vapply(walks, function(x) x$hash, character(1))
	## fewest swaps first, so dedup keeps the closest visit of each karyotype
	ord = order(swaps)
	ord = ord[!duplicated(hash[ord]) & hash[ord] != truth$hash]
	walks = walks[ord]
	swaps = swaps[ord]
	stats = .mclapply_strict(walks, function(x) {
		list(edit = edit_dist_cpp(truth_raw, x, graph = ctx$graph,
			use.nodes = ctx$use.nodes,
			node.widths = ctx$edit_widths, split.ends = ctx$split_ends),
			sig = .local_footprint_signature(x, ctx))
	}, mc.cores = mc.cores)
	edit = vapply(stats, `[[`, numeric(1), 'edit')
	sig = vapply(stats, `[[`, character(1), 'sig')
	truth_sig = .local_footprint_signature(truth_raw, ctx)
	keep = which(sig != truth_sig & !duplicated(sig))
	## the n_neighbors nearest by edit distance (ties broken at random), not a random subset: a
	## random subset of a large pool rarely includes the hardest (nearest) alternatives, so P
	## would depend on the pool size
	keep = keep[order(edit[keep], runif(length(keep)))][seq_len(min(length(keep), n_neighbors))]
	locus = .haploid_locus(ctx$graph)
	hap = vapply(c(list(truth_raw), walks[keep]), .local_footprint_signature, character(1),
		ctx = ctx, locus = locus)
	list(kars = c(list(truth), lapply(walks[keep], as_gw)),
		edit = c(0, edit[keep]), swaps = c(0L, swaps[keep]), hap = hap)
}

## Hi-C NLL of n_obs noisy maps of kars[[1]] (the truth) under every candidate:
## an n_obs x length(kars) matrix. Candidates are simulated once, scaled to
## each map's depth by the first candidate's total, and scored by the negative
## binomial likelihood summed over pixels, vectorised over maps. Each pixel is weighted by its area
## width_i * width_j / pix.size^2 (as compdats() does): the tiles are cut at node boundaries, and a
## sliver tile should not count as much as a full pixel.
## On allelic graphs the h1/h2 copies of a node share coordinates, so the tiling has one tile per
## haplotype at each locus. The observed gMatrix sums them into one bin (Hi-C can't see haplotype),
## so candidate tiles are summed onto the same bins before scoring (.tiles_to_bins());
## simulate_walks() has already doubled the h1-h2 pixels that land on a bin's diagonal
## (double_samelocus_pixels()).
local_hic_nll_matrix <- function(kars, ctx, n_obs = 100, depth = 10, theta = 2) {
	true_expected = forward_simulate(kars[[1]], target_region = ctx$target_region,
		pix.size = ctx$pix.size, depth = depth)
	obs = make_noisydat(true_expected, nsamp = n_obs, theta = theta)
	gr = true_expected$gr
	template = make_template_dat(gr)[, .(i, j, id, widthprod)]
	setkey(template, id)
	weight = template$widthprod / ctx$pix.size^2
	X = round(vapply(obs, function(d) d[template, on = 'id']$value, numeric(nrow(template))))
	X = matrix(X, nrow = nrow(template))

	prepped = prep_for_sim(kars[[1]], ctx$target_region, ctx$pix.size)
	bin = .tiles_to_bins(prepped$tiled.target, gr)
	Y = vapply(kars, function(gw) {
		s = simulate_walks(gw, prepped$tiled.target, prepped$widthdt,
			if.sum = TRUE, depth = depth / 2, gm.out = FALSE)$dat
		if (!is.null(bin)) {
			s = s[, .(i = pmin(bin[i], bin[j]), j = pmax(bin[i], bin[j]), value)][,
				.(value = sum(value)), by = .(i, j)]
		}
		s = s[, .(i, j, value)][template, on = c('i', 'j')]
		s[is.na(value), value := 0]
		s[order(id)]$value
	}, numeric(nrow(template)))
	Y = matrix(Y, nrow = nrow(template))
	ratio = colSums(X) / sum(Y[, 1])

	out = matrix(NA_real_, n_obs, length(kars))
	for (k in seq_along(kars)) {
		nz = Y[, k] > 0
		mu = outer(Y[nz, k], ratio)
		lp = matrix(dnbinom(X[nz, , drop = FALSE], mu = mu, size = theta, log = TRUE),
			nrow = sum(nz))
		out[, k] = -colSums(lp * weight[nz], na.rm = TRUE)
	}
	out
}

## Bin index in gr (the observed gMatrix bins) of every tile of a prep_for_sim() tiling, or NULL
## when the tiles already are the bins (no two tiles share coordinates). Tiles must match bins
## exactly: h1/h2 nodes with different boundaries would cut tiles that the gMatrix splits by copying
## values, so stop instead.
.tiles_to_bins <- function(tiled.target, gr) {
	if (nrow(tiled.target) == length(gr)) return(NULL)
	key = function(s, a, b) paste(as.character(s), a, b)
	bin = match(key(tiled.target$seqnames, tiled.target$start, tiled.target$end),
		key(GenomicRanges::seqnames(gr), GenomicRanges::start(gr), GenomicRanges::end(gr)))
	if (anyNA(bin)) {
		stop('tiles overlap without matching coordinates ',
			'(do h1/h2 nodes have different boundaries?)')
	}
	bin
}

## Long-read NLL of n_obs read sets drawn from kars[[1]] (the truth) under
## every candidate: reads restricted to those touching the event, words
## hashed, background smoothing over the shared vocabulary. n_obs x length(kars) matrix.
local_longread_nll_matrix <- function(kars, ctx, readL, n_obs = 100, depth = 10,
	background = 1e-10) {
	hash_words = digest::getVDigest(algo = 'xxhash64')
	tabs = lapply(kars, function(gw) {
		rt = .identifiability_event_reads(gw, readL, ctx$use.nodes)
		if (!nrow(rt)) return(numeric())
		rt = data.table(h = hash_words(rt$words, serialize = FALSE), n = rt$nums)[,
			.(n = sum(n)), by = h]
		setNames(rt$n, rt$h)
	})
	out = matrix(Inf, n_obs, length(kars))
	truth = tabs[[1]]
	if (!length(truth)) return(out)
	V = length(unique(unlist(lapply(tabs, names), use.names = FALSE)))
	context = ctx$target_width + 2 * readL
	n_reads = max(1L, as.integer(round(depth / (readL / context))))
	for (m in seq_len(n_obs)) {
		oc = table(sample(names(truth), size = n_reads, prob = truth, replace = TRUE))
		for (k in seq_along(tabs)) {
			tk = tabs[[k]]
			if (!length(tk)) next
			cnt = tk[names(oc)]
			cnt[is.na(cnt)] = 0
			out[m,
				k] = -sum(as.numeric(oc) * log((cnt + background) / (sum(tk) +
				background * V)))
		}
	}
	attr(out, 'n_reads') = n_reads
	out
}

## Per observation: the truth's (column 1) NLL rank, the number of candidates
## tied for the best NLL, and p_pick = P(MLE = truth) with ties broken
## uniformly (1/k if the truth ties k-way for best, else 0). With class (one
## label per column, e.g. haploid signatures), candidates of one class are
## first collapsed into one solution scored by its best member's NLL, so ranks,
## ties and p_pick count solutions (the truth's class first).
.local_pick_summary <- function(nll, tol = 1e-8, class = NULL) {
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

run_graph_local_identifiability <- function(graph,
	footprint = NULL,
	event = NULL,
	seed = NULL,
	n_neighbors = 99,
	n_walkers = 200,
	n_swaps = 3,
	n_obs = 100,
	modalities = c('hic', 'longread'),
	longread_lengths = c(1e5, 1e7),
	depth = 10,
	theta = 2,
	hic_binsperft = 300,
	footprint_buffer_fraction = 1/5,
	footprint_buffer_min = 1e4,
	edit_mode = 'fragment',
	longread_background = 1e-10,
	wholegenome = NULL,
	truth_graph_dir = NULL,
	mc.cores = 1) {
	modalities = match.arg(modalities, choices = c('hic', 'longread'), several.ok = TRUE)
	ctx = identifiability_context(graph = graph, footprint = footprint,
		wholegenome = wholegenome, hic_binsperft = hic_binsperft,
		footprint_buffer_fraction = footprint_buffer_fraction,
		footprint_buffer_min = footprint_buffer_min, edit_mode = edit_mode)
	label = if (!is.null(event$event_id)) as.character(event$event_id) else 'event'
	.identifiability_log(label, 'start: ', length(ctx$graph$nodes), ' nodes, target ',
		ctx$target_width, ' bp, pix ', ctx$pix.size)
	## Fixed truth: with truth_graph_dir (folder of phased graphs, <pair>.rds), draw the truth
	## on the event's phased graph exactly as sample_local_candidates() would (same seed, same
	## draw), map it onto this graph, and start the usual local sampling from it.
	tctx = NULL
	if (!is.null(truth_graph_dir)) {
		tg = readRDS(file.path(truth_graph_dir, paste0(event$pair, '.rds')))
		if (!is.null(tg$copy)) tg = tg$copy
		tctx = identifiability_context(graph = tg, footprint = footprint,
			wholegenome = wholegenome, hic_binsperft = hic_binsperft,
			footprint_buffer_fraction = footprint_buffer_fraction,
			footprint_buffer_min = footprint_buffer_min, edit_mode = edit_mode)
	}
	if (!is.null(seed)) set.seed(seed)
	truth = NULL
	if (!is.null(tctx)) {
		tw = gg.to.wiring(tctx$graph)$internal.edges
		tw[, right := if (.N > 1) sample(right) else right, by = n]
		truth = .map_truth_walks(traverse_graph_cpp(tw,
			gg.to.wiring(tctx$graph)$loose.ends),
			tctx$graph, ctx$graph)
	}
	cand = sample_local_candidates(ctx, n_neighbors = n_neighbors, n_walkers = n_walkers,
		n_swaps = n_swaps, mc.cores = mc.cores, truth = truth)
	.identifiability_log(label, length(cand$kars) - 1L, ' candidates besides the truth')

	nll = list()
	if ('hic' %in% modalities && length(cand$kars) > 1) {
		nll[['hic']] = local_hic_nll_matrix(cand$kars, ctx, n_obs = n_obs, depth = depth,
			theta = theta)
		.identifiability_log(label, 'hic scored')
	}
	if ('longread' %in% modalities && length(cand$kars) > 1) {
		for (readL in longread_lengths) {
			nll[[paste0('longread_', readL)]] = local_longread_nll_matrix(
				cand$kars, ctx, readL, n_obs = n_obs, depth = depth,
				background = longread_background)
			.identifiability_log(label, 'long reads ', readL, ' scored')
		}
	}

	picks = rbindlist(lapply(names(nll), function(a) {
		dt = .local_pick_summary(nll[[a]], class = cand$hap)
		dt[, `:=`(modality = sub('_.*', '', a),
			readL = if (a == 'hic') NA_real_ else as.numeric(sub('.*_', '', a)),
			n_reads = if (a == 'hic') NA_integer_ else attr(nll[[a]], 'n_reads'))]
		dt
	}), fill = TRUE)
	## Only one haploid karyotype (inside the footprint) is possible, so every
	## assay finds the truth: one row per assay with p_pick = 1.
	n_hap = uniqueN(cand$hap)
	unique_walk = n_hap == 1
	if (unique_walk) {
		picks = data.table(obs_id = NA_integer_, truth_rank = 1L, n_best = 1L, p_pick = 1,
			modality = c(if ('hic' %in% modalities) 'hic',
				if ('longread' %in% modalities) rep('longread',
					length(longread_lengths))),
			readL = c(if ('hic' %in% modalities) NA_real_,
				if ('longread' %in% modalities) longread_lengths),
			n_reads = NA_integer_)
	}
	meta = data.table(n_cand = length(cand$kars), n_hap = n_hap, unique_walk = unique_walk,
		event_size = ctx$event_size, target_width = ctx$target_width)
	if (!is.null(event)) meta = cbind(as.data.table(event), meta)
	if (nrow(picks)) picks = cbind(meta[rep(1L, nrow(picks))], picks)
	.identifiability_log(label, 'done')
	list(picks = picks, meta = meta, edit = cand$edit, swaps = cand$swaps, hap = cand$hap,
		nll = nll)
}
