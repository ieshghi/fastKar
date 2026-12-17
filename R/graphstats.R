#' @useDynLib fastKar, .registration = TRUE
#' @importFrom Rcpp sourceCpp
NULL

#goes from a ggraph to a "wiring", which gives all the internal edges of the graph (going from left
#side of a node to right side) along with the loose node ids and a reference data table with the new
#node ids (all copies of each node are de-duplicated)
## Output is identical to the reference (fastKar 0a5497e) implementation, which encoded each edge
## end as the string paste0(node, substr(side, 1, 1)), melted, and recovered left/right ends with
## grepl/substr. Here the ends are kept as integer node ids plus a side code:
##  * edge copies: external edges (graph edges, then left loose ends, then right loose ends, as in
##    the reference rbind) with cn > 0, each repeated cn times; subid = copy index;
##  * the melted long table lists every copy's n1 end, then every copy's n2 end;
##  * left (right) table = long rows whose side starts with 'l' ('r') and whose node is > 0,
##    stably sorted by node (as setkeyv did);
##  * loose.ends = subids of copies of type 'LOO', ascending (= unique() over the melted order).
gg.to.wiring = function(gg){
	if(!(('loose.cn.left' %in% colnames(gg$nodes$dt)) &
		('loose.cn.right' %in% colnames(gg$nodes$dt)))){
		gg = loosefix(gg)
	}
	nodesdt = gg$nodes$dt[,
		.(start, end, seqnames, snode.id, cn, loose.cn.left, loose.cn.right)]
	edgesdt = gg$edges$dt[, .(cn, n1, n2, n1.side, n2.side, type)]
	## same NA fill as the reference (data.table coercion rules included)
	nodesdt[is.na(loose.cn.right), loose.cn.right:=cn]
	nodesdt[is.na(loose.cn.left), loose.cn.left:=cn] #adjusting CN at chromosome ends
	lsel = which(nodesdt$loose.cn.left > 0)
	rsel = which(nodesdt$loose.cn.right > 0)
	nL = length(lsel)
	nR = length(rsel)
	## left loose ends: n1 = 0 (right side), n2 = node (left side)
	## right loose ends: n1 = node (right side), n2 = 0 (left side)
	ext.cn = c(edgesdt$cn, nodesdt$loose.cn.left[lsel], nodesdt$loose.cn.right[rsel])
	ext.n1 = c(edgesdt$n1, rep(0, nL), nodesdt$snode.id[rsel])
	ext.n2 = c(edgesdt$n2, nodesdt$snode.id[lsel], rep(0, nR))
	ext.s1 = c(substr(edgesdt$n1.side, 1, 1), rep('r', nL + nR))
	ext.s2 = c(substr(edgesdt$n2.side, 1, 1), rep('l', nL + nR))
	ext.loo = c(as.character(edgesdt$type), rep("LOO", nL + nR)) == "LOO"
	keep = which(ext.cn > 0)
	copies = keep[rep(seq_along(keep), ext.cn[keep])] #separate all copies of all edges
	ncp = length(copies)
	node.long = suppressWarnings(c(as.integer(ext.n1[copies]), as.integer(ext.n2[copies])))
	side.long = c(ext.s1[copies], ext.s2[copies])
	subid.long = c(seq_len(ncp), seq_len(ncp))
	lrows = which(side.long == 'l' & node.long > 0)
	rrows = which(side.long == 'r' & node.long > 0)
	lrows = lrows[order(node.long[lrows], method = 'radix')]
	rrows = rrows[order(node.long[rrows], method = 'radix')]
	# each copy of each node has two edges coming out of it, one on the left one on the right.
	# Each of those edges has a unique edge id which we call "subid"
	internal.edges = data.table(n = node.long[lrows], left = subid.long[lrows],
		right = subid.long[rrows])
	setattr(internal.edges, 'sorted', 'n')
	#each unique mapping of right-edged to left-edges (reorderings of the third column)
	#corresponds to a unique walk decomposition of the graph
	internal.edges[, cn:=.N, by=n]
	# where are the loose edges?
	loose.subids = which(ext.loo[copies])
	internal.edges[, id:=.I]
	return(list(internal.edges = internal.edges, loose.ends = loose.subids, gg=gg))
}

#sample gWalks from graph gg, take N samples and return all unique permutations among them
#' @import pbmcapply
#' @import digest
sample.gwalks = function(gg, N=1, mc.cores=1, chunksize = 1e3, return.gw=T, remove.dups=T,
	verbose=T, onlyhash=F, keep.circular=T, frozen.nodes = NULL){
	wiring = gg.to.wiring(gg)
	internal.edges = wiring$internal.edges
	loose.ends = wiring$loose.ends

	hash_fn  =  hash_karyotype_cpp

	if(verbose){
		message('Sampling permutations')
	}
	n_groups   <- split(seq_len(nrow(internal.edges)), internal.edges$n)
	n_vals = as.integer(names(n_groups))
	right_vec0 <- internal.edges$right
	shuffle_edges <- function(edges) {
		out <- right_vec0
		for (i in 1:length(n_groups)){
			g = n_groups[[i]]
			if (length(g) > 1 & !(n_vals[i] %in% frozen.nodes)) out[g] <- sample(out[g])
		}
		out
	}
	shuffle_chunk <- function(K, edges) {
		replicate(K, shuffle_edges(edges), simplify = FALSE)
	}
	chunks <- N %/% chunksize
	if (chunks > 1){
		# full chunks plus a last partial one, so exactly N permutations are drawn
		# (multiples of chunksize are unchanged)
		sizes = c(rep(chunksize, chunks), if (N %% chunksize) N %% chunksize)
		if(verbose){
			perms <- do.call('c',
				pbmclapply(sizes, function(K) shuffle_chunk(K, internal.edges),
					mc.cores = mc.cores))
		}else{
			perms <- do.call('c',
				mclapply(sizes, function(K) shuffle_chunk(K, internal.edges),
					mc.cores = mc.cores))
		}
	}else{
		if(verbose){
			perms <- pbmclapply(seq_len(N), function(i) shuffle_edges(internal.edges),
				mc.cores = mc.cores)
		}else{
			perms <- mclapply(seq_len(N), function(i) shuffle_edges(internal.edges),
				mc.cores = mc.cores)
		}
	}

	if(verbose & remove.dups){
		message('Only keeping unique permutations')
	}
	hashes = unlist(mclapply(perms, digest, mc.cores=mc.cores))
	dt = data.table(hash=hashes, idx=1:N)[, id:=1:.N, by=hash]
	if(remove.dups){uniqueperms = perms[dt[id==1]$idx]}else{uniqueperms = perms}
	permchunks = split(uniqueperms, ceiling(seq_along(uniqueperms)/chunksize))

	if(verbose){
		message('Generating walks')
	}
	makewalk_chunk <- function(permchunk) {
		ws = traverse_graph_v2_batch_cpp(internal.edges, permchunk, loose.ends)
		if (return.gw){
			ws = lapply(ws,
				function(w){gW(graph=gg, snode.id=w$snode.id, circular=w$circular)})
		}
		if (onlyhash){
			return(lapply(ws, function(w){hash_fn(w$snode.id, w$circular)}))
		} else{
			return(ws)
		}
	}
	if(verbose){
		walks.out <- do.call('c',
			pbmclapply(permchunks, makewalk_chunk, mc.cores = mc.cores))
	}else{
		walks.out <- do.call('c', mclapply(permchunks, makewalk_chunk, mc.cores = mc.cores))
	}
	if (onlyhash){
		hash.dt = data.table(hash=unlist(walks.out))[, idx:=.I][, id:=1:.N, by=hash]
		if (remove.dups){return(unique(hash.dt$hash))}else{return(hash.dt)}
	}else{if (remove.dups){
		if (return.gw){
			hashes = do.call('c',
				mclapply(walks.out, function(w){w$hash}, mc.cores=mc.cores))}
		else{
			hashes = do.call('c',
				mclapply(walks.out, function(w){hash_fn(w$snode.id, w$circular)},
					mc.cores=mc.cores))}
		hash.dt = data.table(hash=hashes)[, idx:=.I][, id:=1:.N, by=hash]
		walks.out = walks.out[hash.dt[id==1]$idx]
	}
		if (!keep.circular){
			keep = unlist(lapply(walks.out, function(w){sum(w$circular)==0}))
			walks.out = walks.out[keep]
		}
		return(walks.out)
	}
}

## Integer view of a wiring table (internal.edges) for the samplers below. Only `right` changes
## between karyotypes, so the samplers carry a `right` vector instead of copying the table, and
## look up the rows of a node through `rows` (rows of each distinct n, in row order: exactly what
## the reference selected with edges[n == x]).
.wiring_state = function(edges, loose.ends) {
	n = edges$n
	un = unique(n)
	list(n = n, cn = edges$cn, right = edges$right, un = un,
		rows = unname(split(seq_along(n), factor(match(n, un), levels = seq_along(un)))),
		n_int = as.integer(n), left_int = as.integer(edges$left),
		id_int = as.integer(edges$id),
		loose = as.numeric(loose.ends))
}
.wiring_rows = function(st, node) st$rows[[match(node, st$un)]]
## traverse_graph_cpp(edges with this right column, loose.ends)
.wiring_traverse = function(st, right) traverse_graph_fast_cpp(st$n_int, st$left_int,
	as.integer(right), st$id_int, st$loose)
## the reference permute.node swap: same sample() call, same assignment
.wiring_swap = function(right, rows) {
	edges.to.permute = right[rows]
	inds = sample(seq_along(edges.to.permute), 2)
	edges.to.permute[c(inds[1], inds[2])] <- edges.to.permute[c(inds[2], inds[1])]
	right[rows] = edges.to.permute
	right
}
## the reference initial shuffle (in place on `edges`), kept verbatim for its RNG stream
.wiring_shuffle = function(edges) {
	new_right = edges[, if (.N > 1) sample(right, .N) else right, by = n]$V1
	return(edges[, right:=new_right])
}
## internal.edges of a wiring: the wiring's own table when it was computed here (the reference
## shuffles that in place), a copy when the caller passed one in, so the caller's object is kept.
.wiring_edges = function(wiring, supplied) {
	if (supplied) data.table::copy(wiring$internal.edges) else wiring$internal.edges
}

#samples karyotype space using markov chains always starting at the same walk, initialized randomly.
## wiring: optional precomputed gg.to.wiring(gg) (not modified). Same RNG draws and outputs as the
## reference: the by-group shuffle of `right` (unless starter_edges), then per step
## sample.int(#pivots, 1) and sample(seq_along(rows), 2).
local.sampling = function(gg, nsteps, nwalk, frozen.nodes=NULL, onlyhash=F, starter_edges=NULL,
	return.edges=F, return.gw=F, wiring=NULL){
	supplied = !is.null(wiring)
	if (!supplied) wiring = gg.to.wiring(gg)
	if (is.null(starter_edges)){
		internal.edges = .wiring_shuffle(.wiring_edges(wiring, supplied))
	} else {
		internal.edges = starter_edges
	}
	loose.ends = wiring$loose.ends
	st = .wiring_state(internal.edges, loose.ends)
	## n and cn never change between steps, so the pivots (and their rows) are fixed
	pivots = setdiff(st$n[which(st$cn > 1)], frozen.nodes)
	pivot.rows = lapply(pivots, function(p) .wiring_rows(st, p))
	permute.node = function(right) {
		if (length(pivots)==0){return(right)}
		#sample(x,1) on a single integer x would draw from 1:x
		k = sample.int(length(pivots), 1)
		.wiring_swap(right, pivot.rows[[k]])
	}
	## the reference's first step evaluates edges[n == pivot] on internal.edges itself, which
	## makes data.table add an auto-index when the table is not keyed by n; repeat it so
	## starter_edges comes back with the same attributes
	if (nwalk >= 1 && nsteps >= 2 && length(pivots) > 0)
		invisible(internal.edges[n == pivots[1L]])
	gw0 = .wiring_traverse(st, st$right)
	if (return.gw){
		gw0 = gW(graph=gg, snode.id=gw0$snode.id, circular=gw0$circular)
	}else{
		gw0$hash = hash_karyotype_cpp(gw0$snode.id, gw0$circular)
	}
	#initialize nwalk walkers at the same point
	walkhist = lapply(1:nwalk, function(i){list(gw0)})
	hashhist = lapply(1:nwalk, function(i){gw0$hash}) #initialize hashes
	for (i in seq_len(nwalk)){
		steps = seq_len(nsteps-1)
		if (!length(steps)) next
		right = st$right
		wl = c(walkhist[[i]], vector('list', length(steps)))
		hl = c(hashhist[[i]], character(length(steps)))
		for (j in steps){
			right = permute.node(right)
			newwalk = .wiring_traverse(st, right)
			if (return.gw){
				newwalk = gW(graph=gg, snode.id=newwalk$snode.id,
					circular=newwalk$circular)
				newhash = newwalk$hash
			}
			else{
				newhash = hash_karyotype_cpp(newwalk$snode.id, newwalk$circular)
				newwalk$hash = newhash
			}
			wl[[j+1]] = newwalk
			hl[j+1] = newhash
		}
		walkhist[[i]] = wl
		hashhist[[i]] = hl
	}
	if (return.edges){
		hashhist = list(hashes=hashhist, starter_edges = internal.edges)
		walkhist = list(walks=walkhist, starter_edges = internal.edges)
	}
	if (onlyhash){
		return(hashhist)
	} else{
		return(walkhist)
	}
}

sort_snodes = function(nodelist, circ=NULL) {
	# Fast C++ canonicalization using the same Booth-rotation implementation
	# and lexicographic ordering as hash_karyotype_cpp().
	if (is.null(circ)) {
		return(sort_snodes_cpp(nodelist, rep(FALSE, length(nodelist))))
	}
	return(sort_snodes_cpp(nodelist, circ))
}

## Long-read words of a walk set: one row per distinct word (node ids of the reads' overlapped
## nodes joined by '|', both orientations, nodes narrower than minsize or outside use.nodes
## dropped) with nums = number of read start positions giving it, summed over walks.
## Identical (words, nums and row order) to the reference foverlaps implementation; the sweep is
## in reads_fromwalk_cpp (src/graphstats_reads.cpp).
reads_fromwalk = function(walk, readL, minsize=0, use.nodes=NULL){
	gr = walk$graph$gr[, c('node.id')]
	tinynodes = gr[width(gr) < minsize]$node.id
	if (!is.null(use.nodes)){
		tinynodes = c(tinynodes, gr$node.id[!(gr$node.id %in% use.nodes)])
	}
	sn = walk$snode.id
	lens = lengths(sn)
	circ = as.logical(walk$circular)
	if (!(is.numeric(readL) && length(readL) == 1 && is.finite(readL) && readL >= 1 &&
		readL == round(readL)) ||
		!length(sn) || any(lens == 0) || length(circ) != length(sn) || anyNA(circ)){
		return(.reads_fromwalk_ref(walk, readL, minsize=minsize, use.nodes=use.nodes))
	}
	x = unlist(sn, use.names = FALSE)
	ax = abs(x)
	## tokens per walk, so each walk's ids print as as.character() prints that walk's vector
	fwd = unlist(lapply(sn, function(v) as.character(v)), use.names = FALSE)
	rtok = unlist(lapply(sn, function(v) as.character(-v)), use.names = FALSE)
	res = reads_fromwalk_cpp(width(gr)[ax], as.integer(lens), circ, as.numeric(readL), fwd,
		rtok, !(ax %in% tinynodes))
	data.table(words = res$words, nums = res$nums)
}

## Reference (fastKar 0a5497e) implementation, kept verbatim as the fallback of reads_fromwalk()
## for read lengths that are not integer-valued (where foverlaps' end adjustment on doubles could
## matter) and for degenerate walks.
.reads_fromwalk_ref = function(walk, readL, minsize=0, use.nodes=NULL){
	gr = walk$graph$gr[, c('node.id')]
	tinynodes = gr[width(gr) < minsize]$node.id
	if (!is.null(use.nodes)){
		tinynodes = c(tinynodes, gr$node.id[!(gr$node.id %in% use.nodes)])
	}
	reads = do.call('rbind', lapply(1:length(walk$snode.id), function(i){
		snodes = walk$snode.id[[i]]
		widths = width(gr[abs(snodes)])
		grdt = data.table(snode.id=snodes)
		grdt[, end:=cumsum(widths)]
		grdt[, start:=end-widths+1]
		total_length = max(grdt$end)
		if (walk$circular[i]) {
			effective_readL = min(readL, total_length)
			domain_lo = 1
			domain_hi = total_length
			grdt[, wrap := 0]
			add.gr = copy(grdt)[,
				`:=`(start = start + total_length, end   = end   + total_length,
					wrap  = 1)]
			max_read_end = total_length + effective_readL - 1
			add.gr = add.gr[start <= max_read_end]
			add.gr[end > max_read_end, end := max_read_end]
			grdt <- rbindlist(list(grdt, add.gr), use.names = TRUE)
		} else {
			effective_readL = readL
			domain_lo = min(grdt$start) - effective_readL + 1
			domain_hi = max(grdt$end)
			grdt[, wrap := 0]
		}
		setorder(grdt, start, end)
		grdt[, node_order := .I]
		cuts = sort(unique(c(domain_lo, domain_hi + 1, grdt$start -effective_readL + 1,
			grdt$end + 1)))
		cuts = cuts[cuts >= domain_lo & cuts <= domain_hi + 1]
		# Each row represents an interval of starts with an identical overlap word.
		bins = data.table(read_start = head(cuts, -1), next_start = tail(cuts, -1))
		bins = bins[read_start < next_start]
		bins[,
			`:=`(bin_id = .I, start_max = next_start - 1,
				multiplicity = next_start - read_start,
				read_end = read_start + effective_readL - 1)]
		# Find all nodes overlapped by the representative read from each bin.
		nodes = grdt[, .(start, end, snode.id, node_order)]
		setkey(nodes, start, end)
		hits = foverlaps(x = bins, y = nodes, by.x = c("read_start", "read_end"),
			by.y = c("start", "end"), type = "any", nomatch = 0L)
		setorder(hits, bin_id, node_order)
		reads_by_bin = hits[, .(read = list(snode.id), multiplicity = first(multiplicity)),
			by = bin_id]
		rev_reads_by_bin = reads_by_bin[,
			.(bin_id, read=lapply(reads_by_bin$read, function(x){-rev(x)}),
				multiplicity)]
		all_reads = rbind(reads_by_bin, rev_reads_by_bin)[, row:=.I]
		readnames = unlist(lapply(all_reads$read, function(x){
			x = x[!(abs(x) %in% tinynodes)]
			paste0(as.character(x), collapse='|')
		}))
		all_reads$words = readnames
		out = all_reads[, .(nums = sum(multiplicity)), by = words]
		setorder(out, -nums, words)
		out
	}))
	reads[, nums:=sum(nums), by=words]
	return(unique(reads))
}

hic_kl = function(walk_x, walk_y, target_region=NULL, graph=NULL, pix.size=1e6, depth = 1, theta=2,
	mask=NULL) {
	if (is.null(walk_x$graph)){
		if(is.null(graph)){
			stop('Must provide either a gWalk object or a graph as input to function')
		}
		walk_x$graph = graph
		walk_y$graph = graph
	}else{
		graph = walk_x$graph
	}
	if (is.null(target_region)){target_region=graph$footprint}
	hic_x = forward_simulate(walk_x, target_region = target_region, pix.size=pix.size,
		depth=depth)
	hic_y = forward_simulate(walk_y, target_region = target_region, pix.size=pix.size,
		depth=depth)
	kl = .hic_kl_maps(hic_x, hic_y, theta=theta, pix.size=pix.size, mask=mask)
	#kl = kl_nb(hic_x$value,hic_y$value,r=theta)
	return(kl)
}
## the comparison step of hic_kl, on already simulated maps
.hic_kl_maps = function(hic_x, hic_y, theta=2, pix.size, mask=NULL){
	compmaps(hic_x, hic_y, theta=theta, return_kl=T, area0=pix.size^2, ifsum=T, mask=mask)
}

## Cut sorted walks into fragments of nonzero-penalty nodes that stay inside a
## region. left.in/right.in (indexed by node id) say whether each node's left
## and right end lies in the region. Consecutive kept nodes share a fragment
## only if no dropped node lies between them and the walk leaves the first and
## enters the second through in-region ends. For a circular walk, the last
## fragment continues into the first when the wrap-around step qualifies.
split_walk_fragments = function(nodelist, circ, penalty, left.in, right.in){
	exit.in = function(s) ifelse(s > 0, right.in[abs(s)], left.in[abs(s)])
	entry.in = function(s) ifelse(s > 0, left.in[abs(s)], right.in[abs(s)])
	## pieces of each walk are collected per walk and concatenated once at the end (the
	## reference grew `out = c(out, pieces)` inside the loop, quadratic in the number of walks)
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

## node.widths: optional per-node weights (named by node.id) replacing node widths;
## nodes not named get weight 0.
## split.ends: optional list(left = , right = ) of logicals named by node.id,
## whether each node's left/right end lies in the comparison region. When given,
## walks are compared as fragments inside that region (see split_walk_fragments)
## rather than as whole walks. Both NULL reproduces the original behaviour.
edit_dist_cpp = function(gwx, gwy, graph=NULL, return_all = F, constpenalty=F, use.nodes=NULL,
	node.widths=NULL, split.ends=NULL){
	if (is.null(graph)){
		graph = gwx$graph
		if (is.null(graph)){
			stop('Must provide a graph object or have a graph as an element of gwx')
		}
	}
	penalty = .edit_penalty(graph, constpenalty=constpenalty, use.nodes=use.nodes,
		node.widths=node.widths)
	sx = sort_snodes(gwx$snode.id, gwx$circular)
	sy = sort_snodes(gwy$snode.id, gwy$circular)
	.edit_pair(.edit_pieces(sx, penalty, split.ends), .edit_pieces(sy, penalty, split.ends),
		penalty, return_all)
}

## edit_dist_cpp in three steps, so callers comparing many walks can sort each walk
## once. Same code as the reference body, split at the walk-independent / per-walk boundaries.
.edit_penalty = function(graph, constpenalty=F, use.nodes=NULL, node.widths=NULL){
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
	if (constpenalty){
		penalty[abs(ids)] = -1
	}else{
		penalty[abs(ids)] = -widthvec
	}
	penalty
}
## sorted walks (sort_snodes output) -> the pieces that are aligned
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

# does something similar to walks() but only returns linear walks on a given graph by sampling and
# keeping only unique walks. Doesn't return linear walks that exist on no possible decomposition,
# unlike walks()
get_unique_walks = function(gg, N=1, mode = c('all', 'lin', 'circular'), frozen.nodes = NULL,
	mc.cores=1){
	walksets = sample.gwalks(gg, N, mc.cores=mc.cores, frozen.nodes = frozen.nodes, verbose=F,
		return.gw=F)
	snodeslist = unlist(lapply(walksets, '[[', 'snode.id'), recursive=F)
	circlist = unname(unlist(lapply(walksets, '[[', 'circular')))
	if (mode=='lin'){
		keep = circlist==F
	}else if(mode=='circular'){
		keep = circlist==T
	}else{
		keep = rep(T, length(circlist))
	}
	snodeslist = snodeslist[keep]
	circlist = circlist[keep]
	if (length(snodeslist)){
		hashvec = unlist(mclapply(1:length(circlist),
			function(x){hash_karyotype_cpp(snodeslist[x], circlist[x])},
			mc.cores=mc.cores))
		unq = which(!duplicated(hashvec))
		all_walks = gW(graph=gg, snode.id=snodeslist[unq], circular=circlist[unq])
		return(all_walks)
	}else{
		return(gW())
	}
}


library(data.table)



## `gr` with the chromosome lengths of graph `gg`, so that padding it (gr + x, then streduce) stops
## at the chromosome ends. parse.gr() takes them from DEFAULT_GENOME / DEFAULT_BSGENOME, and without
## either it ends each chromosome at gr's own last base, which cuts any padding on the right.
## Chromosomes the graph has no length for get its last node end; chromosomes not in the graph are
## left as they are.
graph_seqlengths = function(gr, gg){
	ngr = gg$nodes$gr
	sl = GenomeInfoDb::seqlengths(ngr)
	nend = tapply(end(ngr), as.character(seqnames(ngr)), max)
	sl[is.na(sl)] = nend[names(sl)[is.na(sl)]]
	lv = intersect(GenomeInfoDb::seqlevels(gr), names(sl)[!is.na(sl)])
	s = GenomeInfoDb::seqlengths(gr)
	s[lv] = sl[lv]
	GenomeInfoDb::seqlengths(gr) = s
	gr
}
