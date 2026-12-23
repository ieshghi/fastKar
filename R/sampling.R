#' @useDynLib fastKar, .registration = TRUE
#' @importFrom Rcpp sourceCpp
NULL

library(data.table)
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

# does something similar to walks() but only returns linear walks on a given graph by sampling and
# keeping only unique walks. Doesn't return linear walks that exist on no possible decomposition,
# unlike walks()
get_unique_walks = function(gg, N=1, mode = c('all', 'lin', 'circular'), frozen.nodes = NULL,
	mc.cores=1){
	mode = match.arg(mode)  # 'all' if not given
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
