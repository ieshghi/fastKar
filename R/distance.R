# distance.R: comparing two karyotypes inside a region
#
# The region is a set of genomic intervals: for Fig. 4, an event and its surroundings, which is all
# the simulated assays observe. How pieces are connected outside it must not count as a difference.
# Two questions are asked about a pair of karyotypes:
#   - are they the same inside the region? region_signature() (equal hashes);
#   - if not, how far apart are they?      edit_dist_cpp() (bp).
# Both first turn a karyotype into the same pieces, region_pieces():
#   1. canonicalize every walk (sort_snodes()): fixed orientation, and circles rotated to a fixed
#      start (Booth's algorithm), so one walk is always written the same way;
#   2. cut the walks wherever they leave the region (split_walk_fragments()).
# The edit distance is the bp to delete and insert to turn the pieces of one karyotype into those of
# the other:
#   3. align every piece of one with every piece of the other, in both orientations
#      (compute_cost_matrix_cpp()); a node costs its bp inside the region;
#   4. pair the pieces up so that the total is lowest.
#
# Do not use distance 0 to decide that two karyotypes are the same: the distance ignores which
# pieces are circular, the signature does not.
#
# KNOWN LIMITATION: distances involving circles can be too large, never too small. A circle is
# aligned from its canonical start, which depends only on its own nodes. Identical circles start at
# the same node (distance 0), but similar ones may not: with node ids A = 1, B = 2, C = 3, circle
# A-C-B is read as C-A-B and circle A-B as B-A, so losing C (10 kb) costs C plus twice the smaller
# of A and B. The exact distance is the minimum over all rotations of one circle; it is not
# computed because it multiplies the cost by the number of nodes. This concerns only circles that
# lie wholly inside the region (others are cut into linear pieces).

## What the functions below need to know about the region, as vectors indexed by node id:
##   weight             bp of the node inside the region (0 if it is outside)
##   left.in, right.in  is the node's left / right end inside the region?
## region = NULL: the whole graph, i.e. full node widths and nothing to cut.
region_nodes = function(graph, region = NULL){
	nodes = graph$nodes$gr
	id = nodes$node.id
	weight = numeric(max(id))
	left.in = right.in = logical(max(id))
	if (is.null(region)){
		weight[id] = width(nodes)
		left.in[id] = right.in[id] = TRUE
		return(list(weight = weight, left.in = left.in, right.in = right.in))
	}
	overlaps = gr.findoverlaps(nodes, region)
	inside = tapply(as.numeric(width(overlaps)), id[overlaps$query.id], sum)
	weight[as.integer(names(inside))] = inside
	left.in[id] = gr.start(nodes, ignore.strand = TRUE) %^% region
	right.in[id] = gr.end(nodes, ignore.strand = TRUE) %^% region
	list(weight = weight, left.in = left.in, right.in = right.in)
}

## Canonical form of each walk (step 1 above), as list(nodelist, circ). Uses the same C++ code as
## hash_karyotype_cpp().
sort_snodes = function(nodelist, circ=NULL) {
	if (is.null(circ)) circ = rep(FALSE, length(nodelist))
	sort_snodes_cpp(nodelist, circ)
}

## Cut canonical walks into the fragments that lie inside the region (step 2 above); region is the
## result of region_nodes(). Two nodes that follow each other in a walk stay in one fragment only
## if the walk leaves the first and enters the second through ends inside the region. So a walk
## that runs out of the far end of a partly covered node is cut there, even if its next node is
## back inside. A circle that is cut somewhere becomes linear fragments, and the piece spanning its
## arbitrary start is rejoined. A circle that is never cut stays a circle.
## Returns list(nodelist, circ), one entry per fragment.
split_walk_fragments = function(nodelist, circ, region){
	# signed node ids: a walk crosses node 5 left to right, and node -5 right to left
	left.in = region$left.in
	right.in = region$right.in
	exit.in = function(node) ifelse(node > 0, right.in[abs(node)], left.in[abs(node)])
	entry.in = function(node) ifelse(node > 0, left.in[abs(node)], right.in[abs(node)])
	fragments = vector('list', length(nodelist))
	uncut_circle = vector('list', length(nodelist))
	for (k in seq_along(nodelist)){
		walk = nodelist[[k]]
		inside = which(region$weight[abs(walk)] > 0)
		n = length(inside)
		if (!n) next
		nodes = walk[inside]
		# is each node joined to the next one inside the region?
		joined = diff(inside) == 1 & exit.in(nodes[-n]) & entry.in(nodes[-1])
		pieces = unname(split(nodes, cumsum(c(TRUE, !joined))))
		# does the circle's closing step, from its last node to its first, stay inside too?
		closes = isTRUE(circ[k]) && inside[1] == 1 && inside[n] == length(walk) &&
			exit.in(nodes[n]) && entry.in(nodes[1])
		n_pieces = length(pieces)
		if (closes && n_pieces > 1){
			pieces[[1]] = c(pieces[[n_pieces]], pieces[[1]])
			pieces = pieces[-n_pieces]
		}
		fragments[[k]] = pieces
		uncut_circle[[k]] = rep(closes && n_pieces == 1, length(pieces))
	}
	list(nodelist = as.list(unlist(fragments, recursive = FALSE)),
		circ = as.logical(unlist(uncut_circle)))
}

## A karyotype (anything with $snode.id and $circular) as its canonical pieces inside the region
region_pieces = function(walks, region){
	canonical = sort_snodes(walks$snode.id, walks$circular)
	split_walk_fragments(canonical$nodelist, canonical$circ, region)
}

## Hash of a karyotype's pieces inside the region: equal for two karyotypes exactly when they are
## the same there, whatever the order, orientation or (for circles) starting node of the pieces. A
## circle and a linear piece with the same nodes differ. With locus (haploid_locus()), node ids are
## first replaced by loci, so karyotypes differing only in h1/h2 labels get the same signature.
region_signature = function(walks, region, locus = NULL){
	pieces = region_pieces(walks, region)
	nodelist = pieces$nodelist
	if (!is.null(locus)){
		nodelist = lapply(nodelist, function(nodes) sign(nodes) * locus[abs(nodes)])
	}
	hash_karyotype_cpp(lapply(nodelist, as.integer), pieces$circ)
}

## Haploid locus of each node id (indexed by node id): nodes with the same coordinates (the h1/h2
## copies of a locus on allelic graphs) share a locus. On other graphs every node is its own locus.
haploid_locus = function(graph){
	nodes = graph$nodes$dt
	coordinates = paste(nodes$seqnames, nodes$start, nodes$end)
	locus = integer(max(nodes$node.id))
	locus[nodes$node.id] = match(coordinates, unique(coordinates))
	locus
}

## Edit distance (bp) between two karyotypes (anything with $snode.id and $circular).
## region: result of region_nodes(); NULL = whole walks at full node widths, for which the graph is
## needed (graph, or gwx$graph).
## return_all: list(pairing, cost of each pair) instead of the total.
edit_dist_cpp = function(gwx, gwy, graph=NULL, return_all = F, region=NULL){
	if (is.null(region)){
		if (is.null(graph)) graph = gwx$graph
		if (is.null(graph)) stop('give a graph, a region, or a gwx that has a graph')
		region = region_nodes(graph)
	}
	pieces_x = region_pieces(gwx, region)$nodelist
	pieces_y = region_pieces(gwy, region)$nodelist
	# pad the shorter list with empty pieces: a piece without a partner costs its full length
	n = max(length(pieces_x), length(pieces_y))
	if (n == 0) return(if (return_all) list(integer(0), numeric(0)) else 0)
	pieces_x = c(pieces_x, rep(list(integer(0)), n - length(pieces_x)))
	pieces_y = c(pieces_y, rep(list(integer(0)), n - length(pieces_y)))
	cost = compute_cost_matrix_cpp(pieces_x, pieces_y, -region$weight)
	pairing = clue::solve_LSAP(pmax(cost, 0), maximum=F)
	pair_cost = cost[cbind(seq_along(pairing), pairing)]
	if (return_all) list(pairing, pair_cost) else sum(pair_cost)
}
