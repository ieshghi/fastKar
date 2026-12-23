# shared_truth.R: one truth karyotype used on several versions of the same graph
#
# Used to ask how much phasing helps identifiability (run_graph_local_identifiability(
# truth_graph_dir = )). The same tumour has a phased graph (separate nodes for the two parental
# copies) and partly phased or unphased versions. If each version drew its own truth, a difference
# in P(correct) could come from the truth and not from the phasing. So the truth is drawn once, on
# the phased graph, and re-created on the version being analysed:
#   1. draw a random karyotype of the phased graph;
#   2. translate its walks to the other graph's nodes, by coordinates (.map_truth_walks());
#   3. wire the other graph so that it gives exactly those walks (.walks_to_wiring()).

## A random karyotype of phased_graph, as walks on graph (steps 1 and 2)
draw_shared_truth = function(phased_graph, graph){
	truth = local.sampling(phased_graph, nsteps = 1, nwalk = 1)[[1]][[1]]
	.map_truth_walks(truth, phased_graph, graph)
}

## Walks on the graph `from` -> the same walks on the graph `to`, matching nodes by coordinates. A
## node of `to` with allele major / minor takes the `from` node with the same coordinates and
## allele; an unphased (or allele-less) node takes both alleles.
.map_truth_walks = function(walks, from, to){
	coordinates = function(nodes) paste(nodes$seqnames, nodes$start, nodes$end)
	from_nodes = from$nodes$dt
	to_nodes = to$nodes$dt
	from_locus = coordinates(from_nodes)
	to_locus = coordinates(to_nodes)
	to_allele = rep('unphased', nrow(to_nodes))
	if ('allele' %in% names(to_nodes)) to_allele = as.character(to_nodes$allele)

	# nodes are matched by coordinates, plus the allele where `to` is phased
	phased = to_allele != 'unphased'
	to_key = ifelse(phased, paste(to_locus, to_allele), to_locus)
	from_key = ifelse(from_locus %in% to_locus[phased],
		paste(from_locus, from_nodes$allele), from_locus)
	new_id = integer(max(from_nodes$node.id))
	new_id[from_nodes$node.id] = to_nodes$node.id[match(from_key, to_key)]
	if (anyNA(new_id[from_nodes$node.id]))
		stop('phased truth has nodes missing from this graph')
	list(snode.id = lapply(walks$snode.id, function(nodes) sign(nodes) * new_id[abs(nodes)]),
		circular = walks$circular)
}

## Re-pair the wiring so that it gives `walks`. wiring is gg.to.wiring()$internal.edges: one row per
## copy of a node n, with the ids of the edge copies at its left and right ends. The walks say which
## edges each node copy joins, so:
##   1. list the free copies of every edge, by the two node ends it joins;
##   2. follow each walk, taking one free copy for every step (and a loose-end copy at both ends of
##      a linear walk), and note the edge copies on the left and right of each node visited;
##   3. write these pairs of left and right copies into the wiring.
## Node ends are written '5l' / '5r' (left / right end of node 5). Errors if the walks don't fit the
## graph's edges or copy numbers.
.walks_to_wiring = function(walks, wiring){
	# 1. an edge copy that appears at one node end only is a loose end
	edge_ends = rbind(wiring[, .(edge = left, end = paste0(n, 'l'))],
		wiring[, .(edge = right, end = paste0(n, 'r'))])
	edge_ends = edge_ends[, .(joins = paste(sort(end), collapse = '|')), by = edge]
	free = split(edge_ends$edge, edge_ends$joins)
	take_copy = function(...){
		joins = paste(sort(c(...)), collapse = '|')
		copies = free[[joins]]
		if (!length(copies)) stop('fixed truth needs an edge copy the graph lacks: ', joins)
		free[[joins]] <<- copies[-1]
		copies[1]
	}
	exit_end = function(node) paste0(abs(node), ifelse(node > 0, 'r', 'l'))
	entry_end = function(node) paste0(abs(node), ifelse(node > 0, 'l', 'r'))

	# 2. one row per node visited
	follow_walk = function(nodes, circular){
		n_nodes = length(nodes)
		steps = vapply(seq_len(n_nodes - 1), function(i){
			take_copy(exit_end(nodes[i]), entry_end(nodes[i + 1]))
		}, integer(1))
		if (circular){
			closing = take_copy(exit_end(nodes[n_nodes]), entry_end(nodes[1]))
			edge_in = c(closing, steps)
			edge_out = c(steps, closing)
		} else {
			edge_in = c(take_copy(entry_end(nodes[1])), steps)
			edge_out = c(steps, take_copy(exit_end(nodes[n_nodes])))
		}
		data.table(n = abs(nodes), left = ifelse(nodes > 0, edge_in, edge_out),
			right = ifelse(nodes > 0, edge_out, edge_in))
	}
	visits = rbindlist(Map(follow_walk, walks$snode.id, walks$circular))

	# 3. rows are matched by node and left edge copy; a copy joining two left ends of one node
	# appears twice there, so equal rows are numbered
	wiring = data.table::copy(wiring)
	visits[, repeat_id := rowid(n, left)]
	wiring[, repeat_id := rowid(n, left)]
	wiring[, right := NA_integer_][visits, right := i.right, on = .(n, left, repeat_id)]
	if (nrow(visits) != nrow(wiring) || anyNA(wiring$right))
		stop('fixed truth does not match graph copy numbers')
	wiring[, repeat_id := NULL][]
}
