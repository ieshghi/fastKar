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
.map_truth_walks = function(walks, from, to) {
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

## Re-pair `right` in w (gg.to.wiring()$internal.edges) so that the wiring gives `walks`. Each step
## a -> b takes a free edge copy joining a's exit end to b's entry end; a linear walk starts and
## ends on free loose-end copies. Errors if the walks don't fit the graph's edges or copy numbers.
.walks_to_wiring = function(walks, w) {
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
