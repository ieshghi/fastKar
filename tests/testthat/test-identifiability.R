## run_graph_local_identifiability() from graph to P(MLE = truth), on a graph where the answer is
## known in the limits.

# O1-A-X-Y-B-O2: tandem duplication of A..B, one copy without Y and one without X. 4 karyotypes.
duplication_graph = function(){
	nodes = GenomicRanges::GRanges('1', IRanges::IRanges(1 + 1e5 * (0:5), width = 1e5))
	nodes$cn = c(1, 2, 1, 1, 2, 1)
	edges = data.table(n1 = c(1, 2, 2, 3, 4, 5, 5), n1.side = 'right',
		n2 = c(2, 3, 4, 5, 5, 6, 2), n2.side = 'left', cn = 1,
		type = c('REF', 'REF', 'ALT', 'ALT', 'REF', 'REF', 'ALT'))
	gGnome::gG(nodes = nodes, edges = edges)
}

run_toy = function(graph = duplication_graph(), ...){
	run_graph_local_identifiability(graph, seed = 1, n_obs = 20, hic_binsperft = 40,
		footprint = GenomicRanges::GRanges('1', IRanges::IRanges(100001, 500000)),
		footprint_buffer_fraction = 0, footprint_buffer_min = 0, ...)
}

test_that('P(MLE = truth) is 1 with deep data and 1 / candidates when the data say nothing', {
	# Poisson noise (theta = 0): the negative binomial's extra noise does not shrink with depth
	deep = run_toy(longread_lengths = 1e7, depth = 1e4, theta = 0)
	expect_equal(deep$meta$n_cand, 4)
	expect_equal(deep$edit[1], 0)
	expect_equal(nrow(deep$picks), 2 * 20)
	expect_true(all(deep$picks$p_pick == 1))
	# reads of 1 bp only count nodes, and all karyotypes have the same nodes
	short = run_toy(modalities = 'longread', longread_lengths = 1, depth = 1e-3)
	expect_equal(short$picks$p_pick, rep(1 / 4, 20))
	# no Hi-C contacts at all
	empty = run_toy(modalities = 'hic', depth = 1e-12)
	expect_equal(empty$picks$p_pick, rep(1 / 4, 20))
})

test_that('the result depends on the seed only, not on mc.cores', {
	expect_equal(run_toy(mc.cores = 2), run_toy())
})

test_that('a graph with one karyotype is always identified', {
	nodes = GenomicRanges::GRanges('1', IRanges::IRanges(1 + 1e5 * (0:5), width = 1e5), cn = 1)
	edges = data.table(n1 = 1:5, n1.side = 'right', n2 = 2:6, n2.side = 'left', cn = 1,
		type = 'REF')
	one = run_toy(gGnome::gG(nodes = nodes, edges = edges))
	expect_true(one$meta$unique_walk)
	expect_equal(one$picks$p_pick, rep(1, 3))
})

test_that('.local_pick_summary: rank, ties, and candidates of one class counted once', {
	# truth best; truth tied with one other; truth second
	nll = rbind(c(1, 2, 3), c(1, 1, 3), c(2, 1, 3))
	s = .local_pick_summary(nll)
	expect_equal(s$p_pick, c(1, 1 / 2, 0))
	expect_equal(s$truth_rank, c(1, 1, 2))
	expect_equal(s$n_best, c(1, 2, 1))
	# candidate 2 is the truth with other h1/h2 labels
	expect_equal(.local_pick_summary(nll, class = c('a', 'a', 'b'))$p_pick, c(1, 1, 1))
})
