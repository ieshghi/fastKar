## Candidates of sample_local_candidates() are told apart from the truth by their footprint
## signature, not by edit distance 0.

test_that('a karyotype that differs from the truth only in which piece is circular is kept', {
	# O1-A-X-Y-B-O2: tandem duplication of A..B, one copy without Y and one without X
	nodes = GenomicRanges::GRanges('1', IRanges::IRanges(1 + 1e5 * (0:5), width = 1e5))
	nodes$cn = c(1, 2, 1, 1, 2, 1)
	edges = data.table(n1 = c(1, 2, 2, 3, 4, 5, 5), n1.side = 'right',
		n2 = c(2, 3, 4, 5, 5, 6, 2), n2.side = 'left', cn = 1,
		type = c('REF', 'REF', 'ALT', 'ALT', 'REF', 'REF', 'ALT'))
	gg = gGnome::gG(nodes = nodes, edges = edges)
	ctx = identifiability_context(gg,
		footprint = GenomicRanges::GRanges('1', IRanges::IRanges(100001, 500000)),
		footprint_buffer_fraction = 0, footprint_buffer_min = 0)
	truth = list(snode.id = list(c(1L, 2L, 3L, 5L, 6L), c(2L, 4L, 5L)),
		circular = c(FALSE, TRUE))
	set.seed(1)
	candidates = sample_local_candidates(ctx, truth = truth)
	signature = vapply(candidates$kars, .local_footprint_signature, '', ctx = ctx)
	# the graph has 4 karyotypes: the truth and 3 others, one of them at edit distance 0
	expect_length(candidates$kars, 4)
	expect_false(any(duplicated(signature)))
	expect_equal(sum(candidates$edit == 0), 2)
})
