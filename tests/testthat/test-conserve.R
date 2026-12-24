## Backgrounds of the Hi-C model (R/conserve.R): conserved (every copy-bp has the same total
## contacts) and constant.

## per-tile row sums of an upper-triangle pixel table on n tiles (each off-diagonal pixel counts for
## both tiles)
row_totals = function(d, n) {
	off = d$i != d$j
	tabulate_w = function(k, w) {
		v = numeric(n)
		s = tapply(w, k, sum)
		v[as.integer(names(s))] = s
		v
	}
	tabulate_w(d$i, d$value) + tabulate_w(d$j[off], d$value[off])
}

alpha_toy = function() {
	nodes = GenomicRanges::GRanges(c('1', '1', '1', '2', '2'),
		IRanges::IRanges(c(1, 2e6 + 1, 3e6 + 1, 1, 1e6 + 1), c(2e6, 3e6, 5e6, 1e6, 3e6)),
		seqlengths = c('1' = 5e6, '2' = 3e6))
	edges = data.table(n1 = c(1, 2, 2, 4, 1, 4), n1.side = 'right', n2 = c(2, 3, 2, 5, 5, 2),
		n2.side = 'left')
	gg = gGnome::gG(nodes = nodes, edges = edges)
	gg$nodes$mark(cn = c(2, 7, 2, 2, 2))
	gw = gGnome::gW(graph = gg, snode.id = list(c(1, 2, 3), 2, c(1, 5), c(4, 5), c(4, 2, 3)),
		circular = c(FALSE, TRUE, FALSE, FALSE, FALSE))
	gw$set(cn = c(1, 5, 1, 1, 1))
	gw
}

test_that(paste0('alpha: 10 kb row sums are K CN w / G (circle and translocation), and ',
	'negative background is an error'), {
	gw = alpha_toy()
	pp = prep_for_sim(gw, gw$graph$footprint, 1e4)
	tt = pp$tiled.target
	n = nrow(tt)
	for (al in c(0.2, 0.6)) {
		# haploid depth 1 = depth 2
		d = simulate_walks(gw, tt, pp$widthdt, gm.out = FALSE, depth = 1, alpha = al)$dat
		x = .walk_cis(gw, tt, pp$widthdt)
		aw = .alpha_weights(x$phi, x$cnw, x$cis, x$G, al)
		kG = 2 * contact_ends_per_bp_1x
		# + background to the rest of the genome: K ap_I (1 - sum_{J != I} p_J)
		v = row_totals(d[i != j], n) + kG * x$G * aw$ap * (1 - (sum(aw$ap) - aw$ap) / al)
		rel = abs(v / (kG * x$cnw) - 1)
		# walk-end tiles have half the adjacent-tile contacts
		expect_lt(stats::quantile(rel, 0.98), 1e-4)
		expect_lt(max(rel), 0.03)
	}
	expect_error(.alpha_weights(2, 1, 100, 100, 0.1), class = 'negative_trans')
})

test_that('conserve = FALSE: rate x CN x CN on top of cis, whatever alpha', {
	gw = alpha_toy()
	pp = prep_for_sim(gw, gw$graph$footprint, 1e5)
	tt = pp$tiled.target
	sim = function(...) simulate_walks(gw, tt, pp$widthdt, gm.out = FALSE, depth = 1.5,
		conserve = FALSE, ...)$dat
	a = sim()
	cis = sim(if.interchr = FALSE)$value
	bg = 1.5 * interchrom_density * (tt$width * tt$cn)[a$i] * (tt$width * tt$cn)[a$j]
	expect_equal(a$value, cis + bg, tolerance = 1e-12)
	expect_identical(sim(alpha = 0.6)$value, a$value)
})

test_that('conserve = TRUE needs an alpha in (0, 1)', {
	gw = alpha_toy()
	for (al in list(NULL, FALSE, 0, 1, NA_real_))
		expect_error(forward_simulate(gw, alpha = al), 'conserve = FALSE')
})

test_that('.quiet_regions stays away from loose ends of a graph without loose.cn columns', {
	# CN drops from 3 to 2 at 50 Mb without a junction: a loose end
	nodes = GenomicRanges::GRanges('1', IRanges::IRanges(c(1, 5e7 + 1), c(5e7, 1e8)), cn = c(3, 2))
	gg = gGnome::gG(nodes = nodes, edges = data.table(n1 = 1, n1.side = 'right', n2 = 2,
		n2.side = 'left', cn = 2, type = 'REF'))
	expect_false('loose.cn.right' %in% names(gg$nodes$dt))
	quiet = .quiet_regions(gg)
	expect_length(quiet, 2)
	expect_false(any(IRanges::overlapsAny(quiet,
		GenomicRanges::GRanges('1', IRanges::IRanges(5e7 - 4e6, 5e7 + 4e6)))))
})

test_that('.map_bins stops when the .mcool lacks a chromosome', {
	hic = tempfile(fileext = '.mcool')
	rhdf5::h5createFile(hic)
	for (group in c('resolutions', 'resolutions/10000', 'resolutions/10000/bins'))
		rhdf5::h5createGroup(hic, group)
	bins = list(chrom = rep('chr1', 3), start = c(0, 1e4, 2e4), end = c(1e4, 2e4, 3e4))
	for (name in names(bins))
		rhdf5::h5write(bins[[name]], hic, paste0('resolutions/10000/bins/', name))
	expect_error(.map_bins(hic, NULL, c('1', '2')), 'chromosomes missing from .*: 2')
})
