## prep_data_for_py(): the problem folder for the Python search (pure R).

test_that('prep_data_for_py writes every table and the truth files', {
	skip_if_no_loosefix()
	data.table::setDTthreads(1)
	x = kinf_toy()
	ex = kinf_export(x)
	fs = c('tiled_target', 'dedup_tiles', 'nodes', 'internal_edges', 'external_edges', 'bins',
		'gm_dat', 'depth', 'purity')
	expect_true(all(file.exists(file.path(ex$dir, paste0(fs, '.csv')))))
	expect_true(file.exists(file.path(ex$dir, 'truth_gwalks.json')))
	expect_true(file.exists(file.path(ex$dir, 'truth_expected.csv')))
	## every half-node copy appears once; internal edges pair left and right copies of each node
	nd = ex$out$nodes
	expect_equal(nrow(nd), 2 * sum(x$gg$nodes$dt$cn))
	expect_equal(sort(nd$unique.id), seq_len(nrow(nd)))
	ie = ex$out$internal_edges
	expect_equal(nrow(ie), sum(x$gg$nodes$dt$cn))
	expect_true(all(ie$copies == x$gg$nodes$dt$cn[match(ie$node_id, x$gg$nodes$dt$node.id)]))
})

test_that(paste0('the observed counts are exported on the data bins as they are, and ',
	'every tile lies in one bin'), {
	skip_if_no_loosefix()
	data.table::setDTthreads(1)
	## data on 300 kb bins, simulation tiles of 100 kb: the bins are scored, the tiles nest in
	## them
	x = kinf_toy(pix = 1e5, sim_pix = 3e5)
	ex = kinf_export(x)
	expect_equal(nrow(ex$out$bins), length(x$gm$gr))
	expect_gt(nrow(ex$out$tiled_target), nrow(ex$out$bins))
	expect_equal(sum(ex$out$gm_dat$value), sum(x$gm$dat$value), tolerance = 1e-10)
	obs = merge(x$gm$dat[, .(i, j, value)], ex$out$gm_dat[, .(i, j, v2 = value)],
		by = c('i', 'j'), all = TRUE)
	expect_equal(obs[!is.na(value)]$value, obs[!is.na(value)]$v2) # no split, no rescale
	tt = ex$out$tiled_target
	b = ex$out$bins
	expect_true(all(tt$start >= b$start[tt$bin.id] & tt$end <= b$end[tt$bin.id] &
		tt$seqnames == b$seqnames[tt$bin.id]))
	expect_equal(sum(tt$width), sum(b$width))
})

test_that('truth_gwalks.json round-trips through read_kinf_gwalks', {
	skip_if_no_loosefix()
	data.table::setDTthreads(1)
	for (nm in c('toy_repdup', 'ccle_pyrgo_local')) {
		x = if (nm == 'toy_repdup') kinf_toy(nm, pix = 5e4) else kinf_toy(nm, k = 'circ',
			pix = NULL)
		ex = kinf_export(x)
		raw = read_kinf_gwalks(file.path(ex$dir, 'truth_gwalks.json'))
		expect_equal(raw$snode.id, lapply(x$truth$snode.id, as.integer))
		expect_equal(raw$circular, as.logical(x$truth$circular))
		gw = read_kinf_gwalks(file.path(ex$dir, 'truth_gwalks.json'), x$gg)
		expect_s3_class(gw, 'gWalk')
		expect_equal(gw$circular, x$truth$circular)
		expect_equal(lapply(gw$snode.id, as.integer), lapply(x$truth$snode.id, as.integer))
	}
})

test_that('.kinf_check_graph rejects unbalanced graphs', {
	skip_if_no_loosefix()
	x = kinf_toy()
	bad = x$gg$copy
	bad$edges$mark(cn = bad$edges$dt$cn + 5L)
	expect_error(opt('.kinf_check_graph')(bad), 'not balanced')
	expect_no_error(opt('.kinf_check_graph')(x$gg))
})

test_that(paste0('allelic graphs (nodes sharing coordinates): one tile per locus ',
	'carrying the copies of every node there'), {
	skip_if_no_loosefix()
	data.table::setDTthreads(1)
	fx = load_fixture('toy_circ')  # h1/h2 nodes with identical coordinates
	kk = fx$kars[[1]]
	cn = if (is.null(kk$cn)) rep(1, length(kk$snode.id)) else kk$cn
	idx = rep(seq_along(kk$snode.id), cn)
	gg = fx$gg
	walks = gW(graph = gg, snode.id = kk$snode.id[idx], circular = kk$circular[idx])
	## graph CNs = what the truth uses
	eid = unlist(lapply(seq_along(walks), function(i) walks[i]$edges$dt$edge.id))
	gg$edges$mark(cn = tabulate(eid, nbins = length(gg$edges)))
	gg$nodes$mark(cn = tabulate(abs(unlist(kk$snode.id[idx])), nbins = length(gg$nodes)))
	truth = gW(graph = gg, snode.id = kk$snode.id[idx], circular = kk$circular[idx])
	gm = forward_simulate(truth, target_region = fx$ft, depth = 10, pix.size = 1e5)
	d = tempfile('kinf_allelic_')
	dir.create(d)
	out = prep_data_for_py(gg = gg, gm = gm, depth = 10, pix.size = 1e5, target_region = fx$ft,
		write.to.folder = paste0(d, '/'), truth = truth)
	tt = out$tiled_target
	expect_false(any(duplicated(tt[, .(seqnames, start, end)])))
	## copies per tile = summed CN of the nodes containing its centre
	nd = gg$nodes$dt
	mid = floor((tt$start + tt$end) / 2)
	want = sapply(seq_len(nrow(tt)),
		function(k) sum(nd$cn[as.character(nd$seqnames) == as.character(tt$seqnames[k]) &
			nd$start <= mid[k] & nd$end >= mid[k]]))
	expect_equal(as.numeric(tabulate(out$dedup_tiles$tile.id, nbins = nrow(tt))),
		as.numeric(want))
	## truth map = forward_simulate on the data bins, summed into them
	te = data.table::fread(file.path(d, 'truth_expected.csv'))
	expect_equal(sum(te$value), sum(rebin_matrix(gm, out$bins %>% dt2gr)$dat$value),
		tolerance = 1e-10)
})

test_that('a warm start from a gWalk lists every copy of a walk', {
	x = kinf_toy()
	n = length(x$truth)
	walks = gW(graph = x$gg, snode.id = x$truth$snode.id, circular = x$truth$circular,
		meta = data.table::data.table(cn = rep(2L, n)))
	dir = tempfile('kinf_init_')
	dir.create(dir)
	written = read_kinf_gwalks(opt('.kinf_init_file')(walks, dir))
	expect_equal(written$snode.id, lapply(x$truth$snode.id, as.integer)[rep(seq_len(n), each = 2)])
	expect_equal(written$circular, rep(as.logical(x$truth$circular), each = 2))
})
