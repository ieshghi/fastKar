## Integration calls on a made-up fit; no Hi-C, no Python.

# column-major .npy, as numpy.save() of a Fortran-ordered array writes it
write_npy = function(x, f){
	h = sprintf("{'descr': '<i4', 'fortran_order': True, 'shape': (%s), }",
		paste(dim(x), collapse = ', '))
	h = paste0(h, strrep(' ', 63 - (10 + nchar(h)) %% 64), '\n')
	con = file(f, 'wb')
	on.exit(close(con))
	writeBin(c(as.raw(0x93), charToRaw('NUMPY'), as.raw(c(1, 0))), con)
	writeBin(nchar(h), con, size = 2, endian = 'little')
	writeBin(charToRaw(h), con)
	writeBin(as.integer(x), con, size = 4, endian = 'little')
}

# Folder of a fit: gene on chr 1; background chr 2, 3, 4 (50 bins each, v = 2, level 5, so mean 10).
# Data peaks: 2:10-12 (predicted too), 3:20-21 (not predicted), 4:5-6 (predicted, centromere share
# 0.25), 2:40-41 (not near a breakend); chr 1 (not background) is far above the level.
fake_fit = function(theta = 20){
	d = tempfile('fit_')
	dir.create(d)
	b = data.table::CJ(chr = as.character(1:4), k = 0:49)
	b[, `:=`(start = k * 1e6 + 1, end = (k + 1) * 1e6, v = 2, x = 10)]
	b[, near_breakend := (chr == '2' & k %in% c(10, 11, 30)) | (chr == '3' & k == 20) |
		(chr == '4' & k == 5) | chr == '1']
	b[, B := chr != '1']
	b[, pred_x := 10]
	b[(chr == '2' & k %in% 10:11) | (chr == '4' & k == 5), `:=`(x = 200, pred_x = 200)]
	b[(chr == '3' & k == 20) | (chr == '2' & k == 40), x := 200]
	b[chr == '1', `:=`(x = 5000, pred_x = 5000)]
	va = 4
	b[, `:=`(obs = x / (va * v), pred = pred_x / (va * v))]
	data.table::fwrite(b[, .(chr, start, end, near_breakend, B)], file.path(d, 'bin_table.tsv'),
		sep = '\t')
	data.table::fwrite(b[, .(chr, start, end, x, v, obs, pred)], file.path(d, 'best_vec.tsv'),
		sep = '\t')
	jsonlite::write_json(list(theta = theta), file.path(d, 'summary.json'), auto_unbox = TRUE,
		null = 'null')
	## chains x steps x centromeres: first half of the run all linked (not counted)
	links = array(1L, c(2, 8, 3))
	links[, 5:8, 3] = 0L
	links[1, 5:6, 3] = 2L
	write_npy(links, file.path(d, 'centromere_links.npy'))
	writeLines(as.character(2:4), file.path(d, 'centromeres.txt'))
	list(workdir = d, out = d, table = b)
}

test_that('infer_topology() scores the amplicon rows by default', {
	expect_equal(eval(formals(infer_topology)$rows)[1], 'amplicon')
})

test_that('.read_npy reads a column-major array', {
	x = array(1:24, c(2, 3, 4))
	f = tempfile(fileext = '.npy')
	write_npy(x, f)
	expect_equal(fastKar:::.read_npy(f), x)
})

test_that('call_integrations: background level, breakend candidates, both filters', {
	r = call_integrations(fake_fit())
	expect_setequal(r$sites$site, c('2:10-12', '3:20-21', '4:5-6'))
	expect_equal(r$sites[site == '2:10-12']$n_bins, 2)
	expect_setequal(r$predicted$site, c('2:10-12', '4:5-6'))
	expect_equal(r$sites[fit == TRUE]$site, r$surviving$data_site)
	expect_equal(r$surviving[data_site == '4:5-6']$cen_share, 0.25)
	expect_equal(r$integration$centromere, 'chr2')
	expect_equal(r$integration$sites, '2:10-12')
	expect_equal(call_integrations(fake_fit(), min_share = 0.2)$integration$centromere,
		c('chr2', 'chr4'))
})

test_that('call_integrations: p values are the NB tail at the fitted theta, Bonferroni', {
	fit = fake_fit(theta = 3)
	bg = fit$table[B == TRUE]
	mu = 2 * sum(bg$x) / sum(bg$v)
	p = sum(bg$near_breakend) * pnbinom(199, size = 3, mu = mu, lower.tail = FALSE)
	expect_equal(call_integrations(fit, alpha = 1)$sites[site == '3:20-21']$p_adj, min(1, p))
	expect_lt(call_integrations(fake_fit(theta = 20))$sites$p_adj[1], p)
})

test_that('call_integrations: a fit without theta stops', {
	expect_error(call_integrations(fake_fit(theta = NULL)), "rows = 'amplicon'")
})
