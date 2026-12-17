## Long-read karyotyping helpers (R/longreads.R), ported from matools. Synthetic inputs only.

suppressWarnings(suppressMessages(library(data.table)))

quiet = function(x) suppressWarnings(suppressMessages(x))

## ---- toy inputs ----
toy_alns = function() {
	gr = GenomicRanges::GRanges(c("1", "1", "1", "2", "2"),
		IRanges::IRanges(c(1001, 5001, 9001, 1001, 7001),
			width = c(300, 400, 500, 100, 250)),
		strand = c("+", "+", "-", "+", "+"))
	gr$qname = c("a", "b", "c", "d", "d")
	gr$cigar = c("100M5D100M", "100M60D100M", "10S100M5I100M", "100S100M", "100M2D50M3I100M")
	gr$flag = c(0L, 0L, 16L, 0L, 0L)
	gr$qwidth = c(200L, 200L, 215L, 200L, 253L)
	gr
}

toy_graph = function() makerepdup(1e6, geometry = "trans")$graph

## split the middle node of each chromosome at 1.5e6
toy_fine_nodes = function(gg) {
	bps = GenomicRanges::GRanges(c("1", "2"), IRanges::IRanges(c(1.5e6, 1.5e6), width = 1))
	gUtils::gr.stripstrand(gUtils::gr.breaks(bps = bps, query = gg$nodes$gr))[, c()]
}

toy_fine_graph = function(gg = toy_graph()) edgefix(quiet(gg$copy$disjoin(toy_fine_nodes(gg))))

toy_reads_gw = function() {
	reads = GenomicRanges::GRanges(c("1", "1", "2"),
		IRanges::IRanges(c(1, 1.2e6, 1.2e6), c(1.8e6, 1.8e6, 2.6e6)),
		strand = c("+", "-", "+"))
	reads$qname = c("r1", "r2", "r3")
	gGnome::gW(grl = S4Vectors::split(reads, reads$qname))
}


## ---- smooth.cigar ----
test_that("smooth.cigar merges small I/D, keeps big D, preserves query width", {
	al = toy_alns()
	out = smooth.cigar(al, smooth.thresh = 50)
	expect_s4_class(out, "GRanges")
	expect_identical(out$cigar, c("200M", "100M60D100M", "10S205M", "100S100M", "253M"))
	expect_true(all(GenomicAlignments::cigarWidthAlongQuerySpace(out$cigar) == out$qwidth))
	## everything but the cigar is untouched
	S4Vectors::mcols(out)$cigar = S4Vectors::mcols(al)$cigar
	expect_identical(out, al)
	## larger threshold also merges the 60 bp deletion, smaller keeps the 5 bp one
	expect_identical(smooth.cigar(al, smooth.thresh = 60)$cigar[2], "200M")
	expect_identical(smooth.cigar(al, smooth.thresh = 1)$cigar[1], "100M5D100M")
	## GRangesList input is unlisted
	expect_identical(smooth.cigar(S4Vectors::split(al, al$qname))$cigar,
		smooth.cigar(al[order(al$qname)])$cigar)
	expect_error(smooth.cigar(GenomicRanges::GRanges("1", IRanges::IRanges(1, 10))), "qname")
})

## ---- get.readL ----
test_that("get.readL dedups by qname and drops NA qwidth", {
	al = toy_alns()
	al$qwidth[4] = NA
	r = get.readL(al)
	expect_identical(names(r), c("read.lengths.ls", "mean.read.length"))
	expect_identical(names(r$read.lengths.ls), c("a", "b", "c", "d"))
	expect_equal(unname(r$read.lengths.ls), c(200, 200, 215, 253))
	expect_equal(r$mean.read.length, mean(c(200, 200, 215, 253)))
	expect_error(get.readL(1:3), "GRanges")
})

## ---- jaccard ----
test_that("jaccard", {
	expect_equal(jaccard(1:4, 3:6), 2 / 6)
	expect_equal(jaccard(letters[1:3], letters[1:3]), 1)
	expect_equal(jaccard(1:2, 3:4), 0)
})

## ---- jct.cluster / jct.filter ----
toy_bp = function(chr, pos, strand = "*") GenomicRanges::GRanges(chr,
	IRanges::IRanges(pos, width = 1), strand = strand)

test_that("jct.cluster collapses to the median and applies min.support", {
	bp = toy_bp(c("1", "1", "1", "1", "1", "2", "2", "2"),
		c(1000, 1010, 1020, 5000, 5005, 900, 905, 910))
	bp$junk = seq_along(bp)
	out = jct.cluster(bp, gap = 50, min.support = 3L)
	expect_identical(as.character(GenomicRanges::seqnames(out)), c("1", "2"))
	expect_identical(BiocGenerics::start(out), c(1010L, 905L))
	expect_identical(out$support, c(3L, 3L))
	expect_true(all(BiocGenerics::width(out) == 1L))
	expect_identical(names(S4Vectors::mcols(out)), "support")
	out2 = jct.cluster(bp, gap = 50, min.support = 2L)
	# round(median(5000, 5005)) = 5002
	expect_identical(BiocGenerics::start(out2), c(1010L, 5002L, 905L))
	expect_identical(out2$support, c(3L, 2L, 3L))
	## gap too small -> nothing clusters
	expect_length(jct.cluster(bp, gap = 1, min.support = 3L), 0)
	expect_error(jct.cluster(data.frame(a = 1)))
	## empty input returns an empty result with a support column instead of erroring
	e0 = jct.cluster(GRanges())
	expect_length(e0, 0)
	expect_true("support" %in% names(mcols(e0)))
})

test_that("jct.cluster respects strand when ignore.strand = FALSE", {
	bp = toy_bp(rep("1", 6), c(1000, 1010, 1020, 1005, 1015, 1025), rep(c("+", "-"), each = 3))
	out = jct.cluster(bp, gap = 50, min.support = 3L, ignore.strand = TRUE)
	expect_length(out, 1)
	expect_identical(out$support, 6L)
	out = jct.cluster(bp, gap = 50, min.support = 3L, ignore.strand = FALSE)
	expect_length(out, 2)
	expect_identical(as.character(BiocGenerics::strand(out)), c("+", "-"))
	expect_identical(BiocGenerics::start(out), c(1010L, 1015L))
})

test_that("jct.filter snaps to anchors, clusters the rest, flags anchors", {
	bp = toy_bp(rep("1", 9), c(1000, 1010, 1020, 7000, 7010, 7020, 50000, 90000, 91000))
	anchors = toy_bp(c("1", "1"), c(1005, 20000))
	out = jct.filter(bp, anchors, snap = 250, gap = 50, min.support = 3L)
	expect_identical(BiocGenerics::start(out), c(1005L, 20000L, 7010L))
	expect_identical(out$support, c(3L, 0L, 3L))
	expect_identical(out$anchor, c(TRUE, TRUE, FALSE))
	## drop unsupported anchors
	out2 = jct.filter(bp, anchors, snap = 250, gap = 50, min.support = 3L,
		keep.unsupported.anchors = FALSE)
	expect_identical(BiocGenerics::start(out2), c(1005L, 7010L))
	## a tiny snap distance releases the reads, which then cluster on their own (and the anchor
	## keeps 0 support)
	out3 = jct.filter(bp, anchors, snap = 1, gap = 50, min.support = 3L)
	expect_identical(BiocGenerics::start(out3), c(1005L, 20000L, 1010L, 7010L))
	expect_identical(out3$support, c(0L, 0L, 3L, 3L))
	## no anchors -> plain collapse, no anchor column
	out4 = jct.filter(bp, anchors[0], snap = 250, gap = 50, min.support = 3L)
	expect_identical(BiocGenerics::start(out4), c(1010L, 7010L))
	expect_null(out4$anchor)
	## every read snaps to an anchor (reads fully confirm the graph): anchors only, no error
	out5 = jct.filter(bp[1:3], anchors, snap = 250, gap = 50, min.support = 3L)
	expect_identical(BiocGenerics::start(out5), c(1005L, 20000L))
	expect_identical(out5$anchor, c(TRUE, TRUE))
	## no read breakpoints at all
	out6 = jct.filter(bp[0], anchors, snap = 250, gap = 50, min.support = 3L)
	expect_identical(out6$support, c(0L, 0L))
})

## ---- graph helpers ----
test_that("get.freeze returns the nodes with only REF edges", {
	gg = toy_graph()
	expect_identical(get.freeze(gg), c(1L, 3L, 4L, 6L))
	expect_error(get.freeze(1), "gGraph")
})

test_that("edgefix fills NA edge cn from the origin node and does not touch the input", {
	gg = toy_graph()
	dg = quiet(gg$copy$disjoin(toy_fine_nodes(gg)))
	expect_true(anyNA(dg$edges$dt$cn))
	fx = edgefix(dg)
	expect_s3_class(fx, "gGraph")
	expect_false(anyNA(fx$edges$dt$cn))
	expect_true(anyNA(dg$edges$dt$cn))                      # input unchanged
	ed = fx$edges$dt
	nd = fx$nodes$dt
	## the two edges that were NA now take their origin node's cn (3)
	expect_equal(ed[edge.id %in% c(7, 8), cn], c(3, 3))
	expect_error(edgefix(1), "gGraph")
})

test_that("map.fine maps coarse walks to finer node ids, honouring strand", {
	fine = toy_fine_graph()
	rg = toy_reads_gw()
	ids = quiet(map.fine(rg, fine, return.gw = FALSE))
	expect_equal(ids, list(r1 = c(1, 2, 3), r2 = c(-3, -2), r3 = c(6, 7, 8)),
		ignore_attr = TRUE)
	gw = quiet(map.fine(rg, fine, minsize = 0, return.gw = TRUE))
	expect_s3_class(gw, "gWalk")
	expect_identical(gw$dt$name, c("r1", "r2", "r3"))
	expect_identical(unname(lapply(gw$grl, function(x) x$map.snode.id)), unname(ids))
	## minsize drops the small nodes from the gWalk but not from the id list
	gw2 = quiet(map.fine(rg, fine, minsize = 6e5, return.gw = TRUE))
	expect_true(all(BiocGenerics::width(gUtils::grl.unlist(gw2$grl)) >= 6e5))
	expect_error(map.fine(1, fine), "gWalk")
	expect_error(map.fine(rg, 1), "gGraph")
})

## ---- sample_kars / map_reads / kar_probdists / score_kars ----
test_that("sample_kars is deterministic for a fixed seed and freezes REF-only nodes", {
	fine = toy_fine_graph()
	k1 = quiet(sample_kars(fine, n = 20, seed = 1))
	k2 = quiet(sample_kars(fine, n = 20, seed = 1))
	expect_identical(names(k1), paste0("kar_", seq_along(k1)))
	expect_identical(lapply(k1, function(k) k$snode.id), lapply(k2, function(k) k$snode.id))
	expect_gt(length(k1), 1L)
	## no-freeze path runs too
	k3 = quiet(sample_kars(fine, n = 20, seed = 1, freeze = FALSE))
	expect_gt(length(k3), 0L)
})

test_that("map_reads gives words per read", {
	fine = toy_fine_graph()
	mr = quiet(map_reads(toy_reads_gw(), fine))
	expect_identical(names(mr), c("gw", "snodes", "words"))
	expect_identical(mr$words, list(r1 = "1|2|3", r2 = "-3|-2", r3 = "6|7|8"))
	expect_equal(mr$snodes$r2, c(-3, -2))
})

toy_scoring = function() {
	fine = toy_fine_graph()
	kars = quiet(sample_kars(fine, n = 20, seed = 1))
	rl = setNames(c(1.5e6, 2e6, 1e6), c("r1", "r2", "r3"))
	words = list(a = "7|2|3", b = "1|2|3", c = "6|7|8")        # "7|2|3" uses the ALT junction
	pd = quiet(kar_probdists(kars, readLs = rl, obs_words = unlist(words), minsize = 0,
		mc.cores = 1))
	list(fine = fine, kars = kars, rl = rl, words = words, pd = pd)
}

test_that("kar_probdists + score_kars: normalized, aligned, deterministic", {
	s = toy_scoring()
	expect_identical(names(s$pd), c("plist", "unmapped", "observed"))
	expect_identical(names(s$pd$plist), names(s$kars))
	expect_equal(unname(vapply(s$pd$plist, sum, numeric(1))), rep(1, length(s$kars)),
		tolerance = 1e-9)
	expect_true(all(vapply(s$pd$plist, function(p) all(p > 0) && !anyNA(p), logical(1))))
	expect_identical(s$pd$observed, 3L)
	expect_equal(unname(s$pd$unmapped), rep(0L, length(s$kars)))
	sc = score_kars(s$pd, s$words, "P", 1L)
	expect_s3_class(sc, "data.table")
	expect_identical(names(sc), c("pair", "ev.id", "kar", "sumloglik", "unmapped", "observed"))
	expect_identical(sc$kar, names(s$kars))
	expect_identical(sc$observed, rep(3L, length(s$kars)))
	expect_true(all(is.finite(sc$sumloglik)) && all(sc$sumloglik < 0))
	## the karyotype(s) carrying the ALT junction used by read "a" score best
	has.alt = vapply(s$kars, function(k) any(vapply(k$snode.id,
		function(w) any(w[-length(w)] == 7 & w[-1] == 2), logical(1))), logical(1))
	expect_true(any(has.alt))
	expect_true(all(sc$sumloglik[has.alt] > max(sc$sumloglik[!has.alt])))
	## same inputs, same outputs
	pd2 = quiet(kar_probdists(s$kars, readLs = s$rl, obs_words = unlist(s$words), minsize = 0,
		mc.cores = 1))
	expect_identical(s$pd, pd2)
	expect_identical(score_kars(pd2, s$words, "P", 1L), sc)
})

## ---- compare_kars_data (seed) / build_events (mc.events) on synthetic stores ----
toy_store = function(dir) {
	s = toy_scoring()
	mr = quiet(map_reads(toy_reads_gw(), s$fine))
	mr$words = s$words  # words incl. one that uses the ALT junction
	sc = score_kars(s$pd, mr$words, "P", 1L)
	fp = function(tag) file.path(dir, paste0(tag, "_P_1.rds"))
	csv = file.path(dir, "loglik_kars_P_1.csv")
	saveRDS(list(e.gg = toy_graph(),
		e.gr = GenomicRanges::GRanges("1", IRanges::IRanges(1, 3e6))), fp("event_g"))
	saveRDS(list(e.rs = NULL, e.gw = toy_reads_gw()), fp("read_gws"))
	saveRDS(list(e.dis = s$fine, dis.bps = NULL), fp("disjoin"))
	saveRDS(s$kars, fp("samp_kars"))
	saveRDS(mr, fp("map"))
	saveRDS(s$pd, fp("probdists"))
	data.table::fwrite(sc, csv)
	data.table(pair = "P", ev.id = 1L, event_g = fp("event_g"), read_gws = fp("read_gws"),
		disjoin = fp("disjoin"),
		samp_kars = fp("samp_kars"), map = fp("map"), probdists = fp("probdists"),
		loglik = csv)
}

test_that("compare_kars_data(seed=) is reproducible and seed=NULL keeps the old interface", {
	skip_if_no_loosefix()
	d = withr::local_tempdir()
	prdt = toy_store(d)
	run = function(seed, out = d) quiet(compare_kars_data("P", 1L, prdt, OUTDIR = out,
		NSAMP = 50, seed = seed))
	r1 = run(7)
	r2 = run(7)
	r3 = run(8)
	expect_identical(r1, r2)
	expect_false(identical(r1$samp.avg.llr, r3$samp.avg.llr))
	expect_equal(r1$N.mapped, 3L)
	expect_identical(r1$comp.llr, r3$comp.llr)  # data-derived part does not depend on the seed
	expect_true(file.exists(file.path(d, "compare_rank_1v-1_P_1.rds")))
	expect_true("seed" %in% names(formals(compare_kars_data)) &&
		is.null(formals(compare_kars_data)$seed))
	## seed = NULL: the result follows the session RNG state, as before
	set.seed(3)
	a = run(NULL)
	set.seed(3)
	b = run(NULL)
	expect_identical(a, b)
	## and a seed is the same as set.seed() right before the call
	set.seed(7)
	expect_identical(run(NULL), r1)
})

test_that("build_events(mc.events=) keeps the input order and matches the sequential result", {
	d = withr::local_tempdir()
	ev = data.table(pair = c("C", "A", "B", "D"), ev.id = c(3L, 1L, 2L, 1L))
	cfg = list(prdir = d)
	testthat::local_mocked_bindings(.package = "fastKar",
		build_event = function(pr, eid, pairs.dt, cfg, force = FALSE) {
			Sys.sleep(runif(1, 0, 0.2))
			data.table(pair = pr, ev.id = eid, path = file.path("x", pr, eid))
		})
	m1 = quiet(build_events(ev, NULL, cfg))
	m2 = quiet(build_events(ev, NULL, cfg, mc.events = 2))  # R CMD check allows at most 2 cores
	expect_identical(m1, m2)
	expect_identical(m2$pair, ev$pair)
	expect_identical(readRDS(file.path(d, "pairs.rds")), m2)
	## a failing event is reported, not silently dropped
	testthat::local_mocked_bindings(.package = "fastKar",
		build_event = function(pr, eid,
			...) if (pr == "B") stop("boom") else data.table(pair = pr))
	expect_error(quiet(suppressWarnings(build_events(ev, NULL, cfg, mc.events = 2))), "failed")
	expect_error(quiet(build_events(ev, NULL, cfg)), "boom")
})
