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
test_that("smooth.cigar merges small I/D, keeps big D, preserves the reference span", {
	al = toy_alns()
	out = smooth.cigar(al, smooth.thresh = 50)
	expect_s4_class(out, "GRanges")
	expect_identical(out$cigar, c("205M", "100M60D100M", "10S200M", "100S100M", "252M"))
	expect_identical(GenomicAlignments::cigarWidthAlongReferenceSpace(out$cigar),
		GenomicAlignments::cigarWidthAlongReferenceSpace(al$cigar))
	## everything but the cigar is untouched
	S4Vectors::mcols(out)$cigar = S4Vectors::mcols(al)$cigar
	expect_identical(out, al)
	## larger threshold also merges the 60 bp deletion, smaller keeps the 5 bp one
	expect_identical(smooth.cigar(al, smooth.thresh = 60)$cigar[2], "260M")
	expect_identical(smooth.cigar(al, smooth.thresh = 1)$cigar[1], "100M5D100M")
	## GRangesList input is unlisted
	expect_identical(smooth.cigar(S4Vectors::split(al, al$qname))$cigar,
		smooth.cigar(al[order(al$qname)])$cigar)
	expect_error(smooth.cigar(GenomicRanges::GRanges("1", IRanges::IRanges(1, 10))), "qname")
})

test_that("smooth.cigar keeps reference coordinates through alignments2gw (toy cigars)", {
	mk = function(cig, start) {
		g = GenomicRanges::GRanges("1", IRanges::IRanges(start,
			width = GenomicAlignments::cigarWidthAlongReferenceSpace(cig)),
			strand = "+")
		g$qname = "r"
		g$cigar = cig
		g$flag = 0L
		g$qwidth = GenomicAlignments::cigarWidthAlongQuerySpace(cig)
		g
	}
	## small deletion inside one run: the run keeps its 25-bp reference span
	a = mk("5S10M5D10M5S", 100)
	sm = smooth.cigar(a, 50)
	expect_identical(sm$cigar, "5S25M5S")
	g = gUtils::grl.unlist(quiet(alignments2gw(sm, verbose = FALSE))$grl)
	expect_identical(c(BiocGenerics::start(g), BiocGenerics::end(g)), c(100L, 124L))
	## a 60-bp deletion splits the alignment: both segments, incl. the second one's START, stay
	## on the reference
	a = mk("20M5D20M60D40M", 1000)
	sm = smooth.cigar(a, 50)
	expect_identical(sm$cigar, "45M60D40M")
	g = gUtils::grl.unlist(quiet(alignments2gw(sm, verbose = FALSE))$grl)
	expect_identical(BiocGenerics::start(g), c(1000L, 1105L))
	expect_identical(BiocGenerics::end(g), c(1044L, 1144L))
})

## ---- alignments2gw: joining records that put the same read bases on the same reference ----
## records of one read "r" (cigars in BAM orientation, as read.bam gives them)
toy_recs = function(...) {
	r = list(...)
	g = GenomicRanges::GRanges(vapply(r, `[[`, "", "chr"),
		IRanges::IRanges(vapply(r, function(x) as.integer(x$start), 1L),
			width = GenomicAlignments::cigarWidthAlongReferenceSpace(vapply(r, `[[`, "", "cigar"))),
		strand = vapply(r, `[[`, "", "strand"))
	g$qname = "r"
	g$cigar = vapply(r, `[[`, "", "cigar")
	g$flag = c(0L, rep(2048L, length(r) - 1))
	g
}
rec = function(chr, start, cigar, strand) list(chr = chr, start = start, cigar = cigar,
	strand = strand)
segs = function(x, ...) gUtils::grl.unlist(quiet(alignments2gw(x, verbose = FALSE, ...))$grl)
span_of = function(g) paste0(as.character(GenomicRanges::seqnames(g)), ":", GenomicRanges::start(g),
	"-", GenomicRanges::end(g), as.character(GenomicRanges::strand(g)))

test_that("alignments2gw joins a '+' staircase (same read bases on the same reference bases)", {
	## A: read 1-1000 on 1:10001-11000; B: read 801-2000 on 1:10801-12000, i.e. read bases 801-1000
	## on 1:10801-11000 in both records
	x = toy_recs(rec("1", 10001, "1000M1000S", "+"), rec("1", 10801, "800S1200M", "+"))
	expect_equal(span_of(segs(x)), "1:10001-12000+")
	## a few bp off (smoothing shifts read positions) still joins; a negative join.tol joins nothing
	x2 = toy_recs(rec("1", 10001, "1000M1000S", "+"), rec("1", 10806, "800S1200M", "+"))
	expect_equal(span_of(segs(x2)), "1:10001-12005+")
	expect_equal(span_of(segs(x, join.tol = -1)), c("1:10001-11000+", "1:10801-12000+"))
	## join.tol must be a single non-NA number
	for (bad in list(NA, NA_real_, c(10, 50), "50", NULL))
		expect_error(segs(x, join.tol = bad), "join.tol must be a single non-NA number")
	## ignore.overlaps = FALSE is unchanged by join.tol
	expect_equal(span_of(segs(x, ignore.overlaps = FALSE)),
		span_of(segs(x, ignore.overlaps = FALSE, join.tol = -1)))
})

test_that("alignments2gw joins a '-' staircase", {
	## read orientation: A puts read 1-1000 on 1:21000 down to 1:20001, so read base 801 on 20200;
	## B puts read 801-2000 on 1:20200 down to 1:19001
	x = toy_recs(rec("1", 20001, "1000S1000M", "-"), rec("1", 19001, "1200M800S", "-"))
	expect_equal(span_of(segs(x)), "1:19001-21000-")
})

test_that("alignments2gw joins a 3-record staircase into one segment", {
	x = toy_recs(rec("1", 70001, "1000M2000S", "+"), rec("1", 70801, "800S1000M1200S", "+"),
		rec("1", 71601, "1600S1400M", "+"))
	expect_equal(span_of(segs(x)), "1:70001-73000+")
})

test_that("alignments2gw keeps junction overlaps: other locus, fold-back, tandem duplication", {
	## other locus, 10 bp of homology: read 991-1000 in both records, on different reference bases
	x = toy_recs(rec("1", 30001, "1000M1000S", "+"), rec("1", 50001, "990S1010M", "+"))
	expect_equal(span_of(segs(x)), c("1:30001-31000+", "1:50001-51010+"))
	x = toy_recs(rec("1", 30001, "1000M1000S", "+"), rec("2", 50001, "990S1010M", "+"))
	expect_equal(span_of(segs(x)), c("1:30001-31000+", "2:50001-51010+"))
	## fold-back: B goes back over A's last 20 bp on the other strand
	x = toy_recs(rec("1", 40001, "1000M1000S", "+"), rec("1", 39981, "1020M980S", "-"))
	expect_equal(span_of(segs(x)), c("1:40001-41000+", "1:39981-41000-"))
	## tandem duplication junction without read overlap: B steps back 500 bp on the reference
	x = toy_recs(rec("1", 60001, "1000M1000S", "+"), rec("1", 60501, "1000S1000M", "+"))
	expect_equal(span_of(segs(x)), c("1:60001-61000+", "1:60501-61500+"))
	## the same junction with 5 bp of homology (read overlap 5, reference step 505)
	x = toy_recs(rec("1", 60001, "1000M1000S", "+"), rec("1", 60496, "995S1005M", "+"))
	expect_equal(span_of(segs(x)), c("1:60001-61000+", "1:60496-61500+"))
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

test_that("get.readL takes the longest qwidth of a qname's records", {
	al = toy_alns()[1:2]
	al$qname = c("a", "a")
	al$qwidth = c(0L, 200L)
	expect_equal(unname(get.readL(al)$read.lengths.ls), 200)
	al$qwidth = c(200L, 0L)
	expect_equal(unname(get.readL(al)$read.lengths.ls), 200)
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

## ---- read-end snapping (snap_read_ends / read_snap_windows / map_reads(snap.reads=)) ----
## toy graph: ALT edge 5 = chr2 node 5 right -> chr1 node 2 left (breakends 2:2000000-,
## 1:1000001+), ALT edge 6 = chr1 node 2 right -> chr2 node 5 left; cuts ('cut after') at 1:1e6,
## 1:2e6, 2:1e6, 2:2e6
toy_cuts = function(gg, imprecise.edge = NULL, snap = 250, snap.precise = 30) {
	if (!is.null(imprecise.edge)) {
		gg = gg$copy
		gg$edges[imprecise.edge]$mark(IMPRECISE = TRUE)
	}
	anc = gUtils::gr.start(gg$junctions[type == "ALT"]$breakpoints)[, c()]
	anc = gUtils::gr.stripstrand(anc)
	anc$support = 1L
	anc$anchor = TRUE
	novel = toy_bp("1", 2500000)
	novel$support = 3L
	novel$anchor = FALSE
	read_snap_windows(c(anc, novel), gg, snap = snap, snap.precise = snap.precise)
}
toy_split_read = function(chr, s, e, strand, qname = "q") {
	r = GenomicRanges::GRanges(chr, IRanges::IRanges(s, e), strand = strand)
	r$qname = qname
	gGnome::gW(grl = S4Vectors::split(r, r$qname))
}
words_of = function(gw, gg, ...) unlist(quiet(map_reads(gw, gg, ...))$words)
gw_summary = function(w) list(dt = w$dt, nodes = gUtils::gr2dt(gUtils::grl.unlist(w$grl)))

test_that("read_snap_windows: precise anchors get snap.precise, IMPRECISE/DSCRD anchors get snap, novel cuts NA", {
	gg = toy_graph()
	cu = toy_cuts(gg)  # no VCF fields -> all anchors precise
	expect_identical(cu$snap.win, c(30L, 30L, 30L, 30L, NA))
	expect_identical(cu$precise, c(TRUE, TRUE, TRUE, TRUE, NA))
	## defaults: one window of 100 bp
	expect_identical(read_snap_windows(cu[, c("support", "anchor")], gg, 250)$snap.win,
		c(100L, 100L, 100L, 100L, NA))
	expect_identical(c(formals(jct.filter)$snap, formals(score_others)$snap,
		formals(score_others)$snap.precise, formals(disjoin_graph)$snap.precise),
		c(100, 100, 100, 100))
	cu = toy_cuts(gg, imprecise.edge = 5)  # edge 5's breakpoints: 2:2000000 and 1:1000000
	key = paste(as.character(GenomicRanges::seqnames(cu)), BiocGenerics::start(cu))
	expect_identical(cu$snap.win[match(c("2 2000000", "1 1000000", "1 2000000", "2 1000000"),
		key)], c(250L, 250L, 30L, 30L))
	## EVDNC == "DSCRD" counts as imprecise too
	g2 = gg$copy
	g2$edges[5]$mark(EVDNC = "DSCRD")
	expect_identical(read_snap_windows(cu[, c("support", "anchor")], g2, 250, 30)$snap.win,
		cu$snap.win)
	expect_warning(capped <- read_snap_windows(cu[, c("support", "anchor")], gg, snap = 20,
		snap.precise = 30), "snap.precise (30) capped at snap (20)", fixed = TRUE)
	expect_identical(unique(capped$snap.win[1:4]), 20L)
	## no warning when the cap changes nothing
	expect_no_warning(read_snap_windows(cu[, c("support", "anchor")], gg, snap = 30,
		snap.precise = 30))
})

test_that("snapping: a read starting 1 bp before a precise '+' breakend loses the 1-bp piece", {
	gg = toy_graph()
	cu = toy_cuts(gg)
	## chr2 node 5 to its right end, then chr1 from 1000000 (1 bp before node 2 starts)
	rd = toy_split_read(c("2", "1"), c(1500000, 1000000), c(2000000, 1500000), c("+", "+"))
	expect_identical(unname(words_of(rd, gg, snap.reads = FALSE)), "5|1|2")
	expect_identical(unname(words_of(rd, gg, dis.bps = cu)), "5|2")
	## same read in the other orientation: the junction ends are the segments' starts / ends on
	## '-'
	rv = toy_split_read(c("1", "2"), c(1000000, 1500000), c(1500000, 2000000), c("-", "-"))
	expect_identical(unname(words_of(rv, gg, snap.reads = FALSE)), "-2|-1|-5")
	expect_identical(unname(words_of(rv, gg, dis.bps = cu)), "-2|-5")
	## the read's outer ends (not at a read junction) never move
	qq = gUtils::grl.unlist(rd$grl)
	sn = snap_read_ends(qq, cu)
	expect_identical(BiocGenerics::start(sn), c(1500000L, 1000001L))
	expect_identical(BiocGenerics::end(sn), c(2000000L, 1500000L))
})

test_that("snapping: 60-bp overhang at an imprecise anchor snaps; a precise anchor 236 bp away does not", {
	gg = toy_graph()
	## chr2 segment runs 60 bp past the node-5/6 cut at 2:2000000 before jumping to chr1 node 2
	rd = toy_split_read(c("2", "1"), c(1500000, 1000001), c(2000060, 1500000), c("+", "+"))
	expect_identical(unname(words_of(rd, gg, snap.reads = FALSE)), "5|6|2")
	# precise: 60 > 30
	expect_identical(unname(words_of(rd, gg, dis.bps = toy_cuts(gg))), "5|6|2")
	# imprecise: 60 <= 250
	expect_identical(unname(words_of(rd, gg, dis.bps = toy_cuts(gg, imprecise.edge = 5))),
		"5|2")
	## a read junction 236 bp from a precise anchor is absorbed by jct.filter (<= 250) but not
	## snapped (> 30)
	far = toy_split_read(c("2", "1"), c(1500000, 1000237), c(2000000, 1500000), c("+", "+"))
	qq = gUtils::grl.unlist(far$grl)
	expect_identical(BiocGenerics::start(snap_read_ends(qq, toy_cuts(gg)))[2], 1000237L)
	expect_identical(BiocGenerics::start(snap_read_ends(qq,
		toy_cuts(gg, imprecise.edge = 5)))[2], 1000001L)
	## novel cuts (snap.win NA) never attract read ends
	nv = toy_split_read(c("1", "2"), c(2400000, 1500000), c(2500010, 1600000), c("+", "+"))
	expect_identical(BiocGenerics::end(snap_read_ends(gUtils::grl.unlist(nv$grl),
		toy_cuts(gg)))[1], 2500010L)
})

test_that("snap.reads = FALSE (or no dis.bps) reproduces the old words; missing snap.win is an error", {
	fine = toy_fine_graph()
	rg = toy_reads_gw()
	mr_summary = function(m) c(m[c("snodes", "words")], gw_summary(m$gw))
	old = mr_summary(quiet(map_reads(rg, fine)))
	cu = toy_cuts(toy_graph())
	expect_identical(mr_summary(quiet(map_reads(rg, fine, dis.bps = cu, snap.reads = FALSE))),
		old)
	expect_identical(mr_summary(quiet(map_reads(rg, fine, dis.bps = NULL))), old)
	## single-segment reads have no junction ends: snapping is a no-op
	expect_identical(quiet(map_reads(rg, fine, dis.bps = cu))$words, old$words)
	expect_error(quiet(map_reads(rg, fine, dis.bps = cu[, c("support", "anchor")])), "snap.win")
})

## ---- orientation-aware read-end snapping ----
## anchor cuts ('cut after') as disjoin_graph() returns them: the strand is the breakend
## orientation ('+': a segment starts right after the cut, '-': a segment ends at the cut)
toy_ori_cuts = function(pos, ori, win = 30L, chr = "1") {
	cu = toy_bp(chr, pos, ori)
	cu$support = 1L
	cu$anchor = TRUE
	cu$snap.win = as.integer(win)
	cu
}
## one two-segment '+' read per element of `at`. side "start": a chr2 piece, then chr1 from at[i]
## (a junction-side start); side "end": chr1 up to at[i] (a junction-side end), then a chr2 piece
toy_junction_reads = function(at, side) {
	n = length(at)
	q = rep(sprintf("q%04d", seq_len(n)), each = 2)
	if (side == "start")
		return(toy_split_read(rep(c("2", "1"), n), as.vector(rbind(1500000L, at)),
			as.vector(rbind(1600000L, 1500000L)), "+", q))
	toy_split_read(rep(c("1", "2"), n), as.vector(rbind(500000L, 1500000L)),
		as.vector(rbind(at, 1600000L)), "+", q)
}
## the reads' segments as map.fine() passes them to snap_read_ends(), on 3 Mb chromosomes (gW
## would otherwise end each chromosome at the reads' last base)
toy_qq = function(gw) {
	qq = gUtils::grl.unlist(gw$grl)
	GenomeInfoDb::seqlengths(qq) = c("1" = 3e6, "2" = 3e6)[GenomeInfoDb::seqlevels(qq)]
	qq
}
## the chr1 junction-side end of each read, in read order
chr1_end = function(qq, side) {
	k = as.character(GenomicRanges::seqnames(qq)) == "1"
	x = if (side == "start") BiocGenerics::start(qq)[k] else BiocGenerics::end(qq)[k]
	unname(x[order(qq$grl.ix[k])])
}
## the rule without orientation: nearest anchor cut if within the window, else unchanged
## (breakpoints 'cut after')
nearest_cut = function(bp, cuts, win = 30L) vapply(bp, function(b) {
	d = abs(cuts - b)
	if (min(d) <= win) cuts[which.min(d)] else b
}, integer(1))
unoriented = function(cu) {
	BiocGenerics::strand(cu) = "*"
	cu
}

test_that("orientation: of two opposite-orientation anchors 12 bp apart, a read end snaps to the one on its side", {
	cu = toy_ori_cuts(c(1000000L, 1000012L), c("-", "+"))
	## start-side end at 1000004 (breakpoint 1000003): 3 bp from the '-' cut, 9 bp from the '+' cut
	st = toy_qq(toy_junction_reads(1000004L, "start"))
	expect_identical(chr1_end(snap_read_ends(st, cu), "start"), 1000013L)
	## end-side end at 1000009: 3 bp from the '+' cut, 9 bp from the '-' cut
	en = toy_qq(toy_junction_reads(1000009L, "end"))
	expect_identical(chr1_end(snap_read_ends(en, cu), "end"), 1000000L)
	## the same ends on '-' reads: the side is the segment's reference side, not the read direction
	st.rv = toy_qq(toy_split_read(c("1", "2"), c(1000004, 1500000), c(1500000, 1600000),
		c("-", "-")))
	expect_identical(chr1_end(snap_read_ends(st.rv, cu), "start"), 1000013L)
	en.rv = toy_qq(toy_split_read(c("2", "1"), c(1500000, 500000), c(1600000, 1000009),
		c("-", "-")))
	expect_identical(chr1_end(snap_read_ends(en.rv, cu), "end"), 1000000L)
	## the outer read ends never move
	expect_identical(BiocGenerics::end(snap_read_ends(st, cu))[2], 1500000L)
	## anchors without orientation ('*'): the nearer, wrong-side cut wins (the rule before
	## orientation was used)
	expect_identical(chr1_end(snap_read_ends(st, unoriented(cu)), "start"), 1000001L)
	expect_identical(chr1_end(snap_read_ends(en, unoriented(cu)), "end"), 1000012L)
})

test_that("orientation: an end whose only anchor on its side is beyond the window stays unsnapped", {
	## start-side end at 1000016 (breakpoint 1000015): '-' cut 15 bp away (within 30), the only '+'
	## cut 42 bp away
	st = toy_qq(toy_junction_reads(1000016L, "start"))
	cu = toy_ori_cuts(c(1000000L, 1000057L), c("-", "+"))
	expect_identical(snap_read_ends(st, cu), st)
	## before: wrong side
	expect_identical(chr1_end(snap_read_ends(st, unoriented(cu)), "start"), 1000001L)
	## a lone anchor of the other orientation never takes the end
	expect_identical(snap_read_ends(st, toy_ori_cuts(1000000L, "-")), st)
	## the window is the matching anchor's own: an imprecise '+' anchor (250 bp) 42 bp away does
	## take it
	cu.imp = toy_ori_cuts(c(1000000L, 1000057L), c("-", "+"), win = c(30L, 250L))
	expect_identical(chr1_end(snap_read_ends(st, cu.imp), "start"), 1000058L)
	## end-side mirror: end at 1000045, '+' cut 12 bp away, the only '-' cut 45 bp away
	en = toy_qq(toy_junction_reads(1000045L, "end"))
	expect_identical(snap_read_ends(en, toy_ori_cuts(c(1000000L, 1000057L), c("-", "+"))), en)
})

test_that("orientation: a single anchor, or anchors of one orientation, snap ends on their side as before", {
	## one anchor; two anchors 13 bp apart (no ties)
	for (pos in list(1000000L, c(1000000L, 1000013L))) {
		## read breakpoints ('cut after') all around them
		bp = (min(pos) - 40L):(max(pos) + 40L)
		## start-side ends (breakpoint s - 1) and '+' anchors
		qq = toy_qq(toy_junction_reads(bp + 1L, "start"))
		cu = toy_ori_cuts(pos, "+")
		sn = snap_read_ends(qq, cu)
		expect_identical(chr1_end(sn, "start") - 1L, nearest_cut(bp, pos))
		expect_identical(sn, snap_read_ends(qq, unoriented(cu)))
		## end-side ends (breakpoint e) and '-' anchors
		qq = toy_qq(toy_junction_reads(bp, "end"))
		cu = toy_ori_cuts(pos, "-")
		sn = snap_read_ends(qq, cu)
		expect_identical(chr1_end(sn, "end"), nearest_cut(bp, pos))
		expect_identical(sn, snap_read_ends(qq, unoriented(cu)))
	}
})

## chr1: A = 1-1e6, B = 1000001-1000012 (12 bp), C = 1000013-2e6; chr2: D, E, F (1 Mb each). One
## chr1 copy has E in place of B, so chr1 has two ALT breakends 12 bp apart: A's right end ('-',
## cut 1000000) and C's left end ('+', cut 1000012)
toy_close_graph = function() {
	gr = GenomicRanges::GRanges(rep(c("1", "2"), each = 3),
		IRanges::IRanges(c(1, 1000001, 1000013, 1, 1000001, 2000001),
			c(1e6, 1000012, 2e6, 1e6, 2e6, 3e6)))
	gr$cn = 1
	names(gr) = c("A", "B", "C", "D", "E", "F")
	w = gGnome::gW(grl = GenomicRanges::GRangesList(gr[c("A", "B", "C")], gr[c("D", "E", "F")],
		gr[c("A", "E", "C")]))
	w$graph$edges$mark(cn = 1)
	w$graph$nodes$mark(cn = 1)
	w$disjoin()
	w$graph
}

test_that("orientation end to end: disjoin_graph() cuts carry the breakend orientation, reads skip the 12 bp node", {
	gg = toy_close_graph()
	## r1 (E -> C) starts 9 bp early on chr1, r2 (A -> E) ends 9 bp late; n1 is a far-away read
	## junction that no anchor absorbs
	rr = toy_split_read(c("2", "1", "1", "2", "2", "2"),
		c(1500000, 1000004, 500000, 1000001, 2400000, 2800001),
		c(2000000, 1500000, 1000009, 1500000, 2500000, 2900000), "+",
		c("r1", "r1", "r2", "r2", "n1", "n1"))
	dj = quiet(disjoin_graph(gg, rr, snap = 250))
	anc = dj$dis.bps[dj$dis.bps$anchor %in% TRUE]
	expect_setequal(paste(as.character(GenomicRanges::seqnames(anc)), BiocGenerics::start(anc),
		as.character(BiocGenerics::strand(anc))),
		c("1 1000000 -", "1 1000012 +", "2 1000000 +", "2 2000000 -"))
	nd = dj$e.dis$nodes$dt
	id = function(chr, s) nd$node.id[as.character(nd$seqnames) == chr & nd$start == s]
	A = id("1", 1)
	B = id("1", 1000001)
	C = id("1", 1000013)
	E = id("2", 1000001)
	expect_identical(unname(words_of(rr, dj$e.dis, dis.bps = dj$dis.bps)[c("r1", "r2")]),
		c(paste(E, C, sep = "|"), paste(A, E, sep = "|")))
	## without orientation the nearer, wrong-side cut wins and the 12 bp node B stays in both
	## words, as unsnapped
	old = c(paste(E, B, C, sep = "|"), paste(A, B, E, sep = "|"))
	expect_identical(unname(words_of(rr, dj$e.dis,
		dis.bps = unoriented(dj$dis.bps))[c("r1", "r2")]), old)
	expect_identical(unname(words_of(rr, dj$e.dis, snap.reads = FALSE)[c("r1", "r2")]), old)
})

test_that("disjoin_graph passes min.support to the clustering of novel breakpoints", {
	gg = toy_graph()
	## two reads share a junction far from every anchor: 2 breakpoints at each of its sides
	rd = toy_split_read(c("1", "2", "1", "2"), c(2300000, 100000, 2300010, 100010),
		c(2400000, 200000, 2400010, 200000), "+", c("n1", "n1", "n2", "n2"))
	novel = function(...) {
		cu = quiet(disjoin_graph(gg, rd, snap = 250, ...))$dis.bps
		cu[!cu$anchor]
	}
	expect_length(novel(), 0)
	expect_length(novel(min.support = 3L), 0)
	two = novel(min.support = 2L)
	expect_length(two, 2)
	expect_identical(two$support, c(2L, 2L))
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

toy_scoring = function(extra.words = NULL,
	# "7|2|3" uses the ALT junction
	words = list(a = "7|2|3", b = "1|2|3", c = "6|7|8")) {
	fine = toy_fine_graph()
	kars = quiet(sample_kars(fine, n = 20, seed = 1))
	rl = setNames(c(1.5e6, 2e6, 1e6), c("r1", "r2", "r3"))
	words = c(words, extra.words)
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
toy_store = function(dir, extra.words = NULL, ...) {
	s = toy_scoring(extra.words, ...)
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

test_that("compare_kars_data: N.mapped counts reads whose word kar a or b produces (here = observed - unmapped)", {
	skip_if_no_loosefix()
	d = withr::local_tempdir()
	prdt = toy_store(d, extra.words = list(z = "999|998"))  # a word no karyotype produces
	ll = data.table::fread(prdt$loglik)
	expect_true(all(ll$observed == 4L) && all(ll$unmapped == 1L))
	r = quiet(compare_kars_data("P", 1L, prdt, OUTDIR = d, NSAMP = 20, seed = 1))
	expect_identical(r$N.mapped, 3L)
	expect_identical(r$N.mapped, ll$observed[1] - ll$unmapped[1])
})

test_that("compare_kars_data: N.mapped ignores reads that only a third karyotype produces", {
	skip_if_no_loosefix()
	d = withr::local_tempdir()
	## three sampled karyotypes: 3 reads fit kar_1 only, 1 fits kar_3 only, 1 fits all three, 1 none
	words = list(w1 = "7|2|3|6", w2 = "7|2|3|6", w3 = "7|2|3|6", w4 = "3|6|7|2", w5 = "1|2|3",
		w6 = "999|998")
	prdt = toy_store(d, words = words)
	pl = readRDS(prdt$probdists)$plist
	expect_length(pl, 3)
	made = vapply(pl, function(p) p[c("7|2|3|6", "3|6|7|2", "1|2|3", "999|998")] > 1e-12,
		logical(4))
	expect_identical(unname(made), cbind(c(TRUE, FALSE, TRUE, FALSE),
		c(FALSE, FALSE, TRUE, FALSE), c(FALSE, TRUE, TRUE, FALSE)))
	ll = data.table::fread(prdt$loglik)
	r = quiet(compare_kars_data("P", 1L, prdt, OUTDIR = d, NSAMP = 20, seed = 1))
	expect_setequal(c(r$kar.a, r$kar.b), c("kar_1", "kar_2"))
	expect_identical(r$N.mapped, 4L)
	## observed - unmapped would also count the read that only kar_3 produces
	expect_identical(ll$observed[1] - ll$unmapped[1], 5L)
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

test_that("score_others: snap.reads = FALSE maps raw reads; TRUE snaps onto the event's anchors (stored dis.bps w/o snap.win)", {
	skip_if_no_loosefix()
	d = withr::local_tempdir()
	prdt = toy_store(d)
	## the event: toy graph; read "s" enters chr1 1 bp before the '+' breakend 1:1000001 of ALT
	## edge 5; read "n" has a junction far from every anchor (jct.cluster() fails on an empty
	## set of novel breakpoints)
	gg = toy_graph()
	r = GenomicRanges::GRanges(c("2", "1", "1", "2", "1", "2"),
		IRanges::IRanges(c(1500000, 1000000, 1200000, 1200000, 2300000, 100000),
			c(2000000, 1500000, 1800000, 2600000, 2400000, 200000)),
		strand = "+")
	r$qname = c("s", "s", "r1", "r3", "n", "n")
	gw = gGnome::gW(grl = S4Vectors::split(r, r$qname))
	dj = quiet(disjoin_graph(gg, gw, snap = 250, pad = 50))
	e.rs = r
	e.rs$qwidth = 1000000L
	saveRDS(list(e.rs = e.rs, e.gw = gw), prdt$read_gws)
	# as stored before snap.win
	saveRDS(list(e.dis = dj$e.dis, dis.bps = dj$dis.bps[, c("support", "anchor")]),
		prdt$disjoin)
	saveRDS(list(e.gg = gg,
		e.gr = GenomicRanges::GRanges(c("1", "2"), IRanges::IRanges(1, 3e6))), prdt$event_g)
	## a second pair whose complex graph is the same toy graph
	pairs.dt = data.table(pair = c("P", "Q"),
		complex = file.path(d, c("P_complex.rds", "Q_complex.rds")))
	for (f in pairs.dt$complex) saveRDS(gg, f)
	prdt = rbind(prdt, data.table::copy(prdt)[, pair := "Q"])
	run = function(snap.reads, out) {
		dir.create(out)
		res = quiet(score_others("P", 1L, prdt, pairs.dt, PLOTDIR = out, OUTDIR = out,
			N_WALKS = 5, seed = 1, snap.reads = snap.reads))
		list(res = res, self.dis = readRDS(res$disgraph.path)[["P"]],
			pd = readRDS(res$master.pdpath))
	}
	off = run(FALSE, file.path(d, "off"))
	on = run(TRUE, file.path(d, "on"))
	## the event's anchor cuts are node ends of the union partition
	nd = off$self.dis$nodes$gr
	anc = dj$dis.bps[dj$dis.bps$anchor %in% TRUE]
	expect_true(all(paste(GenomicRanges::seqnames(anc), BiocGenerics::start(anc)) %in%
		paste(GenomicRanges::seqnames(nd), BiocGenerics::end(nd))))
	## FALSE: summary = scores of the unsnapped words (the old code path: map_reads without
	## cuts)
	sll = function(pd, w) unname(vapply(pd, function(p) sum(log(p[unlist(w)])), numeric(1)))
	w.old = quiet(map_reads(gw, off$self.dis))$words
	expect_equal(off$res$summary$sumloglik, sll(off$pd, w.old))
	## TRUE: the split read loses its 1-bp node; the other reads are unchanged; summary = scores
	## of the snapped words
	w.new = quiet(map_reads(gw, on$self.dis,
		dis.bps = read_snap_windows(dj$dis.bps, gg, 100)))$words
	expect_identical(base::lengths(strsplit(c(w.old$s, w.new$s), "\\|")), c(3L, 2L))
	expect_identical(w.new[c("n", "r1", "r3")], w.old[c("n", "r1", "r3")])
	expect_equal(on$res$summary$sumloglik, sll(on$pd, w.new))
	expect_false(isTRUE(all.equal(on$res$summary$sumloglik, off$res$summary$sumloglik)))
})

test_that("build_event saves its settings and warns when a cached build used other ones", {
	skip_if_no_loosefix()
	d = withr::local_tempdir()
	gg = toy_graph()
	gg$set(events = data.table(ev.id = 1L, footprint = "1:1-3000000,2:1-3000000"))
	pairs.dt = data.table(pair = "P", complex = file.path(d, "complex.rds"))
	saveRDS(gg, pairs.dt$complex)
	## no bam: the reads are given
	r = GenomicRanges::GRanges(c("2", "1", "1", "2", "1", "2"),
		IRanges::IRanges(c(1500000, 1000000, 1200000, 1200000, 2300000, 100000),
			c(2000000, 1500000, 1800000, 2600000, 2400000, 200000)),
		strand = "+")
	r$qname = c("s", "s", "r1", "r3", "n", "n")
	gw = gGnome::gW(grl = S4Vectors::split(r, r$qname))
	r$qwidth = 1000000L
	testthat::local_mocked_bindings(.package = "fastKar",
		read_walk = function(...) list(e.rs = r, e.gw = gw))
	cfg = list(outdir = d, snap = 250, pad = 50, ftpad = 1e4, seed = 1, nsamp = 5,
		mc.cores = 1, minsize = 0)
	build = function(cfg, ...) build_event("P", 1L, pairs.dt, cfg, ...)
	row = quiet(build(cfg))
	f = file.path(d, "settings_P_1.rds")
	s = readRDS(f)
	expect_identical(names(s), c("snap", "pad", "ftpad", "ftpad.frac", "snap.precise",
		"snap.reads", "min.support", "nsamp", "seed", "minsize", "version"))
	expect_equal(s[c("ftpad.frac", "snap.precise", "snap.reads", "min.support")],
		list(ftpad.frac = 0.1, snap.precise = 100, snap.reads = TRUE, min.support = 3))
	## same settings, also with a default written out: reused silently
	suppressMessages(expect_no_warning(expect_identical(build(cfg), row)))
	suppressMessages(expect_no_warning(build(c(cfg, list(snap.precise = 100)))))
	## changed entries are named, the cache is kept as it is
	suppressMessages(expect_warning(
		expect_identical(build(c(cfg, list(snap.precise = 30))), row),
		"different settings (snap.precise)", fixed = TRUE))
	cfg2 = cfg
	cfg2$nsamp = 6
	cfg2$min.support = 2L
	suppressMessages(expect_warning(build(cfg2), "(min.support, nsamp)", fixed = TRUE))
	expect_identical(readRDS(f), s)
	## force = TRUE rebuilds and stores the new settings
	quiet(build(cfg2, force = TRUE))
	expect_equal(readRDS(f)$nsamp, 6)
	## a cache without stored settings is reused with a message
	unlink(f)
	expect_message(expect_identical(build(cfg), row), "no stored settings")
	expect_false(file.exists(f))
})

## ---- event_graph: chromosome names and lengths come from the graph ----
test_that("event_graph takes names and lengths from the graph (chr-prefixed, non-hg19, and chr-less)", {
	gg0 = toy_graph()  # chromosomes "1", "2", 3e6 long each, so not hg19
	gg_chr = {
		n = gg0$nodes$gr
		GenomeInfoDb::seqlevels(n) = paste0("chr", GenomeInfoDb::seqlevels(n))
		gG(nodes = n[, "cn"],
			edges = gg0$edges$dt[, .(n1, n2, type, cn, n1.side, n2.side)])
	}
	run = function(gg, chr) {
		gg$set(events = data.table(ev.id = 1L, footprint = paste0(chr, ":1900000-2100000")))
		f = tempfile(fileext = ".rds")
		on.exit(unlink(f))
		saveRDS(gg, f)
		quiet(event_graph("p", 1L, data.table(pair = "p", complex = f), ftpad = 1e5))
	}
	for (case in list(list(gg_chr, "chr1"), list(gg0, "1"))) {
		r = run(case[[1]], case[[2]])
		expect_equal(as.character(GenomicRanges::seqnames(r$e.gr)), case[[2]])
		expect_equal(GenomicRanges::start(r$e.gr), 1.8e6)
		expect_equal(GenomicRanges::end(r$e.gr), 2.2e6)
		# the graph's length, not hg19's
		expect_equal(GenomeInfoDb::seqlengths(r$e.gr)[[case[[2]]]], 3e6)
		expect_gt(length(r$e.gg$nodes), 0)
		expect_true(all(as.character(GenomicRanges::seqnames(r$e.gg$nodes$gr)) ==
			case[[2]]))
	}
})

test_that("event_graph pad = max(ftpad, ftpad.frac x total footprint)", {
	gg = toy_graph()  # chromosomes "1", "2", 3e6 long each
	run = function(fp, ...) {
		gg$set(events = data.table(ev.id = 1L, footprint = fp))
		f = tempfile(fileext = ".rds")
		on.exit(unlink(f))
		saveRDS(gg, f)
		quiet(event_graph("p", 1L, data.table(pair = "p", complex = f), ...))$e.gr
	}
	st = GenomicRanges::start
	en = GenomicRanges::end
	## total width 800 kb: default pad = 10% = 80 kb on both ranges
	r = run("1:1000001-1500000,2:1000001-1300000")
	expect_equal(st(r), c(1000001, 1000001) - 80000)
	expect_equal(en(r), c(1500000, 1300000) + 80000)
	## small footprint (50 kb): ftpad (10 kb) wins
	r = run("1:1000001-1050000")
	expect_equal(st(r), 1000001 - 1e4)
	expect_equal(en(r), 1050000 + 1e4)
	## ftpad.frac = 0: the fixed ftpad, as before
	r = run("1:1000001-1500000,2:1000001-1300000", ftpad.frac = 0)
	expect_equal(st(r), c(1000001, 1000001) - 1e4)
	expect_equal(en(r), c(1500000, 1300000) + 1e4)
	## near the chromosome start / end: the pad (100 kb) is trimmed, nothing out of bounds
	## (windows cross a node boundary so the toy graph has an edge to disjoin on)
	r = run("1:5001-1005000")
	expect_equal(st(r), 1)
	expect_equal(en(r), 1005000 + 1e5)
	r = run("1:2000001-3000000")
	expect_equal(st(r), 2000001 - 1e5)
	expect_equal(en(r), 3e6)
	expect_true(all(st(r) >= 1 & en(r) <= 3e6))
})

## ---- read_walk: "chr" prefix of graph and bam may differ ----
toy_bam = function(contig, dir = tempfile()) {
	dir.create(dir)
	sam = file.path(dir, "toy.sam")
	seq = strrep("A", 100)
	writeLines(c(sprintf("@HD\tVN:1.6\tSO:coordinate\n@SQ\tSN:%s\tLN:3000000", contig),
		sprintf("r1\t0\t%s\t1000001\t60\t100M\t*\t0\t0\t%s\t%s", contig, seq,
			strrep("I", 100)),
		sprintf("r2\t16\t%s\t1000301\t60\t100M\t*\t0\t0\t%s\t%s", contig, seq,
			strrep("I", 100))), sam)
	Rsamtools::asBam(sam, file.path(dir, "toy"), overwrite = TRUE, indexDestination = TRUE)
}

test_that("chr_style / chr_rename detect and convert the chr prefix", {
	bam = toy_bam("chr1")
	gr1 = GenomicRanges::GRanges("1", IRanges::IRanges(1e6, 1.001e6))
	grc = GenomicRanges::GRanges("chr1", IRanges::IRanges(1e6, 1.001e6))
	expect_equal(chr_style(gr1, bam), "add")
	expect_equal(chr_style(grc, bam), "none")
	expect_equal(chr_style(grc, toy_bam("1")), "strip")
	expect_equal(chr_rename(c("1", "X"), "add"), c("chr1", "chrX"))
	expect_equal(chr_rename(c("chr1", "chrX"), "add", back = TRUE), c("1", "X"))
	expect_equal(chr_rename(c("chr1", "chrX"), "strip"), c("1", "X"))
	expect_equal(chr_rename(c("1", "X"), "strip", back = TRUE), c("chr1", "chrX"))
})

test_that("read_walk reads a chr-named bam with a chr-less window and returns reads in graph names", {
	for (case in list(list(bam = "chr1", win = "1"), list(bam = "chr1", win = "chr1"),
		list(bam = "1", win = "chr1"), list(bam = "1", win = "1"))) {
		pdt = data.table(pair = "p", tumor_bam_ont = toy_bam(case$bam))
		e.gr = GenomicRanges::GRanges(case$win, IRanges::IRanges(1e6, 1.001e6))
		rw = quiet(read_walk("p", e.gr, pdt))
		expect_length(rw$e.rs, 2)
		expect_true(all(as.character(GenomicRanges::seqnames(rw$e.rs)) == case$win))
		expect_true(all(grepl(paste0("^", case$win, "$"),
			as.character(GenomicRanges::seqnames(unlist(rw$e.gw$grl))))))
		expect_equal(sort(GenomicRanges::start(rw$e.rs)), c(1000001, 1000301))
	}
})

test_that("read_walk drops reads whose only records have no sequence, keeps a primary next to a SEQ-less secondary", {
	dir = tempfile()
	dir.create(dir)
	sam = file.path(dir, "z.sam")
	seq = strrep("A", 100)
	writeLines(c("@HD\tVN:1.6\tSO:coordinate", "@SQ\tSN:chr1\tLN:3000000",
		paste("r1", 0, "chr1", 1000001, 60, "100M", "*", 0, 0, seq, strrep("I", 100),
			sep = "\t"),
		paste("r1", 256, "chr1", 1000201, 60, "100M", "*", 0, 0, "*", "*", sep = "\t"),
		paste("r2", 256, "chr1", 1000301, 60, "100M", "*", 0, 0, "*", "*", sep = "\t")),
		sam)
	bam = Rsamtools::asBam(sam, file.path(dir, "z"), overwrite = TRUE, indexDestination = TRUE)
	pdt = data.table(pair = "p", tumor_bam_ont = bam)
	e.gr = GenomicRanges::GRanges("1", IRanges::IRanges(1e6, 1.001e6))
	rw = quiet(read_walk("p", e.gr, pdt))
	expect_equal(unique(rw$e.rs$qname), "r1")
	expect_equal(unname(get.readL(rw$e.rs)$read.lengths.ls), 100)
})

## ---- read_walk: a record fetched for two windows is kept once ----
toy_bam_records = function(recs, dir = tempfile()) {
	dir.create(dir)
	sam = file.path(dir, "d.sam")
	writeLines(c("@HD\tVN:1.6\tSO:coordinate", "@SQ\tSN:1\tLN:3000000",
		vapply(recs, function(r) paste(r[1], r[2], "1", r[3], 60, r[4], "*", 0, 0,
			strrep("A", 200), strrep("I", 200), sep = "\t"), "")), sam)
	Rsamtools::asBam(sam, file.path(dir, "d"), overwrite = TRUE, indexDestination = TRUE)
}

test_that("read_walk keeps one copy of a record that overlaps two windows, and the read's other record", {
	## r1: primary on 1:1000001-1000100 (read bases 1-100), supplementary on 1:2000001-2000100
	## (read bases 101-200); the first two windows both overlap the primary
	bam = toy_bam_records(list(c("r1", 0, 1000001, "100M100S"), c("r1", 2048, 2000001, "100S100M")))
	e.gr = GenomicRanges::GRanges("1", IRanges::IRanges(c(999991, 1000061, 1999991),
		c(1000040, 1000120, 2000200)))
	## read.bam returns the primary once per window
	raw = quiet(bamUtils::read.bam(bam, gr = e.gr, stripstrand = FALSE, isPaired = FALSE,
		pairs.grl = FALSE, ignore.indels = FALSE, tag = c("SA")))
	expect_equal(sort(raw$flag), c(0, 0, 2048))
	msgs = testthat::capture_messages(rw <- suppressWarnings(read_walk("p", e.gr,
		data.table(pair = "p", tumor_bam_ont = bam))))
	expect_true(any(grepl("dropping 1 duplicate record", msgs)))
	expect_equal(sort(rw$e.rs$flag), c(0, 2048))
	seg = gUtils::grl.unlist(rw$e.gw$grl)
	expect_equal(GenomicRanges::start(seg), c(1000001, 2000001))
	expect_equal(GenomicRanges::end(seg), c(1000100, 2000100))
	expect_false(anyDuplicated(as.character(seg)) > 0)
})

test_that("read_walk keeps a read's primary and supplementary records that share start and cigar", {
	## same start and cigar, different flag and strand (an inverted copy): two records, not duplicates
	bam = toy_bam_records(list(c("r2", 0, 1000001, "100M100S"), c("r2", 2064, 1000001, "100M100S")))
	e.gr = GenomicRanges::GRanges("1", IRanges::IRanges(c(999991, 1000061), c(1000040, 1000120)))
	msgs = testthat::capture_messages(rw <- suppressWarnings(read_walk("p", e.gr,
		data.table(pair = "p", tumor_bam_ont = bam))))
	## each record was fetched for both windows: the copies go, both records stay
	expect_true(any(grepl("dropping 2 duplicate record", msgs)))
	expect_equal(sort(rw$e.rs$flag), c(0, 2064))
	seg = gUtils::grl.unlist(rw$e.gw$grl)
	expect_equal(as.character(GenomicRanges::strand(seg)), c("+", "-"))
	expect_equal(GenomicRanges::start(seg), c(1000001, 1000001))
	expect_equal(GenomicRanges::end(seg), c(1000100, 1000100))
})
