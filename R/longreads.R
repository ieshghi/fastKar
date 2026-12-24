## Long-read karyotyping helpers, ported from the matools package
## (R/karyotyping_utils.R and R/pipeline_stages.R).
## Behaviour is unchanged apart from the renames score -> score_kars (clashes
## with BiocGenerics::score), probdists -> kar_probdists and jac -> jaccard, and
## the opt-in arguments compare_kars_data(seed=) and build_events(mc.events=).

#' @importFrom data.table fifelse rleid fwrite data.table setkeyv
#' @importFrom GenomicAlignments explodeCigarOps explodeCigarOpLengths cigarWidthAlongQuerySpace
#' @importFrom GenomicAlignments cigarWidthAlongReferenceSpace
#' @importFrom GenomicRanges granges
#' @importFrom IRanges ranges `ranges<-` nearest distance
#' @importFrom S4Vectors `mcols<-` values `values<-` split
#' @importFrom GenomeInfoDb `seqlengths<-`
#' @importFrom gChain cgChain links lift
#' @importFrom gUtils grl.unlist gr.disjoin gr.breaks grbind ra.overlaps
#' @importFrom skitools dunlist staveRDS
#' @importFrom bamUtils read.bam
#' @importFrom stats complete.cases
NULL

#' @name smooth.cigar
#' @title smooth.cigar
#'
#' @description
#' makes a smoothed cigar: every run of M/=/X ops and of I/D ops of at most `smooth.thresh` bp
#' becomes one M op spanning the run's REFERENCE length (M + D). Small insertions are dropped and
#' small deletions become M, so the alignment's reference span (and hence the reference coordinates
#' downstream, e.g. in [alignments2gw()], whose gChain::cgChain takes each alignment's reference
#' width from its cigar) is preserved exactly. The query length of the cigar then differs from
#' `qwidth` by (small D - small I); only read-internal ordering uses query coordinates. Larger I/D
#' and all other ops are kept as they are.
#'
#' @param alignments (default = NULL) GRanges or GRangesList of pooled reads
#' @param smooth.thresh (default = 50) integer for largest insertion/deletion size to smooth
#' @return GRanges of pooled reads with smoothed cigar strings (a GRangesList input is unlisted)
#' @author Andrew Ma
#' @export
smooth.cigar = function(alignments = NULL, smooth.thresh = 50){
	if (inherits(alignments, 'GRangesList') | inherits(alignments, 'CompressedGRangesList')){
		alignments = grl.unlist(alignments)
	}

	if (!inherits(alignments, 'GRanges') ||
		!all(c('qname', 'cigar', 'flag') %in%  names(values(alignments))))
		stop('alignments input must be GRanges with fields $qname $cigar and $flag')

	# reads to cigars
	cigars.dt <- mcols(alignments) %>% as.data.table() %>% .[, .(qname, cigar, flag)]

	# cigar editing: merge I's and D's into M's if they are below a certain threshold; preserves
	# the reference span
	ops <- data.table(
		listid = dunlist(explodeCigarOps(cigars.dt$cigar))$listid,
		c.str  = as.character(dunlist(explodeCigarOps(cigars.dt$cigar))$V1),
		c.len  = as.integer(dunlist(explodeCigarOpLengths(cigars.dt$cigar))$V1))

	ops[, mergeable := c.str %in% c("M","=","X") |
		(c.str %in% c("I","D") & c.len <= smooth.thresh)]
	# reference-consuming length
	ops[, rlen := fifelse(c.str %in% c("M","=","X","D"), c.len, 0L)]
	ops[, run  := rleid(mergeable), by = listid]

	new <- ops[, if (mergeable[1L]) .(c.str = "M", c.len = sum(rlen))
		else               .(c.str = c.str, c.len = c.len),
		by = .(listid, run)][c.len > 0L]

	agg <- new[, .(cigar = paste0(c.len, c.str, collapse = "")), by = listid]
	new.cigar <- agg$cigar[match(seq_len(nrow(cigars.dt)), agg$listid)]

	stopifnot(!anyNA(new.cigar))
	stopifnot(all(cigarWidthAlongReferenceSpace(new.cigar) ==
		cigarWidthAlongReferenceSpace(cigars.dt$cigar)))

	# re-map back to alignments
	new.alignments <- copy(alignments)
	mcols(new.alignments)$cigar <- new.cigar

	return(new.alignments)
}


#' @name alignments2gw
#' @title alignments2gw
#'
#' @description
#' taken from alignments2gg, spits out intermediate gWalk object w/ nodes + edges lifted to ref
#' coords. With `ignore.overlaps = TRUE`, two segments that follow each other in a read, on the same
#' chromosome and strand, whose read ranges overlap and that put the shared read bases on the same
#' reference bases (within `join.tol` bp) are joined into one segment, so that overlapping
#' alignment records along one stretch do not step back; other overlaps (junctions, fold-backs)
#' stay as they are.
#'
#' @param alignments GRanges or GRangesList of pooled reads
#' @param ignore.overlaps (default = T) logical for whether to ignore overlaps in alignments when
#' lifting to reference
#' @param drop (default = 0) integer for dropping nodes in read space
#' @param verbose (default = T)
#' @param join.tol (default = 50) single number, bp: with `ignore.overlaps = TRUE`, the tolerance
#' for "same placement". For '+' records the next record's reference start, and for '-' records its
#' reference end, must lie within `join.tol` bp of where the shared read bases would place it. The
#' default of 50 bp matches the 50 bp threshold of [smooth.cigar()]. Read positions after
#' [smooth.cigar()] are off by (small deletions - small insertions), so the two rarely agree
#' exactly; a negative value joins nothing.
#' @return gWalk object with nodes and edges lifted to reference coordinates
#' @author Marcin Imielinski, Joe DeRose, Xiaotong Yao, Andrew Ma
#' @export
alignments2gw = function(alignments, drop = 0, ignore.overlaps = TRUE, verbose = TRUE,
	join.tol = 50){

	if (inherits(alignments, 'GRangesList') | inherits(alignments, 'CompressedGRangesList')){
		alignments = grl.unlist(alignments)
	}

	if (!inherits(alignments, 'GRanges') ||
		!all(c('qname', 'cigar', 'flag') %in%  names(values(alignments))))
		stop('alignments input must be GRanges with fields $qname $cigar and $flag')

	if (!is.numeric(join.tol) || length(join.tol) != 1 || is.na(join.tol))
		stop('join.tol must be a single non-NA number (bp)')

	if (verbose)
		message('making cgChain')

	cg = gChain::cgChain(alignments)

	lgr = gChain::links(cg)$x
	verboten = c("seqnames", "ranges",
		"strand", "seqlevels", "seqlengths", "isCircular", "start", "end",
		"width", "element")
	values(lgr) = cbind(values(lgr), values(cg)[, setdiff(names(values(cg)), verboten)])

	grl <- split(lgr, lgr$qname)
	# gr.disjoin() on each individual read
	grc <- lapply(grl, function(gr){
		grd <- gr.disjoin(gr)

		## option to toss small nodes in read space ##
		grd <- grd[width(grd) > drop]

		grd$qname <- unique(gr$qname)
		return(grd)
	})
	grc <- grl.unlist(GRangesList(grc))
	grr = gChain::lift(cg, grc)    # map to ref

	# disjoin and lift will create new duplicate nodes for overlapping alignment records, but
	# only one of the two actually aligns
	# instead, we'll use original link.ids to collapse overlapping segments back to the original
	# link ranges
	if (ignore.overlaps){
		if (verbose)
			message('>>> mapping back to original links to collapse overlapping segments...')

		mcols(grr)$links.x.ranges <- ranges(gChain::links(cg)$x[mcols(grr)$link.id])
		mcols(grr)$links.y.ranges <- gChain::links(cg)$y[mcols(grr)$link.id]

		# create new grr with original link ranges
		new.grr <- GRanges(seqnames = seqnames(grr),
			ranges = ranges(mcols(grr)$links.y.ranges), strand = strand(grr))

		# grl and query information don't seem to be ordered/helpful here
		remove_cols <- c("grl.ix","grl.iix","query.id","query.start","query.end")
		mcols(new.grr) <- mcols(grr)[, setdiff(names(mcols(grr)), remove_cols)]

		# dedup on $link.id to avoid collapsing tandem dups or inversions
		new.grr.dt <- gr2dt(new.grr)
		new.grr.dt <- new.grr.dt[!duplicated(new.grr.dt$link.id)]
		# ensure order is preserved
		new.grr.dt <- new.grr.dt[order(new.grr.dt$qname, new.grr.dt$links.x.ranges.start)]
		# each segment keeps its full reference range, so where two records align the same read
		# bases to the same reference bases the walk would step back by the overlap: join those
		new.grr.dt <- join_same_placement(new.grr.dt, tol = join.tol, verbose = verbose)
		grr <-  dt2gr(new.grr.dt)
	}

	grw <- gW(grl = split(grr, grr$qname))

	return(grw)
}

#' Join consecutive segments of a read that put the same read bases on the same reference bases
#'
#' Helper of [alignments2gw()]. `dt` has one row per alignment link: seqnames, start, end and strand
#' are its reference range, links.x.ranges.start/end its read range (read orientation; a link is
#' one M run, so both ranges have the same width); rows are ordered by qname and read start. A row
#' is joined to the segment before it (the previous row, or the run of rows already joined) when
#' both are on the same read, chromosome and strand, the read ranges overlap
#' (o > 0, o = read bases from the row's first base to the segment's last base) and the row's
#' reference range starts where the segment puts that first base: on '+', start = segment end -
#' o + 1; on '-', end = segment start + o - 1; each within `tol` bp. A joined segment spans the
#' reference and read ranges of its rows, and keeps the other columns of its first row. All other
#' rows are left as they are: other chromosome or strand (e.g. fold-backs), no read overlap (e.g.
#' a tandem duplication junction), or a reference step that the read overlap does not explain.
#'
#' Known limit: the overlap and the placement are computed from the smoothed read coordinates, so a
#' long record's net small indels shift the expected placement (a same-placement continuation after
#' a record with many net deletions can be missed; it then stays as a step-back). Only the previous
#' row (or the segment being built) is compared, so a record that sorts between two same-placement
#' records blocks their join.
#' @noRd
join_same_placement <- function(dt, tol = 50, verbose = TRUE) {
	n <- nrow(dt)
	if (n < 2)
		return(dt)
	qn  <- dt$qname
	chr <- as.character(dt$seqnames)
	str <- as.character(dt$strand)
	qs  <- dt$links.x.ranges.start; qe <- dt$links.x.ranges.end
	rs  <- dt$start; re <- dt$end
	grp <- integer(n)
	grp[1] <- 1L
	cq <- qe[1]; cs <- rs[1]; ce <- re[1]  # current segment: last read base, reference start, end
	for (i in 2:n) {
		o <- cq - qs[i] + 1
		join <- qn[i] == qn[i - 1] && chr[i] == chr[i - 1] && str[i] == str[i - 1] && o > 0 &&
			abs(if (str[i] == "-") re[i] - (cs + o - 1) else rs[i] - (ce - o + 1)) <= tol
		if (join) {
			grp[i] <- grp[i - 1]
			cq <- max(cq, qe[i]); cs <- min(cs, rs[i]); ce <- max(ce, re[i])
		} else {
			grp[i] <- grp[i - 1] + 1L
			cq <- qe[i]; cs <- rs[i]; ce <- re[i]
		}
	}
	if (verbose)
		message('>>> joined ', n - grp[n], ' segment(s) to the one before (same reference placement)')
	if (grp[n] == n)
		return(dt)
	# one row per segment: the first row, with the union of its rows' reference and read ranges
	span <- data.table(grp, rs, re, qs, qe)[, .(rs = min(rs), re = max(re),
		qs = min(qs), qe = max(qe)), by = grp]
	out <- dt[!duplicated(grp)]
	out[, `:=`(start = span$rs, end = span$re,
		links.y.ranges.start = span$rs, links.y.ranges.end = span$re,
		links.y.ranges.width = span$re - span$rs + 1L,
		links.x.ranges.start = span$qs, links.x.ranges.end = span$qe,
		links.x.ranges.width = span$qe - span$qs + 1L)]
	out
}


#' @name get.readL
#' @title get.readL
#'
#' @description
#' outputs read length distribution and mean read length from reads (just uses $qwidth param)
#'
#' @param reads GRanges or GRangesList of reads
#' @return list with read length distribution and mean read length
#' @author Andrew Ma
#' @export
get.readL <- function(reads){
	if(inherits(reads,'GRangesList') | inherits(reads, 'CompressedGRangesList')){
		reads.gr <- grl.unlist(reads)
	}
	else if(inherits(reads, 'GRanges')){
		reads.gr <- reads
	}
	else{
		stop("reads must be a GRanges or GRangesList object")
	}

	# Get read length distribution and average read length
	reads.gr <- reads.gr[!is.na(mcols(reads.gr)$qwidth)]      # first remove NA qwidth entries
	u.reads.gr <- reads.gr[!duplicated(mcols(reads.gr)$qname)]    # dedup by qname
	# a read's length is the longest of its records (a secondary alignment can carry no
	# sequence, qwidth 0)
	read.lengths <- as.vector(tapply(mcols(reads.gr)$qwidth, mcols(reads.gr)$qname, max)[
		as.character(mcols(u.reads.gr)$qname)])
	mean.read.length <- mean(read.lengths)

	read.lengths.ls <- read.lengths
	names(read.lengths.ls) <- mcols(u.reads.gr)$qname

	return(list(read.lengths.ls = read.lengths.ls, mean.read.length = mean.read.length))
}


#' @name edgefix
#' @title edgefix
#'
#' @description
#' fills in missing edge cn (NA after disjoin), then loosefixes output before returning
#'
#' @param gg gGraph object to paste edge CN's onto
#' @return gGraph object with pasted edge CN's
#' @author Andrew Ma
#' @export
edgefix <- function(gg){
	if(!inherits(gg, 'gGraph')) stop("gg must be a gGraph object")

	fix.edges <- gg$edges[is.na(cn)]$dt$edge.id
	fix.nodes <- gg$edges[fix.edges]$dt$n1        # taking cn from origin node of edge
	cn.edges <- gg$nodes[fix.nodes]$dt$cn

	new.gg <- gg$copy
	new.gg$edges[fix.edges]$mark(cn = cn.edges)
	new.gg <- loosefix(new.gg)

	return(new.gg)
}



#' @name get.freeze
#' @title get.freeze
#'
#' @description
#' Gets nodes with only REF edges to be frozen in sample.gwalks; returns a vector of the node id's
#'
#' @param gg gGraph object to get frozen nodes from
#' @return vector of node id's to be frozen
#' @author Andrew Ma
#' @export
get.freeze <- function(gg){
	if(!inherits(gg, 'gGraph')) stop("gg must be a gGraph object")

	samp.nodes <- as.vector(as.matrix(gg$edges$dt[gg$edges$dt$type=="ALT",.(n1,n2)]))
	freeze.nodes <- setdiff(gg$nodes$dt$node.id,samp.nodes)

	return(freeze.nodes)
}



#' @name map.fine
#' @title map.fine
#'
#' @description
#' maps gWalks to a finer reference gGraph's node.id's (e.g. read-disjoined ref graph)
#' and returns a new gWalk object with the finer node.id's
#'
#' @param gws gWalk object to be mapped
#' @param gg gGraph object to map to
#' @param return.gw logical, if TRUE returns a new gWalk object, if FALSE returns a list of mapped
#' snode.id's
#' @param minsize minimum size of a node to be included in the output
#' @param cuts (default = NULL) optional graph cuts with a `snap.win` column
#' (`disjoin_graph()$dis.bps`, see [read_snap_windows()]); if given, the junction-side ends of the
#' read segments are first snapped onto them ([snap_read_ends()]). NULL maps the read coordinates
#' as they are.
#' @return list of mapped snode.id's or a new gWalk object
#' @author Andrew Ma
#' @export
map.fine <- function(gws, gg, minsize=0, return.gw = TRUE, cuts = NULL){
	if(!inherits(gws, 'gWalk')) stop("gws must be a gWalk object")
	if(!inherits(gg, 'gGraph')) stop("gg must be a gGraph object")

	qq <- grl.unlist(gws$grl)     # coarse nodes, grl.ix = read walk, grl.iix = node in walk
	# move junction-side read ends onto their graph cut
	if (!is.null(cuts)) qq <- snap_read_ends(qq, cuts)

	ov <- gr.findoverlaps(qq, gg$nodes$gr, ignore.strand = TRUE)    # we ignore gg's strands

	str <- as.character(strand(qq))[ov$query.id]
	strand(ov) <- str
	ov$walk <- qq$grl.ix[ov$query.id]   # walk id number
	ov$qname <- qq$qname[ov$query.id]   # walk name
	ov$pos <- qq$grl.iix[ov$query.id]   # position in walk
	ov$node.id <- gg$nodes$gr$node.id[ov$subject.id]   # node id in fine graph

	# now order by walk, coarse node in walk, then orient finer node id's by strand of coarse
	# node
	k <- fifelse(str == "-", -start(ov), start(ov))
	ov <- ov[order(ov$walk, ov$pos, k)]

	# add sign back in for snode.id's
	ov$snode.id <- fifelse( as.character(strand(ov))=="-",-ov$node.id,ov$node.id )

	# return snode.id's
	ovdt <- gr2dt(ov)
	snode.idlist = split(ovdt$snode.id, ovdt$qname)

	out <- snode.idlist

	if(return.gw){
		# instantiating a new gWalk object will overwrite the snode.ids
		# instead, we will store the mapped ids in $map.snode.id
		ov$map.node.id <- ov$node.id
		ov$map.snode.id <- ov$snode.id
		ov <- ov[which(width(ov) >= minsize)]      # filter out nodes below minsize
		out <- gW(grl = split(ov, ov$qname))
	}

	return(out)
}


#' Snap the junction-side ends of read segments onto graph cuts
#'
#' A read's segments are joined by read junctions. Each segment end that sits at such a junction
#' (the end of segment k < K and the start of segment k > 1, in read orientation) defines a
#' breakpoint in the `Junction$breakpoints` convention ('cut after'): a start-side end s gives
#' s - 1, an end-side end e gives e. As in [jct.filter()], the breakpoint is matched to the nearest
#' anchor cut on the same sequence (cuts with `snap.win = NA`, i.e. read-derived novel cuts, are
#' left out of the search); if it lies within that anchor's `snap.win` bp, the read end is moved
#' onto the cut (start-side s -> cut + 1, end-side e -> cut). An end is left alone if moving it
#' would empty the segment. Read ends that are not at a read junction are never moved. Breakpoints
#' that jct.filter absorbed into a precise anchor but lie more than `snap.win` bp from it (possible
#' only when `snap.precise` < `snap`; both are 100 by default) are deliberately not moved: they keep
#' their partial node.
#'
#' JaBbA graphs place '+' breakends 1 bp after the VCF POS (JaBbA's karyograph cuts after p on both
#' strands), while read alignments follow the VCF position; snapping absorbs this.
#'
#' Only anchors whose breakend orientation matches the read end's side are searched: a start-side
#' end snaps only to the cut of a '+' breakend (a segment that starts right after the cut), an
#' end-side end only to the cut of a '-' breakend (a segment that ends at the cut). The orientation
#' is the anchor cut's strand: the anchors of [disjoin_graph()] are the event graph's
#' `Junction$breakpoints`, whose strand [jct.filter()] keeps, and a cut that is the breakpoint of
#' breakends of both orientations appears once per strand. So of two opposite-orientation anchors
#' closer together than the window, a read end goes to the one on its own side even if the other
#' is nearer, and if the nearest anchor on its side is beyond that anchor's window the end is left
#' alone. An anchor with strand '*' (orientation unknown) can be reached from either side.
#'
#' @param qq GRanges of coarse read segments (`grl.unlist(gws$grl)`: `grl.ix` = read, `grl.iix` =
#' order in read)
#' @param cuts GRanges of width-1 cuts with integer column `snap.win` (bp; NA = never snap); the
#' strand of an anchor cut is its breakend orientation ('*' = unknown)
#' @return `qq` with snapped ranges (all metadata kept)
#' @author Andrew Ma
#' @keywords internal
snap_read_ends <- function(qq, cuts) {
	# JaBbA graphs place '+' breakends 1 bp after the VCF POS (JaBbA's karyograph cuts after p on
	# both strands), while read alignments follow the VCF position; snapping absorbs this
	if (is.null(cuts$snap.win)) stop("cuts need a snap.win column (see read_snap_windows())")
	a <- cuts[!is.na(cuts$snap.win)]
	if (!length(a) || !length(qq)) return(qq)
	# ori: breakend orientation of the anchor ('*' = unknown)
	A <- data.table(chr = as.character(seqnames(a)), pos = start(a),
		win = as.numeric(a$snap.win), ori = as.character(strand(a)))
	K <- ave(qq$grl.iix, qq$grl.ix, FUN = max)
	st <- as.character(strand(qq))
	s.j <- (qq$grl.iix > 1 & st == "+") | (qq$grl.iix < K & st == "-")  # junction-side start
	e.j <- (qq$grl.iix < K & st == "+") | (qq$grl.iix > 1 & st == "-")  # junction-side end
	chr <- as.character(seqnames(qq))
	# bp: read breakpoints ('cut after'); side: the anchor orientation that matches the read end;
	# returns the snapped breakpoints
	near <- function(bp, ix, side) {
		# only anchors on the read end's side
		As <- unique(A[A$ori %in% c(side, "*")], by = c("chr", "pos"))
		if (!nrow(As)) return(bp)
		setkeyv(As, c("chr", "pos"))
		Q <- data.table(chr = chr[ix], pos = bp, i = seq_along(bp))
		m <- As[Q, on = c("chr", "pos"), roll = "nearest",
			.(i = i.i, apos = x.pos, win = x.win)]
		hit <- !is.na(m$apos) & abs(m$apos - bp[m$i]) <= m$win
		out <- bp
		out[m$i[hit]] <- m$apos[hit]
		out
	}
	s <- start(qq)
	e <- end(qq)
	ns <- s
	ne <- e
	# a segment start meets a '+' breakend, a segment end a '-' breakend
	if (any(s.j)) ns[s.j] <- near(s[s.j] - 1L, which(s.j), "+") + 1L
	if (any(e.j)) ne[e.j] <- near(e[e.j], which(e.j), "-")
	bad <- ns > ne
	ns[bad] <- s[bad]
	ne[bad] <- e[bad]
	ranges(qq) <- IRanges(ns, ne, names = names(qq))
	qq
}


#' Read-snapping windows for the cuts of a disjoined event graph
#'
#' Annotates the cuts returned by [jct.filter()] with the distance within which [snap_read_ends()]
#' moves a read's junction-side end onto them. Only anchors (cuts that come from the event graph's
#' ALT junctions) attract reads; read-derived novel cuts get `NA`. An anchor is *imprecise* if
#' every ALT junction with a breakend there is flagged `IMPRECISE = TRUE` or has
#' `EVDNC == "DSCRD"` (SV-caller VCF fields kept on the event graph's ALT edges:
#' discordant-pair-only calls whose coordinates are approximate); it then gets `snap` bp. All other
#' anchors, including those whose precision is unknown (no such fields), count as precise and get
#' `snap.precise` bp.
#'
#' @param dis.bps GRanges of cuts from [jct.filter()] (column `anchor`; may be absent if there were
#' no anchors)
#' @param e.gg event gGraph whose ALT junctions gave the anchors
#' @param snap window (bp) for imprecise anchors, normally the `snap` used to build the cuts
#' @param snap.precise (default = 100) window (bp) for precise anchors; capped at `snap`, with a
#' warning when the cap changes it
#' @return `dis.bps` with logical column `precise` (NA for novel cuts) and integer column
#' `snap.win`
#' @author Andrew Ma
#' @export
read_snap_windows <- function(dis.bps, e.gg, snap, snap.precise = 100) {
	# a wider precise window could carry a read end across a novel cut
	if (snap.precise > snap) {
		warning("snap.precise (", snap.precise, ") capped at snap (", snap, ")")
		snap.precise <- snap
	}
	anc <- if (is.null(dis.bps$anchor)) rep(FALSE, length(dis.bps)) else
		dis.bps$anchor %in% TRUE
	prec <- rep(NA, length(dis.bps))
	j <- e.gg$junctions[type == "ALT"]
	if (length(j) && any(anc)) {
		jd <- j$dt
		imp <- if ("IMPRECISE" %in% names(jd)) as.logical(jd$IMPRECISE) %in% TRUE else
			rep(FALSE, nrow(jd))
		dsc <- if ("EVDNC" %in% names(jd)) as.character(jd$EVDNC) %in% "DSCRD" else
			rep(FALSE, nrow(jd))
		be <- grl.unlist(j$grl)
		## breakend -> breakpoint as in Junction$breakpoints: '+' at q -> q - 1, '-' at
		## q -> q
		B <- data.table(chr = as.character(seqnames(be)),
			pos = start(be) - (as.character(strand(be)) == "+"),
			precise = !(imp | dsc)[be$grl.ix])[, .(precise = any(precise)),
			by = c("chr", "pos")]
		m <- match(paste(as.character(seqnames(dis.bps)), start(dis.bps)),
			paste(B$chr, B$pos))
		prec[anc] <- ifelse(is.na(m[anc]), TRUE, B$precise[m[anc]])  # unknown -> precise
	}
	dis.bps$precise <- prec
	dis.bps$snap.win <- ifelse(anc,
		ifelse(prec %in% FALSE, as.integer(snap), as.integer(snap.precise)), NA_integer_)
	dis.bps
}


#' @name jaccard
#' @title jaccard
#'
#' @description
#' computes the Jaccard index between two sets (formerly `jac` in matools)
#'
#' @param a (vector) first set
#' @param b (vector) second set
#' @return Jaccard index
#' @author Andrew Ma
#' @export
jaccard <- function(a, b) length(intersect(a, b)) / length(union(a, b))



#' @name jct.cluster
#' @title jct.cluster
#' @description
#' collapse a set of breakpoints into representative cut positions
#'
#' @param bp GRanges of width-1 breakpoints
#' @param gap (default = 50) integer for largest gap size to collapse
#' @param min.support (default = 3) integer for minimum number of breakpoints to support a cluster
#' @param ignore.strand (default = TRUE) logical for whether to ignore strand when collapsing
#' @return GRanges of collapsed breakpoints with metadata col `support` indicating number of
#' breakpoints supporting each collapsed breakpoint
#' @author Andrew Ma
#' @export
jct.cluster <- function(bp, gap = 50, min.support = 3L, ignore.strand = TRUE) {
	stopifnot(inherits(bp, "GRanges"))
	b   <- granges(bp)                                  # drop mcols, keep seqnames/strand
	if (length(b) == 0L) {                              # nothing to cluster
		out <- b
		out$support <- integer(0)
		return(out)
	}
	cl  <- GenomicRanges::reduce(b, min.gapwidth = gap, with.revmap = TRUE,
		ignore.strand = ignore.strand)
	rv  <- cl$revmap  # IntegerList: which breakends -> each cluster
	pos <- start(b)                                     # width-1 => start == breakpoint
	med <- vapply(rv, function(ix) as.integer(round(median(pos[ix]))), integer(1L))
	keep <- lengths(rv) >= min.support
	out  <- GRanges(seqnames(cl), IRanges(med, width = 1L),
		strand = if (ignore.strand) "*" else strand(cl))[keep]
	out$support <- lengths(rv)[keep]
	out
}



#' @name jct.filter
#' @title jct.filter
#'
#' @description
#' snap read breakpoints onto authoritative anchors first, then gap-cluster the rest
#'
#' @param bp GRanges of width-1 breakpoints
#' @param anchors GRanges of width-1 breakpoints to snap onto first
#' @param snap (default = 100) integer for maximum distance to first snap read breakpoints to
#' anchors
#' @param gap (default = 50) integer for largest gap size to collapse
#' @param min.support (default = 3) integer for minimum number of breakpoints to support a cluster
#' @param ignore.strand (default = TRUE) logical for whether to ignore strand when collapsing
#' @param keep.unsupported.anchors (default = TRUE) logical for whether to keep anchors with no
#' snapped breakpoints
#' @return GRanges of collapsed breakpoints with support mcol
#' @author Andrew Ma
#' @export
jct.filter <- function(bp, anchors, snap = 100, gap = 50, min.support = 3L,
	ignore.strand = TRUE,
	keep.unsupported.anchors = TRUE) {
	b <- granges(bp)
	a <- granges(anchors)
	seqlengths(b) <- NA       # tends to error, seqlengths unnecessary anyways
	seqlengths(a) <- NA

	if (length(a) == 0L)                                   # no anchors -> plain collapse
		return(jct.cluster(b, gap, min.support, ignore.strand))

	## nearest anchor for each read breakpoint, then absorb those within `snap`
	nn  <- nearest(b, a, ignore.strand = ignore.strand)    # index into `a`, NA if none
	d   <- rep(Inf, length(b))
	hit <- !is.na(nn)
	d[hit] <- distance(b[hit], a[nn[hit]], ignore.strand = ignore.strand)
	absorbed <- hit & d <= snap   # use a larger snap threshold to weigh existing anchors more

	## anchors keep their EXACT position; support = # reads that snapped to them
	a$support <- tabulate(nn[absorbed], nbins = length(a))
	a$anchor  <- TRUE
	anchor.out <- if (keep.unsupported.anchors) a else a[a$support > 0L]

	## leftover reads (not near any anchor) cluster among themselves as before
	novel <- jct.cluster(b[!absorbed], gap = gap, min.support = min.support,
		ignore.strand = ignore.strand)
	novel$anchor <- rep(FALSE, length(novel))  # also when empty, so c() sees matching mcols

	c(anchor.out, novel)
}


#' Event graph
#'
#' Imports a pair's complex gGraph, disjoins it on the (padded) event footprint and returns the
#' simplified, loosefixed event subgraph.
#'
#' @param pr pair id
#' @param eid event id (ev.id in the graph's meta$events)
#' @param pairs.dt data.table keyed/queryable by `pair` with a `complex` column (path to gGraph rds)
#' @param ftpad (default = 1e4) minimum padding added to the event footprint (bp)
#' @param ftpad.frac (default = 0.1) fraction of the total footprint width (all ranges summed); the
#' pad is max(ftpad, ftpad.frac x width), the same on every range; 0 gives the fixed ftpad
#' @return list with `e.gg` (event gGraph) and `e.gr` (padded footprint GRanges)
#' @author Andrew Ma
#' @export
event_graph <- function(pr, eid, pairs.dt, ftpad = 1e4, ftpad.frac = 0.1) {
	message("importing graph for ", pr, " event ", eid,"...")
	pr.gg <- readRDS(pairs.dt[pair == pr, complex])
	## chromosome lengths come from the graph itself (graph_seqlengths()), not from a default
	## genome
	e.gr <- pr.gg$meta$events[ev.id == eid]$footprint %>%
		parse.gr(seqlengths = GenomeInfoDb::seqlengths(pr.gg$nodes$gr)) %>%
		graph_seqlengths(pr.gg)
	## pad = the larger of ftpad and ftpad.frac of the total footprint width (all ranges summed),
	## the same pad on every range; trim() keeps it inside the chromosomes
	pad <- max(ftpad, round(ftpad.frac * sum(as.numeric(GenomicRanges::width(e.gr)))))
	message("footprint pad: ", pad, " bp")
	e.gr <- GenomicRanges::trim(e.gr + pad)
	message("disjoining event...")
	e.gg <- pr.gg$copy$disjoin(e.gr) %&% e.gr
	e.gg$simplify()
	loosefix(e.gg)
	list(e.gg = e.gg, e.gr = e.gr)
}

#' How a bam's chromosome names differ from a GRanges' ("chr" prefix)
#'
#' @param gr GRanges (e.g. the event footprint)
#' @param bam path to a bam
#' @return "none" if some seqlevel of `gr` is in the bam header (or no rule helps), "add" if the bam
#' names are the graph names with "chr" prepended, "strip" if they are the graph names without
#' "chr"
#' @noRd
chr_style <- function(gr, bam) {
	bl <- GenomeInfoDb::seqlevels(Rsamtools::BamFile(bam))
	gl <- as.character(unique(GenomicRanges::seqnames(gr)))
	if (any(gl %in% bl)) return("none")
	if (any(paste0("chr", gl) %in% bl)) return("add")
	if (any(sub("^chr", "", gl) %in% bl)) return("strip")
	"none"
}

#' Rename chromosome names with a style from chr_style(); `back = TRUE` undoes it
#' @noRd
chr_rename <- function(x, style, back = FALSE) {
	if ((style == "add") != back) paste0("chr", x) else sub("^chr", "", x)
}

#' Read walks for an event
#'
#' Reads long reads overlapping the event footprint from the tumor ONT bam, smooths their cigars and
#' converts them to a simplified gWalk (one walk per read). A record that overlaps two windows of
#' the footprint is fetched once per window; the identical copies are dropped, keeping one. The same
#' key (qname, flag, position, strand and cigar) also drops records stored twice in the bam itself.
#'
#' @param pr pair id
#' @param e.gr GRanges footprint to read
#' @param pairs.dt data.table with `pair` and `tumor_bam_ont` columns
#' @param pad (default = 50) indel size threshold passed to smooth.cigar
#' @return list with `e.rs` (smoothed read GRanges) and `e.gw` (read gWalk)
#' @author Andrew Ma
#' @export
read_walk <- function(pr, e.gr, pairs.dt, pad = 50) {
	message("importing reads...")
	bam  <- pairs.dt[pair == pr, tumor_bam_ont]
	sty  <- chr_style(e.gr, bam)  # graph and bam may differ in the "chr" prefix
	q.gr <- e.gr
	if (sty != "none")
		GenomeInfoDb::seqlevels(q.gr) <- chr_rename(GenomeInfoDb::seqlevels(q.gr), sty)
	e.r  <- read.bam(bam, gr = q.gr,
		stripstrand = FALSE, isPaired = FALSE, pairs.grl = FALSE,
		ignore.indels = FALSE, tag = c("SA"))
	## read.bam() fetches each window of q.gr on its own, so a record that overlaps two windows
	## comes back twice (identical copies) and would put its segments twice into the read's walk:
	## keep one copy. The same key also drops records stored twice in the bam itself and, with
	## stripstrand = FALSE, the double fetches of opposite-strand windows. The key is the whole
	## record, not the read name (a read's primary and supplementary records share the name and
	## are all kept); end() is not in the key because read.bam's end ignores '='/'X' cigar ops.
	if (length(e.r)) {
		dup <- duplicated(data.table(qname = e.r$qname, flag = e.r$flag,
			seqnames = as.character(GenomicRanges::seqnames(e.r)),
			start = GenomicRanges::start(e.r),
			strand = as.character(GenomicRanges::strand(e.r)), cigar = e.r$cigar))
		message("dropping ", sum(dup),
			" duplicate record(s) (same qname, flag, position, strand and cigar)")
		e.r <- e.r[!dup]
	}
	## the reads go back to the graph's naming, so everything downstream sits in graph names
	if (sty != "none")
		GenomeInfoDb::seqlevels(e.r) <- chr_rename(GenomeInfoDb::seqlevels(e.r), sty,
			back = TRUE)
	## reads with no sequence at all (e.g. a minimap2 secondary alignment, SEQ '*') have length
	## 0: drop them
	if (length(e.r)) {
		qmax <- tapply(e.r$qwidth, e.r$qname, function(w) max(w, na.rm = TRUE))
		zero <- names(qmax)[is.finite(qmax) & qmax == 0]
		message("dropping ", length(zero), " zero-length read(s) (no sequence) of ",
			length(qmax))
		e.r <- e.r[!e.r$qname %in% zero]
	}
	e.rs <- smooth.cigar(e.r, smooth.thresh = pad)
	message("converting to walks...")
	e.gw <- alignments2gw(e.rs, ignore.overlaps = TRUE)$simplify(by = "qname")
	list(e.rs = e.rs, e.gw = e.gw)
}

#' Disjoin the event graph on read breakpoints
#'
#' Filters read-derived ALT breakpoints against the event graph's ALT breakpoints (jct.filter),
#' breaks the event nodes at them and fixes missing edge copy numbers.
#'
#' @param e.gg event gGraph
#' @param e.gw read gWalk
#' @param snap integer, max distance to snap read breakpoints to event-graph anchors; also the
#' read-end snapping window of imprecise anchors (see [read_snap_windows()])
#' @param pad (default = 50) gap used to cluster novel breakpoints
#' @param snap.precise (default = 100) read-end snapping window (bp) of precise anchors (see
#' [read_snap_windows()]); does not change the cuts
#' @param min.support (default = 3) minimum number of read breakpoints that make a novel
#' breakpoint (one away from every anchor), passed to [jct.filter()]
#' @return list with `e.dis` (disjoined gGraph) and `dis.bps` (GRanges of breakpoints with
#' `support`, `anchor`, `precise` and `snap.win`)
#' @author Andrew Ma
#' @export
disjoin_graph <- function(e.gg, e.gw, snap, pad = 50, snap.precise = 100, min.support = 3L) {
	e.r.gg  <- e.gw$graph
	message("filtering junctions...")
	dis.bps <- jct.filter(bp = gr.start(e.r.gg$junctions[type == "ALT"]$breakpoints),
		anchors = gr.start(e.gg$junctions[type == "ALT"]$breakpoints),
		snap = snap,
		gap = pad, min.support = min.support, ignore.strand = TRUE,
		keep.unsupported.anchors = TRUE)
	new.bps.n <- sum(mcols(dis.bps)$anchor==F)
	message(paste0("introducing ",new.bps.n," new breakpoints..."))
	dis.nodes <- gr.breaks(bps = dis.bps, query = e.gg$nodes$gr) %>%
		gr.stripstrand %>% .[, c()]
	e.dis <- edgefix(gg = e.gg$copy$disjoin(dis.nodes))
	# for map_reads()
	dis.bps <- read_snap_windows(dis.bps, e.gg, snap = snap, snap.precise = snap.precise)
	list(e.dis = e.dis, dis.bps = dis.bps)
}

#' Sample karyotypes from a graph
#'
#' Samples karyotypes (gWalks) from a gGraph with sample.gwalks, optionally freezing nodes that only
#' have REF edges; deterministic given `seed`.
#'
#' @param e.dis gGraph to sample from
#' @param n (default = 1e3) number of walks to sample
#' @param seed (default = 1) random seed
#' @param freeze (default = TRUE) freeze nodes with only REF edges (get.freeze)
#' @return named list (kar_1, kar_2, ...) of sampled karyotypes
#' @author Andrew Ma
#' @export
sample_kars <- function(e.dis, n = 1e3, seed = 1, freeze = TRUE) {
	fn <- NULL
	if(freeze){fn <- get.freeze(e.dis)}
	set.seed(seed)
	e.kars <- sample.gwalks(e.dis, N = n, frozen.nodes = fn,
		remove.dups = TRUE, onlyhash = FALSE, keep.circular = FALSE)
	names(e.kars) <- paste0("kar_", seq_along(e.kars))
	message(paste0("sampled ", length(e.kars), " karyotypes"))
	e.kars
}

#' Map read walks onto a disjoined graph
#'
#' Maps read walks onto the finer node ids of a disjoined graph (map.fine) and builds the per-read
#' node 'words'.
#'
#' @param e.gw read gWalk
#' @param e.dis disjoined gGraph
#' @param minsize (default = 0) minimum node width kept
#' @param dis.bps (default = NULL) cuts of the disjoined graph (`disjoin_graph()$dis.bps`, with
#' `snap.win`); needed for read-end snapping
#' @param snap.reads (default = TRUE) snap the junction-side ends of the read segments onto their
#' anchor cut before mapping ([snap_read_ends()]); FALSE, or `dis.bps = NULL`, maps the read
#' coordinates as they are (the behaviour before snapping existed)
#' @return list with `gw` (mapped gWalk), `snodes` (list of signed node ids per read) and `words`
#' (list of 'a|b|c' strings per read)
#' @author Andrew Ma
#' @export
map_reads <- function(e.gw, e.dis, minsize = 0, dis.bps = NULL, snap.reads = TRUE) {
	cuts <- if (isTRUE(snap.reads) && !is.null(dis.bps)) dis.bps else NULL
	if (!is.null(cuts) && is.null(cuts$snap.win))
		stop("dis.bps has no snap.win column: annotate it with read_snap_windows() or use snap.reads = FALSE")
	message("mapping read nodes to disjoined graph, dropping nodes < ", minsize, "bp",
		if (!is.null(cuts)) ", snapping read junction ends to anchors", "...")
	e.map.gw     <- map.fine(e.gw, e.dis, minsize = minsize, return.gw = TRUE, cuts = cuts)
	message("getting words...")
	e.map.snodes <- lapply(e.map.gw$grl, function(gr) gr$map.snode.id)
	names(e.map.snodes) <- e.map.gw$dt$name
	e.map.words  <- lapply(e.map.snodes, function(s) paste0(s, collapse = "|"))
	list(gw = e.map.gw, snodes = e.map.snodes, words = e.map.words)
}

#' Read word probability distributions for karyotypes
#'
#' Computes, for each karyotype, the probability distribution of read words (readdist_probdist) and
#' counts observed reads that were not mapped by each karyotype. Formerly `probdists` in matools.
#'
#' @param e.kars list of karyotypes
#' @param readLs named vector of read lengths (get.readL()$read.lengths.ls)
#' @param obs_words observed read words
#' @param minsize (default = 0) minimum node width
#' @param mc.cores (default = 4) cores
#' @return list with `plist` (per-karyotype probabilities), `unmapped` (count per karyotype) and
#' `observed` (number of observed reads)
#' @author Andrew Ma
#' @export
kar_probdists <- function(e.kars, readLs, obs_words, minsize = 0, mc.cores = 4) {
	obs <- unlist(obs_words)
	message("computing prob dists for ", length(e.kars), " karyotypes, dropping nodes < ",
		minsize, "bp...")
	e.plist <- readdist_probdist(e.kars, readL_vec = readLs, minsize = minsize,
		mc.cores = mc.cores, obs_words = obs)
	names(e.plist) <- names(e.kars)
	message("checking for unmapped observed reads...")
	um.pl <- readdist_probdist(e.kars, readL_vec = readLs, minsize = minsize,
		mc.cores = mc.cores, obs_words = NULL)
	um.n <- vapply(um.pl, function(p) sum(!obs %in% names(p)), integer(1))
	if (any(um.n > 0)) {
		message(sum(um.n > 0), " karyotypes assigned bkgd probs to unmapped reads ",
			"(median = ", median(um.n), " unmapped reads)")
	}
	list(plist = e.plist, unmapped = um.n, observed = length(obs))
}

#' Score karyotypes by read log-likelihood
#'
#' Sums the log probability of the observed read words under each karyotype. Formerly `score` in
#' matools (renamed to avoid BiocGenerics::score).
#'
#' @param pd output of kar_probdists
#' @param e.map.words list of observed words per read (map_reads()$words)
#' @param pr pair id
#' @param eid event id
#' @return data.table with pair, ev.id, kar, sumloglik, unmapped, observed
#' @author Andrew Ma
#' @export
score_kars <- function(pd, e.map.words, pr, eid) {
	obs <- unlist(e.map.words)
	data.table(pair = pr, ev.id = eid, kar = names(pd$plist),
		sumloglik = vapply(pd$plist, function(p) sum(log(p[obs])), numeric(1)),
		unmapped = pd$unmapped, observed = rep(pd$observed,length(pd$plist)))
}

#' Load a built event
#'
#' Loads the stored outputs of build_event for one pair/event from a manifest and checks karyotypes,
#' probability dists and likelihoods are aligned.
#'
#' @param pr pair id
#' @param eid event id
#' @param prdt manifest data.table, or path to an rds of one (columns pair, ev.id, event_g,
#' read_gws, disjoin, samp_kars, map, probdists, loglik)
#' @return list with the event graph, reads, disjoined graph, karyotypes, mapping, probability dists
#' and likelihood table
#' @author Andrew Ma
#' @export
load_event <- function(pr, eid, prdt){
	if (is.character(prdt)) prdt <- readRDS(prdt)          # accept path or table
	r <- prdt[pair == pr & ev.id == eid]
	stopifnot(nrow(r) == 1L)
	g   <- readRDS(r$event_g)      # list(e.gg, e.gr)
	rd  <- readRDS(r$read_gws)     # list(e.rs, e.gw)
	dj  <- readRDS(r$disjoin)      # list(e.dis, dis.bps)
	pd <- readRDS(r$probdists)     # list(plist, unmapped, observed)
	ev <- list(pr=r$pair, eid=r$ev.id,
		e.gg=g$e.gg, e.gr=g$e.gr,
		e.gw=rd$e.gw, e.rs=rd$e.rs,
		e.dis=dj$e.dis, dis.bps=dj$dis.bps,
		e.kars=readRDS(r$samp_kars),
		map=readRDS(r$map),  # mapped to disjoined nodes list(gw, snodes, words)
		e.plist=pd$plist,                        # prob dists for each sampled kar
		e.ll.dt=fread(r$loglik))                 # likelihoods of reads for each kar
	stopifnot(length(ev$e.kars) == length(ev$e.plist),
		length(ev$e.plist) == nrow(ev$e.ll.dt))   # kars x plist x ll aligned
	ev
}

#' Compare two ranked karyotypes
#'
#' Computes the log-likelihood ratio of two ranked karyotypes of a built event, the most
#' differentiating / least informative / ALT-spanning reads and a sampled-read null distribution of
#' the LLR. Saves the full result to OUTDIR and returns a summary row.
#'
#' @param pr pair id
#' @param eid event id
#' @param prdt manifest data.table or path
#' @param rank.a (default = 1) rank of karyotype a (by sumloglik)
#' @param rank.b (default = -1) rank of karyotype b; negative counts from the worst
#' @param OUTDIR directory to save the compare_rank_*.rds
#' @param NSAMP (default = 1000) number of sampled read sets
#' @param PAD (default = 50) bp tolerance for ALT-junction-spanning reads
#' @param seed (default = NULL) if not NULL, set.seed(seed) right before the sampled-read null
#' distribution
#' @param support.th (default = 1e-12) probability above which a word counts as produced by a
#' karyotype; words a karyotype does not produce only get the background pseudocount (1e-10
#' counts, i.e. ~1e-16 after normalising)
#' @return one-row data.table of scalar summaries (comp.llr, samp.* means/sds, error_rate, N.mapped,
#' ...); N.mapped = number of observed reads whose word karyotype a or b produces (probability >
#' support.th), the size of each sampled read set
#' @author Andrew Ma
#' @export
compare_kars_data <- function(pr, eid, prdt, rank.a = 1, rank.b = -1,
	OUTDIR, NSAMP = 1000, PAD = 50, seed = NULL, support.th = 1e-12) {
	# Note: NSAMP and PAD here are defaults for the sampled-read LLR distribution and the
	# ALT-junction-spanning read selection
	# (They are distinct from the $nsamp and $pad specified in the config)
	message(">>> loading results for ", pr, " event ", eid, " from ", OUTDIR)
	e   <- load_event(pr, eid, prdt)
	ord <- order(-e$e.ll.dt$sumloglik)
	idx <- function(r) if (r < 0) ord[length(ord) + r + 1] else ord[r]
	ia <- idx(rank.a)
	ib <- idx(rank.b)
	ka <- e$e.ll.dt$kar[ia]
	kb <- e$e.ll.dt$kar[ib]

	message("calculating llr for ", ka, " vs ", kb, "...")
	p <- e$e.plist[[ka]]
	q <- e$e.plist[[kb]]
	stopifnot(identical(names(p),names(q)))
	d <- log(p) - log(q)
	dll.dt <- data.table(dll = d[unlist(e$map$words)], word = unlist(e$map$words))

	## ------------ show top differentiating reads vs. uninformative reads ------------------ ##
	# canonical key invariant to RC (RC = -rev): min(fwd, -rev)
	rc_canon <- function(w) {
		s <- as.integer(strsplit(w, "\\|")[[1]])
		r <- paste(-rev(s), collapse = "|")
		if (w <= r) w else r
	}
	# rank words by dll, collapse RC pairs to one canonical orientation
	message("identifying some useful reads...")
	word.dll <- d[unique(unlist(e$map$words))]          # word -> dll (unique words)
	canon    <- vapply(names(word.dll), rc_canon, character(1))
	ord      <- order(-word.dll)
	top.words   <- names(word.dll)[ord][!duplicated(canon[ord])][1:5]           # decreasing -LL
	all.uninf.words <- names(word.dll)[order(abs(word.dll))]  # increasing |LL|
	# filter to those with |LL| < 1 -- interpret these w/ grain of salt
	all.uninf.words <- all.uninf.words[abs(word.dll[all.uninf.words]) < 1]
	uninf.words <- setdiff(all.uninf.words, top.words)[1:5]
	# just get the first read matching each chosen word (multiple reads can map to a word)
	first_read <- function(w) names(e$map$words)[match(w, unlist(e$map$words))]
	top.reads   <- vapply(top.words,   first_read, character(1))
	uninf.reads <- vapply(uninf.words, first_read, character(1))
	all.uninf.reads <- vapply(all.uninf.words, first_read, character(1))
	# also show top ALT junction-spanning reads
	message("identifying ALT-junction-spanning reads w/in ", PAD, "bp...")
	read.gg <- e$map$gw$graph
	evt.jj  <- e$e.dis$junctions[type == "ALT"]
	ov      <- as.data.table(ra.overlaps(read.gg$junctions$grl, evt.jj$grl, pad = PAD))
	ov      <- ov[complete.cases(ov)]       # remove NAs
	if (nrow(ov) == 0) {
		message("no ALT-junction-spanning reads")
		alt.reads <- character(0)
	} else {
		span.reads <- unique(mcols(grl.unlist(read.gg$junctions$grl[ov$ra1.ix]))$qname)
		# ALT words, restricted to spanning reads, collapsed RC
		span.words <- unlist(e$map$words[span.reads])
		canon.s    <- vapply(span.words, rc_canon, character(1))
		alt.words  <- span.words[!duplicated(canon.s)]
		alt.words  <- alt.words[order(-abs(d[alt.words]))]      # rank by dll
		# up to 5 — may be fewer
		alt.words  <- alt.words[seq_len(min(5, length(alt.words)))]
		names(alt.words) <- NULL
		alt.reads  <- vapply(alt.words, first_read, character(1))
	}

	## ------------------------- sampled read null distributions ---------------------------- ##
	# observed reads whose word kar a or kar b produces (rest have background probability only)
	N.mapped <- sum((p > support.th | q > support.th)[unlist(e$map$words)])
	message("sampling ", NSAMP, " read sets of size ", N.mapped, "...")
	ll <- function(s) c(a = sum(log(p[s])), b = sum(log(q[s])))
	if (!is.null(seed)) set.seed(seed)
	p.samp <- vapply(1:NSAMP, function(x) ll(sample(names(p), N.mapped, prob=p, replace=TRUE)),
		numeric(2))
	q.samp <- vapply(1:NSAMP, function(x) ll(sample(names(q), N.mapped, prob=q, replace=TRUE)),
		numeric(2))
	pr_ratios <- p.samp["a",] - p.samp["b",]
	qr_ratios <- q.samp["a",] - q.samp["b",]
	err <- (sum(pr_ratios <= 0) + sum(qr_ratios >= 0)) / (2*NSAMP)
	pq  <- data.table(ratio = c(pr_ratios, qr_ratios), type = rep(c(ka,kb), each = NSAMP))

	res <- list(
		pr = pr, eid = eid, kar.a = ka, kar.b = kb, rank.a = rank.a, rank.b = rank.b,
		dll.dt = dll.dt,
		top.reads = top.reads, uninf.reads = uninf.reads,
		all.uninf.reads = all.uninf.reads, alt.reads = alt.reads,
		pq = pq, err = err, N.mapped = N.mapped,
		comp.llr = sum(dll.dt$dll),
		samp.avg.ll.a = mean(p.samp["a",]), samp.avg.ll.b = mean(q.samp["b",]),
		samp.sd.ll.a  = stats::sd(p.samp["a",]),   samp.sd.ll.b  = stats::sd(q.samp["b",]),
		samp.avg.llr = mean(pq$ratio), samp.sd.llr = stats::sd(pq$ratio))
	message("saving results for ", pr, " event ", eid, " to ", OUTDIR)
	staveRDS(res, file.path(OUTDIR, paste0("compare_rank_", rank.a, "v", rank.b, "_", pr, "_",
		eid, ".rds")))

	# return the scalar summary row
	data.table(pr = pr, eid = eid, kar.a = ka, kar.b = kb, rank.a = rank.a, rank.b = rank.b,
		comp.llr = res$comp.llr, samp.avg.ll.a = res$samp.avg.ll.a,
		samp.avg.ll.b = res$samp.avg.ll.b, samp.sd.ll.a = res$samp.sd.ll.a,
		samp.sd.ll.b = res$samp.sd.ll.b, samp.avg.llr = res$samp.avg.llr,
		samp.sd.llr = res$samp.sd.llr, error_rate = res$err, N.mapped = res$N.mapped)
}

#' Score an event's karyotype against other samples' graphs
#'
#' Disjoins the event and other pairs' graphs on a common set of breakpoints, samples karyotypes for
#' each and scores the observed reads under each.
#'
#' @param pr pair id
#' @param eid event id
#' @param prdt manifest data.table or path
#' @param pairs.dt data.table with `pair` and `complex` columns
#' @param PLOTDIR unused, kept for compatibility
#' @param OUTDIR directory for saved master_* rds files
#' @param rank.self (default = 1) rank of the self karyotype to use
#' @param minsize (default = 0) minimum node width
#' @param N_WALKS (default = 100) karyotypes sampled per graph
#' @param seed (default = 1) random seed
#' @param snap (default = 100) read-end snapping window of the event's imprecise anchors; should be
#' the `snap` the event was built with (see [read_snap_windows()]); callers that don't pass snap /
#' snap.precise / snap.reads rely on these defaults matching the settings the event was built with.
#' A warning is given if the stored disjoin has `snap.win` windows that differ from the recomputed
#' ones
#' @param snap.precise (default = 100) read-end snapping window of the event's precise anchors
#' @param snap.reads (default = TRUE) snap the junction-side read ends onto the event's own anchor
#' cuts (`dis.bps` of the stored disjoin; windows recomputed with [read_snap_windows()], so
#' disjoins stored without `snap.win` work) before mapping the reads onto the union partition, as
#' [map_reads()] does in [build_event()]. FALSE maps the raw read coordinates (the behaviour before
#' snapping existed).
#' @return list with `summary` (data.table), the saved file paths and `multi.kar.doc`
#' @author Andrew Ma
#' @export
score_others <- function(pr, eid, prdt, pairs.dt, PLOTDIR, OUTDIR,
	rank.self = 1, minsize = 0, N_WALKS = 100, seed = 1,
	snap = 100, snap.precise = 100, snap.reads = TRUE){
	if (is.character(prdt)) prdt <- readRDS(prdt)  # accept path or table, as load_event does
	e <- load_event(pr, eid, prdt)
	others.prs <- setdiff(prdt$pair, pr)

	message(pr,"_",eid," loaded, gathering graphs + building union disjoin...")
	o.raw <- setNames(lapply(others.prs, function(opr){
		og <- readRDS(pairs.dt[pair == opr, complex])
		og$simplify()
		g <- og$copy$disjoin(e$e.gr) %&% e$e.gr
		# tryCatch({loosefix(g)},error=function(e){message(opr,"\n",e)})            #
		# loosefix breaking on cn.x not found
		g
	}), others.prs)
	raw.graphs <- c(list(e$e.dis), o.raw)
	all.bps <- do.call(grbind, lapply(raw.graphs, function(g){
		g$junctions$breakpoints})) %>% gr.stripstrand %>% unique
	union.nodes <- gr.breaks(bps = all.bps, query = e$e.dis$nodes$gr) %>%
		gr.stripstrand %>% .[, c()]

	disjoin_on_union <- function(gg) {
		g <- gg$copy$disjoin(union.nodes)
		if(length(g$edges$dt$cn)==0 || is.null(g$edges$dt$cn)){
			origin.nodes <- g$edges$dt$n1
			g$edges$mark(cn = g$nodes[origin.nodes]$dt$cn)
		}
		g <- edgefix(g)
	}
	self.dis  <- disjoin_on_union(e$e.dis)
	other.dis <- lapply(o.raw, function(g) disjoin_on_union(g))

	master.dis    <- c(setNames(list(self.dis), pr), other.dis)
	disgraph.path <- file.path(OUTDIR, paste0("master_disjoin_", pr, "_", eid, ".rds"))
	message("saving disjoined graphs to ", disgraph.path)
	staveRDS(master.dis, file = disgraph.path)  # save disjoined graphs

	message("re-mapping reads onto union partition...")
	cuts <- NULL  # the event's own anchor cuts (all are node ends of self.dis)
	if (isTRUE(snap.reads)) {
		if (length(e$dis.bps)) {
			cuts <- read_snap_windows(e$dis.bps, e$e.gg, snap = snap,
				snap.precise = snap.precise)
			if (!is.null(e$dis.bps$snap.win) &&
				!identical(e$dis.bps$snap.win, cuts$snap.win))
				warning("read-snapping windows differ from those stored with the event (built with another snap / snap.precise?)")
		}
		else message("no stored event cuts (dis.bps): read ends not snapped")
	}
	map.u <- map_reads(e$e.gw, self.dis, minsize = minsize, dis.bps = cuts,
		snap.reads = !is.null(cuts))
	obs   <- unlist(map.u$words)

	message("re-sampling + ranking self karyotypes with new words...")
	# freeze = TRUE to avoid shuffling ref-only nodes
	self.gw <- sample_kars(self.dis, n = N_WALKS, seed = seed, freeze = TRUE)
	if (length(self.gw) == 1L) {
		k.self <- self.gw[[1]]
	} else {
		self.pd  <- readdist_probdist(self.gw,
			readL_vec = get.readL(e$e.rs)$read.lengths.ls,
			minsize = minsize, mc.cores = 4, obs_words = obs)
		self.sll <- vapply(self.pd, function(kp) sum(log(kp[obs])), numeric(1))
		k.self   <- self.gw[[ order(-self.sll)[rank.self] ]]  # rank 1 = best self kar
	}

	message("now sampling + scoring other events...")
	doc <- list()
	others <- lapply(others.prs, function(opr){
		o.dis <- other.dis[[opr]]
		fn <- get.freeze(o.dis)  # node.ids with only ref edges
		if (length(fn) == length(o.dis$nodes$gr)) {  # all ref-only -> nothing to shuffle
			message("all nodes frozen for ", opr, ", generating 1 karyotype...")
			nW <- 1L
			FREEZE <- FALSE
		} else {
			message("ALT jcts present for ", opr, ", sampling ", N_WALKS,
				" karyotypes...")
			nW <- N_WALKS
			FREEZE <- TRUE
		}
		gw <- sample_kars(o.dis, n = nW, seed = seed, freeze = FREEZE)
		if (length(gw) != 1L) {
			message("multiple karyotypes for ", opr, ", picking one at random...")
			set.seed(seed)
			pick <- sample(seq_along(gw), 1)
			doc[[opr]] <<- data.table(pair=pr, ev.id=eid, others=opr,
				n.kars=length(gw), picked=pick)
			gw <- gw[[pick]]
		} else gw <- gw[[1]]
		gw
	})
	names(others) <- others.prs

	master <- c(setNames(list(k.self), pr), others)
	master.karpath <- file.path(OUTDIR, paste0("master_kars_", pr, "_", eid, ".rds"))
	staveRDS(master, file = master.karpath)  # save karyotypes

	message("scoring master set...")
	pd <- readdist_probdist(master,
		readL_vec = get.readL(e$e.rs)$read.lengths.ls,
		minsize = minsize, mc.cores = 4, obs_words = obs)
	names(pd) <- names(master)
	master.pdpath <- file.path(OUTDIR, paste0("master_pd_", pr, "_", eid, ".rds"))
	staveRDS(pd, file = master.pdpath)  # save prob dists (not evaluated on reads)
	sll <- vapply(pd, function(kp) sum(log(kp[obs])), numeric(1))

	list(summary = data.table(pair=pr, ev.id=eid, sample=names(sll),
		is.self = names(sll)==pr, rank.self=rank.self,
		sumloglik=sll),
		disgraph.path = disgraph.path,
		master.karpath = master.karpath,
		master.pdpath = master.pdpath,
		multi.kar.doc = rbindlist(doc))
}

#' Build one event end to end
#'
#' Runs event_graph, read_walk, disjoin_graph, sample_kars, map_reads, kar_probdists and score_kars
#' for one pair/event and saves the outputs (rds files + loglik csv) in cfg$outdir. Skips if all
#' outputs exist unless force = TRUE.
#'
#' The settings that affect the results (cfg entries, else the function defaults) and the fastKar
#' version are saved as `settings_<pr>_<eid>.rds` next to the outputs. Reusing outputs whose stored
#' settings differ from `cfg` gives a warning naming the entries; outputs without stored settings
#' are reused with a message.
#'
#' @param pr pair id
#' @param eid event id
#' @param pairs.dt pairs data.table (columns pair, complex, tumor_bam_ont)
#' @param cfg list with outdir, snap, pad, ftpad, seed, nsamp, mc.cores, minsize; optional
#' snap.precise, snap.reads, ftpad.frac and min.support (if absent, the defaults of
#' disjoin_graph(), map_reads() and event_graph() apply)
#' @param force (default = FALSE) rebuild even if outputs exist
#' @return one-row manifest data.table of output paths
#' @author Andrew Ma
#' @export
build_event <- function(pr, eid, pairs.dt, cfg, force = FALSE) {
	fp  <- function(tag) file.path(cfg$outdir, paste0(tag, "_", pr, "_", eid, ".rds"))
	csv <- file.path(cfg$outdir, paste0("loglik_kars_", pr, "_", eid, ".csv"))
	row <- data.table(pair = pr, ev.id = eid,
		event_g = fp("event_g"), read_gws = fp("read_gws"),
		disjoin = fp("disjoin"), samp_kars = fp("samp_kars"),
		map = fp("map"), probdists = fp("probdists"), loglik = csv)

	# settings that affect the results, with the defaults the functions below would apply
	def <- function(key, f) if (is.null(cfg[[key]])) formals(f)[[key]] else cfg[[key]]
	settings <- list(snap = cfg$snap, pad = cfg$pad, ftpad = cfg$ftpad,
		ftpad.frac = def("ftpad.frac", event_graph),
		snap.precise = def("snap.precise", disjoin_graph),
		snap.reads = def("snap.reads", map_reads),
		min.support = def("min.support", disjoin_graph),
		nsamp = cfg$nsamp, seed = cfg$seed, minsize = cfg$minsize,
		version = as.character(utils::packageVersion("fastKar")))

	# rerun only what's missing (force = TRUE to rebuild)
	if (!force && all(file.exists(unlist(row[, !c("pair","ev.id")])))) {
		if (file.exists(fp("settings"))) {
			old <- readRDS(fp("settings"))
			changed <- Filter(function(k) !isTRUE(all.equal(old[[k]], settings[[k]])),
				names(settings))
			if (length(changed))
				warning(pr, "_", eid, ": cached outputs were built with different settings (",
					paste(changed, collapse = ", "), "); use force = TRUE to rebuild")
		} else message(pr, "_", eid, ": no stored settings with the cached outputs, not checked")
		message(pr, "_", eid, ": cached, skipping")
		return(row)
	}

	# optional cfg entries, else function defaults
	opt  <- function(keys) cfg[intersect(keys, names(cfg))]
	g    <- do.call(event_graph, c(list(pr, eid, pairs.dt, ftpad = cfg$ftpad), opt("ftpad.frac")))
	rd   <- read_walk(pr, g$e.gr, pairs.dt, pad = cfg$pad)
	dj   <- do.call(disjoin_graph, c(list(g$e.gg, rd$e.gw, snap = cfg$snap, pad = cfg$pad),
		opt(c("snap.precise", "min.support"))))
	kars <- sample_kars(dj$e.dis, n = cfg$nsamp, seed = cfg$seed, freeze = TRUE)
	rdst <- get.readL(rd$e.rs)
	map  <- do.call(map_reads, c(list(rd$e.gw, dj$e.dis, minsize = cfg$minsize,
		dis.bps = dj$dis.bps), opt("snap.reads")))
	pd  <- kar_probdists(kars, readLs = rdst$read.lengths.ls,
		obs_words = unlist(map$words), minsize = cfg$minsize, mc.cores = cfg$mc.cores)
	ll   <- score_kars(pd, map$words, pr, eid)

	message("likelihoods of reads calculated for ", pr, "_", eid, ", now saving results...")
	staveRDS(g, fp("event_g"))
	staveRDS(rd, fp("read_gws"))
	staveRDS(dj, fp("disjoin"))
	staveRDS(kars, fp("samp_kars"))
	staveRDS(map, fp("map"))
	staveRDS(pd, fp("probdists"))
	fwrite(ll, csv)
	staveRDS(settings, fp("settings"))
	row
}

#' Build many events
#'
#' Applies build_event over the rows of `events` and saves the manifest to cfg$prdir.
#'
#' @param events data.table with columns pair and ev.id
#' @param pairs.dt pairs data.table
#' @param cfg config list (as for build_event, plus prdir)
#' @param manifest_name (default = 'pairs.rds') manifest file name
#' @param force (default = FALSE) rebuild existing events
#' @param mc.events (default = 1) number of events built in parallel (parallel::mclapply); 1 =
#' sequential
#' @return manifest data.table, rows in the order of `events`
#' @author Andrew Ma
#' @export
build_events <- function(events, pairs.dt, cfg, manifest_name = "pairs.rds", force = FALSE,
	mc.events = 1) {
	.one <- function(i) build_event(events$pair[i], events$ev.id[i], pairs.dt, cfg,
		force = force)
	if (mc.events > 1) {
		res <- parallel::mclapply(seq_len(nrow(events)), .one, mc.cores = mc.events,
			# one fork per event: errors are attributed to the right event; keeps input
			# order
			mc.preschedule = FALSE)
		## a worker that dies returns NULL, which rbindlist() would silently drop: rerun
		## those here
		dead <- which(vapply(res, is.null, logical(1)))
		if (length(dead)) {
			message(length(dead),
				" parallel build_event job(s) returned no result; rerunning sequentially")
			res[dead] <- lapply(dead, function(i) try(.one(i), silent = TRUE))
		}
		bad <- vapply(res, inherits, logical(1), what = "try-error")
		if (any(bad)) stop("build_event failed for event(s) ",
			paste(which(bad), collapse = ", "), ": ", res[[which(bad)[1]]])
	} else {
		res <- lapply(seq_len(nrow(events)), .one)
	}
	m <- rbindlist(res)
	message("saving manifest to ", file.path(cfg$prdir, manifest_name))
	staveRDS(m, file.path(cfg$prdir, manifest_name))
	m
}

## ---- long-read distance / likelihood helpers (moved from comparisons.R / graphstats.R) ----

longread_probdist = function(gwlist, readL, minsize=0, background=1e-10, use.nodes=NULL, mc.cores=1,
	obs_words=NULL){
	if (is(gwlist, 'gWalk')){gwlist = list(gwlist)}
	reads_list = mclapply(gwlist, function(walks){
		if (!is.null(use.nodes)) walks = .walks_through(walks, use.nodes)
		reads_fromwalk(walks, readL, minsize=minsize, use.nodes=use.nodes)
	}, mc.cores=mc.cores)
	.probdist_from_reads(reads_list, background=background, mc.cores=mc.cores,
		obs_words=obs_words)
}

## The walks that pass through any of use.nodes. The others (most of the genome, when a full graph
## is studied around one event) only give the empty word, so skipping them saves time and changes
## nothing. If none passes through, all are returned.
.walks_through = function(walks, use.nodes){
	hit = vapply(walks$snode.id, function(nodes) any(abs(nodes) %in% use.nodes), NA)
	if (!any(hit)) return(walks)
	list(graph = walks$graph, snode.id = walks$snode.id[hit], circular = walks$circular[hit])
}

## longread_probdist() given the reads_fromwalk() tables: smoothed word frequencies over the
## shared vocabulary. Words are looked up with match() rather than by name; "" and NA words
## never match a name, so they get count 0 exactly as the named lookup gives them.
## obs_words (optional) are added to the vocabulary so that observed words absent from every walk
## still get (background-smoothed) probability.
.probdist_from_reads = function(reads_list, background=1e-10, mc.cores=1, obs_words=NULL){
	wordlist = lapply(reads_list, function(x){x$words})
	#do.call('union',lapply(reads_list,function(x){x$words}))
	all_words = unique(unname(unlist(wordlist)))
	if (!is.null(obs_words)){
		all_words = union(all_words, obs_words)
	}
	nomatch = is.na(all_words) | all_words == ''
	mclapply(reads_list, function(x){
		m = match(all_words, x$words)
		m[nomatch] = NA_integer_
		cx = unname(x$nums)[m]
		names(cx) = all_words
		cx[is.na(cx)] = 0
		return((cx + background)/(sum(cx) + background * length(all_words)))
	}, mc.cores=mc.cores)
}

## Read-length-mixture version of longread_probdist(): readL_vec is binned in log space,
## longread_probdist() is evaluated at each non-empty bin's mean read length, and the per-walk
## distributions are averaged with weights = fraction of reads in the bin.
readdist_probdist = function(gwlist, readL_vec, bins=10, minsize=0, background=1e-10,
	use.nodes=NULL, mc.cores=1, obs_words=NULL){
	if (is(gwlist, 'gWalk')){gwlist = list(gwlist)}
	log.rl = log(readL_vec)
	log.rl.bins = cut(log.rl, breaks = bins, labels = FALSE)
	bin.ids = sort(unique(log.rl.bins)) #only bins that actually contain reads
	bins.w = as.numeric(table(factor(log.rl.bins, levels=bin.ids))) / length(log.rl)
	bins.avg.rl = as.numeric(tapply(readL_vec, factor(log.rl.bins, levels=bin.ids), mean))
	bins.lrpdist = lapply(seq_along(bin.ids), function(i){
		longread_probdist(gwlist, round(bins.avg.rl[i]), minsize=minsize,
			background=background, use.nodes=use.nodes, mc.cores=mc.cores,
			obs_words=obs_words)
	})
	# combine probs across bins, scaled by frac of reads per bin, and adding zero prob for words
	# not seen in a given bin
	prob_list = lapply(seq_along(gwlist), function(x){
		wtd.ps = lapply(seq_along(bin.ids), function(i){
			return(bins.lrpdist[[i]][[x]]*bins.w[i])
		})
		all.words = unique(names(unlist(wtd.ps)))
		sum.ps = Reduce("+", lapply(wtd.ps, function(v){
			out = v[all.words]
			out[is.na(out)] = 0
			names(out) = all.words
			out
		}))
		return(sum.ps)
	})
	return(prob_list)
}

liktest_separable_lr = function(gwa, gwb, readL, depth=1, nsamp = 20, mc.cores=1, background=1e-10,
	use.nodes=NULL, return.kl = F, return.all=F){
	context = sum(width(gwa$graph$footprint)) + 2*readL
	covperread = readL/context
	N = depth/covperread

	pq = longread_probdist(list(gwa, gwb), readL, background=background, use.nodes=use.nodes)
	.liktest_lr_core(pq, N, nsamp, return.kl, return.all)
}

## the sampling part of liktest_separable_lr() given longread_probdist() output
.liktest_lr_core = function(pq, N, nsamp, return.kl=F, return.all=F){
	p = pq[[1]]
	q = pq[[2]]

	if(return.kl){return(N*sum(p*log(p/q)))}

	nm = names(p)
	if (length(p) >= 1 && !is.null(nm) && identical(nm, names(q))){
		## sample(names(p), N, prob = p, replace = T) is names(p)[sample.int(length(p), N,
		## T, p)], and p[names] / q[names] with unique names is positional, except that ""
		## and NA never match
		lr = log(p) - log(q)
		lr[is.na(nm) | nm == ''] = NA_real_
		np = length(p)
		p_samples = lapply(1:nsamp,
			function(x){sample.int(np, size = N, replace=T, prob=p)})
		q_samples = lapply(1:nsamp,
			function(x){sample.int(np, size = N, replace=T, prob=q)})
		loglikratio = function(sample){sum(lr[sample])}
	}else{
		p_samples = lapply(1:nsamp,
			function(x){sample(names(p), size = N, prob=p, replace=T)})
		q_samples = lapply(1:nsamp,
			function(x){sample(names(q), size = N, prob=q, replace=T)})
		loglikratio = function(sample){sum(log(p[sample]) - log(q[sample]))}
	}

	p_ratios = unlist(lapply(p_samples, loglikratio))
	q_ratios = unlist(lapply(q_samples, loglikratio))
	error_rate = (sum(p_ratios <= 0) + sum(q_ratios >= 0)) / (2*nsamp)
	if (return.all){return(list(error_rate = error_rate, gwa_ratios = p_ratios,
		gwb_ratios = q_ratios))}
	return(error_rate)
}

#what is the minimal readlength required to tell the difference between two karyotypes?
minimal_readlength = function(gw1, gw2){
	if (gw1==gw2){return(NA)}
	count_kmers = function(walks, k) {
		as.data.table(count_kmers_cpp(snode_ids = walks$snode.id, circular = walks$circular,
			k = as.integer(k)))}
	maxl = max(c(gw1$dt$length, gw2$dt$length))
	for (k in 3:maxl){
		k1 = count_kmers(gw1, k) %>% setkey('kmer')
		k2 = count_kmers(gw2, k) %>% setkey('kmer')
		compk = merge.data.table(k1[, .(count, kmer)], k2[, .(count, kmer)], by='kmer',
			all=T)
		compk[is.na(count.x), count.x:=0]
		compk[is.na(count.y), count.y:=0]
		diffk = compk[count.x!=count.y]
		if (nrow(diffk)){break}
	}
	keepcols = c(paste0('node', c(2:(k-1))))
	midnodes = unique(rbind(k1[diffk$kmer, nomatch=0], k2[diffk$kmer, nomatch=0]))[, ..keepcols]
	width_lookup = setNames(gw1$graph$nodes$dt$width, gw1$graph$nodes$dt$node.id)
	midnodes[,
		width_sum := rowSums(matrix(width_lookup[as.character(abs(as.matrix(.SD)))],
			nrow = .N), na.rm = TRUE), .SDcols = keepcols]
	return(min(midnodes$width_sum))
}

longread_kl = function(walk_x, walk_y, graph=NULL, readL=1e4, depth = 1, background = 1e-5,
	use.nodes=use.nodes, mc.cores=1) {
	if (is.null(walk_x$graph)){
		if(is.null(graph)){
			stop('Must provide either a gWalk object or a graph as input to function')
		}
		walk_x$graph = graph
		walk_y$graph = graph
	}else{
		graph = walk_x$graph
	}
	liktest_separable_lr(walk_x, walk_y, readL=readL, depth=depth, background=background,
		mc.cores=mc.cores, use.nodes=use.nodes, return.kl=T)
}

## Long-read words of a walk set: one row per distinct word (node ids of the reads' overlapped
## nodes joined by '|', both orientations, nodes narrower than minsize or outside use.nodes
## dropped) with nums = number of read start positions giving it, summed over walks.
## Identical (words, nums and row order) to the reference foverlaps implementation; the sweep is
## in reads_fromwalk_cpp (src/graphstats_reads.cpp).
reads_fromwalk = function(walk, readL, minsize=0, use.nodes=NULL){
	gr = walk$graph$gr[, c('node.id')]
	tinynodes = gr[width(gr) < minsize]$node.id
	if (!is.null(use.nodes)){
		tinynodes = c(tinynodes, gr$node.id[!(gr$node.id %in% use.nodes)])
	}
	sn = walk$snode.id
	lens = lengths(sn)
	circ = as.logical(walk$circular)
	if (!(is.numeric(readL) && length(readL) == 1 && is.finite(readL) && readL >= 1 &&
		readL == round(readL)) ||
		!length(sn) || any(lens == 0) || length(circ) != length(sn) || anyNA(circ)){
		return(.reads_fromwalk_ref(walk, readL, minsize=minsize, use.nodes=use.nodes))
	}
	x = unlist(sn, use.names = FALSE)
	ax = abs(x)
	## tokens per walk, so each walk's ids print as as.character() prints that walk's vector
	fwd = unlist(lapply(sn, function(v) as.character(v)), use.names = FALSE)
	rtok = unlist(lapply(sn, function(v) as.character(-v)), use.names = FALSE)
	res = reads_fromwalk_cpp(width(gr)[ax], as.integer(lens), circ, as.numeric(readL), fwd,
		rtok, !(ax %in% tinynodes))
	data.table(words = res$words, nums = res$nums)
}

## Reference (fastKar 0a5497e) implementation, kept verbatim as the fallback of reads_fromwalk()
## for read lengths that are not integer-valued (where foverlaps' end adjustment on doubles could
## matter) and for degenerate walks.
.reads_fromwalk_ref = function(walk, readL, minsize=0, use.nodes=NULL){
	gr = walk$graph$gr[, c('node.id')]
	tinynodes = gr[width(gr) < minsize]$node.id
	if (!is.null(use.nodes)){
		tinynodes = c(tinynodes, gr$node.id[!(gr$node.id %in% use.nodes)])
	}
	reads = do.call('rbind', lapply(1:length(walk$snode.id), function(i){
		snodes = walk$snode.id[[i]]
		widths = width(gr[abs(snodes)])
		grdt = data.table(snode.id=snodes)
		grdt[, end:=cumsum(widths)]
		grdt[, start:=end-widths+1]
		total_length = max(grdt$end)
		if (walk$circular[i]) {
			effective_readL = min(readL, total_length)
			domain_lo = 1
			domain_hi = total_length
			grdt[, wrap := 0]
			add.gr = copy(grdt)[,
				`:=`(start = start + total_length, end   = end   + total_length,
					wrap  = 1)]
			max_read_end = total_length + effective_readL - 1
			add.gr = add.gr[start <= max_read_end]
			add.gr[end > max_read_end, end := max_read_end]
			grdt <- rbindlist(list(grdt, add.gr), use.names = TRUE)
		} else {
			effective_readL = readL
			domain_lo = min(grdt$start) - effective_readL + 1
			domain_hi = max(grdt$end)
			grdt[, wrap := 0]
		}
		setorder(grdt, start, end)
		grdt[, node_order := .I]
		cuts = sort(unique(c(domain_lo, domain_hi + 1, grdt$start -effective_readL + 1,
			grdt$end + 1)))
		cuts = cuts[cuts >= domain_lo & cuts <= domain_hi + 1]
		# Each row represents an interval of starts with an identical overlap word.
		bins = data.table(read_start = head(cuts, -1), next_start = tail(cuts, -1))
		bins = bins[read_start < next_start]
		bins[,
			`:=`(bin_id = .I, start_max = next_start - 1,
				multiplicity = next_start - read_start,
				read_end = read_start + effective_readL - 1)]
		# Find all nodes overlapped by the representative read from each bin.
		nodes = grdt[, .(start, end, snode.id, node_order)]
		setkey(nodes, start, end)
		hits = foverlaps(x = bins, y = nodes, by.x = c("read_start", "read_end"),
			by.y = c("start", "end"), type = "any", nomatch = 0L)
		setorder(hits, bin_id, node_order)
		reads_by_bin = hits[, .(read = list(snode.id), multiplicity = first(multiplicity)),
			by = bin_id]
		rev_reads_by_bin = reads_by_bin[,
			.(bin_id, read=lapply(reads_by_bin$read, function(x){-rev(x)}),
				multiplicity)]
		all_reads = rbind(reads_by_bin, rev_reads_by_bin)[, row:=.I]
		readnames = unlist(lapply(all_reads$read, function(x){
			x = x[!(abs(x) %in% tinynodes)]
			paste0(as.character(x), collapse='|')
		}))
		all_reads$words = readnames
		out = all_reads[, .(nums = sum(multiplicity)), by = words]
		setorder(out, -nums, words)
		out
	}))
	reads[, nums:=sum(nums), by=words]
	return(unique(reads))
}
