.bin_coverage = function(gg, hic, bins, mask=NULL, chrs=c(1:22, 'X')){
	# Coverage v_i of each of bins (manuscript: coverage-normalized contact map), for the
	# amplicon score (kinf scores.py amplicon_nb(); infer_topology() writes it as
	# bin_coverage.csv, read by scores.load_bin_coverage()). Coverage in the units of the
	# conservation model and of estimate.alpha(): per 10 kb bin of hic (.mcool or .hic, raw
	# counts), its contacts with every other kept 10 kb bin (own pixel left out; kept = chrs
	# and < half in mask, as estimate.alpha(): the ends S its depth is fit on), summed over the
	# kept 10 kb bins whose midpoint lies in each of bins. kcbp = kept copy-bp of each bin (bp x
	# graph node CN over its kept 10 kb bins, bp-weighted; bp outside gg's nodes CN 0). lam =
	# observed ends per kept copy-bp over the whole genome (sum over all kept 10 kb bins of ends
	# / of copy-bp); the model's coverage of a bin is lam x its copy-bp (conservation: every
	# copy-bp has the same number of ends whatever the walks). Returns data.table(bin (0-based),
	# v, kcbp, lam), one row per bin.
	nochr = .bare_gr
	b = .map_bins(hic, mask, chrs)[, quiet:=FALSE]
	e = .map_ends(hic, b, chrs, per_bin=TRUE)$E
	nd = data.table::as.data.table(gg$nodes$dt)[,
		.(chr=sub('^chr', '', as.character(seqnames)), start, end,
			cn=as.numeric(cn))][is.na(cn), cn:=0]
	bgr = GRanges(b$chr, IRanges(b$start, b$end))
	o = findOverlaps(bgr, GRanges(nd$chr, IRanges(nd$start, nd$end)))
	cbp = numeric(nrow(b))
	s = tapply(as.numeric(width(pintersect(bgr[queryHits(o)],
		GRanges(nd$chr, IRanges(nd$start, nd$end))[subjectHits(o)])))*nd$cn[subjectHits(o)],
		queryHits(o), sum)
	cbp[as.integer(names(s))] = s
	k = b$keep
	tl = nochr(if (inherits(bins, 'GRanges')) bins else GRanges(bins$seqnames,
		IRanges(bins$start, bins$end)))
	o = findOverlaps(GRanges(b$chr[k], IRanges((b$start[k]+b$end[k])%/%2, width=1)), tl)
	v = numeric(length(tl))
	kc = numeric(length(tl))
	s = tapply(e[k][queryHits(o)], subjectHits(o), sum)
	v[as.integer(names(s))] = s
	s = tapply(cbp[k][queryHits(o)], subjectHits(o), sum)
	kc[as.integer(names(s))] = s
	data.table(bin=seq_along(tl)-1L, v=v, kcbp=kc, lam=sum(e[k])/sum(cbp[k]))
}

.centromere_nodes = function(gg, build, gap=1e6, chrs=c(1:22, 'X')){
	# Centromere-flank nodes of a graph (kinf tracks per chromosome the share
	# of amplicon copies on walks holding one of them). Per chromosome and side, the node(s) of
	# gg covering the point gap bp outside the acen band (inst/extdata/centromeres_<build>.tsv):
	# start(acen) - gap (p) and end(acen) + gap (q). Every chromosome gets its flanks regardless
	# of mask or tiling (e.g. the amplicon's own chromosome). Returns data.table(node (gg node
	# id), chr, side, cn).
	cen = data.table::fread(system.file('extdata', paste0('centromeres_', build, '.tsv'),
		package='fastKar'), skip='seqnames',
		colClasses=list(character='seqnames'))[seqnames %in% as.character(chrs)]
	nd = gg$nodes$gr
	nd = GRanges(sub('^chr', '', as.character(seqnames(nd))), ranges(nd))
	cn = gg$nodes$dt$cn
	id = gg$nodes$dt$node.id
	pt = c(GRanges(cen$seqnames, IRanges(cen$start-gap, width=1)),
		GRanges(cen$seqnames, IRanges(cen$end+gap, width=1)))
	pt$side = rep(c('p', 'q'), each=nrow(cen))
	o = findOverlaps(pt, nd)
	data.table::data.table(node=id[subjectHits(o)],
		chr=as.character(seqnames(pt))[queryHits(o)], side=pt$side[queryHits(o)],
		cn=cn[subjectHits(o)])[order(factor(chr, as.character(chrs)), side)]
}
# resolutions of a .hic / .mcool file, and whether an .mcool names its chromosomes chr1, ...
hic_res = function(path) {
	path = normalizePath(path)
	pathtype = tools::file_ext(path)
	if (pathtype=='hic'){
		reses = strawr::readHicBpResolutions(path) %>% sort() %>% signif(., digits = 5)
	}else if (pathtype=='mcool'){
		cooler_details.dt = rhdf5::h5ls(path) %>% as.data.table()
		suppressWarnings(cooler_details.dt[, name := as.integer(name)])
		reses= cooler_details.dt[!is.na(name), ]$name %>% sort()
	}
	return(reses)
}

hic_is_chr = function(path) {
	if (tools::file_ext(path) != 'mcool') return(FALSE)
	chroms = rhdf5::h5read(path, paste0('/resolutions/', hic_res(path)[1], '/chroms/name'))
	any(grepl('^chr', chroms))
}

## `gr` with the chromosome lengths of graph `gg`, so that padding it (gr + x, then streduce) stops
## at the chromosome ends. parse.gr() takes them from DEFAULT_GENOME / DEFAULT_BSGENOME, and without
## either it ends each chromosome at gr's own last base, which cuts any padding on the right.
## Chromosomes the graph has no length for get its last node end; chromosomes not in the graph are
## left as they are.
graph_seqlengths = function(gr, gg){
	ngr = gg$nodes$gr
	sl = GenomeInfoDb::seqlengths(ngr)
	nend = tapply(end(ngr), as.character(seqnames(ngr)), max)
	sl[is.na(sl)] = nend[names(sl)[is.na(sl)]]
	lv = intersect(GenomeInfoDb::seqlevels(gr), names(sl)[!is.na(sl)])
	s = GenomeInfoDb::seqlengths(gr)
	s[lv] = sl[lv]
	GenomeInfoDb::seqlengths(gr) = s
	gr
}
