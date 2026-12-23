# Forward model: from a karyotype (a set of walks on a genome graph) to its expected Hi-C map.
#
#   forward_simulate()        the function to call
#     prep_for_sim()          cuts the target region into tiles (the pixels' rows and columns)
#     simulate_walks()        the map of the tumor karyotype
#       walk_rows()           lays each walk out as a list of tiles, in walk order
#       forward_walks_cpp()   cis map: contacts between tiles of the same walk (C++)
#       .walk_cis(), .alpha_weights()   background weights of the tiles (R/conserve.R)
#       forward_assemble_cpp()          cis + background, times the depth (C++)
#     simulate_diploid_map()  the map of the normal cells, added when purity < 1
#
# LOCAL AND REFERENCE COORDINATES. Local = position along a walk, in bp from its start; reference =
# position on the genome, i.e. the tiles. Distances are measured in local coordinates, the map is in
# reference coordinates. The link between them is the vector orig of walk_rows(): the reference tile
# of every local row. The mapping itself is one line of forward_walks_cpp() (marked LOCAL ->
# REFERENCE in src/forward_kernel.cpp): the contacts of local rows a and b are added to the pixel
# (orig[a], orig[b]).
#
# The map is the EXPECTED number of contacts per pixel; make_noisymap() draws counts from it.
#
# Words used throughout:
#   node   a segment of the genome graph, with a copy number (CN)
#   walk   one molecule: an ordered list of signed node ids (- = reverse strand), linear or circular
#   tile   a piece of the target region, inside one node; about pix.size long
#   pixel  a pair of tiles (i, j), i <= j; its id is its place in the list (1,1), (1,2), ...,
#          (2,2), (2,3), ...
#   cis    contacts along one molecule; background = all other contacts
# Two units of depth: forward_simulate() takes the depth of a normal diploid genome (that of
# estimate.alpha()); the functions below it take the depth per copy, which is half of that.

#' Simulate the Hi-C data of a set of gWalks in reference coordinates using the fastKar framework
#'
#' @param walks either a gGnome::gWalk or a list containing objects "graph" (a gGnome gGraph),
#'   "snode.id" (a list of arrays of node.ids inside "graph" in their walk order), and "circular"
#'   (an array of booleans indicating the circularity of the walks)
#' @param target_region a gRange corresponding to the region of interest for the simulation. If left
#'   blank, assume the footprint of the walks.
#' @param pix.size resolution of the simulation tiles, default is 100kb. If set to 0, each tile
#'   corresponds to half a node in the gGraph.
#' @param if.comps boolean setting whether or not to simulate compartments (defaults to FALSE)
#' @param mc.cores accepted for compatibility (defaults to 1). The walk kernel runs single-threaded
#'   in C++, where forking over walks costs more than it saves; results do not depend on it.
#'   Parallelize over candidates instead.
#' @param if.sum boolean deciding whether to sum the simulated Hi-C signal from all walks or whether
#'   to return a list of Hi-C maps (defaults to TRUE)
#' @param depth Hi-C depth as returned by estimate.alpha() (defaults to 1); halved here to the
#'   per-haploid-copy depth that simulate_walks() and simulate_diploid_map() take
#' @param purity tumor purity/fraction of the sample explained by the supplied walks (defaults to
#'   1). If less than 1, the remaining fraction is simulated as a diploid reference genome over the
#'   same context and added to the tumor simulation.
#' @param model sets whether to simulate Hi-C (model = 0) or long-read data (model = length of reads
#'   in bp)
#' @param if.interchr boolean, sets whether to simulate interchromosomal contacts (default is TRUE).
#'   If if.sum = FALSE, then this is set to FALSE.
#' @param gm.out boolean, chooses whether to return a gMatrix or a data.table (defaults to TRUE,
#'   returning a gMatrtix)
#' @param prepped optional result of prep_for_sim() for this graph, target_region and pix.size,
#'   reused instead of tiling again (target_region, pix.size and if.comps are then not used for
#'   tiling)
#' @param conserve TRUE: contact-conserving background (R/conserve.R): every copy-bp has the same
#'   total contacts, so copies that lose cis (circles, short walks, walk ends) get more background.
#'   FALSE (sanity checks): constant background rate x CN_i x CN_j. Default
#'   getOption('fastKar.conserve', TRUE)
#' @param alpha background fraction of all contacts (conserve = TRUE only), as fitted by
#'   estimate.alpha() together with depth. Default: option fastKar.alpha, else GM12878's 0.325
#' @return either a gMatrix (gm.out = if.sum = T), a list of gMatrices (gm.out = T, if.sum = F), a
#'   data.table (gm.out = F, if.sum = T), or a list of data.tables (gm.out = if.sum = F)
forward_simulate <- function(walks, target_region = NULL, pix.size=1e5, if.comps=FALSE, mc.cores=1,
	if.sum=TRUE, depth=1, purity=1, model=0, if.interchr=T, gm.out=T, prepped=NULL,
	conserve=getOption('fastKar.conserve', TRUE),
	alpha=getOption('fastKar.alpha', alpha_gm12878)){
	if (!is.numeric(purity) || length(purity) != 1 || is.na(purity) || purity < 0 ||
		purity > 1){
		stop('purity must be a single numeric value between 0 and 1')
	}
	if (purity < 1 && !if.sum){
		stop('purity < 1 is currently supported only when if.sum = TRUE')
	}
	alpha = .check_alpha(alpha, conserve, model)
	# depth of one copy
	haploid.depth = depth/2
	if (is.null(prepped)){
		if (is.null(target_region)){target_region = walks$footprint}
		prepped.data = prep_for_sim(walks, target_region, pix.size, if.comps)
	} else{
		prepped.data = prepped
	}
	# only tumor cells
	if (purity == 1){
		return(simulate_walks(walks, prepped.data$tiled.target, prepped.data$widthdt,
			if.comps, mc.cores, if.sum, haploid.depth, model, if.interchr, gm.out,
			conserve=conserve, alpha=alpha))
	}
	# mixture: both maps on the same tiles, each at its share of the depth, then added
	tumor.sim = simulate_walks(walks, prepped.data$tiled.target, prepped.data$widthdt, if.comps,
		mc.cores, TRUE, haploid.depth*purity, model, if.interchr, F, conserve=conserve,
		alpha=alpha)
	normal.sim = simulate_diploid_map(prepped.data$tiled.target, if.comps=if.comps,
		depth=haploid.depth*(1-purity), model=model, if.interchr=if.interchr, gm.out=F,
		conserve=conserve, seqlengths=GenomeInfoDb::seqlengths(walks$graph$gr),
		alpha=alpha)
	if (identical(normal.sim$dat$id, tumor.sim$dat$id) &&
		!is.unsorted(tumor.sim$dat$id, strictly = TRUE)){
		# both maps list the same pixels in the same order (the normal case): add the values
		combined.dat = normal.sim$dat[, .(i, j, id)]
		combined.dat[, value:=normal.sim$dat$value + tumor.sim$dat$value]
		setattr(combined.dat, 'sorted', 'id')
	} else{
		# otherwise match the pixels by id; a pixel missing from one map counts as 0 there
		combined.dat = merge.data.table(normal.sim$dat[, .(i, j, id, value)],
			tumor.sim$dat[, .(id, value)],
			by='id', all=TRUE, suffixes=c('.normal', '.tumor'))
		combined.dat[is.na(value.normal), value.normal:=0]
		combined.dat[is.na(value.tumor), value.tumor:=0]
		combined.dat = combined.dat[, .(i, j, id, value=value.normal+value.tumor)]
	}
	if (gm.out){
		return(gM(gr=dt2gr(prepped.data$tiled.target), dat=combined.dat))
	} else{
		return(list(gr=prepped.data$tiled.target, dat=combined.dat))
	}
}

#' Tile target region and prepare data necessary for Hi-C simulation.
#'
#' The target is cut every pix.size bp and also at every node boundary, so that each tile lies in
#' one node and has one CN. Tiles next to a boundary are therefore narrower than pix.size. On an
#' allelic graph (separate h1 / h2 nodes at the same coordinates) each position gets one tile per
#' haplotype.
#'
#' @param walks either a gGnome::gWalk or a list containing objects "graph" (a gGnome gGraph),
#'   "snode.id" (a list of arrays of node.ids inside "graph" in their walk order), and "circular"
#'   (an array of booleans indicating the circularity of the walks)
#' @param target_region a gRange corresponding to the region of interest for the simulation. If left
#'   blank, assume the footprint of the walks.
#' @param pix.size resolution of the simulation tiles, default is 100kb. If set to 0, each tile
#'   corresponds to half a node in the gGraph.
#' @param if.comps boolean setting whether or not to simulate compartments (defaults to FALSE)
#' @return a list with two elements: "tiled.target", a data.table containing the tiles, their
#'   coordinates, and compartment identity, and "widthdt", a data.table containing the widths of all
#'   nodes from the input gGraph
prep_for_sim = function(walks, target_region=NULL, pix.size=1e5, if.comps=F){
	# 1. the nodes of the graph. gr lists every node on both strands: keep one of them
	if (is.null(walks$graph) | is.null(walks$graph$gr$cn)){
		stop('Please supply gGraph with CN in input walks object')
	}
	nodesgr = walks$graph$gr[, c('node.id', 'cn')]
	nodesgr = nodesgr[strand(nodesgr)=='+']
	# start, end: walk_rows() needs them for nodes the target only partly covers
	widthdt = gr2dt(nodesgr)[, .(nodewidth=width, node.id, start, end)]
	# 2. the target region: as given, else the footprint of the walks
	if (is.null(target_region)){
		if (is.null(walks$footprint)){
			allnodes = unique(abs(do.call(c, walks$snode.id)))
			target_region = nodesgr[allnodes]
		} else{
			target_region = walks$footprint
		}
	}
	# 3. parts of the target that no node covers (outside.target), cut at the chromosome ends.
	# They are tiled too, with node.id = NA and cn = 0: the tumor has no contacts there, but the
	# normal cells (purity < 1) do
	# ranges without strand and metadata, so that setdiff() compares positions only
	bare = function(g) GenomicRanges::GRanges(as.character(GenomicRanges::seqnames(g)),
		IRanges::ranges(g))
	target.ns = bare(target_region)
	nodes.ns = bare(nodesgr)
	any.in.target = any(IRanges::overlapsAny(nodes.ns, target.ns))
	gaps.ns = suppressWarnings(GenomicRanges::setdiff(target.ns, nodes.ns))
	# sl = chromosome length of each gap (Inf where the graph does not give it)
	sl = GenomeInfoDb::seqlengths(nodesgr)[as.character(GenomicRanges::seqnames(gaps.ns))]
	sl[is.na(sl)] = Inf
	keep = GenomicRanges::start(gaps.ns) <= sl
	gaps.ns = gaps.ns[keep]
	sl = sl[keep]
	over = GenomicRanges::end(gaps.ns) > sl
	if (any(over)) GenomicRanges::end(gaps.ns)[over] = as.integer(sl[over])
	outside.target = streduce(gaps.ns)
	# 4. tile both parts; gr.merge() cuts the tiles at the node boundaries and adds node.id
	# and cn
	tiled.parts = list()
	if (any.in.target){
		tiled.parts[[length(tiled.parts)+1]] = gr2dt(gr.merge(gr.tile(target_region,
			pix.size), nodesgr))[, .(start, end, seqnames, width, node.id, cn)]
	}
	if (length(outside.target)){
		outside.dt = gr2dt(gr.tile(outside.target, pix.size))[,
			.(start, end, seqnames, width)]
		outside.dt[, `:=`(node.id=NA_integer_, cn=0)]
		tiled.parts[[length(tiled.parts)+1]] = outside.dt[,
			.(start, end, seqnames, width, node.id, cn)]
	}
	tiled.target = rbindlist(tiled.parts, use.names=TRUE, fill=TRUE)
	# 5. genome order; tile.id = position in the table = row and column of the map
	setorder(tiled.target, seqnames, start, end, node.id)
	tiled.target[, tile.id:=.I]
	tiled.target = tiled.target[, .(start, end, seqnames, tile.id, width, node.id, cn)]
	# compartments are not modelled: every tile is 'A'
	if (if.comps)
		stop('Compartments not supported in this version')
	tiled.target$compartment = 'A'
	return(list(tiled.target=tiled.target, widthdt=widthdt))
}

#' Double the pixels between two distinct tiles at the same locus (in place)
#'
#' On allelic graphs the h1/h2 copies of a node share coordinates, so the tiling has one tile per
#' haplotype at each locus. The kernel stores contacts between tiles p != q once, on the
#' upper-triangle pixel (p, q), and contacts within one tile on (p, p) with both orders counted.
#' When p and q are summed into one bin (gM() disjoining, or .tiles_to_bins()), that bin's diagonal
#' needs (p, q) twice, as (p, q) and (q, p). Graphs without shared tile coordinates are left
#' untouched.
#'
#' @param dat data.table with columns i, j (tile indices) and value, modified by reference
#' @param tiled.target tiling from prep_for_sim()
#' @return dat, invisibly
double_samelocus_pixels <- function(dat, tiled.target){
	# locus = the first tile with the same coordinates: equal for the h1 and h2 tiles of a
	# position
	key = paste(as.character(tiled.target$seqnames), tiled.target$start, tiled.target$end)
	if (!anyDuplicated(key)) return(invisible(dat))
	locus = match(key, key)
	idx = which(dat$i != dat$j & locus[dat$i] == locus[dat$j])
	if (length(idx)) set(dat, i = idx, j = 'value', value = 2 * dat$value[idx])
	invisible(dat)
}

#' Downstream of prep_for_sim, calculate Hi-C data in reference coordinates given sets of walks on a
#' graph and a tiled target region
#'
#' @param walks either a gGnome::gWalk or a list containing objects "graph" (a gGnome gGraph),
#'   "snode.id" (a list of arrays of node.ids inside "graph" in their walk order), and "circular"
#'   (an array of booleans indicating the circularity of the walks)
#' @param tiled.target a data.table produced by prep_for_sim(), containing target tile coordinates,
#'   tile.ids, and corresponding node.ids, as well as CN and width
#' @param widthdt a data.table produced by prep_for_sim(), containing width data for all the nodes
#'   in the gGraph simulated here.
#' @param if.comps boolean setting whether or not to simulate compartments (defaults to FALSE)
#' @param mc.cores accepted for compatibility (defaults to 1). The walk kernel runs single-threaded
#'   in C++, where forking over walks costs more than it saves; results do not depend on it.
#'   Parallelize over candidates instead.
#' @param if.sum boolean deciding whether to sum the simulated Hi-C signal from all walks or whether
#'   to return a list of Hi-C maps (defaults to TRUE)
#' @param depth per-haploid-copy depth, i.e. estimate.alpha()'s depth / 2 (forward_simulate() halves
#'   its depth before calling); defaults to 1
#' @param model sets whether to simulate Hi-C (model = 0) or long-read data (model = length of reads
#'   in bp)
#' @param if.interchr boolean, sets whether to simulate interchromosomal contacts (default is TRUE).
#'   If if.sum = FALSE, then this is set to FALSE.
#' @param gm.out boolean, chooses whether to return a gMatrix or a data.table (defaults to TRUE,
#'   returning a gMatrtix)
#' @param conserve TRUE: contact-conserving background (R/conserve.R): every copy-bp has the same
#'   total contacts, so copies that lose cis (circles, short walks, walk ends) get more background.
#'   FALSE (sanity checks): constant background rate x CN_i x CN_j. Default
#'   getOption('fastKar.conserve', TRUE)
#' @param alpha background fraction of all contacts (conserve = TRUE only), as fitted by
#'   estimate.alpha() together with depth. Default: option fastKar.alpha, else GM12878's 0.325
#' @return either a gMatrix (gm.out = if.sum = T), a list of gMatrices (gm.out = T, if.sum = F), a
#'   data.table (gm.out = F, if.sum = T), or a list of data.tables (gm.out = if.sum = F)
simulate_walks <- function(walks, tiled.target, widthdt, if.comps=F, mc.cores=1, if.sum=T, depth=1,
	model=0, if.interchr=T, gm.out=T, conserve=getOption('fastKar.conserve', TRUE),
	alpha=getOption('fastKar.alpha', alpha_gm12878)){
	if (if.comps){
		stop('Compartments not supported in this version')
	}
	alpha = .check_alpha(alpha, conserve, model)
	snode.id = walks$snode.id
	# 1. walks with at least one node in the target: the others add nothing to the map. (All
	# walks still count for the background: .walk_cis() below gets them all)
	hit_target = walks_hit_target(snode.id, tiled.target$node.id)
	if (!any(hit_target)){
		stop('none of the walks hits the target region')
	}
	circular = walks$circular[hit_target]
	# copies of each walk, 1 if not given
	walk.cn.all = walks$dt$cn
	if(is.null(walk.cn.all)){
		walk.cn = rep(1, sum(hit_target))
	} else{
		walk.cn = walk.cn.all[hit_target]
	}
	# 2. the walks laid out as lists of rows, in the order met along the walk (local order);
	# rows$orig = the reference tile of each row
	rows = walk_rows(snode.id[hit_target], tiled.target, widthdt)
	kern = forward_kernel_args(model)
	n.tiles = nrow(tiled.target)
	# 3. cis map of the walks w (consecutive indices), with cn copies each: one value per
	# reference pixel. LOCAL -> REFERENCE happens inside forward_walks_cpp(), through rows$orig.
	# For every pair of tiles on the same walk, the distance between their midpoints along the
	# walk (the shorter way round on a circle) gives the contacts through the kernel; a tile
	# that a walk visits several times adds up. r = the rows of these walks, ptr = where each
	# walk starts within r (from 0)
	walk_acc = function(w, cn){
		r = seq.int(rows$walk_ptr[w[1]] + 1,
			length.out = rows$walk_ptr[w[length(w)] + 1] - rows$walk_ptr[w[1]])
		ptr = as.integer(rows$walk_ptr[c(w, w[length(w)] + 1)] - rows$walk_ptr[w[1]])
		forward_walks_cpp(ptr, rows$orig[r], rows$width[r], rows$int_width,
			as.logical(circular[w]), as.numeric(cn), n.tiles,
			kern$z, kern$lmin, kern$slope, kern$maxval, kern$maxval_density, kern$model,
			kern$lr_denom, kern$diagf)
	}
	# 4. the background of a pixel (i, j) is
	#   depth x rho x (width_i x bg.weight_i) x (width_j x bg.weight_j)
	# conserve = FALSE: bg.weight = CN and rho = the GM12878 rate per bp x bp
	rho = fastKar::interchrom_density
	bg.weight = tiled.target$cn
	# conserve = TRUE (alpha is NULL otherwise): width x bg.weight = the tile's background share
	# ap, and rho = 1 / Q, so that map = depth s [C + ap_I ap_J / Q] (.alpha_weights())
	if (!is.null(alpha)){
		x = .walk_cis(walks, tiled.target, widthdt)
		aw = .alpha_weights(x$phi, x$cnw, x$cis, x$G, alpha)
		# s is per unit of forward_simulate()'s depth, and depth here is half of that
		depth = 2 * depth * aw$s
		rho = 1 / aw$Q
		bg.weight = aw$ap / tiled.target$width
	}
	# 5. one map of all walks: cis + background, times the depth
	if(if.sum){
		acc = walk_acc(seq_along(walk.cn), walk.cn)
		interchr = if.interchr & model==0
		total.counts = setDT(forward_assemble_cpp(as.numeric(tiled.target$width),
			as.numeric(bg.weight), acc, depth,
			rho, interchr))
		if (interchr){
			# downstream code expects the summed map keyed by id
			setattr(total.counts, 'sorted', 'id')
		}
		double_samelocus_pixels(total.counts, tiled.target)
		if (gm.out){
			return(gM(gr = dt2gr(tiled.target), dat=total.counts))
		} else{
			return(list(gr = tiled.target, dat=total.counts))
		}
	}else{
		# or one cis map per walk (its copies included). No background: that is defined for
		# the whole karyotype, not for one walk
		target.dat = as.data.table(make_template_dat_cpp(tiled.target))
		setattr(target.dat, 'sorted', c('i', 'j'))
		if (gm.out){
			target.gr = dt2gr(tiled.target)
		}
		scaled_out = lapply(seq_along(walk.cn), function(ii){
			x = data.table::copy(target.dat)
			set(x, j='value', value=depth*(walk.cn[ii]*walk_acc(ii, 1)))
			double_samelocus_pixels(x, tiled.target)
			if (gm.out){
				return(gM(gr=target.gr, dat=x))
			} else{
				return(x)
			}
		})
		return(scaled_out)
	}
}

#' Which walks visit at least one node of the target tiling
#'
#' @param snode.id list of signed node id vectors
#' @param target.nodes node.id column of the tiled target (may contain NA)
#' @return logical vector, one per walk
walks_hit_target = function(snode.id, target.nodes){
	lens = base::lengths(snode.id)
	if (!length(lens)) return(logical(0))
	flat = abs(unlist(snode.id, use.names=FALSE))
	hit = flat %in% target.nodes[!is.na(target.nodes)]
	# number of target nodes met by each walk
	tabulate(rep.int(seq_along(lens), lens)[hit], nbins = length(lens)) > 0
}

#' Local rows (tiles in walk order) of a set of walks, as simulate_walks() lays them out
#'
#' Each node visit expands into the node's rows in genomic order (reversed on the minus strand): its
#' tiles in the target tiling plus one untiled row for every part of the node the target does not
#' cover (before, between and after its tiles), or one untiled row with the node's full width if the
#' node has no tiles. Without the untiled parts, tiles on either side of a gap in the target would
#' sit next to each other along the walk.
#' @param widthdt node.id, nodewidth, start, end of every node (prep_for_sim())
#' @return list(walk_ptr = 0-based row offsets per walk (length W+1), orig = tile.id or NA,
#'   width = row width (numeric), int_width = whether the reference width column is integer)
walk_rows = function(snode.id, tiled.target, widthdt){
	if (!all(c('start', 'end') %in% names(widthdt))){
		stop('widthdt needs the node start and end columns (see prep_for_sim())')
	}
	lens = base::lengths(snode.id)
	flat = unlist(snode.id, use.names=FALSE)
	v = abs(flat)
	# 1. A template for each node: the rows one visit to it gives, in genome order. These are
	# its tiles (orig = tile.id) and the parts of the node that no tile covers (orig = NA):
	# gaps before or between tiles, and the end of the node after its last tile
	tt = data.table(node.id = tiled.target$node.id, orig = as.integer(tiled.target$tile.id),
		start = as.numeric(tiled.target$start),
		end = as.numeric(tiled.target$end), width = as.numeric(tiled.target$width),
		r = seq_len(nrow(tiled.target)))[!is.na(node.id)]
	setorder(tt, node.id, start, r)
	nd = match(tt$node.id, widthdt$node.id)
	tt[, `:=`(nstart = as.numeric(widthdt$start[nd]), nend = as.numeric(widthdt$end[nd]))]
	tt[, prev_end := shift(end, fill = nstart[1] - 1), by = node.id]
	gaps = rbind(tt[start - prev_end > 1,
		.(node.id, pos = start - 0.5, orig = NA_integer_, width = start - prev_end - 1)],
		tt[tt[, .I[.N], by = node.id]$V1][nend > end,
			.(node.id, pos = end + 0.5, orig = NA_integer_, width = nend - end)])
	tpl = rbind(tt[, .(node.id, pos = start, orig, width)], gaps)
	# pos puts a gap just before the tile that follows it, or after the last tile
	setorder(tpl, node.id, pos)
	rl = rle(tpl$node.id)
	rl_first = cumsum(c(1L, rl$lengths))[seq_along(rl$values)]
	# 2. One copy of the template per visit of a walk to a node (v = the nodes visited, all
	# walks one after the other). A node without tiles gives a single row
	mt = match(v, rl$values)
	ntile = ifelse(is.na(mt), 0L, rl$lengths[mt])
	nrow_visit = pmax(ntile, 1L)
	# for every output row: its visit, and its position k within the node's template, counted
	# from the other end on the reverse strand
	vis = rep.int(seq_along(v), nrow_visit)
	k = sequence(nrow_visit)
	minus = flat[vis] < 0
	k[minus] = nrow_visit[vis[minus]] - k[minus] + 1L
	tiled = ntile[vis] > 0
	row = rep(NA_integer_, length(vis))
	row[tiled] = rl_first[mt[vis[tiled]]] + k[tiled] - 1L
	# LOCAL -> REFERENCE lookup: the reference tile of each local row
	orig = tpl$orig[row]
	width = tpl$width[row]
	# visits to nodes without tiles: one row with the full width of the node
	untiled = !tiled
	width[untiled] = as.numeric(widthdt$nodewidth[match(v[vis[untiled]], widthdt$node.id)])
	# 3. where each walk starts: rows of all the visits before its first one
	walk_ptr = c(0, cumsum(as.numeric(nrow_visit)))[cumsum(c(0, lens)) + 1]
	list(walk_ptr = walk_ptr,
		orig = orig,
		width = width,
		int_width = is.integer(tiled.target$width))
}

#' Constants of the distance kernel for the C++ functions, read from the package data at call time
#'
#' @param model 0 = Hi-C, else the read length of the long-read model
#' @return list: z = knots and coefficients of the spline of log(rho) against log(distance); lmin =
#'   its first knot (log 10 kb) and slope = its slope there (power law below); maxval = 1e8 bp and
#'   maxval_density = rho there (1 / distance above); model; lr_denom = scale of the long-read
#'   model; diagf = log contacts of a tile with itself against log(width^2), a straight line
forward_kernel_args = function(model){
	f = fastKar::splineobj$distance_spline
	z = environment(f)$z
	lmin = z$x[1]
	list(z = z, lmin = lmin, slope = f(lmin, deriv = 1), maxval = 1e8,
		maxval_density = distance_density(1e8), model = model,
		lr_denom = if (model > 0) 10*min(fastKar::small_lookup[d>0]$d)^2 else 1,
		diagf = fastKar::splineobj$diag_spline)
}

#' Pixel id of reference pixel (i, j), i <= j, on an n-tile template: its row in make_template_dat()
#'
#' @param i,j integer tile indices (1-based) with i <= j
#' @param n number of tiles
#' @return integer pixel ids
pixel_id = function(i, j, n){
	i = as.numeric(i)
	j = as.numeric(j)
	as.integer((i - 1)*n - (i - 1)*(i - 2)/2 + (j - i + 1))
}

#' Hi-C contact density per bp^2 at genomic distance dist (bp), from the Rao 2014 distance spline
#'
#' The spline is trained on distances of 10 kb to 249 Mb. Below 10 kb its cubic (fmm) extrapolation
#' diverges as dist -> 0 (~1e10 at 2 bp), which walks that revisit tiny nodes back to back can
#' reach. Below the first knot we instead extend it as a power law with the slope at that knot (~
#' -1).
#' @param dist numeric vector of distances in bp (> 0)
#' @return numeric vector of contact densities
distance_density = function(dist){
	ldist = log(dist)
	lmin = environment(fastKar::splineobj$distance_spline)$z$x[1]
	out = fastKar::splineobj$distance_spline(pmax(ldist, lmin))
	below = ldist < lmin
	out[below] = out[below] +
		fastKar::splineobj$distance_spline(lmin, deriv = 1) * (ldist[below] - lmin)
	exp(out)
}

#' Map of a single walk in its own coordinates, written in R
#'
#' The simulations use forward_walks_cpp(); this version of the same calculation is the reference
#' that the tests compare it with.
#'
#' @param walk.dt data.table prepared by simulate_walks(), each row is a tile to simulate and
#'   columns are start,end,midpoints of the tile in local walk coordinates.
#' @param is.circular boolean indicating whether the walk is circular or not (defaults to FALSE)
#' @param model sets whether to simulate Hi-C (model = 0) or long-read data (model = length of reads
#'   in bp)
#' @return data.table of long-format gMatrix with columns i,j,id,value
simulate_map<-  function(walk.dt, is.circular=FALSE, model=0){
	dat.new = as.data.table(make_template_dat_cpp(walk.dt))
	totl = 0 # circle length (0 = linear). On a circle the distance is the shorter way round
	if (is.circular){
		totl = walk.dt$end[nrow(walk.dt)]
		dat.new[, dist_temp:= abs(walk.dt$mid[j]-walk.dt$mid[i])]
		dat.new[, dist:=pmin(dist_temp, totl-dist_temp)][, dist_temp:=NULL]
	}else{
		dat.new[, dist:= abs(walk.dt$mid[j]-walk.dt$mid[i])]
	}
	if(model==0){
		# pixel-integrated kernel (as the C++ kernels), 1/distance beyond 1e8
		ka = forward_kernel_args(0)
		dat.new[dist>0,
			value:=forward_pixel_cpp(walk.dt$width[i], walk.dt$width[j], dist, ka$z,
				ka$lmin, ka$slope, ka$maxval, ka$maxval_density, totl)]
		dat.new[dist==0, value:=exp(fastKar::splineobj$diag_spline(log(widthprod)))]
	}else {
		min.res = min(fastKar::small_lookup[d>0]$d)
		dat.new[, value:=widthprod/(10*min.res^2)*(exp(-dist/model))]
		#some analytical model for short/long reads with readlength as an input parameter
	}
	dat.new[is.na(value), value:=0]
	#   return(dat.new[,.(i,j,value,id)])
	return(dat.new[, .(i, j, value, id, dist)])
}

#' Given a set of bins, make the gMatrix data.table corresponding to all pairwise contacts for those
#' bins
#'
#' @param target.bins either a GRanges, or a data.table. If DT, must have a column "width", giving
#'   the width of all the bins
#' @return data.table with columns i,j,id,widthprod corresponding to all pairwise contacts,
#'   widthprod is the product of widths of tiles i and j
make_template_dat = function(target.bins, if.comps=FALSE){
	if (inherits(target.bins, 'GRanges')){
		return(as.data.table(make_template_dat_cpp(gr2dt(target.bins))))
	}
	else if (inherits(target.bins, 'data.table')){
		return(as.data.table(make_template_dat_cpp(target.bins)))
	}
}

# make_template_dat_cpp() is compiled with the package (src/forward_kernel.cpp).

#' Directly simulate a diploid reference Hi-C map on an existing tiling
#'
#' This is the fast/reference-specialized equivalent of simulating two linear
#' reference homologs through make_diploid_walks() + simulate_walks(), but it
#' takes the already-prepared tile table from prep_for_sim() and computes the
#' diploid signal directly in reference coordinates.  Using the tumor simulation
#' tiling makes the normal and tumor data.tables directly combinable by pixel id.
#'
#' Every position has 2 copies, on two separate molecules, each a whole reference chromosome. On an
#' allelic tiling (one tile per haplotype at each position) the 2 copies are split evenly over the
#' tiles of the position.
#'
#' @param tiled.target data.table produced by prep_for_sim(), containing at least start, end,
#'   seqnames, width, and tile.id columns
#' @param if.comps boolean setting whether or not to simulate compartments (currently unsupported)
#' @param depth per-haploid-copy depth, i.e. estimate.alpha()'s depth / 2, as in simulate_walks()
#' @param model 0 (Hi-C); long-read models (model > 0) are not supported here, so forward_simulate()
#'   with purity < 1 needs model = 0
#' @param if.interchr boolean, whether to add the same interchromosomal/background term as
#'   simulate_walks()
#' @param gm.out boolean, chooses whether to return a gMatrix or a list with gr/dat data.tables
#' @param conserve as simulate_walks()
#' @param seqlengths optional chromosome lengths for the reference positions under conserve (else
#'   hg38 calibration lengths)
#' @param alpha background fraction of all contacts (conserve = TRUE only), as fitted by
#'   estimate.alpha() together with depth. Default: option fastKar.alpha, else GM12878's 0.325
#' @return either a gMatrix or a list with tiled target and contact data.table
simulate_diploid_map = function(tiled.target, if.comps=FALSE, depth=1, model=0, if.interchr=TRUE,
	gm.out=TRUE, conserve=getOption('fastKar.conserve', TRUE), seqlengths=NULL,
	alpha=getOption('fastKar.alpha', alpha_gm12878)){
	if (missing(tiled.target) || is.null(tiled.target)){
		stop('tiled.target must be supplied for direct diploid simulation')
	}
	if (if.comps){
		stop('Compartments not supported in direct diploid simulation')
	}
	tiled.target = data.table::copy(as.data.table(tiled.target))
	required.cols = c('start', 'end', 'seqnames', 'width')
	if (!all(required.cols %in% colnames(tiled.target))){
		stop('tiled.target must contain start, end, seqnames, and width columns')
	}
	if (!'tile.id' %in% colnames(tiled.target)){
		tiled.target[, tile.id:=.I]
	}
	alpha = .check_alpha(alpha, conserve, model)
	tiled.target[, cn:=2]
	tiled.target[, compartment:='A']

	if (model == 0){
		# cis: 2 x the contacts of one chromosome copy, at the reference distance; 0 between
		# chromosomes
		chrom = match(as.character(tiled.target$seqnames),
			unique(as.character(tiled.target$seqnames)))
		chrom[is.na(tiled.target$seqnames)] = NA_integer_
		kern = forward_kernel_args(0)
		cis = forward_diploid_cpp(as.integer(chrom),
			as.numeric((tiled.target$start+tiled.target$end)/2),
			as.numeric(tiled.target$width),
			kern$z, kern$lmin, kern$slope, kern$maxval, kern$maxval_density, kern$diagf)
		# background as in simulate_walks(). With conserve = TRUE the genome is 2 copies of
		# chr1-22 + X, so cis and copy-bp are those of the reference chromosomes
		rho = fastKar::interchrom_density
		bg.weight = tiled.target$cn
		if (!is.null(alpha)){
			m = .cis_integrals()
			L = conserve_chrlen_hg38
			G = 2 * sum(L)
			phi = 2 * .conserve_refint(m, tiled.target$start - 1, tiled.target$end,
				.conserve_lengths(tiled.target$seqnames, seqlengths,
					tiled.target$end))
			aw = .alpha_weights(phi, 2 * tiled.target$width,
				2 * sum(.conserve_refint(m, 0, L, L)), G, alpha)
			depth = 2 * depth * aw$s
			rho = 1 / aw$Q
			bg.weight = aw$ap / tiled.target$width
		}
		out.dat = setDT(forward_assemble_cpp(as.numeric(tiled.target$width),
			as.numeric(bg.weight), cis, depth,
			rho, if.interchr))
		# The map above has 2 copies on every tile. On an allelic graph a position has one
		# tile per haplotype, n in all, that share the 2 copies. Splitting every pixel
		# between two positions evenly over its n_i x n_j tile pairs keeps the total right
		tiles.at.locus = tiled.target[, .(n = rep(.N, .N), row = .I),
			by = .(seqnames, start, end)][order(row), n]
		if (any(tiles.at.locus > 1)){
			out.dat[, value := value / (tiles.at.locus[i] * tiles.at.locus[j])]
			double_samelocus_pixels(out.dat, tiled.target)
		}
	} else{
		stop('simulate_diploid_map: only the Hi-C model (model = 0) is supported; ',
			'long-read diploid simulation (purity < 1 with model > 0) ',
			'is not implemented')
	}

	if (gm.out){
		return(gM(gr=dt2gr(tiled.target), dat=out.dat))
	} else{
		return(list(gr=tiled.target, dat=out.dat))
	}
}
