# Background (trans) model of the Hi-C forward model, and the estimation of its library parameters.
#
# conserve = TRUE (default): every bp of every copy has the same total number of contacts. Its cis
# contacts are the distance kernel integrated along its own walk, F(x) + F(L - x) at position x of
# a linear walk of length L (2 F(L/2) on a circle), F(d) = integral of distance_density from 10 kb
# to d; the background takes the rest. alpha = the background fraction of all contacts, fixed
# across karyotypes and fitted per library with the depth (estimate.alpha()). Formulas: comment
# above .alpha_weights(). Totals run over the whole genome: the walks' copies, each node's
# remaining graph copies (node CN - copies the walks use, at their reference positions) and,
# outside the graph's nodes, 2 reference copies of chr1-22 + X.
#
# conserve = FALSE (sanity checks): constant background, width_i width_j CN_i CN_j x
# interchrom_density (the GM12878 rate) at the depth of estimate.depthratio(). alpha is not used.
#
# The default of conserve is options(fastKar.conserve), that of alpha options(fastKar.alpha).


# ---- constants

#' hg38 lengths of chr1-22 and X (from the GM12878 .hic the kernel was trained on): used where a
#' graph has no chromosome lengths
conserve_chrlen_hg38 = c(
	`1` = 248956422, `2` = 242193529, `3` = 198295559, `4` = 190214555,
	`5` = 181538259, `6` = 170805979, `7` = 159345973, `8` = 145138636,
	`9` = 138394717, `10` = 133797422, `11` = 135086622, `12` = 133275309,
	`13` = 114364328, `14` = 107043718, `15` = 101991189, `16` = 90338345,
	`17` = 83257441, `18` = 80373285, `19` = 58617616, `20` = 64444167,
	`21` = 46709983, `22` = 50818468, `X` = 156040895)

# contact ends per copy-bp of GM12878 at depth 1 (10 kb tiles, own tile left out)
contact_ends_per_bp_1x = 0.004590656
# background fraction of GM12878: default of simulations and of failed fits
alpha_gm12878 = 0.325


# ---- small helpers

# TRUE if alpha is a single number in (0, 1)
.is_alpha = function(alpha){
	is.numeric(alpha) && length(alpha) == 1 && is.finite(alpha) && alpha > 0 && alpha < 1
}

# checked alpha of the conserved background; NULL when it is not used (conserve = FALSE: constant
# background; model > 0: long reads, no background)
.check_alpha = function(alpha, conserve = TRUE, model = 0){
	if (!isTRUE(conserve) || model != 0)
		return(NULL)
	if (!.is_alpha(alpha))
		stop('alpha must be a single number in (0, 1); ',
			'for a constant background use conserve = FALSE')
	alpha
}

# GRanges of a table with columns chr, start, end
.as_gr = function(d){
	GenomicRanges::GRanges(d$chr, IRanges::IRanges(d$start, d$end))
}

# for each range of query, the bp it shares with the ranges of subject, summed over them (each
# overlap multiplied by the weight of its subject range, if weight is given)
.overlap_bp = function(query, subject, weight = NULL){
	hits = GenomicRanges::findOverlaps(query, subject)
	q = S4Vectors::queryHits(hits)
	s = S4Vectors::subjectHits(hits)
	shared = GenomicRanges::pintersect(query[q], subject[s])
	bp = BiocGenerics::width(shared)
	if (!is.null(weight))
		bp = bp * weight[s]
	sums = tapply(bp, q, sum)
	# tapply() drops the ranges without overlap: they stay 0
	total = numeric(length(query))
	total[as.integer(names(sums))] = as.numeric(sums)
	total
}


# ---- cis contacts of the distance kernel
#
# rho(s) = distance_density(s): expected contacts between two single bp a distance s apart on the
# same molecule (per bp x bp, at haploid depth 1). Everything in this section is an integral of it:
#
#   F(d) = int_{10 kb}^{d} rho(s) ds    contacts of ONE bp with the DNA on one side of it, from
#                                       10 kb to d away
#   G(x) = int_{10 kb}^{x} F(d) dd      F summed over a STRETCH of bp: the first x bp of a molecule
#                                       have G(x) contacts with the DNA to their left (the bp at
#                                       position d has d bp to its left, so F(d) contacts there)
#
# F and G are 0 below 10 kb. They replace sums over pixels: the cis contacts of any interval of any
# walk are a few values of G (.conserve_refint()), whatever the length of the walk.
#
# Why integrals, when rho(distance) x width x width is so much simpler? For the pixels of a map the
# simple formula is fine at most distances. It fails only near the diagonal, where rho changes a
# lot within a pixel: for equal tiles of 10 kb to 1 Mb it is 15-30% too low for adjacent tiles,
# 3-7% at 2 tiles, under 1% from 5 tiles on. In this file the integrals have a second use: the
# conserved model needs the total cis contacts of every tile with its whole walk, and G gives them
# without summing over all pairs of tiles.
#
# Two different things are called G in this file: this function (always used as integrals$G or
# m$G) and the number G = copy-bp of the whole genome (.walk_cis(), .alpha_weights()).

#' Cumulative integrals F and G of the Hi-C kernel, as R functions
#'
#' How they are evaluated (forward_FG_cpp(), src/forward_kernel.cpp: build_pixint(), Ffun(),
#' Gfun()):
#' 1. The kernel. rho is stored as a cubic spline of log(rho) against log(s) (R's splinefun(),
#'    method 'fmm'; fastKar::splineobj). It passes through every knot; the knots are the 10 kb
#'    multiples from 10 kb to 100 Mb. Above 100 Mb rho = rho(100 Mb) x 100 Mb / s.
#' 2. The table. log(s) from 10 kb to 100 Mb is cut into equal steps of about 0.002 (s grows by
#'    0.2% per step). rho is integrated numerically over each step (5-point Gauss-Legendre) and the
#'    steps are added up, which gives F and G at every table point.
#' 3. Between two table points, G is the cubic polynomial in s that matches G and its slope F at
#'    both points (cubic Hermite interpolation); F is the derivative of that cubic, so the two stay
#'    consistent.
#' 4. Above 100 Mb, F and G have a closed form (integrals of the 1/s tail).
#' The simulated maps use the same G for pixels closer than 20 tile widths, and the simple
#' width x width x rho(distance) farther out, where the two agree to about 0.1%: these totals match
#' the maps.
#'
#' Contacts below 10 kb are left out here: they are about the same for every copy-bp whatever the
#' karyotype, and are added as one constant E per copy-bp (.conserve_adjacent()).
#' @return list(F, G): functions of a vector of distances in bp
#' @noRd
.cis_integrals = function(){
	# spline coefficients and constants of the kernel; 0 = the Hi-C model (not long reads)
	kernel = forward_kernel_args(0)
	x0 = 1e4
	# F and G of the C++ code, which start at the first knot of the spline
	FG = function(s) {
		forward_FG_cpp(as.numeric(s), kernel$z, kernel$lmin, kernel$slope, kernel$maxval,
			kernel$maxval_density)
	}
	# their values at 10 kb, subtracted below so that F and G are 0 there. The first knot is
	# at 10 kb too, so this is 0 up to rounding; it matters only for a kernel with another
	# first knot
	FG0 = FG(x0)
	list(
		# int_{10 kb}^{d} rho; distances below 10 kb count as 10 kb, giving 0
		F = function(d) FG(pmax(d, x0))$F - FG0$F,
		# int_{10 kb}^{x} F. Moving the start of F to x0 lowers F by the constant FG0$F,
		# which lowers its integral by FG0$F (x - x0)
		G = function(x){
			x = pmax(x, x0)
			FG(x)$G - FG0$G - FG0$F * (x - x0)
		})
}

#' Cis contacts of the interval [a, b] of a linear molecule (chromosome or walk) of length L
#'
#' The bp at position x has x bp on its left and L - x on its right, so it has F(x) + F(L - x) cis
#' contacts: fewest at the ends, where one side is missing. Summed over the bp from a to b:
#'   int_a^b F(x) dx     = G(b) - G(a)            contacts to the left
#'   int_a^b F(L - x) dx = G(L - a) - G(L - b)    contacts to the right
#' Contacts between two bp of the interval count twice, once from each end.
#' @param m .cis_integrals()
#' @param a,b start and end, 0-based continuous coordinates (a tile start..end is start - 1, end)
#' @noRd
.conserve_refint = function(m, a, b, L) m$G(b) - m$G(a) + m$G(L - a) - m$G(L - b)

#' E: cis contacts per copy-bp at distances below 10 kb, which F leaves out
#'
#' The model works on 10 kb tiles and ignores contacts within a tile, so at < 10 kb only contacts
#' between ADJACENT tiles count. For a separation s < h = 10 kb, s of the h positions of a tile have
#' their partner across a given boundary. Per bp, with the two neighbours of a tile:
#'   E = 2 int_0^h rho(s) (s / h) ds
#' Below the first knot (h) the kernel is a power law, rho(s) = rho(h) (s / h)^slope with the
#' spline's slope at h, so the integral is E = 2 rho(h) h / (slope + 2).
#' The same E is used for every copy-bp (walk ends within 10 kb are not treated separately).
#' @noRd
.conserve_adjacent = function(){
	kernel = forward_kernel_args(0)
	h = exp(kernel$lmin)  # first knot of the spline (lmin is its log)
	# the formula needs the first knot at 10 kb and an integrable power law
	stopifnot(isTRUE(all.equal(h, 1e4)), kernel$slope > -2)
	2 * distance_density(h) * h / (kernel$slope + 2)
}

#' Chromosome lengths for reference positions: given seqlengths where known, else the calibration
#' (hg38) length of the same chromosome ('chr' prefix ignored), else the largest end seen (ends)
#' @noRd
.conserve_lengths = function(chr, seqlengths = NULL, ends = NULL){
	chr = as.character(chr)
	chrom_length = if (is.null(seqlengths))
		rep(NA_real_, length(chr))
	else
		as.numeric(seqlengths[chr])
	miss = is.na(chrom_length)
	chrom_length[miss] = conserve_chrlen_hg38[sub('^chr', '', chr[miss])]
	miss = is.na(chrom_length)
	if (any(miss) && !is.null(ends))
		chrom_length[miss] = stats::ave(as.numeric(ends), chr, FUN = max)[miss]
	chrom_length
}


# ---- cis contacts and copy-bp of a karyotype
#
# Every copy of every bp of the genome belongs to one of three sets, treated in turn by .walk_cis():
#   1. copies in the walks (.walk_row_cis()): cis depends on the walk's length and shape
#   2. copies in the graph that no walk uses (.remaining_copies()): node CN - copies in the walks,
#      taken to sit at their reference position on a normal chromosome
#   3. the genome outside the graph's nodes (conserve_outside()): 2 normal copies
# "Tiles" are the pixels of the target region (prep_for_sim()); the totals run over all three sets,
# on and off the target.

# nodes of a graph: node.id, chr, start, end, cn (0 where missing), chrom_length
.node_table = function(graph, seqlengths){
	nodes = data.table::as.data.table(graph$nodes$dt)[,
		.(node.id, chr = as.character(seqnames), start, end, cn = as.numeric(cn))]
	nodes[is.na(cn), cn := 0]
	nodes[, chrom_length := .conserve_lengths(chr, seqlengths, end)]
	nodes
}

# The walks laid out piece by piece: a table with one row per piece of DNA, in the order met when
# following walk 1 from start to end, then walk 2, etc. A piece is a tile, or a part of a node that
# no tile covers (off the target; kept so that positions and lengths along the walk are right). A
# tile that a walk passes through three times has three rows.
# Columns: walk; orig = index of the tile (NA if not a tile); width; from, to = position along the
# walk; walk_length; circular; cn = copies of the walk; cis = the cis contacts (>= 10 kb) of one
# copy of the piece with its whole walk:
#   linear walk    .conserve_refint() at the piece's position: less cis near the walk's ends
#   circular walk  every bp has half the circle (walk_length / 2) on each side and no end, so
#                  2 F(walk_length / 2) per bp, the same everywhere on the circle
.walk_row_cis = function(walks, walk_cn, tiled.target, widthdt, integrals){
	snode_id = walks$snode.id
	is_circular = walks$circular
	# walk_rows() (R/forward.R) makes the pieces; walk_ptr = where each walk starts in the list,
	# so its differences are the number of pieces per walk
	expanded = walk_rows(snode_id, tiled.target, widthdt)
	rows = data.table(walk = rep(seq_along(snode_id), diff(expanded$walk_ptr)),
		orig = expanded$orig, width = expanded$width)
	# from, to = position of the piece along its walk, in bp from the walk's start
	rows[, to := cumsum(width), by = walk]
	rows[, `:=`(from = to - width, walk_length = sum(width)), by = walk]
	rows[, `:=`(cn = walk_cn[walk], circular = is_circular[walk])]
	rows[, cis := ifelse(circular,
		width * 2 * integrals$F(walk_length / 2),
		.conserve_refint(integrals, from, to, walk_length))]
	rows
}

# the graph copies of each node that the walks do not use, at their reference positions: adds
# remaining (number of copies) and ref_cis (cis contacts of one of them) to the node table
.remaining_copies = function(nodes, snode_id, walk_cn, integrals){
	# one line per visit of a walk to a node (the sign of the id is the strand)
	visits = data.table(node.id = abs(unlist(snode_id)),
		cn = rep(walk_cn, base::lengths(snode_id)))
	walk_use = visits[, .(used = sum(cn)), by = node.id]
	nodes = merge(nodes, walk_use, by = 'node.id', all.x = TRUE)
	nodes[is.na(used), used := 0]
	nodes[, remaining := cn - used]
	if (any(nodes$remaining < 0)){
		warning(sum(nodes$remaining < 0),
			' nodes are used by the walks more often than their graph CN; ',
			'their remaining copies are set to 0')
		nodes[remaining < 0, remaining := 0]
	}
	nodes[, ref_cis := .conserve_refint(integrals, start - 1, end, chrom_length)]
	nodes
}

#' Genome outside a graph's nodes, as 2 reference copies
#'
#' Chromosomes 1-22 + X at the graph's own lengths (else the hg38 lengths), minus the graph's nodes.
#' Used by .walk_cis() and written by prep_data_for_py() for kinf.
#' @param gg gGraph
#' @return list(cis = their cis contacts (>= 10 kb), bp = their copy-bp)
conserve_outside = function(gg){
	integrals = .cis_integrals()
	nodes = data.table::as.data.table(gg$nodes$dt)[,
		.(chr = as.character(seqnames), start, end)]
	seqlengths = GenomeInfoDb::seqlengths(gg$gr)
	# chromosome names in the graph's style (with or without 'chr')
	bare = names(conserve_chrlen_hg38)
	graph_chr = unique(nodes$chr)
	has_prefix = paste0('chr', bare) %in% graph_chr & !(bare %in% graph_chr)
	style = ifelse(has_prefix, paste0('chr', bare), bare)
	full_length = .conserve_lengths(style, seqlengths)
	whole_genome = GenomicRanges::GRanges(style, IRanges::IRanges(1, full_length))
	gaps = GenomicRanges::setdiff(whole_genome, .as_gr(nodes))
	outside = data.table::as.data.table(gaps)
	outside[, chrom_length := full_length[match(as.character(seqnames), style)]]
	cis = if (nrow(outside))
		outside[, 2 * sum(.conserve_refint(integrals, start - 1, end, chrom_length))]
	else
		0
	list(cis = cis, bp = 2 * sum(outside$width))
}

#' Cis contacts of a set of walks over the whole genome (closed form)
#'
#' @param walks gWalk or list(graph, snode.id, circular) as in simulate_walks(); every walk counts
#'   (also those off the target)
#' @param tiled.target,widthdt from prep_for_sim()
#' @return list(phi = per tile, cis contacts of its copies (walks + remaining graph copies);
#'   cnw = per tile, copy-bp of those copies; cis, G = cis contacts and copy-bp of the whole
#'   genome (walks, remaining graph copies, 2 reference copies outside the graph))
#' @noRd
.walk_cis = function(walks, tiled.target, widthdt){
	if (is.null(walks$graph))
		stop('the conserved background needs the genome graph: ',
			'pass a gWalk or list(graph, snode.id, circular)')
	integrals = .cis_integrals()
	seqlengths = GenomeInfoDb::seqlengths(walks$graph$gr)
	nodes = .node_table(walks$graph, seqlengths)
	walk_cn = walks$dt$cn
	if (is.null(walk_cn))
		walk_cn = rep(1, length(walks$snode.id))

	# the three sets of copies: in the walks, remaining in the graph, outside the graph
	rows = .walk_row_cis(walks, walk_cn, tiled.target, widthdt, integrals)
	nodes = .remaining_copies(nodes, walks$snode.id, walk_cn, integrals)
	outside = conserve_outside(walks$graph)

	# per tile, sets 1 and 2: the walks' copies (a tile can be in several rows: several walks,
	# or several visits of one walk) + the node's remaining copies.
	# Tiles outside the graph (node.id NA) stay 0: set 3 only enters the genome totals below
	tiles = tiled.target
	phi = cnw = numeric(nrow(tiles))
	# LOCAL -> REFERENCE: rows of the walks summed by their reference tile (orig)
	in_walks = rows[!is.na(orig), .(cis = sum(cn * cis), bp = sum(cn * width)), by = orig]
	phi[in_walks$orig] = in_walks$cis
	cnw[in_walks$orig] = in_walks$bp
	tile_remaining = nodes$remaining[match(tiles$node.id, nodes$node.id)]
	tile_remaining[is.na(tile_remaining)] = 0
	tile_chrom_length = .conserve_lengths(tiles$seqnames, seqlengths, tiles$end)
	tile_ref_cis = .conserve_refint(integrals, tiles$start - 1, tiles$end, tile_chrom_length)
	phi = phi + tile_remaining * tile_ref_cis
	cnw = cnw + tile_remaining * tiles$width

	# whole genome: sets 1 + 2 + 3
	list(phi = phi, cnw = cnw,
		cis = rows[, sum(cn * cis)] + nodes[, sum(remaining * ref_cis)] + outside$cis,
		G = rows[, sum(cn * width)] + nodes[, sum(remaining * (end - start + 1))] +
			outside$bp)
}


# ---- background weights
#
# In words: every bp of DNA has the same number of contacts. A share 1 - alpha of all contacts is
# cis and a share alpha is background. A tile's budget is its share of the DNA (w_I / G); what its
# cis contacts do not use ((1 - alpha) f_I) is its background (alpha p_I). A tile on a small circle
# has little cis, so it gets more background. The background of a pixel is the product of the two
# tiles' shares.
#
# Conserved model (derivation: ~/public_html/reports/balanced_trans_model). The map is
#   M_IJ = K [ (1 - alpha) c_IJ + alpha p_I p_J ],   alpha p_I = w_I / G - (1 - alpha) f_I
# alpha = background fraction, K = contact ends, w_I = copy-bp of tile I (cnw), G = copy-bp of the
# genome, c_IJ = cis share of the pair, f_I = share of all cis ends. In the code: C = walk cis map
# (kernel, >= 10 kb), phi_I = its total over the copies of tile I, E = cis per copy-bp below 10 kb
# (.conserve_adjacent()), Gc = all cis ends of the genome (cis + E G), so c_IJ = C_IJ / Gc,
# f_I = (phi_I + E w_I) / Gc, ap_I = alpha p_I.
# The map is assembled as s [C_IJ + ap_I ap_J / Q] with s = K (1 - alpha) / Gc and
# Q = alpha (1 - alpha) / Gc (.alpha_weights(); kinf's trans_model() returns the same s, Q, ap).
# Only the shape of the cis kernel matters. alpha and K are fixed across karyotypes. Depth is per
# copy-bp: K / G = contact_ends_per_bp_1x x depth.

#' Scale and background weights of the conserved model (notation of the
#' derivation page)
#'
#' @param phi,w per-tile cis contacts (kernel, >= 10 kb) and copy-bp w_I; cis, G whole-genome
#'   totals (.walk_cis())
#' @param alpha background fraction of all contacts, in (0, 1)
#' @param E cis per copy-bp below 10 kb, added to phi and cis (.conserve_adjacent())
#' @return list(s = K (1 - alpha) / Gc per unit depth (fastKar's depth, 2 copies): the scale of the
#'   walk cis map C, s C_IJ = K (1 - alpha) c_IJ; Q = alpha (1 - alpha) / Gc, so that
#'   s ap_I ap_J / Q = K alpha p_I p_J; ap = alpha p_I; f = f_I; Gc = all cis ends of the
#'   genome). forward_assemble_cpp() takes the background as rho = 1 / Q and per-bp weights
#'   ap / width.
#' @noRd
.alpha_weights = function(phi, w, cis, G, alpha, E = .conserve_adjacent()){
	if (!.is_alpha(alpha))
		stop('alpha must be a single number in (0, 1)')
	# all cis ends of the genome: >= 10 kb (cis) and < 10 kb (E per copy-bp)
	Gc = cis + E * G
	# share of them on each tile
	f = (phi + E * w) / Gc
	# background share = share of the DNA - share used by cis. Sums to alpha over the genome
	ap = w / G - (1 - alpha) * f
	# cis alone exceeds the budget of a tile (the tolerance is for rounding)
	negative = ap < -1e-9 * w / G
	if (any(negative)){
		text = paste0(sum(negative), ' tiles have negative background contacts at ',
			'alpha = ', signif(alpha, 3),
			': this karyotype is not possible at this background fraction')
		stop(structure(class = c('negative_trans', 'error', 'condition'),
			list(call = NULL, message = text)))
	}
	list(s = contact_ends_per_bp_1x * G * (1 - alpha) / Gc, Q = alpha * (1 - alpha) / Gc,
		ap = ap, f = f, Gc = Gc)
}


# ---- reading maps

# chromosomes of a map file (.hic, else .mcool): name, length
.read_chroms = function(hic, res){
	if (tools::file_ext(hic) == 'hic')
		strawr::readHicChroms(hic)
	else
		rhdf5::h5read(hic, paste0('/resolutions/', as.integer(res), '/chroms'))
}

# 10 kb bins of a map: chr (no prefix), start, end, id, keep (in chrs and < half masked).
# .hic: the bins of chrs; .mcool: all bins of the file, in file order
.map_bins = function(hic, mask, chrs, res = 1e4){
	if (tools::file_ext(hic) == 'hic'){
		chroms = .read_chroms(hic, res)
		sel = match(chrs, sub('^chr', '', chroms$name))
		if (anyNA(sel))
			stop('chromosomes missing from ', hic)
		bins = data.table::rbindlist(lapply(seq_along(chrs), function(k){
			chrom_length = as.numeric(chroms$length[sel[k]])
			s = seq(0, chrom_length - 1, by = res)
			data.table(chr = chrs[k], start = s + 1, end = pmin(s + res, chrom_length))
		}))
	} else {
		group = paste0('/resolutions/', as.integer(res))
		on.exit(rhdf5::h5closeAll())
		read_column = function(name) rhdf5::h5read(hic, paste0(group, '/bins/', name))
		bins = data.table(
			chr = sub('^chr', '', as.character(read_column('chrom'))),
			start = as.vector(read_column('start')) + 1,
			end = as.vector(read_column('end')))
		missing = setdiff(chrs, bins$chr)
		if (length(missing))
			stop('chromosomes missing from ', hic, ': ', paste(missing, collapse = ', '))
	}
	# the genome build (hg19 / hg38) is recognised by the length of chr1
	mask = .read_mask(mask, .build_from_chr1(bins[chr == '1', max(end)]))
	masked_bp = suppressWarnings(.overlap_bp(.as_gr(bins), mask))
	bins[, `:=`(id = .I, masked = masked_bp)]
	bins[, keep := chr %in% chrs & masked < (end - start + 1) / 2]
	bins[, masked := NULL]
	bins[]
}

# calls add(i, j, counts) on the pixels of every chromosome pair of chrs of a .hic file (i, j =
# rows of the bin table b)
.hic_pixels = function(hic, b, chrs, res, add){
	chroms = strawr::readHicChroms(hic)
	sel = match(chrs, sub('^chr', '', chroms$name))
	file_name = chroms$name[sel]
	first_row = match(chrs, b$chr) - 1L
	for (p in seq_along(chrs)) for (q in p:length(chrs)){
		x = strawr::straw('NONE', hic, file_name[p], file_name[q], 'BP', as.integer(res))
		if (!nrow(x))
			next
		# straw's x is the first chromosome in file order (chroms is sorted by name;
		# index is the file order)
		swap = chroms$index[sel[p]] > chroms$index[sel[q]]
		chr_x = if (swap) q else p
		chr_y = if (swap) p else q
		add(first_row[chr_x] + as.integer(x$x / res) + 1L,
			first_row[chr_y] + as.integer(x$y / res) + 1L, x$counts)
	}
}

# calls add(i, j, counts) on the pixels of an .mcool file, chunk pixels at a time (i, j = bins in
# file order)
.mcool_pixels = function(hic, res, chunk, add){
	group = paste0('/resolutions/', as.integer(res), '/pixels')
	on.exit(rhdf5::h5closeAll())
	listing = rhdf5::h5ls(hic)
	n_pixels = as.numeric(listing$dim[listing$group == group & listing$name == 'count'])
	for (s in seq(1, n_pixels, by = chunk)){
		rows = list(seq(s, min(n_pixels, s + chunk - 1)))
		read_column = function(name){
			as.vector(rhdf5::h5read(hic, paste0(group, '/', name), index = rows))
		}
		add(read_column('bin1_id') + 1L, read_column('bin2_id') + 1L,
			as.numeric(read_column('count')))
	}
}

# contact ends of a map on 10 kb bins b (id, chr, keep, quiet): S = ends of pixels between distinct
# kept bins, T = those between quiet bins of different chromosomes; per_bin: also E = contact ends
# of each bin counted in S (its contacts with other kept bins)
.map_ends = function(hic, b, chrs, res = 1e4, chunk = 5e7, per_bin = FALSE){
	keep = b$keep
	quiet = b$quiet
	chr_index = match(b$chr, chrs)
	S = 0
	T_quiet = 0
	E = if (per_bin) numeric(nrow(b))
	# adds the pixels (bin i, bin j, count v) to the totals
	add = function(i, j, v){
		observed = keep[i] & keep[j] & i != j
		between_quiet = observed & quiet[i] & quiet[j] & chr_index[i] != chr_index[j]
		S <<- S + 2 * sum(v[observed])
		T_quiet <<- T_quiet + 2 * sum(v[between_quiet])
		# each pixel: one end on each bin
		if (per_bin && any(observed)){
			ends = rowsum(c(v[observed], v[observed]), c(i[observed], j[observed]))
			bin = as.integer(rownames(ends))
			E[bin] <<- E[bin] + ends[, 1]
		}
	}
	if (tools::file_ext(hic) == 'hic')
		.hic_pixels(hic, b, chrs, res, add)
	else
		.mcool_pixels(hic, res, chunk, add)
	list(S = S, T = T_quiet, E = E)
}


# ---- depth of the constant background (conserve = FALSE)

# CN of each bin of kept (chr, start, end): bp-weighted graph node CN where the graph has nodes,
# ploidy elsewhere (everywhere without a graph)
.bin_cn = function(kept, gg, ploidy){
	cn = rep(ploidy, nrow(kept))
	if (is.null(gg))
		return(cn)
	nodes = data.table::as.data.table(gg$nodes$dt)[,
		.(chr = sub('^chr', '', as.character(seqnames)), start, end, cn = as.numeric(cn))]
	nodes[is.na(cn), cn := 0]
	bin_gr = .as_gr(kept)
	node_gr = .as_gr(nodes)
	copy_bp = .overlap_bp(bin_gr, node_gr, weight = nodes$cn)
	node_bp = .overlap_bp(bin_gr, node_gr)
	width = kept$end - kept$start + 1
	# bp outside the graph's nodes: ploidy
	hit = node_bp > 0
	cn[hit] = (copy_bp[hit] + ploidy * (width[hit] - node_bp[hit])) / width[hit]
	cn
}

#' Hi-C depth from total off-diagonal contacts per unit of genomic content
#'
#' For the constant background (conserve = FALSE). The conserved model's depth comes with alpha from
#' estimate.alpha().
#'
#' depth = N / (calib x C). N = contacts between distinct kept 10 kb bins (each pixel once; the
#' 10 kb self-pixels are left out, so library differences in very short-range contacts do not set
#' the depth), C = kept copy-bp (sum over kept bins of bp x CN: graph node CN where the graph has
#' nodes, ploidy elsewhere and everywhere without a graph).
#' A bin is kept if < half of it is in the reference mask. calib = contacts per kept copy-bp per
#' unit depth on GM12878 at the training depth (valid-pair coverage, per scripts/modeltraining.R),
#' so GM12878 returns the training depth and depth is in GM12878-equivalent valid-pair coverage.
#' forward_simulate() takes this depth and halves it to the haploid depth.
#' @param hic .hic or .mcool path (raw counts; needs the 10 kb resolution)
#' @param gg optional gGraph with node CN (same build as hic); bp not covered by its nodes get
#'   CN = ploidy
#' @param mask reference mask (GRanges or .rds path) of the build of hic; NULL = the shipped mask
#'   (inst/extdata/mask_{hg19,hg38}.rds), build picked from the chr1 length in the file
#' @param ploidy CN outside the graph (everywhere when gg is NULL)
#' @param purity only 1 is supported (normal contamination not handled yet)
#' Works at 10 kb only (the resolution of the calibration and of the excluded self-pixels).
#' @param calib off-diagonal contacts per kept copy-bp per unit depth (GM12878 training; default
#'   the shipped depth_calibration)
#' @param chrs chromosomes used
#' @param mc.cores accepted, not used
#' @return depth (numeric, with attributes N, content (kept copy-bp), kept_bp)
#' @export
estimate.depthratio = function(hic, gg = NULL, mask = NULL, ploidy = 2, purity = 1,
	calib = fastKar::depth_calibration, chrs = c(1:22, 'X'), mc.cores = 1){
	if (purity != 1)
		stop('estimate.depthratio: purity != 1 is not supported yet')
	res = 1e4
	if (!tools::file_ext(hic) %in% c('hic', 'mcool'))
		stop('estimate.depthratio: .hic or .mcool only')

	# mask of the build given by the file's chr1; all chrs must be in the file
	chroms = .read_chroms(hic, res)
	bare = sub('^chr', '', chroms$name)
	chr1_length = as.numeric(chroms$length)[match('1', bare)]
	mask = .read_mask(mask, .build_from_chr1(chr1_length))
	sel = match(chrs, bare)
	if (any(is.na(sel)))
		stop('estimate.depthratio: chromosomes missing from ', hic, ': ',
			paste(chrs[is.na(sel)], collapse = ', '))

	# C: kept copy-bp, summed in the order of chrs
	bins = .map_bins(hic, mask, chrs, res = res)
	kept = bins[keep == TRUE]
	kept = kept[order(match(chr, chrs))]
	width = kept$end - kept$start + 1
	content = sum(width * .bin_cn(kept, gg, ploidy))

	# N: kept x kept pixels, each once, 10 kb self-pixels excluded (S counts both ends)
	bins[, quiet := FALSE]
	N = .map_ends(hic, bins, chrs, res = res)$S / 2

	depth = N / (calib * content)
	structure(depth, N = N, content = content, kept_bp = sum(width))
}


# ---- background fraction and depth of a library (conserve = TRUE)

# Library parameters of the conserved model (derivation and notation:
# ~/public_html/reports/balanced_trans_model, section 5): alpha = background fraction of all
# contacts, K = total contact ends (10 kb tiles, own tile left out), from a raw map and a genome
# graph. Conservation runs over the whole genome; only pixels between kept (visible) 10 kb bins
# (less than half masked) are observed. Per bin I: w = w_I / G (copy-bp share of the genome),
# f = f_I (share of all cis ends). S = observed ends (pixel set P_v: kept I != J), T = ends
# between quiet bins of different chromosomes (P_t). For x in {v, t}: x_cis = sum over P_x of
# c_IJ; x_0, x_1, x_2 = sums over P_x of w_I w_J, w_I f_J, f_I f_J;
#   x(alpha) = (1 - alpha) x_cis + [x_0 - 2 (1 - alpha) x_1 + (1 - alpha)^2 x_2] / alpha   (eq. 9)
# alpha = the larger root of T v(alpha) = S t(alpha) (eq. 10), K = S / v(alpha).
# Approximations: v_0, v_1, v_2 include the diagonal I = J (they factorise: (sum w)^2,
# sum w sum f, (sum f)^2 over kept bins); v_cis uses the kept share of each bin's cis along its
# reference chromosome (.visible_cis()); w and f are computed on tiles of size tile (1 Mb) and
# spread uniformly over their 10 kb bins; t_cis comes from a simulated cis map.
# f, c and t_cis come from one random karyotype (median over seeds). Only the shape of the kernel
# is used.

# -- the bins: visible cis share and quiet bins

# share of the cis of each bin of one chromosome (keep: which of its bins are kept) whose partner
# bin is kept:
#   vr_i = sum_j c(|i - j|) keep_j / sum_j c(|i - j|)
#   c(k) = cis contacts of two bins k bins apart, c(0) = 0
# Both sums are convolutions of c with a vector, computed with the fast Fourier transform (FFT)
# because a chromosome has up to ~25,000 bins. The FFT convolves on a ring; padding to at least
# twice the length with zeros keeps the two ends of the chromosome from touching.
.chrom_visible_share = function(keep, res, kernel){
	n = length(keep)
	n_fft = 2^ceiling(log2(2 * n))  # power of 2: fast
	bin_width = rep(res, n)
	# cis contacts of two bins by their offset (0: none)
	by_offset = c(0,
		forward_pixel_cpp(bin_width, bin_width, res * seq_len(n), kernel$z, kernel$lmin,
			kernel$slope, kernel$maxval, kernel$maxval_density, 0))
	# c on the ring: offsets 0, 1, 2, ... from the start and -1, -2, ... from the end
	wrapped = numeric(n_fft)
	wrapped[1:n] = by_offset[1:n]
	wrapped[n_fft - (1:(n - 1)) + 1] = by_offset[2:n]
	# cis of each bin with the bins where x = 1
	convolve_kernel = function(x) {
		padded = c(x, rep(0, n_fft - n))
		product = stats::fft(wrapped) * stats::fft(padded)
		Re(stats::fft(product, inverse = TRUE))[1:n] / n_fft
	}
	convolve_kernel(as.numeric(keep)) / convolve_kernel(rep(1, n))
}

# per 10 kb bin: share of its cis (along its reference chromosome) whose partner bin is kept;
# v_cis = sum over kept bins of f vr
.visible_cis = function(b, res = 1e4){
	kernel = forward_kernel_args(0)
	b[, .(id = id, vr = .chrom_visible_share(keep, res, kernel)), by = chr]
}

# the bins of the map, with vr (visible cis share, chrs only) and quiet (not yet set)
.alpha_bins = function(hic, mask, chrs){
	bins = .map_bins(hic, mask, chrs)
	bins[, vr := NA_real_]
	visible = .visible_cis(bins[chr %in% chrs])
	bins[visible$id, vr := visible$vr]
	bins[, quiet := FALSE]
	bins
}

# chromosome lengths as the last bin end
.chrom_ends = function(bins, chrs){
	bins[chr %in% chrs, .(chrom_length = max(end)), by = chr]
}

# quiet regions of a graph (GRanges without chr prefix): graph nodes of chrs, farther than buf from
# any ALT junction, loose end or chromosome end
.quiet_regions = function(gg, buf = 5e6, chrs = c(1:22, 'X')){
	# graphs without loose end copy numbers: computed from the node and edge CN
	if (!all(c('loose.cn.left', 'loose.cn.right') %in% names(gg$nodes$dt)))
		gg = loosefix(gg)
	node_gr = .bare_gr(gg$nodes$gr)
	node_dt = gg$nodes$dt
	node_chr = as.character(GenomicRanges::seqnames(node_gr))
	node_start = GenomicRanges::start(node_gr)
	node_end = GenomicRanges::end(node_gr)

	# positions to stay away from: ALT breakends
	breaks = data.table(chr = character(), pos = numeric())
	edge_dt = gg$edges$dt
	alt = if (nrow(edge_dt)) which(edge_dt$type == 'ALT' & edge_dt$cn > 0) else integer()
	if (length(alt)){
		ends = .bare_gr(unlist(gg$edges[alt]$grl))
		breaks = data.table(chr = as.character(GenomicRanges::seqnames(ends)),
			pos = GenomicRanges::start(ends))
	}
	# loose ends
	loose = which(node_dt$loose.cn.left > 0)
	breaks = rbind(breaks, data.table(chr = node_chr[loose], pos = node_start[loose]))
	loose = which(node_dt$loose.cn.right > 0)
	breaks = rbind(breaks, data.table(chr = node_chr[loose], pos = node_end[loose]))
	bad = data.table(chr = breaks$chr, start = breaks$pos - buf,
		end = breaks$pos + buf)

	# first / last buf of every chromosome
	extent = data.table(chr = node_chr, start = node_start, end = node_end)[,
		.(start = min(start), end = max(end)), by = chr]
	bad = rbind(bad,
		extent[, .(chr, start = start, end = pmin(end, start + buf - 1))],
		extent[, .(chr, start = pmax(start, end - buf + 1), end = end)])

	bad_gr = GenomicRanges::GRanges(bad$chr, IRanges::IRanges(pmax(1, bad$start), bad$end))
	GenomicRanges::setdiff(
		GenomicRanges::reduce(node_gr[node_chr %in% as.character(chrs)]),
		GenomicRanges::reduce(bad_gr))
}

# the CN of the most bp of the graph's nodes on chrs
.modal_cn = function(gg, chrs){
	node_gr = .bare_gr(gg$nodes$gr)
	nodes = data.table(chr = as.character(GenomicRanges::seqnames(node_gr)),
		cn = as.numeric(gg$nodes$dt$cn),
		bp = as.numeric(BiocGenerics::width(node_gr)))
	by_cn = nodes[chr %in% chrs & cn > 0, .(bp = sum(bp)), by = cn]
	if (!nrow(by_cn))
		stop('no graph node with CN > 0 on chr1-22 + X')
	by_cn$cn[which.max(by_cn$bp)]
}

# sets quiet without a graph: kept bins > 5 Mb from the chromosome ends
.mark_quiet_reference = function(bins, chrs){
	chrom = .chrom_ends(bins, chrs)
	bins[chrom, on = 'chr', quiet := keep & start > 5e6 & end <= i.chrom_length - 5e6]
	bins
}

# sets quiet with a graph: kept bins inside the quiet regions whose nodes all have the modal CN
.mark_quiet_graph = function(bins, gg, quiet_gr, modal_cn){
	node_gr = .bare_gr(gg$nodes$gr)
	node_cn = as.numeric(gg$nodes$dt$cn)
	bin_gr = .as_gr(bins)
	inside = GenomicRanges::findOverlaps(bin_gr, quiet_gr, type = 'within')
	candidates = intersect(which(bins$keep), S4Vectors::queryHits(inside))
	hits = GenomicRanges::findOverlaps(bin_gr[candidates], node_gr)
	overlaps = data.table(candidate = S4Vectors::queryHits(hits),
		cn = node_cn[S4Vectors::subjectHits(hits)])
	modal = overlaps[, .(ok = all(cn == modal_cn)), by = candidate][ok %in% TRUE]
	bins[candidates[modal$candidate], quiet := TRUE]
	bins
}

# -- the karyotypes: w, f and t_cis
#
# w and f are shares of the genome per tile (of the DNA, of the cis ends). t_cis = the share of cis
# contacts that fall between quiet bins of different reference chromosomes: walks that join two
# chromosomes put cis contacts there, which must not be counted as background.

# without a graph: tiles of size tile of a diploid reference genome, t_cis = 0
.reference_karyotype = function(bins, chrs, tile, integrals, E){
	tiles = bins[chr %in% chrs, .(start = min(start), end = max(end)),
		by = .(chr, tile_index = (start - 1) %/% tile)]
	chrom = .chrom_ends(bins, chrs)
	tiles[chrom, on = 'chr', chrom_length := i.chrom_length]
	tiles[, width := end - start + 1]
	phi = .conserve_refint(integrals, tiles$start - 1, tiles$end, tiles$chrom_length) +
		E * tiles$width
	G = 2 * sum(tiles$width)
	tiles[, `:=`(w = 2 * width / G, f = phi / sum(phi))]
	list(tiles = tiles, G = G, tcis = 0)
}

# the two tilings shared by all random karyotypes of a graph: all bins of chrs on tiles of size
# tile (for w and f), and the quiet modal-CN regions on 1 Mb tiles (for t_cis), with quiet_share =
# the quiet kept share of each of the latter
.karyotype_tilings = function(gw, gg, bins, chrs, tile, quiet_gr, modal_cn){
	prefixed = any(grepl('^chr', as.character(GenomicRanges::seqnames(gg$nodes$gr))))
	prefix = if (prefixed) 'chr' else ''
	genome_bins = bins[chr %in% chrs]
	genome = GenomicRanges::reduce(GenomicRanges::GRanges(paste0(prefix, genome_bins$chr),
		IRanges::IRanges(genome_bins$start, genome_bins$end)))
	all_tiles = prep_for_sim(gw, genome, tile)

	node_gr = .bare_gr(gg$nodes$gr)
	modal_gr = node_gr[as.numeric(gg$nodes$dt$cn) %in% modal_cn]
	touching = GenomicRanges::findOverlaps(quiet_gr, modal_gr)
	region = quiet_gr[S4Vectors::queryHits(touching)]
	region = GenomicRanges::intersect(GenomicRanges::reduce(region),
		GenomicRanges::reduce(modal_gr))
	region = GenomicRanges::GRanges(
		paste0(prefix, as.character(GenomicRanges::seqnames(region))),
		IRanges::ranges(region))
	quiet_tiles = prep_for_sim(gw, region, 1e6)

	tiles = quiet_tiles$tiled.target
	tile_gr = GenomicRanges::GRanges(sub('^chr', '', as.character(tiles$seqnames)),
		IRanges::IRanges(tiles$start, tiles$end))
	quiet_bp = .overlap_bp(tile_gr, .as_gr(bins)[bins$quiet])
	list(all_tiles = all_tiles, quiet_tiles = quiet_tiles,
		quiet_share = quiet_bp / tiles$width)
}

# one random karyotype (gw): 1 Mb tiles with w = w_I / G and f = f_I; G; and t_cis, the cis share
# between quiet bins of different chromosomes
.alpha_karyotype = function(gw, tilings, E){
	tiling = tilings$all_tiles
	cis_totals = .walk_cis(gw, tiling$tiled.target, tiling$widthdt)
	tiles = tiling$tiled.target
	Gc = cis_totals$cis + E * cis_totals$G  # all cis ends of the genome
	# tiles outside the graph's nodes: 2 reference copies, as in G (.walk_cis() leaves them 0)
	out = is.na(tiles$node.id)
	if (any(out)){
		cis_totals$cnw[out] = 2 * tiles$width[out]
		chrom_length = .conserve_lengths(tiles$seqnames[out],
			GenomeInfoDb::seqlengths(gw$graph$gr), tiles$end[out])
		cis_totals$phi[out] = 2 * .conserve_refint(.cis_integrals(), tiles$start[out] - 1,
			tiles$end[out], chrom_length)
	}
	weights = tiles[, .(chr = sub('^chr', '', as.character(seqnames)), start, end, width,
		w = cis_totals$cnw / cis_totals$G,
		f = ifelse(cis_totals$cnw > 0, (cis_totals$phi + E * cis_totals$cnw) / Gc, 0))]

	# walk cis map C on the quiet tiles, without any background (if.interchr = FALSE); depth = 2
	# is haploid depth 1, the unit of F and G. t_cis from its pixels between different
	# chromosomes, x 2 because each pixel is stored once but has two ends
	sim = forward_simulate(gw, depth = 2, prepped = tilings$quiet_tiles, if.interchr = FALSE,
		gm.out = FALSE, conserve = FALSE)
	sim_chr = sub('^chr', '', as.character(sim$gr$seqnames))
	between = sim$dat[sim_chr[i] != sim_chr[j]]
	share = tilings$quiet_share
	tcis = 2 * sum(between$value * share[between$i] * share[between$j]) / Gc
	list(tiles = weights, G = cis_totals$G, tcis = tcis)
}

# one random karyotype of the graph per seed
.random_karyotypes = function(gg, bins, seeds, chrs, tile, quiet_gr, modal_cn, E){
	tilings = NULL
	lapply(seeds, function(s){
		set.seed(s)
		gw = sample.gwalks(gg, N = 1, verbose = FALSE)[[1]]
		# the tilings depend on the graph only: made for the first seed, then reused
		if (is.null(tilings))
			tilings <<- .karyotype_tilings(gw, gg, bins, chrs, tile, quiet_gr, modal_cn)
		.alpha_karyotype(gw, tilings, E)
	})
}

# -- the fit
#
# Two numbers are observed: S, the contact ends between all kept bins, and T, those between quiet
# bins of different chromosomes, where nearly all contacts are background. The model gives the share
# of all contact ends K expected in each set at a given alpha: S = K v(alpha), T = K t(alpha). Their
# ratio T / S does not depend on K, so it fixes alpha; then K = S / v(alpha) gives the depth.

# v_0, v_1, v_2, v_cis and t_0, t_1, t_2, t_cis of one karyotype (.alpha_karyotype()) on the bins
# (keep, quiet, vr). fmax = the largest f_I / (w_I / G) (cis relative to the genome mean; reported
# only)
.alpha_pieces = function(karyotype, bins){
	tiles = karyotype$tiles
	kept = which(bins$keep)
	hits = GenomicRanges::findOverlaps(.as_gr(bins)[kept], .as_gr(tiles))
	i = kept[S4Vectors::queryHits(hits)]
	j = S4Vectors::subjectHits(hits)
	# w and f of each tile spread over its bins
	share = (pmin(bins$end[i], tiles$end[j]) - pmax(bins$start[i], tiles$start[j]) + 1) /
		tiles$width[j]
	bin_weights = data.table(chr = bins$chr[i], quiet = bins$quiet[i], vr = bins$vr[i],
		w = tiles$w[j] * share, f = tiles$f[j] * share)
	quiet = bin_weights[quiet == TRUE, .(w = sum(w), f = sum(f)), by = chr]
	# sum of x_I y_J over ordered pairs of bins on different chromosomes: all pairs minus those
	# on the same chromosome (x, y = sums per chromosome)
	pairs = function(x, y) sum(x) * sum(y) - sum(x * y)
	W = bin_weights[, sum(w)]
	Fv = bin_weights[, sum(f)]
	list(v0 = W^2, v1 = W * Fv, v2 = Fv^2, vcis = bin_weights[, sum(f * vr)],
		t0 = pairs(quiet$w, quiet$w), t1 = pairs(quiet$w, quiet$f),
		t2 = pairs(quiet$f, quiet$f), tcis = karyotype$tcis,
		fmax = tiles[w > 0, max(f / w)])
}

# v(al) of eq. 9 from the pieces p of one karyotype
.visible_share = function(al, p){
	(1 - al) * p$vcis + (p$v0 - 2 * (1 - al) * p$v1 + (1 - al)^2 * p$v2) / al
}

# alpha from the pieces of one karyotype: both roots of eq. 10 (divided by S), TS = T / S
.alpha_root = function(TS, p){
	# eq. 9 times alpha, for x = v and t:
	#   alpha x(alpha) = alpha^2 (x_2 - x_cis) + alpha (x_cis + 2 x_1 - 2 x_2)
	#                    + (x_0 - 2 x_1 + x_2)
	# so TS v(alpha) = t(alpha) becomes A alpha^2 + B alpha + C = 0
	A = TS * (p$v2 - p$vcis) - (p$t2 - p$tcis)
	B = TS * (p$vcis + 2 * p$v1 - 2 * p$v2) - (p$tcis + 2 * p$t1 - 2 * p$t2)
	C = TS * (p$v0 - 2 * p$v1 + p$v2) - (p$t0 - 2 * p$t1 + p$t2)
	disc = B^2 - 4 * A * C
	if (!is.finite(disc) || disc < 0)
		return(c(NA_real_, NA_real_))
	sort((-B + c(-1, 1) * sqrt(disc)) / (2 * A))
}

# one row per karyotype (seeds NULL: no graph, seed NA): alpha, v(alpha), v_gm = v at the fallback
# alpha, G, and diagnostics that the fit does not use: b_quiet, b_min = background per copy-bp
# relative to the genome mean, p_I / (w_I / G) = (1 - (1 - alpha) f_I / (w_I / G)) / alpha, in the
# quiet bins and at the tile with the most cis (b_min < 0: karyotype not possible at this alpha)
.fit_per_seed = function(karyotypes, pieces, ends, seeds){
	data.table::rbindlist(lapply(seq_along(karyotypes), function(k){
		p = pieces[[k]]
		root = .alpha_root(ends$T / ends$S, p)[2]  # the larger root
		data.table(seed = if (is.null(seeds)) NA_integer_ else seeds[k], alpha = root,
			v = .visible_share(root, p), v_gm = .visible_share(alpha_gm12878, p),
			G = karyotypes[[k]]$G,
			tcis = p$tcis, vcis = p$vcis,
			b_quiet = (1 - (1 - root) * p$t1 / p$t0) / root,
			b_min = (1 - (1 - root) * p$fmax) / root)
	}))
}

# why alpha cannot be fitted ('' if it can)
.alpha_fit_failure = function(quiet_mb, n_min, ends, alphas){
	if (quiet_mb < n_min)
		sprintf('only %.0f Mb of quiet modal-CN bins (< %g)', quiet_mb, n_min)
	else if (!is.finite(ends$T / ends$S) || ends$T <= 0)
		'no contacts between quiet bins'
	else if (!any(is.finite(alphas) & alphas > 0 & alphas < 1))
		'no solution in (0, 1)'
	else
		''
}

#' Background fraction and depth of a library under the conserved model
#'
#' @param hic .hic or .mcool path (raw counts; 10 kb resolution needed)
#' @param gg gGraph with node CN (same build as hic); NULL: a diploid reference genome
#' @param mask reference mask as estimate.depthratio()
#' @param seeds one random karyotype per seed; alpha = the median of their fits
#' @param n_min fewest Mb of quiet bins (kept, modal CN, > 5 Mb from any ALT junction, loose end
#'   or chromosome end) for a fit
#' @param chrs chromosomes used
#' @param alpha a given background fraction: only the depth is estimated (at that alpha)
#' @param tile size of the reference tiles on which w and f are computed and spread uniformly over
#'   their 10 kb bins (t_cis stays on 1 Mb tiles)
#' @return list(alpha, depth (per copy-bp, GM12878 units: K / G = contact_ends_per_bp_1x x depth),
#'   K, G, v, converged, reason, S, T, modal_cn, quiet_mb, per.seed = data.table of every fit).
#'   A failed fit gives alpha_gm12878 with a warning; K and depth then use it.
#' @export
estimate.alpha = function(hic, gg = NULL, mask = NULL, seeds = 42:44, n_min = 100,
	chrs = as.character(c(1:22, 'X')), alpha = NULL, tile = 1e6){
	# the caller's random number state is restored on exit
	seed_state = get0('.Random.seed', .GlobalEnv)
	on.exit(if (is.null(seed_state))
		suppressWarnings(rm('.Random.seed', envir = .GlobalEnv))
		else
		assign('.Random.seed', seed_state, .GlobalEnv))
	E = .conserve_adjacent()
	integrals = .cis_integrals()

	# 1. 10 kb bins of the map: kept, visible cis share, quiet
	bins = .alpha_bins(hic, mask, chrs)
	if (is.null(gg)){
		bins = .mark_quiet_reference(bins, chrs)
		modal_cn = 2
	} else {
		modal_cn = .modal_cn(gg, chrs)
		quiet_gr = .quiet_regions(gg, chrs = chrs)
		bins = .mark_quiet_graph(bins, gg, quiet_gr, modal_cn)
	}
	quiet_mb = bins[quiet == TRUE, sum(end - start + 1)] / 1e6

	# 2. observed contact ends S and T
	ends = .map_ends(hic, bins, chrs)

	# 3. w, f and t_cis of one or several karyotypes
	karyotypes = if (is.null(gg))
		list(.reference_karyotype(bins, chrs, tile, integrals, E))
	else
		.random_karyotypes(gg, bins, seeds, chrs, tile, quiet_gr, modal_cn, E)

	# 4. solve for alpha, one fit per karyotype
	pieces = lapply(karyotypes, .alpha_pieces, bins = bins)
	per = .fit_per_seed(karyotypes, pieces, ends, if (!is.null(gg)) seeds)
	reason = .alpha_fit_failure(quiet_mb, n_min, ends, per$alpha)

	# 5. alpha and v(alpha): given, fallback (failed fit) or median of the fits
	if (!is.null(alpha)){
		v = stats::median(vapply(pieces, function(p) .visible_share(alpha, p), 0))
		reason = 'alpha given'
	} else if (nzchar(reason)){
		warning('background fraction not fitted (', reason, '): alpha = ', alpha_gm12878,
			call. = FALSE)
		alpha = alpha_gm12878
		v = stats::median(per$v_gm)
	} else {
		ok = is.finite(per$alpha) & per$alpha > 0 & per$alpha < 1
		alpha = stats::median(per$alpha[ok])
		v = stats::median(per$v[ok])
	}

	# 6. contact ends K and depth
	K = ends$S / v
	G = per$G[1]
	list(alpha = alpha, depth = K / G / contact_ends_per_bp_1x, K = K, G = G, v = v,
		converged = !nzchar(reason), reason = reason, S = ends$S, T = ends$T,
		modal_cn = modal_cn, quiet_mb = quiet_mb, per.seed = per[, v_gm := NULL][])
}
