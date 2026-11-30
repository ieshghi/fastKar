# Contact-conserving ("balanced") trans term of the Hi-C forward model.
#
# Principle: every bp of every copy has the same total number of contacts K. Its cis contacts are the distance kernel
# integrated along its own walk, F(x) + F(L - x) at position x of a linear walk of length L (2 F(L/2) on a circle),
# F(d) = integral of distance_density from 10 kb to d. Trans takes the rest: per copy-bp b = (K - cis) / (D S), and the
# trans pixel is width_i width_j D B_i B_j, B_i = the sum of b over the copies on tile i (replaces CN_i in the current
# term width_i width_j D CN_i CN_j). Since trans is rank one, S has a closed form: S^2 = sum over all copies (K - cis) w / D.
# S runs over the whole genome: the walks' copies, each node's remaining graph copies (node CN - copies the walks use,
# placed at their reference positions) and, outside the graph's nodes, 2 reference copies of chr1-22 + X.
# K is fixed (diploid calibration on hg38 chr1-22 + X): K = D 2G + mean reference cis, so a diploid reference genome has
# bp-weighted mean b = 1 (its trans equals the current model's) and S_ref = 2G. A fixed K makes the genome-wide total
# contacts linear in copy number, as estimate.depthratio() assumes (depth per kept copy-bp).
# trans.ratio (2026-11-24, model A): the library's trans density relative to GM12878. D = trans.ratio x interchrom_density, and K, S_ref
# follow from that D (K = trans.ratio D 2G + mean reference cis); cis is unchanged. 1 = the GM12878 model. Fitted with the depth by
# estimate.depthratio(); the two go together (depth = depth_1 K_1 / K).
# On by default (2026-11-18); off with options(fastKar.conserve = FALSE) (or conserve = FALSE in forward_simulate(), simulate_walks(), simulate_diploid_map()).
# Derivation and checks: ~/contexts/fastKar/docs/conservation_model_handoff.md.

#' hg38 lengths of chr1-22 and X (from the GM12878 .hic the kernel was trained on): calibration genome of K
conserve_chrlen_hg38 = c(`1` = 248956422, `2` = 242193529, `3` = 198295559, `4` = 190214555, `5` = 181538259, `6` = 170805979,
                         `7` = 159345973, `8` = 145138636, `9` = 138394717, `10` = 133797422, `11` = 135086622, `12` = 133275309,
                         `13` = 114364328, `14` = 107043718, `15` = 101991189, `16` = 90338345, `17` = 83257441, `18` = 80373285,
                         `19` = 58617616, `20` = 64444167, `21` = 46709983, `22` = 50818468, `X` = 156040895)

.conserve_cache = new.env(parent = emptyenv())

#' Constants of the conserved trans term: D, F, G (= integral of F), K, S_ref. Built once per D (= trans.ratio x interchrom_density) and spline.
#'
#' F and G are the Hi-C kernel's own cumulative integrals (forward_FG_cpp(), the G of the pixel-integrated kernel), restarted
#' at 10 kb: contacts below 10 kb are left out of F, since they are about the same for every bp, so K absorbs them.
#' @param trans.ratio trans density relative to GM12878 (scales D; K and S_ref follow)
#' @return list(D, z, F, G, K, S_ref, chrlen)
conserve_model = function(trans.ratio = 1){
    if (!is.numeric(trans.ratio) || length(trans.ratio) != 1 || !is.finite(trans.ratio) || trans.ratio <= 0) stop('trans.ratio must be a single positive number')
    D = trans.ratio * fastKar::interchrom_density
    z = environment(fastKar::splineobj$distance_spline)$z  # cache keyed on the spline too (K and S_ref depend on it)
    key = sprintf('%.17g', D)
    m = .conserve_cache[[key]]
    if (!is.null(m) && identical(m$D, D) && identical(m$z, z)) return(m)
    ka = forward_kernel_args(0); x0 = 1e4
    FG = function(s) forward_FG_cpp(as.numeric(s), ka$z, ka$lmin, ka$slope, ka$maxval, ka$maxval_density)
    FG0 = FG(x0)
    m = list(D = D, z = z,
             F = function(d) FG(pmax(d, x0))$F - FG0$F,                                     # int_{10 kb}^{d} rho
             G = function(x){ x = pmax(x, x0); FG(x)$G - FG0$G - FG0$F * (x - x0) },         # int_{10 kb}^{x} F
             chrlen = conserve_chrlen_hg38)
    L = m$chrlen; G2 = 2 * sum(L); refcis = .conserve_refint(m, 0, L, L)
    m$K = D * G2 + 2 * sum(refcis) / G2
    m$S_ref = sqrt(2 * sum(m$K * L - refcis) / D)
    .conserve_cache[[key]] = m
    m
}

#' Integral of the reference cis contacts per bp over [a, b] (0-based continuous coordinates) of a chromosome of length L
#' @noRd
.conserve_refint = function(m, a, b, L) m$G(b) - m$G(a) + m$G(L - a) - m$G(L - b)

#' Chromosome lengths for reference positions: given seqlengths where known, else the calibration (hg38) length of the
#' same chromosome ('chr' prefix ignored), else the largest end seen (ends)
#' @noRd
.conserve_lengths = function(chr, seqlengths = NULL, ends = NULL){
    chr = as.character(chr)
    L = if (is.null(seqlengths)) rep(NA_real_, length(chr)) else as.numeric(seqlengths[chr])
    miss = is.na(L)
    L[miss] = conserve_chrlen_hg38[sub('^chr', '', chr[miss])]
    miss = is.na(L)
    if (any(miss) && !is.null(ends)) L[miss] = stats::ave(as.numeric(ends), chr, FUN = max)[miss]
    L
}

#' Cis contacts of a set of walks over the whole genome (closed form; used by both trans models)
#'
#' @param walks gWalk or list(graph, snode.id, circular) as in simulate_walks(); every walk counts (also those off the target)
#' @param tiled.target,widthdt from prep_for_sim()
#' @return list(phi = per tile, cis contacts of its copies (walks + remaining graph copies); cnw = per tile, copy-bp of those copies;
#'   cis, G = cis contacts and copy-bp of the whole genome (walks, remaining graph copies, 2 reference copies outside the graph); outside_bp)
#' @noRd
.walk_cis = function(walks, tiled.target, widthdt){
    if (is.null(walks$graph)) stop('the conserved trans term needs the genome graph: pass a gWalk or list(graph, snode.id, circular)')
    m = conserve_model()  # F, G only: they do not depend on the trans ratio
    nd = data.table::as.data.table(walks$graph$nodes$dt)[, .(node.id, chr = as.character(seqnames), start, end, cn = as.numeric(cn))]
    nd[is.na(cn), cn := 0]
    sl = GenomeInfoDb::seqlengths(walks$graph$gr)
    nd[, L := .conserve_lengths(chr, sl, end)]
    sn = walks$snode.id
    wcn = walks$dt$cn; if (is.null(wcn)) wcn = rep(1, length(sn))
    circ = walks$circular
    # every row (tile or untiled node part) of every walk, its position along the walk and its cis integral I
    rows = walk_rows(sn, tiled.target, widthdt)
    r = data.table(w = rep(seq_along(sn), diff(rows$walk_ptr)), orig = rows$orig, width = rows$width)
    r[, x2 := cumsum(width), by = w][, `:=`(x1 = x2 - width, Lw = sum(width)), by = w][, `:=`(cn = wcn[w], circ = circ[w])]
    r[, I := ifelse(circ, width * 2 * m$F(Lw / 2), m$G(x2) - m$G(x1) + m$G(Lw - x1) - m$G(Lw - x2))]
    # remaining graph copies of each node, at reference positions
    used = data.table(node.id = abs(unlist(sn)), u = rep(wcn, base::lengths(sn)))[, .(used = sum(u)), by = node.id]
    nd = merge(nd, used, by = 'node.id', all.x = TRUE)[is.na(used), used := 0][, res := cn - used]
    if (any(nd$res < 0)){
        warning(sum(nd$res < 0), ' nodes are used by the walks more often than their graph CN; their remaining copies are set to 0')
        nd[res < 0, res := 0]
    }
    nd[, Iref := .conserve_refint(m, start - 1, end, L)]
    og = conserve_outside(walks$graph)
    # per tile: the walks' copies + the node's remaining copies
    tt = tiled.target
    phi = cnw = numeric(nrow(tt))
    bw = r[!is.na(orig), .(v = sum(cn * I), b = sum(cn * width)), by = orig]
    phi[bw$orig] = bw$v; cnw[bw$orig] = bw$b
    res = nd$res[match(tt$node.id, nd$node.id)]; res[is.na(res)] = 0
    ttL = .conserve_lengths(tt$seqnames, sl, tt$end)
    phi = phi + res * .conserve_refint(m, tt$start - 1, tt$end, ttL)
    cnw = cnw + res * tt$width
    list(phi = phi, cnw = cnw, outside_bp = og$outside_bp,
         cis = r[, sum(cn * I)] + nd[, sum(res * Iref)] + 2 * og$outside_bp * m$K - og$Q_out,
         G = r[, sum(cn * width)] + nd[, sum(res * (end - start + 1))] + 2 * og$outside_bp)
}

#' Per-tile trans weights B of a set of walks under the conserved trans term
#'
#' @param walks gWalk or list(graph, snode.id, circular) as in simulate_walks(); every walk counts (also those off the target)
#' @param tiled.target,widthdt from prep_for_sim()
#' @param trans.ratio as conserve_model()
#' @return list(B = per-tile weight, replacing tiled.target$cn in the trans term; S; outside_bp = genome bp outside the graph's nodes)
trans_weights = function(walks, tiled.target, widthdt, trans.ratio = 1){
    m = conserve_model(trans.ratio)
    x = .walk_cis(walks, tiled.target, widthdt)
    S = sqrt((m$K * x$G - x$cis) / m$D)
    list(B = (m$K * x$cnw - x$phi) / (tiled.target$width * m$D * S), S = S, outside_bp = x$outside_bp)
}

# Fixed background fraction model (2026-11-25; derivation and notation: ~/public_html/reports/balanced_trans_model; alpha = not NULL). The map is
#   M_IJ = K [ (1 - alpha) c_IJ + alpha p_I p_J ],   alpha p_I = w_I / G - (1 - alpha) f_I
# alpha = background fraction, K = contact ends, w_I = copy-bp of tile I (cnw), G = copy-bp of the genome, c_IJ = cis share of the pair, f_I = share of
# all cis ends. In the code: C = walk cis map (kernel, >= 10 kb), phi_I = its total over the copies of tile I, E = cis per copy-bp below 10 kb
# (.conserve_adjacent()), Gc = all cis ends of the genome (cis + E G), so c_IJ = C_IJ / Gc, f_I = (phi_I + E w_I) / Gc, ap_I = alpha p_I.
# The map is assembled as s [C_IJ + ap_I ap_J / Q] with s = K (1 - alpha) / Gc and Q = alpha (1 - alpha) / Gc (.alpha_weights(); kinf's
# _alpha_trans() returns the same s, Q, ap). Only the shape of the cis kernel matters. alpha and K are fixed across karyotypes. Depth is per copy-bp: K / G = contact_ends_per_bp_1x x depth.

# contact ends per copy-bp at depth 1 (10 kb tiles, own tile left out) of GM12878, and its background fraction (estimated 2026-11-25, iraj_blog.R)
contact_ends_per_bp_1x = 0.004590656
alpha_gm12878 = 0.325  # default background fraction of simulations and of failed fits

# alpha argument of the simulators -> number, or NULL = the previous model (trans.ratio / conserve). Default option fastKar.alpha (FALSE: previous
# model), else alpha_gm12878; a default gives way to trans.ratio != 1, conserve = FALSE and the long-read models
.resolve_alpha = function(alpha, default, trans.ratio = 1, conserve = TRUE, model = 0){
    if (is.null(alpha) || isFALSE(alpha)) return(NULL)
    if (trans.ratio != 1 || !isTRUE(conserve) || model != 0){
        if (default) return(NULL)
        stop('alpha (fixed background fraction model) needs model = 0 and no trans.ratio / conserve = FALSE')
    }
    alpha
}

#' Cis contacts per copy-bp between adjacent 10 kb tiles at < 10 kb, which F (restarted at 10 kb) leaves out: 2 int_0^10kb rho(s) s / 10kb ds
#' @noRd
.conserve_adjacent = function(){
    ka = forward_kernel_args(0); h = exp(ka$lmin)
    stopifnot(isTRUE(all.equal(h, 1e4)), ka$slope > -2)
    2 * distance_density(h) * h / (ka$slope + 2)  # power law below the first knot
}

#' Scale and background weights of the fixed background fraction model (notation of the derivation page)
#'
#' @param phi,w per-tile cis contacts (kernel, >= 10 kb) and copy-bp w_I; cis, G whole-genome totals (.walk_cis())
#' @param alpha background fraction of all contacts, in (0, 1)
#' @param E cis per copy-bp below 10 kb, added to phi and cis (.conserve_adjacent())
#' @return list(s = K (1 - alpha) / Gc per unit depth (fastKar's depth, 2 copies): the scale of the walk cis map C, s C_IJ = K (1 - alpha) c_IJ;
#'   Q = alpha (1 - alpha) / Gc, so that s ap_I ap_J / Q = K alpha p_I p_J; ap = alpha p_I; f = f_I; Gc = all cis ends of the genome).
#'   forward_assemble_cpp() takes the background as rho = 1 / Q and per-bp weights ap / width.
#' @noRd
.alpha_weights = function(phi, w, cis, G, alpha, E = .conserve_adjacent()){
    if (!is.numeric(alpha) || length(alpha) != 1 || !is.finite(alpha) || alpha <= 0 || alpha >= 1) stop('alpha must be a single number in (0, 1)')
    Gc = cis + E * G
    f = (phi + E * w) / Gc
    ap = w / G - (1 - alpha) * f
    if (any(ap < -1e-9 * w / G)) stop(structure(class = c('negative_trans', 'error', 'condition'), list(call = NULL, message = paste0(sum(ap < -1e-9 * w / G),
        ' tiles have negative background contacts at alpha = ', signif(alpha, 3), ': this karyotype is not possible at this background fraction'))))
    list(s = contact_ends_per_bp_1x * G * (1 - alpha) / Gc, Q = alpha * (1 - alpha) / Gc, ap = ap, f = f, Gc = Gc)
}

#' Contribution of the genome outside a graph's nodes to D S^2 of the conserved trans term
#'
#' Chromosomes 1-22 + X at the graph's own lengths (else the calibration lengths), minus the graph's nodes, as 2 reference
#' copies: Q_out = sum 2 (K w - I_ref). Used by trans_weights() and written by prep_data_for_py() for kinf.
#' @param gg gGraph
#' @param trans.ratio as conserve_model()
#' @return list(Q_out, outside_bp)
conserve_outside = function(gg, trans.ratio = 1){
    m = conserve_model(trans.ratio); K = m$K
    nd = data.table::as.data.table(gg$nodes$dt)[, .(chr = as.character(seqnames), start, end)]
    sl = GenomeInfoDb::seqlengths(gg$gr)
    key = names(m$chrlen); gchr = unique(nd$chr)
    style = ifelse(paste0('chr', key) %in% gchr & !(key %in% gchr), paste0('chr', key), key)
    Lfill = .conserve_lengths(style, sl)
    out = data.table::as.data.table(GenomicRanges::setdiff(GenomicRanges::GRanges(style, IRanges::IRanges(1, Lfill)),
                                                           GenomicRanges::GRanges(nd$chr, IRanges::IRanges(nd$start, nd$end))))
    out[, L := Lfill[match(as.character(seqnames), style)]]
    list(Q_out = if (nrow(out)) out[, sum(2 * (K * width - .conserve_refint(m, start - 1, end, L)))] else 0,
         outside_bp = sum(out$width))
}

#' Per-tile trans weights of a diploid reference genome (2 copies at reference positions, calibration S_ref)
#'
#' @param tiled.target data.table with seqnames, start, end, width
#' @param seqlengths optional named chromosome lengths (else the hg38 calibration lengths; else the largest tile end)
#' @param trans.ratio as conserve_model()
reference_trans_weights = function(tiled.target, seqlengths = NULL, trans.ratio = 1){
    m = conserve_model(trans.ratio)
    L = .conserve_lengths(tiled.target$seqnames, seqlengths, tiled.target$end)
    2 * (m$K * tiled.target$width - .conserve_refint(m, tiled.target$start - 1, tiled.target$end, L)) /
        (tiled.target$width * m$D * m$S_ref)
}

# ---- estimation: depth and trans ratio of the previous model (estimate.depthratio()), depth and background fraction of the fixed background fraction model (estimate.alpha())

#' Hi-C depth from total off-diagonal contacts per unit of genomic content
#'
#' depth = N / (calib x C). N = contacts between distinct kept 10 kb bins (each pixel once; the 10 kb self-pixels are left out, so
#' library differences in very short-range contacts do not set the depth), C = kept copy-bp
#' (sum over kept bins of bp x CN: graph node CN where the graph has nodes, ploidy elsewhere and everywhere without a graph).
#' A bin is kept if < half of it is in the reference mask. calib = contacts per kept copy-bp per unit depth on GM12878 at the
#' training depth (valid-pair coverage, per scripts/modeltraining.R), so GM12878 returns the training depth and depth is in
#' GM12878-equivalent valid-pair coverage. forward_simulate() takes this depth and halves it to the haploid depth.
#' Replaces the old formula (sum of the 1 Mb map x 300 / 3e9 x 2 / ploidy), 2026-11-18.
#' @param hic .hic or .mcool path (raw counts; needs the 10 kb resolution)
#' @param gg optional gGraph with node CN (same build as hic); bp not covered by its nodes get CN = ploidy
#' @param mask reference mask (GRanges or .rds path) of the build of hic; NULL = the shipped mask
#'   (inst/extdata/mask_{hg19,hg38}.rds), build picked from the chr1 length in the file
#' @param ploidy CN outside the graph (everywhere when gg is NULL)
#' @param purity only 1 is supported (normal contamination not handled yet)
#' Works at 10 kb only (the resolution of the calibration and of the excluded self-pixels).
#' @param calib off-diagonal contacts per kept copy-bp per unit depth (GM12878 training; default the shipped depth_calibration)
#' @param chrs chromosomes used
#' @param mc.cores cores over chromosome pairs (.hic)
#' @param fit.alpha also fit the library's trans ratio (below): the trans density relative to GM12878 that reproduces the
#'   observed trans:cis ratio of quiet regions (needs gg; 1 Mb resolution). The depth is then depth1 x K(1) / K(trans.ratio), which keeps
#'   the expected total of the conserved model at the observed one: depth and trans.ratio must be used together. Without gg, or when the
#'   fit fails, trans.ratio = 1 and depth = depth1 (a failed fit warns).
#' @param seeds one random karyotype per seed; trans.ratio = the median of their fits
#' @param n_min fewest quiet bins for a fit
#' @param bounds trans.ratio searched here; for each seed the lower end is raised to where every 1 Mb tile of its karyotype keeps a
#'   trans budget >= 1% of K; a root outside gives that bound. Median at a bound: converged = FALSE and a warning.
#' @return fit.alpha = FALSE: depth (numeric, with attributes N, content (kept copy-bp), kept_bp). TRUE: list(depth, trans.ratio,
#'   converged, reason, depth1, fit = modal_cn, n_bins, R_obs, R_mod1, lower, per.seed, cis_obs_mod, trans_obs_mod, leak)
#' @export
estimate.depthratio = function(hic, gg = NULL, mask = NULL, ploidy = 2, purity = 1, calib = fastKar::depth_calibration,
                               chrs = c(1:22, 'X'), mc.cores = 1, fit.alpha = TRUE, seeds = 42:44, n_min = 100, bounds = c(0.2, 10)){
    if (purity != 1) stop('estimate.depthratio: purity != 1 is not supported yet')
    res = 1e4
    mode = tools::file_ext(hic)
    if (mode == 'hic'){
        cl = strawr::readHicChroms(hic); cname = cl$name; clen = as.numeric(cl$length)
    } else if (mode == 'mcool'){
        cl = rhdf5::h5read(hic, paste0('/resolutions/', as.integer(res), '/chroms')); cname = cl$name; clen = as.numeric(cl$length)
    } else stop('estimate.depthratio: .hic or .mcool only')
    bare = sub('^chr', '', cname)
    mask = .read_mask(mask, .build_from_chr1(clen[match('1', bare)]))
    sel = match(chrs, bare)
    if (any(is.na(sel))) stop('estimate.depthratio: chromosomes missing from ', hic, ': ', paste(chrs[is.na(sel)], collapse = ', '))
    clen = setNames(clen[sel], chrs); cname = setNames(cname[sel], chrs)
    # kept 10 kb bins
    bins = gr2dt(gr.tile(si2gr(clen), res))[, .(seqnames = as.character(seqnames), start, end, width)]
    bgr = GenomicRanges::GRanges(bins$seqnames, IRanges::IRanges(bins$start, bins$end))
    o = GenomicRanges::findOverlaps(bgr, mask)
    mbp = tapply(BiocGenerics::width(GenomicRanges::pintersect(bgr[S4Vectors::queryHits(o)], mask[S4Vectors::subjectHits(o)])), S4Vectors::queryHits(o), sum)
    bins[, masked := 0][as.integer(names(mbp)), masked := as.numeric(mbp)][, keep := masked < width/2]
    # kept copy-bp: bp-weighted graph CN of each kept bin
    if (is.null(gg)){
        bins[, cn := ploidy]
    } else {
        nd = data.table::as.data.table(gg$nodes$dt)[, .(chr = sub('^chr', '', as.character(seqnames)), start, end, cn = as.numeric(cn))][is.na(cn), cn := 0]
        ngr = GenomicRanges::GRanges(nd$chr, IRanges::IRanges(nd$start, nd$end))
        o = GenomicRanges::findOverlaps(bgr, ngr)
        cbp = tapply(BiocGenerics::width(GenomicRanges::pintersect(bgr[S4Vectors::queryHits(o)], ngr[S4Vectors::subjectHits(o)])) * nd$cn[S4Vectors::subjectHits(o)],
                     S4Vectors::queryHits(o), sum)
        nbp = tapply(BiocGenerics::width(GenomicRanges::pintersect(bgr[S4Vectors::queryHits(o)], ngr[S4Vectors::subjectHits(o)])), S4Vectors::queryHits(o), sum)
        bins[, cn := ploidy][as.integer(names(cbp)), cn := (as.numeric(cbp) + ploidy * (width - as.numeric(nbp))) / width]  # bp outside the graph's nodes: ploidy
    }
    content = bins[keep == TRUE, sum(width * cn)]
    # N: kept x kept pixels, each once (upper triangle), 10 kb self-pixels excluded
    keepl = split(bins$keep, factor(bins$seqnames, levels = chrs))
    if (mode == 'hic'){
        pr = data.table::CJ(a = seq_along(chrs), b = seq_along(chrs))[a <= b]
        Ns = parallel::mclapply(seq_len(nrow(pr)), function(r){
            A = chrs[pr$a[r]]; B = chrs[pr$b[r]]
            x = data.table::as.data.table(strawr::straw('NONE', hic, cname[[A]], cname[[B]], 'BP', as.integer(res)))
            if (!nrow(x)) return(0)
            xi = as.integer(x$x/res) + 1L; yi = as.integer(x$y/res) + 1L
            sum(x$counts[keepl[[A]][xi] & keepl[[B]][yi] & (A != B | xi != yi)])
        }, mc.cores = mc.cores)
        N = sum(unlist(Ns))
    } else {
        grp = paste0('/resolutions/', as.integer(res))
        bc = rhdf5::h5read(hic, paste0(grp, '/bins/chrom')); bs = rhdf5::h5read(hic, paste0(grp, '/bins/start'))
        bc = sub('^chr', '', as.character(bc))
        off = bins[, .(o = .I[1] - 1L), by = seqnames]; off = setNames(off$o, off$seqnames)
        gid = ifelse(bc %in% chrs, off[bc] + as.integer(bs/res) + 1L, NA_integer_)  # file bin -> our bin
        kb = !is.na(gid) & bins$keep[ifelse(is.na(gid), 1L, gid)]
        dims = rhdf5::h5ls(hic)
        np = as.numeric(dims$dim[dims$group == paste0(grp, '/pixels') & dims$name == 'count'])
        chunk = 5e7; N = 0
        for (s in seq(1, np, by = chunk)){
            ix = list(seq(s, min(np, s + chunk - 1)))
            b1 = rhdf5::h5read(hic, paste0(grp, '/pixels/bin1_id'), index = ix) + 1L
            b2 = rhdf5::h5read(hic, paste0(grp, '/pixels/bin2_id'), index = ix) + 1L
            ct = rhdf5::h5read(hic, paste0(grp, '/pixels/count'), index = ix)
            N = N + sum(as.numeric(ct[kb[b1] & kb[b2] & b1 != b2]))
        }
    }
    depth = N / (calib * content)
    depth = structure(depth, N = N, content = content, kept_bp = bins[keep == TRUE, sum(width)])
    if (!fit.alpha) return(depth)
    d1 = as.numeric(depth)
    if (is.null(gg)){
        message('estimate.depthratio: no graph, trans ratio not fitted (trans.ratio = 1)')
        return(list(depth = d1, trans.ratio = 1, converged = FALSE, reason = 'no graph', depth1 = d1))
    }
    f = .fit_trans_ratio(hic, gg, d1, mask, seeds, n_min, bounds)
    list(depth = d1 * conserve_model()$K / conserve_model(f$trans.ratio)$K, trans.ratio = f$trans.ratio, converged = f$converged, reason = f$reason, depth1 = d1,
         fit = f[setdiff(names(f), c('trans.ratio', 'converged', 'reason'))])
}

# Library trans ratio (model A, 2026-11-24): the trans density of a library relative to GM12878, fitted on quiet regions; used by
# estimate.depthratio(fit.alpha = TRUE). Port of the blog's al_comp() / al_eval() / al_fit() (iraj_blog.R, 2026-11-24).
# Quiet bins: 1 Mb bins inside regions > 5 Mb from any ALT junction (CN > 0), loose end (CN > 0) and chromosome end, less than half
# masked, at one CN = the graph's bp-modal CN. R = (inter-chromosomal contacts per CN_i CN_j) / (cis contacts per copy at 1-5 Mb, same
# region). The ratio is fitted so that R of one random karyotype = observed R (depth cancels). Simulated inter-chromosomal pixels include cis
# across translocations. Cis does not depend on the ratio and the trans budgets are linear in it, so each karyotype is simulated once.

# 1 Mb raw counts on chr1-22 + X: bins (id, chr without prefix, start, end) and pixels i <= j (ids)
.read_1mb = function(hic, chrs = c(1:22, 'X'), res = 1e6){
    if (tools::file_ext(hic) == 'hic'){
        cl = strawr::readHicChroms(hic); bare = sub('^chr', '', cl$name); sel = match(chrs, bare)
        if (any(is.na(sel))) stop('chromosomes missing from ', hic)
        nm = cl$name[sel]; len = as.numeric(cl$length[sel])
        bins = data.table::rbindlist(lapply(seq_along(chrs), function(k){ s = seq(0, len[k] - 1, by = res); data.table(chr = as.character(chrs[k]), start = s + 1, end = pmin(s + res, len[k])) }))
        bins[, id := .I]; off = bins[, .(o = id[1] - 1L), by = chr]; off = setNames(off$o, off$chr)
        px = data.table::rbindlist(lapply(seq_along(chrs), function(a) data.table::rbindlist(lapply(a:length(chrs), function(b){
            x = data.table::as.data.table(strawr::straw('NONE', hic, nm[a], nm[b], 'BP', as.integer(res)))
            if (!nrow(x)) return(NULL)
            # straw's x is the first chromosome in file order
            swap = cl$index[sel[a]] > cl$index[sel[b]]  # cl is sorted by name; index is the file order
            x[, .(i = off[[as.character(chrs[if (swap) b else a])]] + as.integer(x / res) + 1L,
                  j = off[[as.character(chrs[if (swap) a else b])]] + as.integer(y / res) + 1L, v = counts)]
        }))))
    } else {
        G = paste0('/resolutions/', as.integer(res)); on.exit(rhdf5::h5closeAll())
        bins = data.table(chr = sub('^chr', '', as.character(rhdf5::h5read(hic, paste0(G, '/bins/chrom')))),
                          start = as.vector(rhdf5::h5read(hic, paste0(G, '/bins/start'))) + 1, end = as.vector(rhdf5::h5read(hic, paste0(G, '/bins/end'))))
        bins[, id := .I]
        px = data.table(i = as.vector(rhdf5::h5read(hic, paste0(G, '/pixels/bin1_id'))) + 1L, j = as.vector(rhdf5::h5read(hic, paste0(G, '/pixels/bin2_id'))) + 1L,
                        v = as.numeric(rhdf5::h5read(hic, paste0(G, '/pixels/count'))))
        bins = bins[chr %in% as.character(chrs)]; px = px[i %in% bins$id & j %in% bins$id]
    }
    list(bins = bins, px = px[, .(i = pmin(i, j), j = pmax(i, j), v)])
}

# quiet regions of a graph (GRanges without chr prefix)
.quiet_regions = function(gg, buf = 5e6, chrs = c(1:22, 'X')){
    nochr = function(g) GenomicRanges::GRanges(sub('^chr', '', as.character(GenomicRanges::seqnames(g))), IRanges::ranges(g))
    ngr = nochr(gg$nodes$gr); nd = gg$nodes$dt; ch = as.character(GenomicRanges::seqnames(ngr)); s = GenomicRanges::start(ngr); e = GenomicRanges::end(ngr)
    pos = data.table(ch = character(), p = numeric())
    ed = gg$edges$dt
    k = if (nrow(ed)) which(ed$type == 'ALT' & ed$cn > 0) else integer()
    if (length(k)){ b = nochr(unlist(gg$edges[k]$grl)); pos = data.table(ch = as.character(GenomicRanges::seqnames(b)), p = GenomicRanges::start(b)) }
    if ('loose.cn.left' %in% names(nd)){ l = which(nd$loose.cn.left > 0); pos = rbind(pos, data.table(ch = ch[l], p = s[l])) }
    if ('loose.cn.right' %in% names(nd)){ l = which(nd$loose.cn.right > 0); pos = rbind(pos, data.table(ch = ch[l], p = e[l])) }
    bad = data.table(ch = pos$ch, s = pos$p - buf, e = pos$p + buf)
    ext = data.table(ch, s, e)[, .(s = min(s), e = max(e)), by = ch]  # first / last buf of every chromosome
    bad = rbind(bad, ext[, .(ch, s = s, e = pmin(e, s + buf - 1))], ext[, .(ch, s = pmax(s, e - buf + 1), e = e)])
    GenomicRanges::setdiff(GenomicRanges::reduce(ngr[ch %in% as.character(chrs)]),
                           GenomicRanges::reduce(GenomicRanges::GRanges(bad$ch, IRanges::IRanges(pmax(1, bad$s), bad$e))))
}

# observed side: quiet modal-CN bins q (id, chr, reg, cn, pos), cis pairs at 1-5 Mb, R and its parts
.tr_observed = function(m, gg, mask, smax = 5, res = 1e6){
    nochr = function(g) GenomicRanges::GRanges(sub('^chr', '', as.character(GenomicRanges::seqnames(g))), IRanges::ranges(g))
    ngr = nochr(gg$nodes$gr); ncn = as.numeric(gg$nodes$dt$cn)
    w = data.table(chr = as.character(GenomicRanges::seqnames(ngr)), cn = ncn, w = as.numeric(BiocGenerics::width(ngr)))[chr %in% c(1:22, 'X') & cn > 0, .(w = sum(w)), by = cn]
    if (!nrow(w)) stop('no graph node with CN > 0 on chr1-22 + X')
    mcn = w$cn[which.max(w$w)]
    b = m$bins; bgr = GenomicRanges::GRanges(b$chr, IRanges::IRanges(b$start, b$end))
    keep = kept_bins(bgr, mask); b = b[keep]; bgr = bgr[keep]
    o = GenomicRanges::findOverlaps(bgr, .quiet_regions(gg), type = 'within')
    b = b[S4Vectors::queryHits(o)][, reg := S4Vectors::subjectHits(o)]; bgr = bgr[S4Vectors::queryHits(o)]
    q = data.table(id = integer(), chr = character(), reg = integer(), cn = numeric(), pos = numeric())
    if (nrow(b)){
        o = GenomicRanges::findOverlaps(bgr, ngr)
        cr = data.table(k = S4Vectors::queryHits(o), cn = ncn[S4Vectors::subjectHits(o)])[, .(lo = min(cn), hi = max(cn)), by = k][!is.na(lo) & lo == hi & lo == mcn]
        q = b[cr$k, .(id, chr, reg, cn = mcn, pos = start)][order(id)]
    }
    ch = q[, .(n = sum(cn)), by = chr]
    px = merge(merge(m$px, q[, .(i = id, ci = chr)], by = 'i'), q[, .(j = id, cj = chr)], by = 'j')
    ntp = (sum(ch$n)^2 - sum(ch$n^2)) / 2  # sum of CN_i CN_j over all quiet inter-chromosomal pairs
    pr = data.table::rbindlist(lapply(seq_len(smax), function(s){
        x = merge(q[, .(i = id, reg, pos, cn)], q[, .(j = id, reg, pos = pos - s * res)], by = c('reg', 'pos'))
        x[, .(i = pmin(i, j), j = pmax(i, j), cn)] }))
    cis = if (nrow(pr)) sum(merge(pr, m$px, by = c('i', 'j'))$v) / sum(pr$cn) else NA_real_
    tau = px[ci != cj, sum(v)] / ntp
    list(q = q, pr = pr, mcn = mcn, n_bins = nrow(q), n_chr = nrow(ch), n_trans_pairs = ntp, tau = tau, c1_5 = cis, R = tau / cis)
}

# simulated pieces of one random karyotype at trans ratio 1
.tr_simulate = function(gw, obs, bins, pp.quiet, pp.all){
    cm = conserve_model(); res = 1e6
    bgr = GenomicRanges::GRanges(bins$chr, IRanges::IRanges(bins$start, bins$end))
    binof = function(g){
        o = GenomicRanges::findOverlaps(GenomicRanges::GRanges(sub('^chr', '', as.character(GenomicRanges::seqnames(g))), IRanges::ranges(g)), bgr, type = 'within')
        id = rep(NA_integer_, length(g)); id[S4Vectors::queryHits(o)] = bins$id[S4Vectors::subjectHits(o)]; id }
    sim = forward_simulate(gw, pix.size = res, depth = 1, prepped = pp.quiet, if.interchr = FALSE, alpha = NULL)
    t2b = binof(sim$gr)
    cis = data.table::as.data.table(sim$dat)[, .(i = t2b[i], j = t2b[j], v = value)][, .(v = sum(v)), by = .(i = pmin(i, j), j = pmax(i, j))]
    tw = trans_weights(gw, pp.quiet$tiled.target, pp.quiet$widthdt)
    tt = pp.quiet$tiled.target
    q = merge(obs$q, data.table(id = binof(dt2gr(tt)), num = tw$B * tt$width * cm$D * tw$S, cw = tt$cn * tt$width)[, .(num = sum(num), cw = sum(cw)), by = id], by = 'id')
    if (nrow(q) != nrow(obs$q) || anyNA(q$num) || any(q$cw <= 0) || !all(is.finite(cis$v))) stop('simulation of the quiet bins failed')
    pr = merge(obs$pr, cis, by = c('i', 'j'), all.x = TRUE)[is.na(v), v := 0]
    cc = setNames(q$chr, q$id)
    nd = gw$graph$nodes$dt
    G2D = cm$D * 2 * sum(cm$chrlen)
    # lowest ratio at which every 1 Mb tile of the genome keeps a trans budget >= 1% of K: per copy-bp budget(a) = budget(1) + (a - 1) D 2G, K(a) = K + (a - 1) D 2G
    ta = pp.all$tiled.target; b1 = trans_weights(gw, ta, pp.all$widthdt)
    b1 = (b1$B * cm$D * b1$S / ta$cn)[ta$cn > 0]
    list(q = q, pr = pr, leak = cis[cc[as.character(i)] != cc[as.character(j)], sum(v)], T = sum(as.numeric(nd$cn) * (nd$end - nd$start + 1), na.rm = TRUE) + 2 * tw$outside_bp,
         Q1 = cm$D * tw$S^2, K1 = cm$K, G2D = G2D, min.ratio = (0.01 * (cm$K - G2D) + G2D - min(b1)) / (0.99 * G2D))
}

# model tau, cis per copy and leak share at trans ratio a and unit depth of a = 1 (depth1 = 1)
.tr_eval = function(x, a, obs){
    dK = (a - 1) * x$G2D
    n = setNames(x$q$num + x$q$cw * dK, x$q$id); Q = x$Q1 + dK * x$T; ch = tapply(n, x$q$chr, sum)
    trans = (sum(n)^2 - sum(ch^2)) / 2 / Q  # inter-chromosomal background over the quiet pairs
    cis = sum(x$pr$v) + sum(n[as.character(x$pr$i)] * n[as.character(x$pr$j)]) / Q / 2
    kr = x$K1 / (x$K1 + dK)
    list(tau = kr * (0.5 * trans + x$leak) / obs$n_trans_pairs, c = kr * cis / sum(x$pr$cn), leak = x$leak / (0.5 * trans + x$leak))
}

# trans ratio of a library; never an error: list(trans.ratio, converged, reason, ...). depth1 = depth at trans ratio 1.
.fit_trans_ratio = function(hic, gg, depth1, mask, seeds, n_min, bounds){
    out = list(trans.ratio = 1, converged = FALSE, reason = '')
    rs = get0('.Random.seed', .GlobalEnv)
    on.exit(if (is.null(rs)) suppressWarnings(rm('.Random.seed', envir = .GlobalEnv)) else assign('.Random.seed', rs, .GlobalEnv))
    f = tryCatch({
        m = .read_1mb(hic)
        obs = .tr_observed(m, gg, mask)
        out[c('modal_cn', 'n_bins', 'R_obs')] = list(obs$mcn, obs$n_bins, obs$R)
        if (obs$n_bins < n_min) stop('only ', obs$n_bins, ' quiet modal-CN bins (< ', n_min, ')')
        if (obs$n_chr < 2) stop('quiet bins on fewer than 2 chromosomes')
        if (!is.finite(obs$R) || obs$R <= 0) stop('observed trans:cis ratio is ', obs$R)
        # bins in the graph's chromosome naming
        pre = if (any(grepl('^chr', as.character(GenomicRanges::seqnames(gg$nodes$gr))))) 'chr' else ''
        gr = function(d) GenomicRanges::reduce(GenomicRanges::GRanges(paste0(pre, d$chr), IRanges::IRanges(d$start, d$end)))
        xs = lapply(seeds, function(s){
            set.seed(s); gw = sample.gwalks(gg, N = 1, verbose = FALSE)[[1]]
            if (is.null(out$pp)) out$pp <<- list(quiet = prep_for_sim(gw, gr(m$bins[id %in% obs$q$id]), 1e6), all = prep_for_sim(gw, gr(m$bins), 1e6))
            .tr_simulate(gw, obs, m$bins, out$pp$quiet, out$pp$all)
        })
        # per seed: root between the karyotype's own lower bound (slightly above where its trans budgets turn negative) and bounds[2], else the bound
        lower = pmax(bounds[1], vapply(xs, `[[`, 0, 'min.ratio'))
        if (!all(is.finite(lower)) || any(lower >= bounds[2])) stop('no trans ratio without negative trans budgets')
        root = function(x, lo){
            g = function(la){ e = .tr_eval(x, exp(la), obs); log(e$tau / e$c) - log(obs$R) }
            if (g(log(lo)) >= 0) return(lo)
            if (g(log(bounds[2])) <= 0) return(bounds[2])
            exp(stats::uniroot(g, log(c(lo, bounds[2])), tol = 1e-6)$root)
        }
        a = mapply(root, xs, lower); med = stats::median(a); k = which.min(abs(a - med)); x = xs[[k]]
        if (!is.finite(med)) stop('the fit is not finite')
        e = .tr_eval(x, med, obs); e1 = .tr_eval(x, 1, obs)
        list(trans.ratio = med, converged = med > lower[k] * (1 + 1e-5) && med < bounds[2] * (1 - 1e-5), lower = lower, seed = k, per.seed = a, R_mod1 = e1$tau / e1$c,
             cis_obs_mod = obs$c1_5 / (depth1 * e$c), trans_obs_mod = obs$tau / (depth1 * e$tau), leak = e$leak)
    }, error = function(e) conditionMessage(e))
    out$pp = NULL
    if (is.character(f)){
        out$reason = f
        warning('trans ratio not fitted (', f, '): trans.ratio = 1', call. = FALSE)
        return(out)
    }
    out[names(f)] = f
    if (!out$converged){
        out$reason = sprintf('no root between %.3g and %.3g: bound %.3g used', out$lower[out$seed], bounds[2], out$trans.ratio)
        warning('trans ratio: ', out$reason, call. = FALSE)
    }
    if (any(c(out$cis_obs_mod, out$trans_obs_mod) < 0.8 | c(out$cis_obs_mod, out$trans_obs_mod) > 1.25))
        warning(sprintf('quiet bins at the fitted trans ratio: cis obs / model %.2f, trans %.2f (a depth or CN problem, not a ratio problem)', out$cis_obs_mod, out$trans_obs_mod), call. = FALSE)
    out
}

# Library parameters of the fixed background fraction model (derivation and notation: ~/public_html/reports/balanced_trans_model, section 5):
# alpha = background fraction of all contacts, K = total contact ends (10 kb tiles, own tile left out), from a raw map and a genome graph.
# Conservation runs over the whole genome; only pixels between kept (visible) 10 kb bins (less than half masked) are observed. Per bin I:
# w = w_I / G (copy-bp share of the genome), f = f_I (share of all cis ends). S = observed ends (pixel set P_v: kept I != J), T = ends between
# quiet bins of different chromosomes (P_t). For x in {v, t}: x_cis = sum over P_x of c_IJ; x_0, x_1, x_2 = sums over P_x of w_I w_J, w_I f_J, f_I f_J;
#   x(alpha) = (1 - alpha) x_cis + [x_0 - 2 (1 - alpha) x_1 + (1 - alpha)^2 x_2] / alpha                                     (eq. 9)
# alpha = the larger root of T v(alpha) = S t(alpha) (eq. 10), K = S / v(alpha). Approximations: v_0, v_1, v_2 include the diagonal I = J (they
# factorise: (sum w)^2, sum w sum f, (sum f)^2 over kept bins); v_cis uses the kept share of each bin's cis along its reference chromosome
# (.visible_cis()); w and f are computed on tiles of size tile (1 Mb) and spread uniformly over their 10 kb bins; t_cis comes from a simulated cis map.
# f, c and t_cis come from one random karyotype (median over seeds). Only the shape of the kernel is used.

# 10 kb bins of a map: chr (no prefix), start, end, keep (chr1-22 + X, < half masked)
.map_bins = function(hic, mask, chrs, res = 1e4){
    if (tools::file_ext(hic) == 'hic'){
        cl = strawr::readHicChroms(hic); sel = match(chrs, sub('^chr', '', cl$name))
        if (anyNA(sel)) stop('chromosomes missing from ', hic)
        b = data.table::rbindlist(lapply(seq_along(chrs), function(k){ L = as.numeric(cl$length[sel[k]]); s = seq(0, L - 1, by = res); data.table(chr = chrs[k], start = s + 1, end = pmin(s + res, L)) }))
    } else {
        G = paste0('/resolutions/', as.integer(res)); on.exit(rhdf5::h5closeAll())
        b = data.table(chr = sub('^chr', '', as.character(rhdf5::h5read(hic, paste0(G, '/bins/chrom')))),
                       start = as.vector(rhdf5::h5read(hic, paste0(G, '/bins/start'))) + 1, end = as.vector(rhdf5::h5read(hic, paste0(G, '/bins/end'))))
    }
    mask = .read_mask(mask, .build_from_chr1(b[chr == '1', max(end)]))
    gr = GenomicRanges::GRanges(b$chr, IRanges::IRanges(b$start, b$end))
    o = suppressWarnings(GenomicRanges::findOverlaps(gr, mask))
    mbp = tapply(BiocGenerics::width(GenomicRanges::pintersect(gr[S4Vectors::queryHits(o)], mask[S4Vectors::subjectHits(o)])), S4Vectors::queryHits(o), sum)
    b[, `:=`(id = .I, masked = 0)][as.integer(names(mbp)), masked := as.numeric(mbp)]
    b[, keep := chr %in% chrs & masked < (end - start + 1) / 2][, masked := NULL][]
}

# S, T (contact ends) of a map on 10 kb bins b (id, chr, keep, quiet)
.map_ends = function(hic, b, chrs, res = 1e4, chunk = 5e7){
    keep = b$keep; quiet = b$quiet; cid = match(b$chr, chrs); S = Tq = 0
    add = function(i, j, v){
        k = keep[i] & keep[j] & i != j; S <<- S + 2 * sum(v[k])
        Tq <<- Tq + 2 * sum(v[k & quiet[i] & quiet[j] & cid[i] != cid[j]])
    }
    if (tools::file_ext(hic) == 'hic'){
        cl = strawr::readHicChroms(hic); sel = match(chrs, sub('^chr', '', cl$name)); nm = cl$name[sel]
        off = match(chrs, b$chr) - 1L
        for (p in seq_along(chrs)) for (q in p:length(chrs)){
            x = strawr::straw('NONE', hic, nm[p], nm[q], 'BP', as.integer(res))
            if (!nrow(x)) next
            swap = cl$index[sel[p]] > cl$index[sel[q]]  # straw's x is the first chromosome in file order (cl is sorted by name; index is the file order)
            add(off[if (swap) q else p] + as.integer(x$x / res) + 1L, off[if (swap) p else q] + as.integer(x$y / res) + 1L, x$counts)
        }
    } else {
        G = paste0('/resolutions/', as.integer(res), '/pixels'); on.exit(rhdf5::h5closeAll())
        d = rhdf5::h5ls(hic); np = as.numeric(d$dim[d$group == G & d$name == 'count'])
        for (s in seq(1, np, by = chunk)){
            ix = list(seq(s, min(np, s + chunk - 1))); r = function(n) as.vector(rhdf5::h5read(hic, paste0(G, '/', n), index = ix))
            add(r('bin1_id') + 1L, r('bin2_id') + 1L, as.numeric(r('count')))
        }
    }
    list(S = S, T = Tq)
}

# per 10 kb bin: share of its cis (along its reference chromosome) whose partner bin is kept; v_cis = sum over kept bins of f vr
.visible_cis = function(b, res = 1e4){
    ka = forward_kernel_args(0)
    b[, {
        n = .N; L = 2^ceiling(log2(2 * n)); w = rep(res, n)
        cd = c(0, forward_pixel_cpp(w, w, res * seq_len(n), ka$z, ka$lmin, ka$slope, ka$maxval, ka$maxval_density, 0))
        kk = numeric(L); kk[1:n] = cd[1:n]; kk[L - (1:(n - 1)) + 1] = cd[2:n]
        cv = function(x) Re(stats::fft(stats::fft(kk) * stats::fft(c(x, rep(0, L - n))), inverse = TRUE))[1:n] / L
        .(id = id, vr = cv(as.numeric(keep)) / cv(rep(1, n)))
    }, by = chr]
}

# x(alpha) of eq. 9 for x in {v, t}
.x_alpha = function(al, x0, x1, x2, xcis) (1 - al) * xcis + (x0 - 2 * (1 - al) * x1 + (1 - al)^2 * x2) / al
.visible_share = function(al, p) .x_alpha(al, p$v0, p$v1, p$v2, p$vcis)

# alpha from the pieces of one karyotype: both roots of eq. 10 (divided by S), TS = T / S
.alpha_root = function(TS, p){
    A = TS * (p$v2 - p$vcis) - (p$t2 - p$tcis)
    B = TS * (p$vcis + 2 * p$v1 - 2 * p$v2) - (p$tcis + 2 * p$t1 - 2 * p$t2)
    C = TS * (p$v0 - 2 * p$v1 + p$v2) - (p$t0 - 2 * p$t1 + p$t2)
    disc = B^2 - 4 * A * C
    if (!is.finite(disc) || disc < 0) return(c(NA_real_, NA_real_))
    sort((-B + c(-1, 1) * sqrt(disc)) / (2 * A))
}

# pieces of one karyotype: tl = 1 Mb tiles (chr, start, end, width, w = w_I / G, f = f_I), b = 10 kb bins (keep, quiet, vr); tcis = t_cis.
# fmax = the largest f_I / (w_I / G) (cis relative to the genome mean; reported only)
.alpha_pieces = function(tl, b, tcis){
    k = which(b$keep)
    o = GenomicRanges::findOverlaps(GenomicRanges::GRanges(b$chr[k], IRanges::IRanges(b$start[k], b$end[k])), GenomicRanges::GRanges(tl$chr, IRanges::IRanges(tl$start, tl$end)))
    i = k[S4Vectors::queryHits(o)]; j = S4Vectors::subjectHits(o)
    ov = (pmin(b$end[i], tl$end[j]) - pmax(b$start[i], tl$start[j]) + 1) / tl$width[j]
    e = data.table(c = b$chr[i], q = b$quiet[i], vr = b$vr[i], w = tl$w[j] * ov, f = tl$f[j] * ov)
    d = e[q == TRUE, .(w = sum(w), f = sum(f)), by = c]
    pairs = function(x, y) sum(x) * sum(y) - sum(x * y)  # ordered pairs of bins on different chromosomes
    W = e[, sum(w)]; Fv = e[, sum(f)]
    list(v0 = W^2, v1 = W * Fv, v2 = Fv^2, vcis = e[, sum(f * vr)], t0 = pairs(d$w, d$w), t1 = pairs(d$w, d$f), t2 = pairs(d$f, d$f), tcis = tcis,
         fmax = tl[w > 0, max(f / w)])
}

# 1 Mb tiles of one random karyotype (gw): w = w_I / G, f = f_I; and t_cis, the cis share between quiet bins of different chromosomes
.alpha_karyotype = function(gw, pp, ppq, qw, E){
    x = .walk_cis(gw, pp$tiled.target, pp$widthdt); tt = pp$tiled.target; Gc = x$cis + E * x$G  # all cis ends of the genome
    out = is.na(tt$node.id)  # outside the graph's nodes: 2 reference copies, as in G
    if (any(out)){
        x$cnw[out] = 2 * tt$width[out]
        x$phi[out] = 2 * .conserve_refint(conserve_model(), tt$start[out] - 1, tt$end[out], .conserve_lengths(tt$seqnames[out], GenomeInfoDb::seqlengths(gw$graph$gr), tt$end[out]))
    }
    tl = tt[, .(chr = sub('^chr', '', as.character(seqnames)), start, end, width, w = x$cnw / x$G, f = ifelse(x$cnw > 0, (x$phi + E * x$cnw) / Gc, 0))]
    sim = forward_simulate(gw, depth = 2, prepped = ppq, if.interchr = FALSE, gm.out = FALSE, alpha = NULL)  # haploid depth 1: walk cis C
    ch = sub('^chr', '', as.character(sim$gr$seqnames)); d = sim$dat[ch[i] != ch[j]]
    list(tl = tl, G = x$G, tcis = 2 * sum(d$value * qw[d$i] * qw[d$j]) / Gc)
}

#' Background fraction and depth of a library under the fixed background fraction model
#'
#' @param hic .hic or .mcool path (raw counts; 10 kb resolution needed)
#' @param gg gGraph with node CN (same build as hic); NULL: a diploid reference genome
#' @param mask reference mask as estimate.depthratio()
#' @param seeds one random karyotype per seed; alpha = the median of their fits
#' @param n_min fewest Mb of quiet bins (kept, modal CN, > 5 Mb from any ALT junction, loose end or chromosome end) for a fit
#' @param chrs chromosomes used
#' @param alpha a given background fraction: only the depth is estimated (at that alpha)
#' @param tile size of the reference tiles on which w and f are computed and spread uniformly over their 10 kb bins (t_cis stays on 1 Mb tiles)
#' @return list(alpha, depth (per copy-bp, GM12878 units: K / G = contact_ends_per_bp_1x x depth), K, G, v, converged, reason, S, T, modal_cn,
#'   quiet_mb, per.seed = data.table of every fit). A failed fit gives alpha_gm12878 with a warning; K and depth then use it.
#' @export
estimate.alpha = function(hic, gg = NULL, mask = NULL, seeds = 42:44, n_min = 100, chrs = as.character(c(1:22, 'X')), alpha = NULL, tile = 1e6){
    rs = get0('.Random.seed', .GlobalEnv)
    on.exit(if (is.null(rs)) suppressWarnings(rm('.Random.seed', envir = .GlobalEnv)) else assign('.Random.seed', rs, .GlobalEnv))
    nochr = function(g) GenomicRanges::GRanges(sub('^chr', '', as.character(GenomicRanges::seqnames(g))), IRanges::ranges(g))
    E = .conserve_adjacent(); m = conserve_model()
    b = .map_bins(hic, mask, chrs); b[, vr := NA_real_]
    z = .visible_cis(b[chr %in% chrs]); b[z$id, vr := z$vr]
    bgr = GenomicRanges::GRanges(b$chr, IRanges::IRanges(b$start, b$end)); b[, quiet := FALSE]
    if (is.null(gg)){
        len = b[chr %in% chrs, .(L = max(end)), by = chr]
        b[len, on = 'chr', quiet := keep & start > 5e6 & end <= i.L - 5e6]; mcn = 2
    } else {
        ngr = nochr(gg$nodes$gr); ncn = as.numeric(gg$nodes$dt$cn)
        w = data.table(chr = as.character(GenomicRanges::seqnames(ngr)), cn = ncn, w = as.numeric(BiocGenerics::width(ngr)))[chr %in% chrs & cn > 0, .(w = sum(w)), by = cn]
        if (!nrow(w)) stop('no graph node with CN > 0 on chr1-22 + X')
        mcn = w$cn[which.max(w$w)]
        qr = .quiet_regions(gg, chrs = chrs)
        k = intersect(which(b$keep), S4Vectors::queryHits(GenomicRanges::findOverlaps(bgr, qr, type = 'within')))
        o = GenomicRanges::findOverlaps(bgr[k], ngr)
        u = data.table(k = S4Vectors::queryHits(o), cn = ncn[S4Vectors::subjectHits(o)])[, .(ok = all(cn == mcn)), by = k][ok %in% TRUE]
        b[k[u$k], quiet := TRUE]
    }
    qmb = b[quiet == TRUE, sum(end - start + 1)] / 1e6
    ends = .map_ends(hic, b, chrs)
    kar = if (is.null(gg)){
        tl = b[chr %in% chrs, .(start = min(start), end = max(end)), by = .(chr, k = (start - 1) %/% tile)]
        L = b[chr %in% chrs, .(L = max(end)), by = chr]; tl[L, on = 'chr', L := i.L]; tl[, width := end - start + 1]
        phi = .conserve_refint(m, tl$start - 1, tl$end, tl$L) + E * tl$width; G = 2 * sum(tl$width)
        tl[, `:=`(w = 2 * width / G, f = phi / sum(phi))]
        list(list(tl = tl, G = G, tcis = 0))
    } else {
        pre = if (any(grepl('^chr', as.character(GenomicRanges::seqnames(gg$nodes$gr))))) 'chr' else ''
        gr = function(d) GenomicRanges::reduce(GenomicRanges::GRanges(paste0(pre, d$chr), IRanges::IRanges(d$start, d$end)))
        pp = ppq = qw = NULL
        lapply(seeds, function(s){
            set.seed(s); gw = sample.gwalks(gg, N = 1, verbose = FALSE)[[1]]
            if (is.null(pp)){
                pp <<- prep_for_sim(gw, gr(b[chr %in% chrs]), tile)
                qq = qr[S4Vectors::queryHits(GenomicRanges::findOverlaps(qr, ngr[ncn %in% mcn]))]
                qq = GenomicRanges::intersect(GenomicRanges::reduce(qq), GenomicRanges::reduce(ngr[ncn %in% mcn]))
                ppq <<- prep_for_sim(gw, GenomicRanges::GRanges(paste0(pre, as.character(GenomicRanges::seqnames(qq))), IRanges::ranges(qq)), 1e6)
                tq = ppq$tiled.target; h = GenomicRanges::findOverlaps(GenomicRanges::GRanges(sub('^chr', '', as.character(tq$seqnames)), IRanges::IRanges(tq$start, tq$end)), bgr[b$quiet])
                cv = tapply(BiocGenerics::width(GenomicRanges::pintersect(GenomicRanges::GRanges(sub('^chr', '', as.character(tq$seqnames)), IRanges::IRanges(tq$start, tq$end))[S4Vectors::queryHits(h)], bgr[b$quiet][S4Vectors::subjectHits(h)])), S4Vectors::queryHits(h), sum)
                qw <<- numeric(nrow(tq)); qw[as.integer(names(cv))] <<- as.numeric(cv); qw <<- qw / tq$width  # quiet kept share of each tile
            }
            .alpha_karyotype(gw, pp, ppq, qw, E)
        })
    }
    per = data.table::rbindlist(lapply(seq_along(kar), function(k){
        p = .alpha_pieces(kar[[k]]$tl, b, kar[[k]]$tcis); a = .alpha_root(ends$T / ends$S, p)[2]
        data.table(seed = if (is.null(gg)) NA_integer_ else seeds[k], alpha = a, v = .visible_share(a, p), v_gm = .visible_share(alpha_gm12878, p), G = kar[[k]]$G, tcis = p$tcis, vcis = p$vcis,
                   b_quiet = (1 - (1 - a) * p$t1 / p$t0) / a, b_min = (1 - (1 - a) * p$fmax) / a)
    }))
    reason = if (qmb < n_min) sprintf('only %.0f Mb of quiet modal-CN bins (< %g)', qmb, n_min) else if (!is.finite(ends$T / ends$S) || ends$T <= 0) 'no contacts between quiet bins' else
             if (!any(is.finite(per$alpha) & per$alpha > 0 & per$alpha < 1)) 'no solution in (0, 1)' else ''
    if (!is.null(alpha)){
        v = stats::median(vapply(seq_along(kar), function(k) .visible_share(alpha, .alpha_pieces(kar[[k]]$tl, b, kar[[k]]$tcis)), 0)); reason = 'alpha given'
        K = ends$S / v; G = per$G[1]
        return(list(alpha = alpha, depth = K / G / contact_ends_per_bp_1x, K = K, G = G, v = v, converged = FALSE, reason = reason, S = ends$S, T = ends$T, modal_cn = mcn, quiet_mb = qmb, per.seed = per[, v_gm := NULL][]))
    }
    if (nzchar(reason)){
        warning('background fraction not fitted (', reason, '): alpha = ', alpha_gm12878, call. = FALSE)
        alpha = alpha_gm12878; v = stats::median(per$v_gm)
    } else { ok = is.finite(per$alpha) & per$alpha > 0 & per$alpha < 1; alpha = stats::median(per$alpha[ok]); v = stats::median(per$v[ok]) }
    K = ends$S / v; G = per$G[1]
    list(alpha = alpha, depth = K / G / contact_ends_per_bp_1x, K = K, G = G, v = v, converged = !nzchar(reason), reason = reason, S = ends$S, T = ends$T, modal_cn = mcn, quiet_mb = qmb, per.seed = per[, v_gm := NULL][])
}
