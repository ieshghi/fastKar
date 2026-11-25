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
            swap = match(nm[a], cl$name) > match(nm[b], cl$name)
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
    sim = forward_simulate(gw, pix.size = res, depth = 1, prepped = pp.quiet, if.interchr = FALSE)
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
