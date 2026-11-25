## Contact-conserving trans term (R/conserve.R): every copy-bp has the same total contacts.

## per-tile row sums of an upper-triangle pixel table on n tiles (each off-diagonal pixel counts for both tiles)
row_totals = function(d, n) {
    off = d$i != d$j
    tabulate_w = function(k, w) { v = numeric(n); s = tapply(w, k, sum); v[as.integer(names(s))] = s; v }
    tabulate_w(d$i, d$value) + tabulate_w(d$j[off], d$value[off])
}

test_that('conserve: total contacts per copy-bp are the same in every simulated bin (linear copies and a circle)', {
    ## chr1 of 10 Mb as nodes A-B-C; two linear copies A-B-C and a 2 Mb circle on B at CN 5 (node CN = copies used)
    nodes = GenomicRanges::GRanges('1', IRanges::IRanges(c(1, 4e6 + 1, 6e6 + 1), c(4e6, 6e6, 1e7)), seqlengths = c('1' = 1e7))
    edges = data.table(n1 = c(1, 2, 2), n1.side = 'right', n2 = c(2, 3, 2), n2.side = 'left')
    gg = gGnome::gG(nodes = nodes, edges = edges)
    gg$nodes$mark(cn = c(2, 7, 2))
    gw = gGnome::gW(graph = gg, snode.id = list(c(1, 2, 3), 2), circular = c(FALSE, TRUE))
    gw$set(cn = c(2, 5))

    pp = prep_for_sim(gw, gg$footprint, 5e5)
    tt = pp$tiled.target; n = nrow(tt)
    sim = function(interchr) simulate_walks(gw, tt, pp$widthdt, if.interchr = interchr, gm.out = FALSE, conserve = TRUE, alpha = NULL)$dat
    in.map = row_totals(sim(TRUE), n)                      # cis + trans to the copies inside the map
    ## trans to the rest of the genome (2 reference copies of chr2-22 + X), not in the map: D w_i B_i (S - sum_j w_j B_j)
    tw = trans_weights(gw, tt, pp$widthdt)
    expect_equal(tw$outside_bp, sum(conserve_chrlen_hg38[-1]))
    outside = conserve_model()$D * tt$width * tw$B * (tw$S - sum(tt$width * tw$B))
    per.bp = (in.map + outside) / (tt$cn * tt$width)
    ## the same in every bin; contacts below 10 kb are outside the conserved budget, so the bins at the walk ends
    ## (which miss part of them) sit ~4e-4 low; every other bin, circle included, is exact (the kernel and conserve_model()
    ## share F and G)
    rel = per.bp / stats::median(per.bp) - 1
    ends = c(1, n)
    expect_lt(max(abs(rel[ends])), 1e-3)
    expect_lt(max(abs(rel[-ends])), 1e-10)
})

## fixed trans fraction model (alpha)
alpha_toy = function() {
    nodes = GenomicRanges::GRanges(c('1', '1', '1', '2', '2'), IRanges::IRanges(c(1, 2e6 + 1, 3e6 + 1, 1, 1e6 + 1), c(2e6, 3e6, 5e6, 1e6, 3e6)), seqlengths = c('1' = 5e6, '2' = 3e6))
    edges = data.table(n1 = c(1, 2, 2, 4, 1, 4), n1.side = 'right', n2 = c(2, 3, 2, 5, 5, 2), n2.side = 'left')
    gg = gGnome::gG(nodes = nodes, edges = edges); gg$nodes$mark(cn = c(2, 7, 2, 2, 2))
    gw = gGnome::gW(graph = gg, snode.id = list(c(1, 2, 3), 2, c(1, 5), c(4, 5), c(4, 2, 3)), circular = c(FALSE, TRUE, FALSE, FALSE, FALSE))
    gw$set(cn = c(1, 5, 1, 1, 1)); gw
}

test_that('alpha: 10 kb row sums are K CN w / G (circle and translocation), and negative trans is an error', {
    gw = alpha_toy(); pp = prep_for_sim(gw, gw$graph$footprint, 1e4); tt = pp$tiled.target; n = nrow(tt)
    for (al in c(0.2, 0.6)) {
        d = simulate_walks(gw, tt, pp$widthdt, gm.out = FALSE, depth = 1, alpha = al)$dat  # haploid depth 1 = depth 2
        x = .walk_cis(gw, tt, pp$widthdt); aw = .alpha_weights(x$phi, x$cnw, tt$width, x$cis, x$G, al)
        kG = 2 * contact_ends_per_bp_1x
        v = row_totals(d[i != j], n) + kG * al * aw$n * (x$G - sum(aw$n) + aw$n) / x$G   # + trans to the rest of the genome
        rel = abs(v / (kG * x$cnw) - 1)
        expect_lt(stats::quantile(rel, 0.98), 1e-4)  # walk-end tiles have half the adjacent-tile contacts
        expect_lt(max(rel), 0.03)
    }
    expect_error(.alpha_weights(2, 1, 1, 100, 100, 0.1), class = 'negative_trans')
})

test_that('alpha: without the adjacent-tile term the model equals the trans.ratio model at matched parameters', {
    gw = alpha_toy(); pp = prep_for_sim(gw, gw$graph$footprint, 1e5); x = .walk_cis(gw, pp$tiled.target, pp$widthdt)
    kap = conserve_model(0.5)$K; al = 1 - x$cis / x$G / kap; aw = .alpha_weights(x$phi, x$cnw, pp$tiled.target$width, x$cis, x$G, al, E = 0)
    a = simulate_walks(gw, pp$tiled.target, pp$widthdt, gm.out = FALSE, depth = 1.5, trans.ratio = 0.5)$dat
    acc = simulate_walks(gw, pp$tiled.target, pp$widthdt, gm.out = FALSE, depth = 1, if.interchr = FALSE, alpha = NULL)$dat$value
    w = pp$tiled.target$width
    amp = 1.5 * kap / contact_ends_per_bp_1x * aw$amp
    expect_equal(amp * (acc + aw$rho * w[a$i] * w[a$j] * aw$B[a$i] * aw$B[a$j]), a$value, tolerance = 1e-12)
})
