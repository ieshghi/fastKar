# Builds the tutorial's input from the HG008 analysis: the part of the genome graph on
# chromosomes 12, 15, 16 and 17, the Hi-C map of these chromosomes in 300 kb bins, and the
# karyotype fit shown in the tutorial (needs install_kinf() and a GPU, about 3 minutes).
# Usage: Rscript make_tutorial_data.R <graph.rds> <300 kb .mcool> <output folder>
# The package copy is in inst/extdata/tutorial.
args = commandArgs(TRUE)
suppressMessages(suppressWarnings({
	library(data.table)
	setDTthreads(1)
	devtools::load_all('~/git/gGnome', quiet = TRUE)
	devtools::load_all('~/git/fastKar', quiet = TRUE)
}))
chroms = c('12', '15', '16', '17')
whole = readRDS(args[1])
lengths = seqlengths(whole)
region = GRanges(chroms, IRanges(1, lengths[chroms]), seqlengths = lengths)

gg = loosefix(whole$copy[as.character(seqnames(whole$nodes$gr)) %in% chroms])
gg$set(y.field = 'cn')
hic = fastKar:::.kinf_read_hic(args[2], gg, 3e5, region, depth = 1, ploidy = 2,
	verbose = FALSE)$hic

cat('nodes', length(gg$nodes), ' nodes with CN > 1:', sum(gg$nodes$dt$cn > 1), '\n')
print(gg$edges$dt[, .N, by = type])
print(seqlengths(gg)[c('1', chroms)])
print(gg$nodes$dt[, .(nodes = .N, Mb = sum(width)/1e6, mean.cn = weighted.mean(cn, width)),
	by = seqnames])
cat('bins', length(hic$gr), ' contacts', sum(hic$dat$value), '\n')
print(hic)
saveRDS(gg, file.path(args[3], 'graph.rds'), compress = 'xz')
saveRDS(hic, file.path(args[3], 'hic_300kb.rds'), compress = 'xz')

# depth and alpha of the whole library, from estimate.alpha() on the whole graph
fit = infer_karyotype(gg, hic = hic, depth = 34.14, alpha = 0.2003, pix.size = 3e5,
	chains = 16, steps = 1000, block = 100, topk = 3, history_every = 1, seed = 1)
fit$workdir = NULL
fit$summary$problem = NULL
cat('best NLL', fit$summary$best_nll, '\n')
saveRDS(fit, file.path(args[3], 'fit.rds'), compress = 'xz')
