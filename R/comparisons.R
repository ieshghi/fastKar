# comparisons.R: how well does an expected Hi-C map explain an observed one?
#
# A map is a gMatrix: bins ($gr) and a pixel table ($dat) with one row per pair of bins (i, j),
# i <= j, holding value = contacts. "Observed" is a map of counts (real, or drawn by
# make_noisydat()); "expected" is the mean of each pixel under a karyotype (forward_simulate()).
#
# To score an observed map under an expected one, compmaps():
#   1. puts both on the observed map's bins (section 2, rebin_matrix());
#   2. scores every pixel (section 4): minus the log probability of the observed count under a
#      negative binomial with the expected mean and dispersion theta, times the pixel's area
#      relative to a typical pixel;
#   3. gives pixels in masked bins score 0 (section 3) and sums.
#
# Sections: 1 pixel tables, 2 changing bins, 3 masked bins, 4 scoring, 5 noisy maps,
# 6 telling two karyotypes apart

## -----------------------------------------------------------------------------
## 1. Pixel tables
##
## The "template" of n bins is the complete pixel table in a fixed order: (1,1), (1,2), .., (1,n),
## (2,2), .., (n,n), with id = row number and widthprod = width_i * width_j (the pixel's area in
## bp^2). Two maps on the template of the same bins can be compared row by row. The C++ helpers
## cmp_*() are in src/comparisons_kernels.cpp.
## -----------------------------------------------------------------------------

## The pixel table of a gMatrix, without the copy that map$dat makes on every access. Read-only:
## callers must never modify the result, it is the table inside the map.
.pixel_table = function(map){
	if (inherits(map, 'R6')){
		private = tryCatch(map$.__enclos_env__$private, error = function(e) NULL)
		if (!is.null(private) && is.data.table(private$pdat)) return(private$pdat)
	}
	map$dat
}

## Is this pixel table exactly the template of n_bins bins (all pixels, in order)?
.is_template = function(pixels, n_bins){
	has_columns = !is.null(pixels[['i']]) && !is.null(pixels[['j']]) && !is.null(pixels[['id']])
	has_columns && cmp_template_match(pixels[['i']], pixels[['j']], pixels[['id']],
		as.integer(n_bins))
}

## The values of a pixel table in template order; pixels it does not list get 0
.values_in_template_order = function(pixels, n_bins){
	i = as.integer(pixels[['i']])
	j = as.integer(pixels[['j']])
	row = cmp_pix_index(i, j, as.integer(n_bins))
	in_template = which(!is.na(row))
	values = numeric(n_bins * (n_bins + 1) / 2)
	values[row[in_template]] = as.double(pixels[['value']][in_template])
	values
}

## -----------------------------------------------------------------------------
## 2. Changing the bins of a map
## -----------------------------------------------------------------------------

## Do two GRanges hold the same bins in the same order?
.same_gr_bins = function(gr1, gr2){
	length(gr1) == length(gr2) &&
		identical(as.character(seqnames(gr1)), as.character(seqnames(gr2))) &&
		identical(start(gr1), start(gr2)) &&
		identical(end(gr1), end(gr2))
}

## A map on the bins target_gr, with every pixel listed (0 where there are no contacts). A map
## already on these bins only gets its missing pixels filled in; otherwise its counts are shared
## out over the new bins (.rebin_counts()).
rebin_matrix = function(gm, target_gr){
	n_bins = length(target_gr)
	pixels = .pixel_table(gm)
	if (.same_gr_bins(gm$gr, target_gr)){
		if (.is_template(pixels, n_bins)) return(gm)
	}else{
		pixels = .rebin_counts(gm, target_gr)
	}
	template = cmp_template_cols(numeric(n_bins), FALSE)
	# gM() inspects the text of its dat argument, so the table needs a name
	filled = data.table(i = template$i, j = template$j,
		value = .values_in_template_order(pixels, n_bins))
	gM(gr = target_gr, dat = filled)
}

## Share a map's counts out over other bins, conserving the total. Contacts are taken to be spread
## evenly inside a pixel. The target bins cut each source bin into pieces; a piece holds the
## fraction f = (piece width) / (source bin width) of it. The part of source pixel (i, j) that falls
## in target pixel (a, b) is then value * f_ia * f_jb, summed over all source pixels. For a diagonal
## source pixel both orders of the pieces count, so a bin cut into a and b gives 2 f_a f_b to
## (a, b). A source bin inside one target bin is not cut (f = 1), so going to coarser bins that
## contain the old ones is an exact sum. Parts of the source outside target_gr are dropped.
## Returns data.table(i, j, value), i <= j, without the empty pixels.
.rebin_counts = function(gm, target_gr){
	source_gr = gm$gr
	pixels = .pixel_table(gm)
	overlaps = gr2dt(gr.findoverlaps(source_gr, target_gr))
	if (!nrow(overlaps) || !nrow(pixels)){
		return(data.table(i = integer(), j = integer(), value = numeric()))
	}
	source_width = as.numeric(width(source_gr))
	pieces = overlaps[, .(source = query.id, target = subject.id,
		fraction = width / source_width[query.id])]
	pieces_i = pieces[, .(i = source, target_i = target, fraction_i = fraction)]
	pieces_j = pieces[, .(j = source, target_j = target, fraction_j = fraction)]

	shared = data.table(i = as.integer(pixels[['i']]), j = as.integer(pixels[['j']]),
		value = as.double(pixels[['value']]))
	shared = merge(shared, pieces_i, by = 'i', allow.cartesian = TRUE)
	shared = merge(shared, pieces_j, by = 'j', allow.cartesian = TRUE)
	shared[, .(value = sum(value * fraction_i * fraction_j, na.rm = TRUE)),
		by = .(i = pmin(target_i, target_j), j = pmax(target_i, target_j))]
}

## -----------------------------------------------------------------------------
## 3. Masked bins
##
## The reference mask lists regions where Hi-C is unreliable. A bin is kept for scoring if less
## than half of it is masked.
## -----------------------------------------------------------------------------

#' Reference build from the chr1 length (hg19 / hg38), NA if neither
#' @noRd
.build_from_chr1 = function(l1) {
	if (isTRUE(l1 == 249250621))
		'hg19'
	else if (isTRUE(l1 == 248956422))
		'hg38'
	else
		NA_character_
}

#' Reference mask as GRanges without 'chr' prefixes: mask (GRanges or .rds path), or the shipped
#' mask of build when NULL
#' @noRd
.read_mask = function(mask = NULL, build = NULL){
	if (is.null(mask)){
		if (is.null(build) || is.na(build))
			stop('no reference mask: give mask, or a genome whose build (hg19 / hg38) ',
				'is recognised from the chr1 length')
		mask = system.file('extdata', paste0('mask_', build, '.rds'), package = 'fastKar',
			mustWork = TRUE)
	}
	if (is.character(mask)) mask = readRDS(mask)
	GenomicRanges::reduce(GenomicRanges::GRanges(sub('^chr', '',
		as.character(GenomicRanges::seqnames(mask))), IRanges::ranges(mask)))
}

#' Bins kept for scoring: less than half of the bin in the reference mask (the rule of the model
#' training and estimate.depthratio())
#'
#' @param gr bins (GRanges; 'chr' prefixes ignored)
#' @param mask GRanges or .rds path; NULL = the shipped mask of build
#' @param build 'hg19' or 'hg38', used when mask is NULL
#' @return logical, one per bin
#' @export
kept_bins = function(gr, mask = NULL, build = NULL){
	mask = .read_mask(mask, build)
	bins = GenomicRanges::GRanges(sub('^chr', '', as.character(GenomicRanges::seqnames(gr))),
		IRanges::ranges(gr))
	hits = GenomicRanges::findOverlaps(bins, mask)
	masked_bp = numeric(length(bins))
	if (length(hits)){
		bin = S4Vectors::queryHits(hits)
		overlap = GenomicRanges::pintersect(bins[bin], mask[S4Vectors::subjectHits(hits)])
		bp_per_bin = tapply(BiocGenerics::width(overlap), bin, sum)
		masked_bp[as.integer(names(bp_per_bin))] = as.numeric(bp_per_bin)
	}
	masked_bp < BiocGenerics::width(bins)/2
}

## The mask argument of compmaps() as a logical per bin (TRUE = kept): already that, or a
## reference mask (GRanges / .rds path) for kept_bins()
.mask_keep = function(mask, gr){
	if (is.logical(mask)){
		if (length(mask) != length(gr)) stop('mask: logical mask needs one value per bin')
		return(mask)
	}
	kept_bins(gr, mask)
}

#' Kept bins for scoring against a graph: mask FALSE = all; NULL = shipped mask of the graph's build
#' (all kept, with a warning, when the build is not recognised, e.g. toy graphs); else kept_bins(gr,
#' mask)
#' @noRd
.scoring_keep = function(gr, mask, gg){
	if (isFALSE(mask)) return(rep(TRUE, length(gr)))
	if (is.null(mask)){
		b = .graph_build(gg)
		if (is.na(b)){
			warning('reference build not recognised from the graph (chr1 seqlength): ',
				'every bin scored; give mask to mask bins')
			return(rep(TRUE, length(gr)))
		}
		return(kept_bins(gr, NULL, b))
	}
	kept_bins(gr, mask)
}

#' Build of a gGraph from its chr1 seqlength (NA if unknown)
#' @noRd
.graph_build = function(gg){
	sl = GenomeInfoDb::seqlengths(gg$gr)
	.build_from_chr1(sl[match('1', sub('^chr', '', names(sl)))])
}

## -----------------------------------------------------------------------------
## 4. Scoring an observed map under an expected one
## -----------------------------------------------------------------------------

#' KL divergence between negative binomials with means mu1 and mu2 and the same dispersion r
#'
#' For each pair, the expected log-likelihood ratio when the counts come from the first:
#'   KL = mu1 log(mu1 / mu2) + (r + mu1) log((r + mu2) / (r + mu1)).
#' Means below tinyval are raised to it (log 0); tiny negative results from rounding become 0.
#' @noRd
kl_nb = function(mu1, mu2, r=2, tinyval=1e-10, ifsum=T){
	mu1 = as.numeric(pmax(mu1, tinyval))
	mu2 = as.numeric(pmax(mu2, tinyval))
	stopifnot(length(mu1) == length(mu2))
	kl = mu1*log(mu1/mu2) + (r + mu1)*log((r + mu2)/(r + mu1))
	kl[kl < 0] = 0
	if (ifsum) sum(kl) else kl
}

## Area of each pixel (bp^2): the table's widthprod column if it has one; else width_i * width_j
## from the bin widths; else area0 for all (every pixel then has weight 1)
.pixel_areas = function(pixels, widths, area0){
	if (!is.null(pixels[['widthprod']])) return(pixels[['widthprod']])
	if (is.null(widths)) return(area0)
	widths = as.numeric(widths)
	widths[pixels[['i']]] * widths[pixels[['j']]]
}

## Score of every pixel of the table observed under the table expected; both must list the same
## pixels in the same order. Returns data.table(value = score, i, j, id), without the diagonal
## pixels (i = j) unless if.diag.
##
## return_kl = FALSE: score = -log P(observed count | expected mean), negative binomial with
## variance mean + mean^2 / theta, or Poisson if theta = 0. The count is rounded, since rebinned
## counts can be fractions. A pixel with expected mean 0 scores 0, even if contacts were observed.
## return_kl = TRUE: score = KL divergence from observed to expected, both taken as means (kl_nb()).
##
## Each score is multiplied by (pixel area) / area0, so that a small partial pixel at the edge of a
## region does not count as much as a full one.
.score_pixels = function(observed, expected, theta, if.diag, return_kl, area0, widths=NULL){
	count = observed[['value']]
	mean = expected[['value']]
	area = .pixel_areas(observed, widths, area0)
	pixels = observed[, .(i, j, id)]
	if (!if.diag){
		off_diagonal = which(pixels$i != pixels$j)
		count = count[off_diagonal]
		mean = mean[off_diagonal]
		if (length(area) > 1) area = area[off_diagonal]
		pixels = pixels[off_diagonal]
	}
	if (return_kl){
		if (!(theta > 0)) stop('the KL divergence needs theta > 0')
		score = kl_nb(count, mean, r = theta, ifsum = FALSE)
	}else{
		if (theta > 0)
			log_prob = dnbinom(round(count), mu = mean, size = theta, log = TRUE)
		else
			log_prob = dpois(round(count), lambda = mean, log = TRUE)
		log_prob[which(mean == 0)] = 0
		score = -log_prob
	}
	data.table(value = score*area/area0, i = pixels$i, j = pixels$j, id = pixels$id)
}

## NLL (or KL, return_kl = TRUE) of the pixel table dat_test (observed) under dat_true (expected):
## the sum, or with ifsum = FALSE the table of pixel scores (.score_pixels()). The tables must list
## the same pixels, in any order. The area of a pixel comes from dat_test's widthprod column, else
## from widths (bin widths; the $dat of a gMatrix has no widthprod), else all pixels count the same.
compdats = function(dat_test, dat_true, theta=2, ifsum=TRUE, if.diag=FALSE, return_kl=F, area0=1e8,
	widths=NULL){
	if (is.unsorted(dat_test$id)) dat_test = dat_test[order(id)]
	if (is.unsorted(dat_true$id)) dat_true = dat_true[order(id)]
	same_pixels = nrow(dat_test) == nrow(dat_true) && all(dat_test$i == dat_true$i) &&
		all(dat_test$j == dat_true$j) && all(dat_test$id == dat_true$id)
	if (!same_pixels) stop('Equalize gMatrices before comparing data')
	scores = .score_pixels(dat_test, dat_true, theta, if.diag, return_kl, area0, widths)
	if (ifsum) sum(scores$value, na.rm = TRUE) else scores
}

#' Weighted NB NLL (or KL) of one Hi-C map under another
#'
#' Per-pixel NB NLL (or KL) of map_exp under map_theory, both on map_exp's bins, each pixel weighted
#' by its area width_i * width_j / area0. area0 defaults to the squared median bin width of map_exp,
#' so on evenly spaced observed bins every weight is 1 (only partial bins differ)
#'
#' KL divergence between the Hi-C maps of two karyotypes a and b: simulate both with
#' forward_simulate() on the same target_region and pix.size, then
#' compmaps(map_a, map_b, return_kl = TRUE, ifsum = TRUE, area0 = pix.size^2)
#' @param mask NULL (score every pixel); a logical per bin of map_exp$gr (TRUE = kept) or a
#'   reference mask (GRanges / .rds path; kept_bins()): pixels with a dropped bin score 0
compmaps = function(map_exp, map_theory, theta=2, ifsum=F, if.diag=F, mask=NULL,
	return_kl=F, area0=NULL){
	bins = map_exp$gr
	if (is.null(area0)) area0 = median(width(bins))^2
	observed = .pixel_table(rebin_matrix(map_exp, bins))
	expected = .pixel_table(rebin_matrix(map_theory, bins))
	# rebin_matrix() lists every pixel in template order, so the rows of the two tables match
	scores = .score_pixels(observed, expected, theta, if.diag, return_kl, area0, width(bins))
	if (!is.null(mask)){
		dropped = !.mask_keep(mask, bins)
		scores[dropped[i] | dropped[j], value := 0]
	}
	if (ifsum) sum(scores$value) else gM(gr = bins, dat = scores)
}

## -----------------------------------------------------------------------------
## 5. Noisy maps drawn from an expected one
## -----------------------------------------------------------------------------

## nsamp maps of random counts around the expected map map_in, as gMatrix objects
make_noisymap = function(map_in, nsamp=1, theta=2, mc.cores=1){
	samples = make_noisydat(map_in, nsamp, theta)
	mclapply(samples, function(pixels) gM(gr = map_in$gr, dat = pixels), mc.cores = mc.cores)
}

## The same as a list of pixel tables (i, j, widthprod, id, value, map.ids = sample number). Each
## pixel's count is drawn independently from a negative binomial with the expected mean and
## dispersion theta, or from a Poisson if theta = 0.
make_noisydat = function(map_in, nsamp=1, theta=2){
	bins = map_in$gr
	widths = as.numeric(if (inherits(bins, 'GRanges')) width(bins) else bins$width)
	template = cmp_template_cols(widths, TRUE)
	n_pixels = length(template$i)
	expected = .values_in_template_order(.pixel_table(map_in), length(widths))
	expected[is.na(expected)] = 0

	# all samples in one draw: counts of sample 1, then of sample 2, ..
	means = rep(expected, nsamp)
	if (theta == 0)
		counts = rpois(length(means), means)
	else
		counts = rnbinom(length(means), size = theta, mu = means)

	samples = lapply(seq_len(nsamp), function(sample){
		first = (sample - 1)*n_pixels
		data.table(i = template$i, j = template$j, widthprod = template$widthprod,
			id = seq_len(n_pixels), value = counts[first + seq_len(n_pixels)],
			map.ids = rep(sample, n_pixels))
	})
	names(samples) = as.character(seq_len(nsamp))
	samples
}

## -----------------------------------------------------------------------------
## 6. Telling two karyotypes apart
## -----------------------------------------------------------------------------

## How often is a noisy map assigned to the wrong one of two expected maps? Draws nsamp noisy maps
## from map_a and nsamp from map_b, and computes for each the log-likelihood ratio
##   log P(sample | map_a) - log P(sample | map_b),
## which should be positive for samples of a and negative for samples of b. Returns the fraction of
## the 2 nsamp samples with the wrong sign. A ratio of 0 is a coin flip and counts as half an error,
## so two identical maps give 0.5. theta: dispersion of both the draws and the likelihoods (0 =
## Poisson). if.diag: score the diagonal pixels (TRUE for long-read maps).
liktest_separable = function(map_a, map_b, theta=2, nsamp = 20, mc.cores=1, if.diag=FALSE){
	samples_a = make_noisydat(map_a, nsamp = nsamp, theta = theta)
	samples_b = make_noisydat(map_b, nsamp = nsamp, theta = theta)
	expected_a = .pixel_table(map_a)
	expected_b = .pixel_table(map_b)
	log_ratio = function(sample){
		nll_a = compdats(sample, expected_a, theta = theta, if.diag = if.diag)
		nll_b = compdats(sample, expected_b, theta = theta, if.diag = if.diag)
		nll_b - nll_a
	}
	ratios_a = unlist(mclapply(samples_a, log_ratio, mc.cores = mc.cores))
	ratios_b = unlist(mclapply(samples_b, log_ratio, mc.cores = mc.cores))
	n_wrong = sum(ratios_a < 0) + sum(ratios_b > 0)
	n_tied = sum(ratios_a == 0) + sum(ratios_b == 0)
	(n_wrong + n_tied/2) / (2*nsamp)
}
