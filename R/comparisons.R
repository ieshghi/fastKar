## ---------------------------------------------------------------------------------------------
## Internal helpers for the fast paths below. Every fast path reproduces the reference
## (merge/setkey based) implementation exactly; the reference code is kept as the fallback for
## inputs the fast path does not cover (unaligned or duplicated pixels, unusual column types).
## ---------------------------------------------------------------------------------------------

## The pixel table of a gMatrix without the defensive copy that gMatrix$dat makes on every
## access (8.5 M rows at 4131 tiles). Read-only: callers must never modify the result.
.gm_rawdat = function(gm){
	if (inherits(gm, 'R6')){
		p = tryCatch(gm$.__enclos_env__$private, error = function(e) NULL)
		if (!is.null(p) && is.data.table(p$pdat)) return(p$pdat)
	}
	gm$dat
}

## tile widths as make_template_dat() sees them, or NULL if it would not accept the bins
.tile_widths = function(gr){
	if (inherits(gr, 'GRanges')) return(as.numeric(width(gr)))
	if (inherits(gr, 'data.table') && !is.null(gr[['width']]) && is.numeric(gr[['width']]))
		return(as.numeric(gr[['width']]))
	NULL
}

## TRUE iff d's i, j, id columns are identical() to make_template_dat()'s for n tiles
.is_template = function(d, n){
	is.list(d) && !is.null(d[['i']]) && !is.null(d[['j']]) && !is.null(d[['id']]) &&
		cmp_template_match(d[['i']], d[['j']], d[['id']], as.integer(n))
}

## TRUE iff compdats(a, b) would merge a and b row by row after setkey(., 'id'): identical
## i/j/id columns with strictly increasing (so already id-sorted, unique, non-NA) ids
.aligned_pair = function(a, b){
	cols = c('i', 'j', 'id', 'value')
	all(cols %in% names(a)) && all(cols %in% names(b)) &&
		identical(a[['i']], b[['i']]) && identical(a[['j']], b[['j']]) &&
		identical(a[['id']], b[['id']]) &&
		isFALSE(is.unsorted(a[['id']], strictly = TRUE))
}

## Per-pixel compdats() values on aligned vectors, exactly as the reference computes them on the
## merged table: x = observed (value.x), y = expected (value.y), wp = widthprod (vector or scalar).
## Returns the value vector over the rows kept by if.diag (keep = NULL means all rows).
.compdats_values = function(x, y, wp, theta, return_kl, area0){
	if (theta>0){
		if (return_kl){
			kldiv = kl_nb(x, y, r=theta, ifsum=F)
		}else{
			logprob = dnbinom(round(x), mu = y, size = theta, log=TRUE)
		}
	}else{
		logprob = dpois(round(x), lambda = y, log=TRUE)
	}
	if (return_kl){
		return(wp/area0*kldiv)
	}
	logprob[which(y==0)] = 0
	-logprob*wp/area0
}

## Pixel areas widthprod = width_i * width_j of a pixel table: its widthprod column if it has one,
## else from the tile widths (indexed by i, j), else area0 (all pixels taken to be the same size)
.pixel_areas = function(dat, widths, area0){
	if (!is.null(dat$widthprod)) return(dat[['widthprod']])
	if (!is.null(widths)) return(as.numeric(widths)[dat[['i']]]*as.numeric(widths)[dat[['j']]])
	area0
}

## Fast compdats() core for an aligned pair (see .aligned_pair). Returns the per-pixel values
## and the row subset (keep = NULL: all rows) that compdats(ifsum = FALSE) would return.
.compdats_aligned = function(dat_test, dat_true, theta, if.diag, return_kl, area0, widths = NULL){
	x = dat_test[['value']]
	y = dat_true[['value']]
	wp = .pixel_areas(dat_test, widths, area0)
	keep = NULL
	if (if.diag==FALSE){
		keep = which(dat_test[['i']] != dat_test[['j']])
		x = x[keep]
		y = y[keep]
		if (length(wp) > 1) wp = wp[keep]
	}
	list(value = .compdats_values(x, y, wp, theta, return_kl, area0), keep = keep)
}

## can the fast core stand in for the reference merge path?
.compdats_fast_ok = function(theta, return_kl, area0){
	is.numeric(area0) && length(area0) == 1 && is.numeric(theta) && length(theta) == 1 &&
		!is.na(theta) &&
		## reference errors (no kldiv column) for KL with theta <= 0
		!(return_kl && !(theta > 0))
}

## the ifsum = FALSE table of compdats(): value, i, j, id over the kept rows, keyed by id
.compdats_table = function(dat_test, res){
	sel = function(v) if (is.null(res$keep)) v else v[res$keep]
	out = data.table(value = res$value, i = sel(dat_test[['i']]), j = sel(dat_test[['j']]),
		id = sel(dat_test[['id']]))
	setattr(out, 'sorted', 'id')
	out
}

## Template layout and mean values that make_noisydat() draws from, without the merge.
## NULL (and no RNG use) when the inputs need the reference path.
.noisy_prep = function(map_in, nsamp){
	if (!is.numeric(nsamp) || length(nsamp) != 1 || is.na(nsamp) || nsamp < 1 ||
		nsamp != round(nsamp))
		return(NULL)
	w = .tile_widths(map_in$gr)
	if (is.null(w) || !length(w)) return(NULL)
	n = length(w)
	d = .gm_rawdat(map_in)
	if (!is.list(d) || !all(c('i', 'j', 'value') %in% names(d))) return(NULL)
	v = d[['value']]
	if (!(is.double(v) || is.integer(v) || is.logical(v))) return(NULL)
	tc = cmp_template_cols(w, TRUE)
	P = length(tc$i)
	if (length(v) == P && identical(d[['i']], tc$i) && identical(d[['j']], tc$j)){
		meanvals = as.double(v)
	}else{
		if (!is.integer(d[['i']]) || !is.integer(d[['j']])) return(NULL)
		## merge would add rows
		if (anyDuplicated(as.data.table(list(i = d[['i']], j = d[['j']])))) return(NULL)
		idx = cmp_pix_index(d[['i']], d[['j']], n)
		ok = which(!is.na(idx))
		meanvals = rep(NA_real_, P)
		meanvals[idx[ok]] = as.double(v[ok])
	}
	meanvals[is.na(meanvals)] = 0
	# id materialized (not ALTREP)
	list(i = tc$i, j = tc$j, widthprod = tc$widthprod, id = seq_len(P) + 0L,
		meanvals = meanvals, P = P)
}

## the single vectorized draw of make_noisydat() (same RNG stream)
.noisy_draw = function(prep, nsamp, theta){
	meanvals = prep$meanvals
	if (theta==0){
		rpois(length(meanvals)*nsamp, rep(meanvals, nsamp))
	}else {
		rnbinom(length(meanvals)*nsamp, size=theta, mu=rep(meanvals, nsamp))
	}
}

## gM on the template of target_gr with d's values filled in (0 elsewhere): what
## rebin_matrix's template join + gM() returns. NULL if d needs the reference join.
.fill_template_gm = function(target_gr, d){
	if (!is.integer(d[['i']]) || !is.integer(d[['j']])) return(NULL)
	v = d[['value']]
	if (!(is.double(v) || is.integer(v) || is.logical(v))) return(NULL)
	n = length(target_gr)
	tc = cmp_template_cols(numeric(n), FALSE)
	idx = cmp_pix_index(d[['i']], d[['j']], as.integer(n))
	ok = which(!is.na(idx))
	val = numeric(length(tc$i))
	val[idx[ok]] = as.double(v[ok])
	gM(gr=target_gr, dat=data.table(i = tc$i, j = tc$j, value = val))
}

## ---------------------------------------------------------------------------------------------

call_gwalk_longreads = function(longreads, gwa, gwb, readL, depth){
	longreads_aswords = unlist(lapply(longreads, function(r){paste0(r, collapse='|')}))
	pq = longread_probdist(list(gwa, gwb), readL)
	p_a = pq[[1]]
	p_b = pq[[2]]

	loglikratio = sum(log(p_a[longreads_aswords]) - log(p_b[longreads_aswords]))
	if (loglikratio > 0){
		called_gw = gwa
	}else if (loglikratio < 0){
		called_gw = gwb
	}else{
		called_gw = sample(list(gwa, gwb))
	}
	simdata = liktest_separable_lr(gwa, gwb, readL=readL, depth=depth)
	return(list(called_gw = called_gw, loglikratio = loglikratio,
		sim_error_rate = simdata$error_rate, gwa_llr = simdata$gwa_ratios,
		gwb_llr = simdata$gwb_ratios))
}

# if.diag: score the diagonal pixels (TRUE for long-read maps)
liktest_separable = function(map_a, map_b, theta=2, nsamp = 20, mc.cores=1, error.thresh = NULL,
	if.diag=FALSE){
	## fast path: the samples are only scored against map_a and map_b (compdats with its
	## defaults, theta = 2 and area0 = 1e8), so draw them as make_noisydat() does and score the
	## value vectors
	prep_a = .noisy_prep(map_a, nsamp)
	prep_b = .noisy_prep(map_b, nsamp)
	raw_a = .gm_rawdat(map_a)
	raw_b = .gm_rawdat(map_b)
	if (!is.null(prep_a) && !is.null(prep_b) && prep_a$P == prep_b$P &&
		.is_template(raw_a, length(.tile_widths(map_a$gr))) &&
		.is_template(raw_b, length(.tile_widths(map_a$gr)))){
		draws_a = .noisy_draw(prep_a, nsamp, theta)
		draws_b = .noisy_draw(prep_b, nsamp, theta)
		P = prep_a$P
		# diagonal pixels left out unless if.diag (default FALSE), as compdats()
		off = if.diag | raw_a[['i']] != raw_a[['j']]
		ya = raw_a[['value']][off]
		yb = raw_b[['value']][off]
		nll = function(x, y, wp){sum(.compdats_values(x, y, wp, 2, FALSE, 1e8), na.rm=TRUE)}
		ratios = function(draws, wp){
			if (length(wp) > 1) wp = wp[off]
			unlist(mclapply(seq_len(nsamp), function(k){
				x = draws[((k-1)*P+1):(k*P)][off]
				-nll(x, ya, wp)+nll(x, yb, wp)
			}, mc.cores=mc.cores))
		}
		a_ratios = ratios(draws_a, prep_a$widthprod)
		b_ratios = ratios(draws_b, prep_b$widthprod)
	}else{
		a_samples = make_noisydat(map_a, nsamp=nsamp, theta=theta)
		b_samples = make_noisydat(map_b, nsamp=nsamp, theta=theta)
		#c,maskzeros=Tompmaps is the negative log likelihood
		loglikratio = function(sample){-compdats(sample, map_a$dat,
			if.diag=if.diag)+compdats(sample, map_b$dat, if.diag=if.diag)}

		a_ratios = unlist(mclapply(a_samples, loglikratio, mc.cores=mc.cores))
		b_ratios = unlist(mclapply(b_samples, loglikratio, mc.cores=mc.cores))
	}
	error_rate = (sum(a_ratios <= 0) + sum(b_ratios >= 0)) / (2*nsamp)
	return(error_rate)
}

#get KL divergence between two sets of negative binomials
kl_nb <- function(mu1, mu2, r=2, tinyval=1e-10, ifsum=T) {
	mu1 <- as.numeric(pmax(mu1, tinyval))
	mu2 <- as.numeric(pmax(mu2, tinyval))
	stopifnot(length(mu1) == length(mu2))
	kl <- mu1*log(mu1/mu2) + (r+mu1)*log((r+mu2)/(r+mu1))
	kl[kl<0] = 0
	if(ifsum){
		return(sum(kl))
	}else{
		return(kl)
	}
}

## mask of compmaps(): a logical per bin of gr (TRUE = kept), or a reference mask (GRanges / .rds
## path) -> kept_bins()
.mask_keep = function(mask, gr){
	if (is.logical(mask)){
		if (length(mask) != length(gr)) stop('mask: logical mask needs one value per bin')
		return(mask)
	}
	kept_bins(gr, mask)
}

#' Weighted NB NLL (or KL) of one Hi-C map under another
#'
#' Per-pixel NB NLL (or KL) of map_exp under map_theory, both on map_exp's bins, each pixel weighted
#' by its area width_i * width_j / area0. area0 defaults to the squared median bin width of map_exp,
#' so on evenly spaced observed bins every weight is 1 (only partial bins differ)
#' @param mask NULL (score every pixel); a logical per bin of map_exp$gr (TRUE = kept) or a
#'   reference mask (GRanges / .rds path; kept_bins()): pixels with a dropped bin score 0
compmaps = function(map_exp, map_theory, theta=2, ifsum=F, if.diag=F, ifscale=F, mask=NULL,
	return_kl=F, area0=NULL, maskzeros=F){
	if (is.null(area0)){
		area0 = median(width(map_exp$gr))^2
	}
	map_theory = rebin_matrix(map_theory, map_exp$gr)
	map_exp = rebin_matrix(map_exp, map_exp$gr)
	widths = width(map_exp$gr)
	## Fast path: both maps on the same template (the usual case after rebin_matrix). This is
	## compdats(map_exp$dat, map_theory$dat, ...) on the aligned value vectors, without the two
	## table copies, the setkey, the all.equal check and the merge.
	dat_exp = .gm_rawdat(map_exp)
	dat_theory = .gm_rawdat(map_theory)
	if (.compdats_fast_ok(theta, return_kl, area0) && .aligned_pair(dat_exp, dat_theory)){
		res = .compdats_aligned(dat_exp, dat_theory, theta, if.diag, return_kl, area0,
			widths)
		value = res$value
		if (!is.null(mask)){
			drop = !.mask_keep(mask, map_exp$gr)
			ii = dat_exp[['i']]
			jj = dat_exp[['j']]
			if (!is.null(res$keep)){
				ii = ii[res$keep]
				jj = jj[res$keep]
			}
			value[drop[ii] | drop[jj]] = 0
			res$value = value
		}
		if (ifsum){
			return(sum(value))
		}else{
			return(gM(gr=map_exp$gr, dat=.compdats_table(dat_exp, res)))
		}
	}
	comp_dat = compdats(map_exp$dat, map_theory$dat, theta, ifsum=FALSE, if.diag=if.diag,
		return_kl=return_kl, area0=area0, widths=widths)
	if (!is.null(mask)){
		drop = !.mask_keep(mask, map_exp$gr)
		comp_dat[drop[i] | drop[j], value:=0]
	}
	if (ifsum){
		return(sum(comp_dat$value))
	}else{
		return(gM(gr=map_exp$gr, dat=comp_dat))
	}
}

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
	bgr = GenomicRanges::GRanges(sub('^chr', '', as.character(GenomicRanges::seqnames(gr))),
		IRanges::ranges(gr))
	o = GenomicRanges::findOverlaps(bgr, mask)
	mbp = numeric(length(bgr))
	if (length(o)){
		w = tapply(
			BiocGenerics::width(GenomicRanges::pintersect(
				bgr[S4Vectors::queryHits(o)], mask[S4Vectors::subjectHits(o)])),
			S4Vectors::queryHits(o), sum)
		mbp[as.integer(names(w))] = as.numeric(w)
	}
	mbp < BiocGenerics::width(bgr)/2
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

#returns negative log likelihood of test data given true data, each pixel weighted by
#widthprod/area0 widthprod: dat_test's column if present, else widths[i]*widths[j] (widths = tile
#widths of the map's gr, needed for gMatrix $dat tables, which carry no widthprod), else area0 (all
#pixels weighted 1)
compdats = function(dat_test, dat_true, theta=2, ifsum=TRUE, if.diag=FALSE, return_kl=F, area0=1e8,
	widths=NULL){
	setkey(dat_test, 'id')
	setkey(dat_true, 'id')
	## fast path: same template on both sides (identical i/j/id after the sort), so the merge
	## below is a row-by-row pairing and the all.equal() check passes
	if (.compdats_fast_ok(theta, return_kl, area0) && .aligned_pair(dat_test, dat_true)){
		res = .compdats_aligned(dat_test, dat_true, theta, if.diag, return_kl, area0,
			widths)
		if (ifsum==TRUE){
			return(sum(res$value, na.rm=TRUE))
		}else{
			return(.compdats_table(dat_test, res))
		}
	}
	if (is.null(dat_test$widthprod)){
		dat_test$widthprod = .pixel_areas(dat_test, widths, area0)
	}
	if (all.equal(dat_test[, .(i, j, id)], dat_true[, .(i, j, id)])!=T){
		stop('Equalize gMatrices before comparing data')}
	combdat = merge.data.table(dat_test[, .(i, j, id, widthprod, value)],
		dat_true[, .(id, value)], by=c('id'))
	if(if.diag==FALSE){
		combdat = combdat[i!=j]
	}
	if (theta>0){
		if (return_kl){
			combdat[, kldiv:=kl_nb(value.x, value.y, r=theta, ifsum=F)]
		}else{
			combdat[,
				logprob:=dnbinom(round(value.x), mu = value.y, size = theta,
					log=TRUE)]
		}
	}else{
		combdat[, logprob:=dpois(round(value.x), lambda = value.y, log=TRUE)]
	}
	combdat[value.y==0, logprob:=0]
	if (return_kl){
		combdat[, value:=widthprod/area0*kldiv]
	}else{
		combdat[, value:=-logprob*widthprod/area0]
	}
	if (ifsum==TRUE){
		return(sum(combdat$value, na.rm=TRUE))
	}else{
		return(combdat[, .(value, i, j, id)])
	}
}

make_noisymap <- function(map_in, nsamp=1, theta=2, mc.cores=1){
	dats = make_noisydat(map_in, nsamp, theta)
	out.maps = mclapply(dats, function(i){gM(gr=map_in$gr, dat=i)}, mc.cores=mc.cores)
	return(out.maps)
}

#samples from negative binomial distribution, unless theta=0 then uses poisson
make_noisydat = function(map_in, nsamp=1, theta=2){
	prep = .noisy_prep(map_in, nsamp)
	if (is.null(prep)){return(.make_noisydat_ref(map_in, nsamp, theta))}
	## same single vectorized draw as the reference, then one table per sample sliced out of it
	## (instead of rbind-ing nsamp copies of the template and split()-ing them again)
	newval = .noisy_draw(prep, nsamp, theta)
	P = prep$P
	out.dats = lapply(seq_len(nsamp), function(k){
		#each table owns its columns (one copy each, no data.table() copies)
		fresh = function(v){if (k==1) v else copy(v)}
		setDT(list(i=fresh(prep$i), j=fresh(prep$j), widthprod=fresh(prep$widthprod),
			id=fresh(prep$id),
			value=newval[((k-1)*P+1):(k*P)], map.ids=rep(k, P)))
	})
	names(out.dats) = as.character(seq_len(nsamp))
	return(out.dats)
}

## reference make_noisydat(), for inputs the fast path does not take
.make_noisydat_ref = function(map_in, nsamp=1, theta=2){
	mapdat = map_in$dat
	template = make_template_dat(map_in$gr)
	mapdat = merge.data.table(template[, .(i, j, widthprod, id)], mapdat[, .(i, j, value)],
		all.x=TRUE, by=c('i', 'j'))
	meanvals = mapdat$value
	meanvals[is.na(meanvals)] = 0
	if (theta==0){
		newval = rpois(length(meanvals)*nsamp, rep(meanvals, nsamp))
	}else {
		newval = rnbinom(length(meanvals)*nsamp, size=theta, mu=rep(meanvals, nsamp))
	}
	multimap = do.call(rbind, rep(list(mapdat), nsamp))
	multimap$map.ids = lapply(1:nsamp, function(i){rep(i, nrow(mapdat))}) %>% unlist
	multimap$value = newval
	out.dats = split(multimap, by='map.ids')
	#out.gms = lapply(out.dats,function(i){gM(gr=map_in$gr,dat=i)})
	return(out.dats)
}

group_klcomp = function(gw1, gw2=NULL, target_region = NULL, hic_resolution = NULL, depth=10,
	mc.cores=1){
	if (is.null(target_region)){ft = gw1[[1]]$footprint
	}else{ft = target_region}
	symm=F
	if (is.null(gw2)){
		gw2=gw1
		symm=T
	} #compare among selves
	if (is.null(hic_resolution)){
		w = sum(width(ft))
		#about 100 bins across the footprint,rounded off to the nearest kb
		hic_resolution = 1e3*round(w/1e5)
	}
	comppairs = CJ(i=seq_along(gw1), j=seq_along(gw2))
	if (symm){comppairs = comppairs[j>i]}
	## Each pair's KL is hic_kl(gw1[[i]], gw2[[j]], target_region, pix.size = hic_resolution,
	## depth, theta = 2): both walks simulated on target_region (or, if NULL, on the footprint
	## of gw1[[i]]'s graph), then compmaps(KL). Simulate every (walk, target) once and reuse the
	## maps.
	same_hash = vapply(seq_len(nrow(comppairs)),
		function(x){gw1[[comppairs$i[x]]]$hash==gw2[[comppairs$j[x]]]$hash}, logical(1))
	todo = which(!same_hash)
	has_graph = all(vapply(c(gw1[unique(comppairs$i[todo])], gw2[unique(comppairs$j[todo])]),
		function(g){!is.null(g$graph)}, logical(1)))
	if (!length(todo) || !has_graph){
		kldiv = mclapply(1:nrow(comppairs), function(x){
			i = comppairs[x]$i
			j = comppairs[x]$j
			if (gw1[[i]]$hash==gw2[[j]]$hash){return(0)}
			hic_kl(gw1[[i]], gw2[[j]], target_region = target_region,
				pix.size=hic_resolution, depth=depth, theta=2)
		}, mc.cores=mc.cores)
		comppairs$kldiv = unlist(kldiv)
		return(comppairs)
	}
	## target of each pair, as an index into a list of distinct targets
	if (is.null(target_region)){
		targets = list()
		tix = integer(nrow(comppairs))
		for (x in todo){
			fp = gw1[[comppairs$i[x]]]$graph$footprint
			k = Position(function(t){identical(t, fp)}, targets)
			if (is.na(k)){
				targets[[length(targets)+1]] = fp
				k = length(targets)
			}
			tix[x] = k
		}
	}else{
		targets = list(target_region)
		tix = rep(1L, nrow(comppairs))
	}
	## the simulations needed: (set, walk index, target); in the symmetric case both sides are
	## gw1
	side2 = if (symm) 'a' else 'b'
	jobs = unique(rbind(data.table(set='a', w=comppairs$i[todo], t=tix[todo]),
		data.table(set=side2, w=comppairs$j[todo], t=tix[todo])))
	jobs[, key:=paste(set, w, t)]
	sims = mclapply(seq_len(nrow(jobs)), function(k){
		gw = if (jobs$set[k]=='a') gw1[[jobs$w[k]]] else gw2[[jobs$w[k]]]
		forward_simulate(gw, target_region = targets[[jobs$t[k]]], pix.size=hic_resolution,
			depth=depth)
	}, mc.cores=mc.cores)
	names(sims) = jobs$key
	kldiv = mclapply(1:nrow(comppairs), function(x){
		if (same_hash[x]){return(0)}
		hic_x = sims[[paste('a', comppairs$i[x], tix[x])]]
		hic_y = sims[[paste(side2, comppairs$j[x], tix[x])]]
		compmaps(hic_x, hic_y, theta=2, return_kl=T, area0=hic_resolution^2, ifsum=T,
			mask=NULL)
	}, mc.cores=mc.cores)
	comppairs$kldiv = unlist(kldiv)
	return(comppairs)
}

.same_gr_bins = function(gr1, gr2){
	length(gr1)==length(gr2) &&
		identical(as.character(seqnames(gr1)), as.character(seqnames(gr2))) &&
		identical(start(gr1), start(gr2)) &&
		identical(end(gr1), end(gr2))
}

rebin_matrix = function(gm, target_gr, writezeros=T){
	## Fast path: if the gMatrix is already defined on the requested bins, avoid
	## the relatively expensive disjoin()/agg() calls.  Still fill missing pixels
	## with explicit zeroes when needed so compdats() sees identical templates.
	## The pixel table is read in place (gm$dat copies it on every access) and checked
	## against the template layout without building make_template_dat().
	if (.same_gr_bins(gm$gr, target_gr)){
		d = .gm_rawdat(gm)
		if (.is_template(d, length(target_gr))){
			return(gm)
		}
		if (all(c('i', 'j', 'value') %in% names(d)) &&
			!anyDuplicated(as.data.table(list(i=d[['i']], j=d[['j']])))){
			out = .fill_template_gm(target_gr, d)
			if (!is.null(out)){return(out)}
			outdt = make_template_dat(target_gr)
			setkey(outdt, i, j)
			outdt[gm$dat, on = .(i, j), value := i.value]
			return(gM(gr=target_gr, dat=outdt))
		}
	}
	## Different bins: split counts by overlap (not gm$disjoin()$agg(), which copies each
	## pixel's full value to every piece it is cut into and then sums the pieces, inflating the
	## map)
	d2 = .rebin_counts(gm, target_gr)
	out = .fill_template_gm(target_gr, d2)
	if (!is.null(out)){return(out)}
	outdt = make_template_dat(target_gr)
	setkey(outdt, i, j)
	outdt[d2, on = .(i, j), value := i.value]
	return(gM(gr=target_gr, dat=outdt))
}

## Count-conserving rebin of gm's upper-triangle pixels onto target_gr. Each source bin is cut by
## the target bins, with f = overlap width / source bin width per piece, and a source pixel's value
## goes to the target pixels of its pieces in proportion to f_i * f_j (counts assumed uniform within
## a pixel). Ordered piece pairs are summed, so a split diagonal pixel gives 2 f_a f_b to its (a,b)
## target pixel. Source bins nested in target bins are not cut: coarsening onto them is an exact
## sum. Parts of the source outside target_gr are dropped. Returns data.table(i, j, value) with i <=
## j.
.rebin_counts = function(gm, target_gr){
	src = gm$gr
	d = .gm_rawdat(gm)
	ov = gr2dt(gr.findoverlaps(src, target_gr))
	if (!nrow(ov) || !nrow(d)){
		return(data.table(i=integer(), j=integer(), value=numeric()))
	}
	ov = ov[, .(s=query.id, t=subject.id, f=width/as.numeric(width(src))[query.id])]
	pix = data.table(i=as.integer(d[['i']]), j=as.integer(d[['j']]),
		value=as.double(d[['value']]))
	pix = merge(pix, ov[, .(i=s, ti=t, fi=f)], by='i', allow.cartesian=TRUE)
	pix = merge(pix, ov[, .(j=s, tj=t, fj=f)], by='j', allow.cartesian=TRUE)
	pix[, .(value=sum(value*fi*fj, na.rm=TRUE)), by=.(i=pmin(ti, tj), j=pmax(ti, tj))]
}
