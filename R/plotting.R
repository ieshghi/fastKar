
#make a gwalk in cancer coordinates, colored by chromosome
cancercoord_gw = function(gw){
	keepseqs = unique(as.character(seqnames(gw$footprint)))
	sl = seqlengths(gw)[keepseqs]
	seq_colors = colorspace::qualitative_hcl(length(sl))
	seq_colors = setNames(seq_colors,names(sl))
	fake_seqlengths = c(10000000000)
	names(fake_seqlengths)='1'
	cancercoord = function(gr){
		dt = gr2dt(gr[,c('node.id')])
		dt[,seqlabel:=seqnames]
		dt[,fracpos:=((start+end)/2)/sl[seqnames]]
		dt[,col:=colorspace::lighten(seq_colors[seqnames],amount=fracpos)]
		dt[,seqnames:=1]
		dt[,strand:='+']
		dt[,end:=cumsum(width)]
		dt[,start:=end-width+1]
		dt[,oldnode:=node.id]
		dt$node.id=NULL
		return(dt2gr(dt,seqlengths=fake_seqlengths))
	}
	cancer_list = lapply(gw$grl,function(gr){cancercoord(gr)})
	return(gW(grl=GRangesList(cancer_list)))
}
#' Karyogram of a gWalk: one row per walk, laid end to end in walk order (cancer coordinates, as cancercoord_gw()).
#' Nodes are colored by source chromosome (fixed palette over 1-22, X, Y; other contigs grey), lightened along the
#' chromosome (pter dark -> qter light). Runs of nodes on one chromosome and strand, each starting at most merge.gap
#' past (or, for small tandem duplications, at most merge.gap before) the end of the previous one, or across the
#' centromere, are merged into segments labeled chromosome + arm (p, q, or pq if it spans the centromere)
#' + orientation ('>' = + strand, pter -> qter; '<' = - strand). Labels are drawn on segments >= min.label bp; the
#' text at the right of each row lists every segment (runs of the same label collapsed to 'label(xN)'). Centromeres (hg38
#' acen midpoints, inst/extdata/centromeres_hg38.tsv) inside a node of the walk, or in the reference gap between two
#' consecutive nodes of one chromosome and strand, are marked with a black triangle above the bar; walks
#' with none are labeled 'acentric', walks with more than one 'dicentric' / 'Ncentric'.
#' @param gw gWalk
#' @param min.label smallest segment (bp) labeled inside the bar
#' @param merge.gap largest forward gap or backward step (bp) between consecutive nodes merged into one segment
#' @param title plot title
#' @param min.walk walks shorter than this (bp, total node width) are not drawn; their number is given in the caption
#' @param sort.by 'chromosome' (by the chromosome with the most bp in the walk, then length) or 'length' (longest first)
#' @param bar bar height (row spacing 1)
#' @param text.size size of the segment labels (ggplot mm units); the row text uses 0.9x, the axes 3x (pt)
#' @param marks optional data.frame(walk.id, mark, text): mark is put before the row's walk label (e.g. a tick for walks
#'   matching a published derivative) and text after its segment list. Write the pdf with cairo_pdf() for non-ASCII marks.
#' @return ggplot
karyogram_gw = function(gw, min.label = 5e6, merge.gap = 1e6, title = NULL, min.walk = 0, sort.by = c('chromosome', 'length'), bar = 0.55, text.size = 3, marks = NULL){
  sort.by = match.arg(sort.by)
  cen = data.table::fread(system.file('extdata', 'centromeres_hg38.tsv', package = 'fastKar'), skip = 'seqnames')
  cen[, seqnames := as.character(seqnames)]
  chrs = c(1:22, 'X', 'Y')
  pal = setNames(c('#E6194B', '#3CB44B', '#FFE119', '#4363D8', '#F58231', '#911EB4', '#42D4F4', '#F032E6', '#BFEF45', '#FABED4',
                   '#469990', '#DCBEFF', '#9A6324', '#C9B800', '#800000', '#AAFFC3', '#808000', '#FFAA77', '#000075', '#00A36C',
                   '#B03060', '#6A5ACD', '#2F4F4F', '#FF69B4'), chrs) # 24 distinct colors (after Trubetskoy's 20)
  sl = setNames(GenomeInfoDb::seqlengths(gw$graph$gr), sub('^chr', '', names(GenomeInfoDb::seqlengths(gw$graph$gr))))
  dt = data.table::rbindlist(lapply(seq_along(gw), function(i){
    g = gw$grl[[i]]
    data.table::data.table(walk = i, seqnames = sub('^chr', '', as.character(GenomicRanges::seqnames(g))),
                           start = GenomicRanges::start(g), end = GenomicRanges::end(g), strand = as.character(GenomicRanges::strand(g)))
  }))
  dt[, x2 := cumsum(as.numeric(end - start + 1)) / 1e6, by = walk][, x1 := x2 - (end - start + 1) / 1e6]
  dt[, col := ifelse(seqnames %in% chrs, colorspace::lighten(pal[seqnames], amount = 0.5 * ((start + end) / 2) / sl[seqnames]), 'grey70')]
  dt[, `:=`(pchr = data.table::shift(seqnames), pstr = data.table::shift(strand), pend = data.table::shift(end), pstart = data.table::shift(start)), by = walk]
  dt[, gap := ifelse(strand == '+', start - pend - 1, pstart - end - 1)]
  dt = merge(dt, cen[, .(seqnames, cstart = start, cend = end)], by = 'seqnames', all.x = TRUE, sort = FALSE)
  data.table::setorder(dt, walk, x1)
  dt[, acrosscen := !is.na(cstart) & pmin(start, pstart) <= cend & pmax(end, pend) >= cstart] # the gap holds (part of) the centromere
  dt[, seg := cumsum(is.na(pchr) | seqnames != pchr | strand != pstr | gap < -merge.gap | (gap > merge.gap & !acrosscen)), by = walk]
  dt[, cmid := (cstart + cend) / 2]
  cn = rbind(dt[!is.na(cmid) & start <= cmid & end >= cmid, .(walk, xc = ifelse(strand == '+', x1 + (cmid - start) / 1e6, x2 - (cmid - start) / 1e6))],
             # centromere in the reference gap between consecutive nodes (no graph node covers it)
             dt[!is.na(cmid) & !is.na(pchr) & seqnames == pchr & strand == pstr &
                ((strand == '+' & cmid > pend & cmid < start) | (strand == '-' & cmid < pstart & cmid > end)), .(walk, xc = x1)])
  sg = dt[, .(seqnames = seqnames[1], strand = strand[1], gstart = min(start), gend = max(end), x1 = min(x1), x2 = max(x2)), by = .(walk, seg)]
  sg = merge(sg, cen[, .(seqnames, cstart = start, cend = end)], by = 'seqnames', all.x = TRUE)
  sg[, arm := ifelse(is.na(cstart), '', ifelse(gend < cstart, 'p', ifelse(gstart > cend, 'q', 'pq')))]
  sg[, label := paste0(seqnames, arm, ifelse(strand == '+', '>', '<'))]
  data.table::setorder(sg, walk, seg)
  ord = sg[, .(dom = seqnames[which.max(x2 - x1)], len = max(x2)), by = walk]
  ord[, dom := factor(dom, levels = c(chrs, sort(setdiff(unique(dom), chrs))))]
  nhid = ord[len * 1e6 < min.walk, .N]
  ord = ord[len * 1e6 >= min.walk]
  circ = gw$dt$circular
  ord = merge(ord, cn[, .(ncen = .N), by = walk], by = 'walk', all.x = TRUE)[is.na(ncen), ncen := 0L]
  ord = if (sort.by == 'length') ord[order(-len)] else ord[order(dom, -len)]
  ord[, y := .N - seq_len(.N) + 1]
  ord[, ylab := paste0(ifelse(ncen == 0, 'acentric  ', ifelse(ncen == 2, 'dicentric  ', ifelse(ncen > 2, paste0(ncen, '-centric  '), ''))),
                       'walk ', gw$dt$walk.id[walk], ifelse(circ[walk], ' (circ)', ''), '  ', ifelse(len < 10, signif(len, 2), round(len)), ' Mb')]
  ord = merge(ord, sg[, { r = rle(label); .(rhs = paste(ifelse(r$lengths > 1, paste0(r$values, '(x', r$lengths, ')'), r$values), collapse = ' ')) }, by = walk], by = 'walk')
  if (!is.null(marks)){
    mk = data.table::as.data.table(marks)[, .(walk = match(walk.id, gw$dt$walk.id), mark = as.character(mark), text = as.character(text))]
    if (anyNA(mk$walk)) stop('marks: walk.id not in gw: ', paste(marks$walk.id[is.na(mk$walk)], collapse = ' '))
    ord = merge(ord, mk, by = 'walk', all.x = TRUE)
    ord[!is.na(mark), ylab := paste(mark, ylab)][!is.na(text), rhs := paste0(rhs, '    ', text)]
  }
  dt = merge(dt, ord[, .(walk, y)], by = 'walk'); sg = merge(sg, ord[, .(walk, y)], by = 'walk')
  xmax = max(ord$len)
  ggplot2::ggplot() +
    ggplot2::geom_rect(data = dt, ggplot2::aes(xmin = x1, xmax = x2, ymin = y - bar / 2, ymax = y + bar / 2, fill = col), color = NA) +
    ggplot2::geom_rect(data = sg, ggplot2::aes(xmin = x1, xmax = x2, ymin = y - bar / 2, ymax = y + bar / 2), fill = NA, color = 'black', linewidth = 0.15) +
    ggplot2::geom_label(data = sg[(x2 - x1) * 1e6 >= min.label], ggplot2::aes(x = (x1 + x2) / 2, y = y, label = label), size = text.size,
                        fill = grDevices::adjustcolor('white', 0.75), label.size = 0, label.padding = ggplot2::unit(0.05, 'lines')) +
    ggplot2::geom_point(data = merge(cn, ord[, .(walk, y)], by = 'walk'), ggplot2::aes(x = xc, y = y + bar / 2), shape = 25, size = 0.6 * text.size, fill = 'black') +
    ggplot2::geom_text(data = ord, ggplot2::aes(x = len + xmax * 0.01, y = y, label = rhs), hjust = 0, size = 0.9 * text.size) +
    ggplot2::scale_fill_identity() +
    ggplot2::scale_y_continuous(breaks = ord$y, labels = ord$ylab, expand = c(0.01, 0.01)) +
    ggplot2::scale_x_continuous(limits = c(0, xmax * 1.6), breaks = seq(0, xmax, by = 50), expand = c(0, 0)) +
    ggplot2::labs(x = 'position along walk (Mb)', y = NULL, title = title,
                  caption = if (nhid) sprintf('%d walk(s) < %g Mb not shown', nhid, min.walk / 1e6)) +
    ggplot2::theme_minimal(base_size = 3 * text.size) + ggplot2::theme(panel.grid = ggplot2::element_blank())
}

#takes a list of matrices with shared row / column names and plots them together
plot_matrices<- function(mat_list,names = NULL,shared_scale = TRUE,palette = 'magma',axis_text_size = 7,title_size = 10) {
    stopifnot(is.list(mat_list))
    stopifnot(all(sapply(mat_list, is.matrix)))
    N <- length(mat_list)
    if (is.null(names)) {names <- paste0("Hypothesis ", seq_len(N))}
    dims <- lapply(mat_list, dim)
    if (!all(sapply(dims, identical, dims[[1]]))) {stop("All matrices must have the same dimensions.")}
    dt <- rbindlist(lapply(seq_along(mat_list), function(i) {
        m <- mat_list[[i]]
        rn <- rownames(m)
        cn <- colnames(m)
        if (is.null(rn)) rn <- paste0("E", seq_len(nrow(m)))
        if (is.null(cn)) cn <- paste0("P", seq_len(ncol(m)))
        out <- as.data.table(as.table(m))
        setnames(out, c("enhancer", "promoter", "score"))
        out[, enhancer := factor(enhancer, levels = rev(rn))]
        out[, promoter := factor(promoter, levels = cn)]
        out[, rearrangement := factor(names[i], levels = names)]
        out
    }))
    p <- ggplot(dt, aes(x = promoter, y = enhancer, fill = score)) +
        geom_tile() +
        facet_wrap(~ rearrangement, nrow = 1) +
        coord_equal() +
        theme_classic(base_size = 10) +
        theme(
            strip.background = element_blank(),
            strip.text = element_text(size = title_size),
            axis.text.x = element_text(
                angle = 90,
                hjust = 1,
                vjust = 0.5,
                size = axis_text_size
            ),
            axis.text.y = element_text(size = axis_text_size)
        ) +
        labs(
            x = "Promoter",
            y = "Enhancer",
            fill = "E-P score"
        )
    if (shared_scale) {
        p <- p +
            scale_fill_viridis(
		option=palette,
                limits = range(dt$score, na.rm = TRUE)
            )
    } else {
        p <- p +
            scale_fill_viridis(option=palette)
    }
    return(p)
}

#make a nice gtrack object for a list of gwalks
nice_gwgt = function(gw,colorfield='node.id',ywid=0.35){
dodo.call('c',lapply(gw,function(gwi){gwi$gtrack(gr.colorfield=colorfield,lwd=1,height=5,ywid=ywid,labels.suppress=T,border='black')}))
}
