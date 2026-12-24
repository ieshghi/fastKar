# inference.R: karyotype inference from Hi-C (kinf). R front end to the Python search shipped in
# inst/python/kinf (JAX; exact-NLL MCMC over the wirings of a genome graph). Setup once with
# install_kinf(); then
#   res = infer_karyotype(gg, hic = 'sample.mcool', pix.size = 1e6)
# checks the graph and reads the Hi-C (section 2), writes them as a problem folder
# (prep_data_for_py()), runs cli.py on it locally or as a Slurm job (section 3), and reads the best
# karyotypes back as gWalks (section 5).
#
# Sections: 1 setup, 2 input, 3 running the search, 4 infer_karyotype(), 5 results

## -----------------------------------------------------------------------------
## 1. Setup: Python environment and configuration
## -----------------------------------------------------------------------------

.kinf_uv_version = '0.12.24'
.kinf_cache = new.env(parent = emptyenv())

#' Folder of the shipped Python code (cli.py and modules); works installed and under
#' devtools::load_all().
kinf_dir = function(){
	d = system.file('python', 'kinf', package = 'fastKar')
	if (!nzchar(d)) stop('inst/python/kinf not found in the fastKar installation')
	d
}

.kinf_config_path = function() file.path(tools::R_user_dir('fastKar', 'config'), 'kinf.json')

#' The kinf configuration written by install_kinf() (python, envdir, build, standalone, slurm
#' defaults), or an empty list.
kinf_config = function(){
	f = .kinf_config_path()
	if (!file.exists(f)) return(list())
	jsonlite::read_json(f, simplifyVector = TRUE)
}

.kinf_write_config = function(cfg){
	f = .kinf_config_path()
	dir.create(dirname(f), recursive = TRUE, showWarnings = FALSE)
	writeLines(jsonlite::toJSON(cfg, auto_unbox = TRUE, pretty = TRUE, null = 'null'), f)
	invisible(f)
}

#' Python interpreter for kinf. Lookup order: argument > options(fastKar.kinf.python) > env var
#' FASTKAR_KINF_PYTHON > config file (install_kinf()).
kinf_python = function(python = NULL, mustWork = TRUE){
	cand = c(python, getOption('fastKar.kinf.python'), Sys.getenv('FASTKAR_KINF_PYTHON'),
		kinf_config()$python)
	cand = cand[!is.na(cand) & nzchar(cand)]
	if (!length(cand)){
		if (mustWork)
			stop('no Python configured for kinf: run install_kinf() ',
				'(or set options(fastKar.kinf.python = ...))')
		return(NA_character_)
	}
	if (mustWork && !file.exists(cand[1]))
		stop('kinf python not found: ', cand[1], ' (rerun install_kinf()?)')
	cand[1]
}

# Environment settings for every kinf Python subprocess: drop PYTHONPATH/PYTHONHOME (the easybuild
# module PYTHONPATH breaks numpy), and LD_LIBRARY_PATH too when the interpreter is the standalone uv
# Python (it needs none; stray module libraries can shadow the CUDA wheels).
.kinf_envs = function(python, extra = NULL){
	cfg = kinf_config()
	standalone = isTRUE(cfg$standalone) && identical(normalizePath(python, mustWork = FALSE),
		normalizePath(cfg$python %||% '', mustWork = FALSE))
	c('-u', 'PYTHONPATH', '-u', 'PYTHONHOME', if (standalone) c('-u', 'LD_LIBRARY_PATH'),
		'XLA_PYTHON_CLIENT_PREALLOCATE=false', extra)
}

`%||%` = function(a, b) if (is.null(a)) b else a

#' TRUE when a kinf Python is configured and imports jax, numpy and pandas (cached per interpreter).
kinf_available = function(python = NULL){
	py = kinf_python(python, mustWork = FALSE)
	if (is.na(py) || !file.exists(py)) return(FALSE)
	if (is.null(.kinf_cache[[py]])){
		out = suppressWarnings(system2('env',
			c(.kinf_envs(py), shQuote(py), '-c', shQuote('import jax, numpy, pandas')),
			stdout = FALSE, stderr = FALSE))
		.kinf_cache[[py]] = identical(as.integer(out), 0L)
	}
	.kinf_cache[[py]]
}

# Default Slurm settings for kinf jobs: the built-in defaults, overridden by the config file,
# overridden by slurm.
.kinf_slurm = function(slurm = list()){
	def = list(partition = 'gpu', gres = 'gpu:1', time = '2:00:00', mem = '32G', cpus = 8,
		account = NULL,
		extra = NULL)
	cfg = kinf_config()$slurm
	if (length(cfg)) def = utils::modifyList(def, as.list(cfg))
	utils::modifyList(def, as.list(slurm))
}

# folders that exist only on this machine, so Slurm jobs elsewhere cannot see them
.is_node_local = function(path) grepl('^(/tmp|/var/tmp|/dev/shm)', path)

.kinf_fstype = function(path){
	d = path
	while (!dir.exists(d) && d != dirname(d)) d = dirname(d)
	out = tryCatch(suppressWarnings(system2('stat', c('-f', '-c', '%T', shQuote(d)),
		stdout = TRUE, stderr = FALSE)),
		error = function(e) NA_character_)
	if (length(out)) out[1] else NA_character_
}

#' Set up the Python environment for karyotype inference (one time).
#'
#' Builds a dedicated virtual environment with the pinned JAX/numpy/pandas versions of
#' inst/python/kinf/requirements-<build>.txt and records it in the kinf config file
#' (tools::R_user_dir('fastKar', 'config')/kinf.json), then runs kinf_check(). By default the
#' interpreter is a standalone Python fetched by uv (relocatable; runs without environment modules,
#' e.g. in Slurm jobs); uv itself is downloaded into envdir/bin when it isn't on PATH. Nothing is
#' installed into the system Python or R libraries.
#'
#' @param envdir folder for the environment (~1 GB cpu, ~3-4 GB cuda12). It must be visible from the
#'   compute nodes that will run the search (a shared filesystem, not /tmp). Default
#'   tools::R_user_dir('fastKar', 'data')/kinf.
#' @param build 'cuda12' (NVIDIA GPUs; needs only the driver, not a system CUDA), 'cpu', or 'auto'
#'   (cuda12 on Linux x86_64 when nvidia-smi works here, else cpu; pick cuda12 explicitly when
#'   installing from a login node for GPU compute nodes).
#' @param python with uv = FALSE: an existing Python >= 3.11 to build the venv from (default:
#'   python3 on PATH).
#' @param uv use a uv-managed standalone Python (recommended).
#' @param test_gpu_job also run the self test as a short Slurm GPU job (uses your allocation).
#' @param slurm Slurm defaults to store in the config (partition, gres, time, mem, cpus, account,
#'   extra).
#' @param force rebuild the environment from scratch.
#' @return the config list, invisibly.
install_kinf = function(envdir = NULL, build = c('auto', 'cuda12', 'cpu'), python = NULL, uv = TRUE,
	test_gpu_job = FALSE, slurm = list(), force = FALSE){
	build = match.arg(build)
	if (is.null(envdir)) envdir = file.path(tools::R_user_dir('fastKar', 'data'), 'kinf')
	dir.create(envdir, recursive = TRUE, showWarnings = FALSE)
	envdir = normalizePath(envdir)
	fs = .kinf_fstype(envdir)
	if (.is_node_local(envdir) || fs %in% c('tmpfs', 'ramfs'))
		warning('envdir ', envdir, ' looks node-local (', fs,
			'); Slurm jobs on other nodes will not see it')
	sys = Sys.info()
	if (build == 'auto'){
		gpu_here = nzchar(Sys.which('nvidia-smi')) &&
			identical(suppressWarnings(system2('nvidia-smi', '-L', stdout = FALSE,
				stderr = FALSE)), 0L)
		build = if (sys[['sysname']] == 'Linux' && sys[['machine']] == 'x86_64' &&
			gpu_here) 'cuda12' else 'cpu'
		message('build = ', build,
			if (build == 'cpu')
				' (no GPU seen here; use build = "cuda12" for GPU compute nodes)')
	}
	if (build == 'cuda12' && !(sys[['sysname']] == 'Linux' && sys[['machine']] == 'x86_64'))
		stop('build = "cuda12" needs Linux x86_64')
	req = file.path(kinf_dir(), paste0('requirements-', build, '.txt'))
	venv = file.path(envdir, 'venv')
	vpy = file.path(venv, 'bin', 'python')
	if (force && dir.exists(venv)) unlink(venv, recursive = TRUE)
	run = function(cmd, args, envs = NULL){
		message('$ ', cmd, ' ', paste(args, collapse = ' '))
		st = system2('env',
			c('-u', 'PYTHONPATH', '-u', 'PYTHONHOME', envs, shQuote(cmd),
				shQuote(args)))
		if (!identical(as.integer(st), 0L))
			stop('command failed (exit ', st, '): ', cmd, ' ',
				paste(args, collapse = ' '))
	}

	if (uv){
		uvbin = .kinf_get_uv(envdir)
		# env: unsets before assignments
		uvenv = c('-u', 'VIRTUAL_ENV', '-u', 'CONDA_PREFIX',
			paste0('UV_PYTHON_INSTALL_DIR=', file.path(envdir, 'python')),
			paste0('UV_CACHE_DIR=', file.path(envdir, 'uv-cache')),
			'UV_PYTHON_PREFERENCE=only-managed')
		run(uvbin, c('python', 'install', '3.11'), uvenv)
		if (!file.exists(vpy)) run(uvbin, c('venv', '--python', '3.11', venv), uvenv)
		run(uvbin, c('pip', 'install', '--python', vpy, '-r', req), uvenv)
		run(uvbin, c('cache', 'clean'), uvenv)
	} else {
		if (is.null(python)) python = Sys.which('python3')
		if (!nzchar(python)) stop('no python3 found; give python = or use uv = TRUE')
		ver = system2('env', c('-u', 'PYTHONPATH', shQuote(python), '-c',
			shQuote('import sys; print(sys.version_info >= (3, 11))')), stdout = TRUE)
		if (!identical(ver, 'True')) stop(python, ' is older than Python 3.11')
		if (!file.exists(vpy)) run(python, c('-m', 'venv', venv))
		run(vpy, c('-m', 'pip', 'install', '--upgrade', 'pip'))
		run(vpy, c('-m', 'pip', 'install', '-r', req))
		# a venv on a module-system Python needs its libpython from LD_LIBRARY_PATH; jobs
		# without the module fail
		bare = suppressWarnings(system2('env',
			c('-i', shQuote(vpy), '-c', shQuote('import sys')), stdout = FALSE,
			stderr = FALSE))
		if (!identical(as.integer(bare), 0L))
			warning(vpy, ' does not start in an empty environment ',
				'(it needs a module or LD_LIBRARY_PATH): Slurm jobs must load the ',
				'same module. uv = TRUE avoids this.')
	}

	cfg = kinf_config()
	cfg$python = vpy
	cfg$envdir = envdir
	cfg$build = build
	cfg$standalone = uv
	cfg$slurm = utils::modifyList(as.list(cfg$slurm), as.list(slurm))
	if (!length(cfg$slurm)) cfg$slurm = NULL
	f = .kinf_write_config(cfg)
	message('kinf config written to ', f)
	if (exists(vpy, envir = .kinf_cache)) rm(list = vpy, envir = .kinf_cache)
	kinf_check(python = vpy)
	if (test_gpu_job) kinf_check(python = vpy, backend = 'slurm')
	invisible(cfg)
}

# uv binary: from PATH, or the pinned release downloaded into envdir/bin (sha256 checked).
.kinf_get_uv = function(envdir){
	local = file.path(envdir, 'bin', 'uv')
	if (file.exists(local)) return(local)
	onpath = Sys.which('uv')
	if (nzchar(onpath)) return(unname(onpath))
	sys = Sys.info()
	arch = c(x86_64 = 'x86_64', aarch64 = 'aarch64', arm64 = 'aarch64')[sys[['machine']]]
	os = c(Linux = 'unknown-linux-gnu', Darwin = 'apple-darwin')[sys[['sysname']]]
	if (is.na(arch) || is.na(os))
		stop('no uv build for ', sys[['sysname']], '/', sys[['machine']],
			'; use uv = FALSE')
	name = paste0('uv-', arch, '-', os)
	url = sprintf('https://github.com/astral-sh/uv/releases/download/%s/%s.tar.gz',
		.kinf_uv_version, name)
	tmp = tempfile('uv_')
	dir.create(tmp)
	tgz = file.path(tmp, 'uv.tar.gz')
	shaf = file.path(tmp, 'uv.sha256')
	message('downloading uv ', .kinf_uv_version, ' from ', url)
	utils::download.file(url, tgz, mode = 'wb', quiet = TRUE)
	utils::download.file(paste0(url, '.sha256'), shaf, quiet = TRUE)
	want = strsplit(readLines(shaf, warn = FALSE)[1], '[[:space:]]+')[[1]][1]
	got = strsplit(system2(if (nzchar(Sys.which('sha256sum'))) 'sha256sum' else 'shasum',
		c(if (!nzchar(Sys.which('sha256sum'))) c('-a', '256'), shQuote(tgz)),
		stdout = TRUE),
		'[[:space:]]+')[[1]][1]
	if (!identical(tolower(want), tolower(got))) stop('uv download checksum mismatch')
	utils::untar(tgz, exdir = tmp)
	dir.create(dirname(local), recursive = TRUE, showWarnings = FALSE)
	file.copy(file.path(tmp, name, 'uv'), local, overwrite = TRUE)
	Sys.chmod(local, '755')
	unlink(tmp, recursive = TRUE)
	local
}

#' Check the kinf setup: JAX devices, then a short search on the shipped self-test problem (a small
#' simulated graph with a known truth) that must reach the truth NLL.
#'
#' @param python interpreter (default: kinf_python()).
#' @param backend 'local' or 'slurm' (submits the test as a short GPU job with the Slurm defaults).
#' @param device passed to cli.py ('auto', 'gpu', 'cpu').
#' @param slurm Slurm overrides for backend = 'slurm'.
#' @return list(ok, device, summary), invisibly.
kinf_check = function(python = NULL, backend = c('local', 'slurm'),
	device = c('auto', 'gpu', 'cpu'),
	slurm = list(), gpu = NULL, cores = NULL){
	backend = match.arg(backend)
	device = match.arg(device)
	py = kinf_python(python)
	if (backend == 'local'){
		# minimal environment (as a batch job might see it): the interpreter must start and
		# find jax on its own
		probe = paste0("import jax; jax.config.update('jax_enable_x64', True); ",
			"import numpy, pandas; print(jax.__version__, jax.devices())")
		out = suppressWarnings(system2('env',
			c('-i', paste0('HOME=', Sys.getenv('HOME')), 'PATH=/usr/bin:/bin',
				'XLA_PYTHON_CLIENT_PREALLOCATE=false',
				if (!is.null(gpu)) paste0('CUDA_VISIBLE_DEVICES=', gpu),
				shQuote(py), '-c', shQuote(probe)), stdout = TRUE, stderr = TRUE))
		st = attr(out, 'status')
		if (!is.null(st) && st != 0)
			stop('kinf python failed to import jax in a clean environment:\n',
				paste(utils::tail(out, 15), collapse = '\n'))
		message('jax ', utils::tail(out, 1))
	}
	workdir = if (backend == 'slurm') .kinf_runs_dir() else tempfile('kinf_check_')
	if (backend == 'slurm') workdir = tempfile('kinf_check_', tmpdir = workdir)
	dir.create(workdir, recursive = TRUE, showWarnings = FALSE)
	job = .kinf_launch(problem = file.path(kinf_dir(), 'selftest'), workdir = workdir,
		python = py,
		args = list(method = 'mcmc', chains = 4, steps = 2000, block = 250,
			seed = 0, device = if (backend == 'slurm') 'gpu' else device),
		truth = TRUE, backend = backend, slurm = slurm, wait = TRUE, gpu = gpu,
		cores = cores,
		verbose = FALSE)
	summ = jsonlite::read_json(file.path(job$workdir, 'out', 'summary.json'),
		simplifyVector = TRUE)
	ok = isTRUE(summ$exact_recovery) || abs(summ$gap_to_truth) < 1e-6
	message(sprintf(paste0('kinf self test (%s, device %s): %s; ',
		'gap to truth NLL %.3g, exact recovery %s, %.1f s'),
		backend, summ$device, if (ok) 'OK' else 'FAILED', summ$gap_to_truth,
		summ$exact_recovery,
		summ$wall_s))
	if (!ok) warning('kinf self test did not reach the truth; see ', job$workdir)
	invisible(list(ok = ok, device = summ$device, summary = summ, workdir = job$workdir))
}

## -----------------------------------------------------------------------------
## 2. Input: graph checks, observed Hi-C, problem folder
## -----------------------------------------------------------------------------

# Stop unless gg can be exported: copy numbers present and integer, and on every node side the
# junction copies are at most the node copies (loose ends are fine: they become walk ends).
.kinf_check_graph = function(gg){
	nd = gg$nodes$dt
	ed = gg$edges$dt
	if (is.null(nd$cn) || anyNA(nd$cn) || (nrow(ed) && (is.null(ed$cn) || anyNA(ed$cn))))
		stop('gg needs node and junction copy numbers (cn) without NAs; ',
			'run loosefix(gg) / balance() first')
	if (any(nd$cn != round(nd$cn)) || (nrow(ed) && any(ed$cn != round(ed$cn))))
		stop('gg copy numbers must be integers')
	if (nrow(ed)){
		inc = rbind(ed[, .(node.id = n1, side = n1.side, cn)],
			ed[, .(node.id = n2, side = n2.side, cn)])
		inc = inc[, .(ecn = sum(cn)), by = .(node.id, side)]
		inc[, ncn := nd$cn[match(node.id, nd$node.id)]]
		bad = inc[ecn > ncn]
		if (nrow(bad)) stop('gg is not balanced: on ', nrow(bad), ' node sides (nodes ',
			paste(utils::head(unique(bad$node.id), 10), collapse = ','),
			') the junction copies exceed the node copies; ',
			'fix the graph (e.g. loosefix(), balance())')
	}
	invisible(TRUE)
}

# read an .mcool on gr at resolution res, in gr's chromosome naming: the mcool and the graph often
# differ ('chr1' vs '1')
.kinf_cooler = function(path, res, gr){
	map_chr = hic_is_chr(path)
	graph_chr = any(grepl('^chr', as.character(GenomicRanges::seqnames(gr))))
	if (map_chr == graph_chr) return(cooler(path, res = res, gr = gr))
	map = cooler(path, res = res, gr = if (map_chr) gr.chr(gr) else gr.nochr(gr))
	gM(if (map_chr) gr.nochr(map$gr) else gr.chr(map$gr), map$dat)
}

# observed map, depth and background model for kinf, as list(hic, depth, alpha). An .mcool path is
# read at the finest resolution <= pix.size on target_region; a gMatrix needs depth.
#   conserve = TRUE:  alpha and depth from estimate.alpha() where NULL (alpha given, depth NULL:
#                     depth at that alpha; depth given, alpha NULL: alpha_gm12878)
#   conserve = FALSE: depth from estimate.depthratio(), the only use of ploidy; alpha is NULL
.kinf_read_hic = function(hic, gg, pix.size, target_region, depth = NULL, ploidy = 2,
	verbose = TRUE,
	conserve = getOption('fastKar.conserve', TRUE), alpha = getOption('fastKar.alpha', NULL)){
	conserve = isTRUE(conserve)
	if (!conserve) alpha = NULL
	if (!is.null(alpha)) alpha = .check_alpha(alpha)
	if (is.character(hic)){
		if (tools::file_ext(hic) != 'mcool') stop('hic: give a gMatrix or an .mcool path')
		avail = hic_res(hic)
		if (!any(avail <= pix.size))
			stop('no mcool resolution <= pix.size (available: ',
				paste(sort(avail), collapse = ', '), ')')
		res = max(avail[avail <= pix.size])
		if (verbose) message('reading ', hic, ' at ', res, ' bp')
		if (is.null(depth)){
			if (conserve){
				fit = estimate.alpha(hic, gg = gg, alpha = alpha)
				depth = fit$depth
				alpha = fit$alpha
			} else {
				depth = as.numeric(estimate.depthratio(hic, gg = gg,
					ploidy = ploidy))
			}
		}
		hic = .kinf_cooler(hic, res, target_region)
	} else if (is.null(depth)) stop('depth is required when hic is a gMatrix')
	if (conserve && is.null(alpha)) alpha = alpha_gm12878
	if (verbose) message('depth ', signif(depth, 4),
		if (conserve) paste0(', alpha ', signif(alpha, 4)) else ', constant background')
	list(hic = hic, depth = depth, alpha = alpha)
}

#' Export a gGraph + Hi-C map as a problem folder for the Python karyotype search (kinf)
#'
#' A karyotype is a way of joining up the copies of the graph's nodes. The export fixes everything
#' that is the same for all karyotypes, and leaves the search one kind of choice:
#'   1. every node is cut into a left and a right half, and every copy of each half gets its own id
#'      (.half_node_copies());
#'   2. every junction copy is attached to two of these ids (.junction_copies()). Copies of a node
#'      are interchangeable, so which ones it gets does not matter;
#'   3. what is left open is, inside every node with CN > 1, which left half continues into which
#'      right half. A move of the search swaps two of these connections.
#' For example, a node with CN 2, reached on the left by junctions a and b and left on the right by
#' c and d, has the halves L1 (a), L2 (b), R1 (c), R2 (d). Joining L1-R1 and L2-R2 gives the walks
#' a-c and b-d; swapping gives a-d and b-c.
#'
#' The expected map is simulated on tiles, which are the data bins cut at pix.size and at node
#' boundaries (the tiles forward_simulate() uses). Every copy of a tile sits on one half-node copy
#' (.tile_copies()). Its distance to the ends of that half never changes, so a swap only changes how
#' far apart the halves are. Nodes outside the target are wired like the others but get no tiles:
#' they matter only through the distances between target tiles.
#'
#' Used by infer_karyotype(); the folder is read by inst/python/kinf/problem.py (Graph.load,
#' HiC.load).
#'
#' @param gg gGraph with node and junction copy numbers (cn).
#' @param gm gMatrix of observed counts.
#' @param depth Hi-C depth (fastKar convention).
#' @param pix.size simulation tile size (bp); tiles are cut inside the data bins, which are what is
#'   scored.
#' @param target_region GRanges of the Hi-C fit region; the data bins of gm overlapping it are
#'   scored (bins.csv). Default gg$footprint. Nodes outside it are still wired.
#' @param write.to.folder folder to write to; NULL: return the tables only.
#' @param mask reference mask for the bins' keep column (kept_bins(): less than half masked; kinf
#'   scores only pixels between kept bins); NULL = the shipped mask of gg's build, GRanges / .rds
#'   path, or FALSE (every bin kept)
#' @param truth optional gWalk on gg (simulations): also writes truth_gwalks.json and
#'   truth_expected.csv (the noiseless forward_simulate() map on the export's tiles, summed into the
#'   data bins; i, j index rows of bins.csv). gm_dat.csv holds the observed counts on the data bins
#'   (i, j index bins.csv rows); tiled_target.csv has each tile's bin.id.
#' @param conserve,alpha background model of truth_expected.csv, as forward_simulate(). alpha is
#'   written to conserve.csv for kinf's conserved background (its --conserve 0 ignores it)
#' @return named list of the exported tables (conserve.csv: alpha, and the genome outside the
#'   graph's nodes, cis_out and G_out)
prep_data_for_py = function(gg, gm, depth, pix.size=1e5, target_region=NULL, write.to.folder=NULL,
	truth=NULL, mask=NULL, conserve=getOption('fastKar.conserve', TRUE),
	alpha=getOption('fastKar.alpha', alpha_gm12878)){
	alpha = .check_alpha(alpha, conserve)
	if (is.null(target_region)) target_region = gg$footprint

	halves = .half_node_copies(gg)
	# the starting wiring: k-th left copy of a node to its k-th right copy
	inner = halves[side == 'left', .(node_id, left = unique.id)]
	inner[, right := halves[side == 'right', unique.id]]
	inner[, copies := .N, by = node_id]

	bins = .data_bins(gm, target_region, mask, gg)
	tiles = .simulation_tiles(bins, gg, pix.size)
	tables = list(
		tiled_target = unique(tiles[, .(seqnames, start, end, width, bin.id)]),
		dedup_tiles = .tile_copies(tiles, halves),
		nodes = halves[, .(node_id, side, unique.id, width)],
		internal_edges = inner,
		external_edges = .junction_copies(gg, halves),
		bins = gr2dt(bins),
		gm_dat = rebin_matrix(gm, bins)$dat,  # counts as they are; i, j index bins
		depth = depth,
		purity = 1,  # kinf models pure tumor samples only
		conserve = .kinf_conserve_table(gg, alpha))
	if (is.null(write.to.folder)) return(tables)

	folder = sub('/+$', '', write.to.folder)
	for (name in names(tables))
		write.csv(tables[[name]], file.path(folder, paste0(name, '.csv')))
	if (!is.null(truth)){
		# simulated on the tiles above (on allelic graphs one tile per h1/h2 node, both
		# counted); tiles nest in bins, so rebinning is an exact sum
		expected = forward_simulate(truth, target_region=bins, pix.size=pix.size,
			depth=depth, conserve=conserve, alpha=alpha)
		expected = rebin_matrix(expected, bins)$dat[, .(i, j, value)]
		write.csv(expected, file.path(folder, 'truth_expected.csv'), row.names=FALSE)
		.write_walks_json(truth, file.path(folder, 'truth_gwalks.json'))
	}
	tables
}

# One row per copy of every half-node: node_id, side, start, end, width, unique.id (row number) and
# copy (1 to CN). Order: node by node, left copies then right copies. An odd base goes to the right.
.half_node_copies = function(gg){
	nodes = as.data.table(gg$nodes$dt)[, .(node_id = node.id, seqnames, start, end, cn)]
	halves = nodes[rep(seq_len(.N), each = 2)]
	halves[, side := rep(c('left', 'right'), nrow(nodes))]
	halves[, width := end - start + 1]
	halves[, width := ifelse(side == 'left', floor(width/2), ceiling(width/2))]
	halves[side == 'left', end := as.integer(start + width - 1)]
	halves[side == 'right', start := as.integer(end - width + 1)]
	halves = halves[rep(seq_len(.N), cn)]
	halves[, unique.id := .I]
	halves[, copy := rowid(node_id, side)]
	halves[, cn := NULL][]
}

# One row per copy of every junction: edge_id, and the half-node copies n1 and n2 it joins. The
# k-th junction copy at a node side takes the k-th copy of that half (all n1 ends first, then all
# n2 ends). Copies left over are walk ends.
# gg.to.wiring() is not used here: it hands out the copies in another order, and wirings saved by
# earlier runs (best_wiring.npy, wirings.npy) would then silently mean other karyotypes.
.junction_copies = function(gg, halves){
	# a graph without junctions (e.g. diploid) has an edge table without these columns
	if (!length(gg$edges))
		return(data.table(edge_id = integer(0), n1 = integer(0), n2 = integer(0)))
	junctions = as.data.table(gg$edges$dt)
	if (is.null(junctions$cn)) stop('prep_data_for_py: graph edges have no cn')
	junctions = junctions[rep(seq_len(.N), cn)]
	ends = junctions[, .(node_id = c(n1, n2), side = c(n1.side, n2.side))]
	ends[, copy := rowid(node_id, side)]
	id = halves[ends, on = .(node_id, side, copy), unique.id]
	n = nrow(junctions)
	data.table(edge_id = seq_len(n), n1 = id[seq_len(n)], n2 = id[n + seq_len(n)])
}

# The bins that are scored: the map's own bins overlapping the target, so nothing is assumed about
# how counts are spread inside a bin. keep = FALSE: at least half in the reference mask, not scored.
.data_bins = function(gm, target_region, mask, gg){
	bins = gm$gr[gm$gr %^% target_region]
	# no seqinfo: a map's seqlengths can differ from the graph's
	bins = GRanges(as.character(seqnames(bins)), ranges(bins))
	bins$keep = .scoring_keep(bins, mask, gg)
	bins
}

# The tiles the expected map is simulated on: the bins cut at pix.size and at node boundaries, by
# prep_for_sim() as in forward_simulate(). One row per tile and node covering it: on allelic graphs
# the h1 and h2 nodes of a locus share a tile (same tile.id). Every tile lies in one bin (bin.id),
# into which it is summed.
.simulation_tiles = function(bins, gg, pix.size){
	tiles = prep_for_sim(list(graph = gg), bins, pix.size)$tiled.target
	tiles = tiles[cn > 0, .(seqnames, start, end, width, node.id)]
	# chromosomes in the order of the bins
	tiles = tiles[order(match(as.character(seqnames), as.character(seqnames(bins))))]
	tiles[, tile.id := .GRP, by = .(seqnames, start, end)]
	unique_tiles = dt2gr(unique(tiles[, .(seqnames = as.character(seqnames), start, end)]))
	if (any(countOverlaps(unique_tiles, unique_tiles) > 1))
		stop('prep_data_for_py: tiles overlap without matching coordinates ',
			'(do h1/h2 nodes have different boundaries?)')
	in_bin = findOverlaps(unique_tiles, bins, type = 'within')
	if (!identical(sort(queryHits(in_bin)), seq_along(unique_tiles)))
		stop('prep_data_for_py: a tile is not inside exactly one data bin')
	bin = subjectHits(in_bin)[order(queryHits(in_bin))]
	tiles[, bin.id := bin[tile.id]][]
}

# One row per copy of every tile: tile.id, width, and the half-node copy it sits on (unique.id). As
# in the forward model (forward_kernel.cpp: mid) a tile is a point at its centre, so it belongs to
# the half that contains its centre, even if it reaches into the other one. leftdist, rightdist:
# from the centre to the ends of that half (+ 1/2). kinf adds these up to get distances along a
# walk.
.tile_copies = function(tiles, halves){
	copies = merge(tiles, halves[, .(node.id = node_id, unique.id, half_start = start,
		half_end = end)], by = 'node.id', allow.cartesian = TRUE)
	copies[, centre := floor((start + end)/2)]
	copies = copies[centre >= half_start & centre <= half_end]
	copies[, leftdist := start - half_start + width/2]
	copies[, rightdist := half_end - end + width/2]
	copies[order(tile.id, unique.id), .(width, unique.id, tile.id, leftdist, rightdist)]
}

# conserve.csv of a kinf export: alpha (NA with conserve = FALSE) and the 2 reference copies of the
# genome outside the graph's nodes: cis_out (their cis contacts >= 10 kb), G_out (their copy-bp)
.kinf_conserve_table = function(gg, alpha = NULL){
	outside = conserve_outside(gg)
	data.table(alpha = if (is.null(alpha)) NA_real_ else alpha, cis_out = outside$cis,
		G_out = outside$bp)
}

## -----------------------------------------------------------------------------
## 3. Running the search: local process or Slurm job
## -----------------------------------------------------------------------------

.kinf_runs_dir = function(){
	cfg = kinf_config()
	if (is.null(cfg$envdir))
		stop('no shared run folder: give workdir = (on a filesystem the compute nodes see)')
	d = file.path(cfg$envdir, 'runs')
	dir.create(d, recursive = TRUE, showWarnings = FALSE)
	d
}

# Run (local) or submit (slurm) cli.py on an exported problem folder; output goes to out. args:
# named list of cli.py options, NULLs dropped.
.kinf_launch = function(problem, workdir, python, args, truth = FALSE, backend = 'local',
	slurm = list(), wait = TRUE, gpu = NULL, cores = NULL, verbose = TRUE,
	out = file.path(workdir, 'out')){
	cmd = c(python, file.path(kinf_dir(), 'cli.py'), problem, out)
	args = Filter(Negate(is.null), args)
	for (name in names(args))
		cmd = c(cmd, paste0('--', name), format(args[[name]], scientific = FALSE))
	if (truth) cmd = c(cmd, '--truth')
	job = structure(list(job_id = NA, workdir = workdir, backend = backend), class = 'kinf_job')
	if (backend == 'local')
		.kinf_run_local(cmd, python, problem, workdir, out, gpu, cores, verbose)
	else
		job$job_id = .kinf_submit(cmd, python, workdir, out, slurm, wait, verbose)
	job
}

# Run cmd here and stop if it fails. verbose = FALSE: its output goes to a log file,
# workdir/infer.log (<out>.log when out is not the default workdir/out).
.kinf_run_local = function(cmd, python, problem, workdir, out, gpu, cores, verbose){
	if (!is.null(cores)) cmd = c('taskset', '-c', paste(cores, collapse = ','), cmd)
	envs = .kinf_envs(python,
		if (!is.null(gpu)) paste0('CUDA_VISIBLE_DEVICES=', paste(gpu, collapse = ',')))
	if (verbose) message('running: ', paste(cmd, collapse = ' '))
	log = if (out == file.path(workdir, 'out')) file.path(workdir, 'infer.log')
		else paste0(out, '.log')
	output = if (verbose) '' else log
	status = system2('env', c(envs, shQuote(cmd)), stdout = output, stderr = output)
	if (!identical(as.integer(status), 0L))
		stop('cli.py failed (exit ', status, '); problem folder kept in ', problem,
			if (!verbose) paste0('\n', .last_lines(log, 20)))
}

# Submit cmd as a Slurm job and return its id; wait = TRUE: return when the job has finished, stop
# if it failed.
.kinf_submit = function(cmd, python, workdir, out, slurm, wait, verbose){
	if (!nzchar(Sys.which('sbatch')))
		stop('sbatch not found: backend = "slurm" needs a Slurm submit host')
	envs = .kinf_envs(python)
	unsets = envs[which(envs == '-u') + 1]
	script = file.path(workdir, 'kinf_job.sh')
	writeLines(c('#!/bin/bash', 'set -eo pipefail',
		paste('unset', paste(unsets, collapse = ' ')),
		'export XLA_PYTHON_CLIENT_PREALLOCATE=false',
		'echo "host $(hostname) CUDA_VISIBLE_DEVICES=${CUDA_VISIBLE_DEVICES:-unset}"',
		paste(shQuote(cmd), collapse = ' ')), script)
	Sys.chmod(script, '755')

	settings = .kinf_slurm(slurm)
	flags = c(partition = '--partition=', gres = '--gres=', time = '--time=', mem = '--mem=',
		cpus = '--cpus-per-task=', account = '--account=')
	flags = flags[names(flags) %in% names(Filter(Negate(is.null), settings))]
	sbatch_args = c('--parsable', '--job-name', 'kinf',
		'--output', file.path(workdir, 'slurm-%j.out'),
		paste0(flags, unlist(settings[names(flags)])),
		settings$extra, if (wait) '--wait', script)
	if (verbose) message('sbatch ', paste(sbatch_args, collapse = ' '))
	reply = suppressWarnings(system2('sbatch', shQuote(sbatch_args), stdout = TRUE,
		stderr = TRUE))
	id = utils::tail(grep('^[0-9]+', reply, value = TRUE), 1)
	if (!length(id)) stop('sbatch failed:\n', paste(reply, collapse = '\n'))
	id = sub(';.*', '', id)
	if (verbose) message('submitted Slurm job ', id)
	if (!wait) return(id)

	status = attr(reply, 'status')
	job = list(job_id = id, workdir = workdir)
	if (!is.null(status) && status != 0)
		stop('Slurm job ', id, ' failed (sbatch exit ', status, '):\n', .kinf_logtail(job))
	if (!file.exists(file.path(out, 'summary.json')))
		stop('Slurm job ', id, ' finished without results:\n', .kinf_logtail(job))
	id
}

.last_lines = function(file, n){
	paste(utils::tail(readLines(file, warn = FALSE), n), collapse = '\n')
}

.kinf_logtail = function(job, n = 25){
	f = file.path(job$workdir, paste0('slurm-', job$job_id, '.out'))
	if (!file.exists(f)) return('(no slurm log)')
	.last_lines(f, n)
}

## -----------------------------------------------------------------------------
## 4. Inference
## -----------------------------------------------------------------------------

#' Infer a karyotype (wiring of gg) from Hi-C by MCMC on the exact NLL.
#'
#' Exports gg and the map with prep_data_for_py(), runs inst/python/kinf/cli.py (locally or as a
#' Slurm job) and reads the best wiring back as a gWalk on gg. Set up the Python side once with
#' install_kinf().
#'
#' @param gg gGraph with node copy numbers (gg$nodes$dt$cn) and junction copy numbers
#'   (gg$edges$dt$cn).
#' @param hic gMatrix of observed counts, or the path to an .mcool (read at the finest resolution <=
#'   pix.size). The fit is scored on this map's own bins (those overlapping target_region); load a
#'   finer map for a finer fit. An .mcool may name chromosomes 'chr1' or '1' independently of the
#'   graph (matched on reading).
#' @param depth Hi-C depth (fastKar convention). Required for a gMatrix; for an .mcool, estimated
#'   when NULL: with alpha by estimate.alpha(hic, gg), or by estimate.depthratio(hic, gg, ploidy =
#'   ploidy) with conserve = FALSE (needs the mcool's 10 kb resolution; shipped reference mask).
#' @param pix.size simulation tile size (bp): the model is simulated on the data bins cut at
#'   pix.size and at node boundaries, then summed into the bins. For an .mcool it also picks the
#'   resolution read.
#' @param target_region GRanges to fit; default: the whole graph (streduce(gg$nodes$gr)).
#' @param ploidy CN outside the graph's nodes, for the depth estimate from an .mcool with conserve =
#'   FALSE. Not used otherwise.
#' @param method 'mcmc' (independent chains at T = 1) or 'greedy' (T = 0).
#' @param chains,steps,block,seed search settings: chains, proposals per chain, proposals per
#'   compiled block (one trace row each), random seed.
#'   The defaults converge on small events (<= ~50 nodes); graphs with > 200 nodes get a warning
#'   that more steps may be needed.
#' @param device 'auto' (GPU if available, else CPU with a warning), 'gpu' (fail without one),
#'   'cpu'.
#' @param gpu local backend: GPU index (sets CUDA_VISIBLE_DEVICES); NULL leaves it unset.
#' @param cores local backend: CPU cores to pin the Python process to, e.g. 0:7. NULL: no pinning by
#'   R; the Python process then caps itself to FASTKAR_KINF_CORES CPUs (default 8; 0 = no cap),
#'   because each JAX process otherwise starts ~1000 threads and the per-user thread limit can make
#'   parallel runs fail.
#' @param backend 'local' (run here) or 'slurm' (submit a GPU job with sbatch).
#' @param slurm Slurm settings overriding the config defaults: partition, gres, time, mem, cpus,
#'   account, extra (character vector of further sbatch arguments).
#' @param wait slurm backend: wait for the job (sbatch --wait) and return the result; FALSE returns
#'   a kinf_job handle for kinf_collect().
#' @param workdir folder for the exported problem (workdir/problem) and the search output
#'   (workdir/out). Default a temp folder (local) or a new folder under the config's shared run
#'   folder (slurm).
#' @param truth optional gWalk on gg (simulations): also scores it (gap to its NLL, exact recovery).
#' @param topk also return the topk best distinct karyotypes visited by any chain: each chain
#'   keeps its 2*topk lowest-NLL states (NLLs equal to 1e-9 relative count once), merged over
#'   chains and deduplicated as karyotypes.
#' @param history_every record the NLL of every chain every history_every proposals (and at step 0)
#'   for convergence plots; returned as history (data.table steps, chain, nll;
#'   minus the truth NLL when truth is given). 0: off. The best-so-far curve
#'   is cummin over chains.
#' @param init warm start (e.g. a fine-resolution run from a coarse one on the same graph and target
#'   region): a previous infer_karyotype() result or kinf_job (its top-k karyotypes if it has them,
#'   else its best), a path to a best_wiring.npy / gwalks.json / topk.json, or a gWalk on gg. Chains take
#'   these wirings in order (round robin).
#' @param init_random with init: leave this many chains on random starts (a control).
#' @param conserve background model (as forward_simulate(conserve =)); default
#'   getOption('fastKar.conserve', TRUE).
#' @param mask pixels with a bin at least half in the reference mask are not scored
#'   (kept_bins()); NULL = the shipped mask of the graph's build (hg19 / hg38 from the chr1
#'   seqlength), a GRanges / .rds path, or FALSE (score every bin)
#' @param diag score the diagonal (self-)pixels too (compmaps(if.diag = TRUE)); default FALSE
#'   (self-pixels are library dependent and not used for depth either).
#' @param python kinf interpreter (default kinf_python()).
#' @param alpha background fraction (conserve = TRUE): NULL = estimate.alpha() (with the depth, when
#'   depth is NULL; else 0.325), or a number. Recorded in summary.
#' @return list(gw = gWalk on gg, summary = list from summary.json, trace = data.table of the search
#'   curve (best and every chain's NLL per block), workdir); with topk > 1 also kars (list of
#'   gWalks, best first) and nlls; with history_every > 0 also history;
#'   with backend = 'slurm', wait = FALSE a kinf_job handle.
infer_karyotype = function(gg, hic, depth = NULL, pix.size = 1e6, target_region = NULL, ploidy = 2,
	method = c('mcmc', 'greedy'), chains = 16, steps = 20000, block = 500, seed = 0,
	device = c('auto', 'gpu', 'cpu'), gpu = NULL, cores = NULL,
	backend = c('local', 'slurm'), slurm = list(), wait = TRUE, workdir = NULL,
	truth = NULL, topk = 1, history_every = 0, init = NULL,
	init_random = 0, conserve = getOption('fastKar.conserve', TRUE), diag = FALSE, mask = NULL,
	python = NULL,
	verbose = TRUE, alpha = getOption('fastKar.alpha', NULL)){
	method = match.arg(method)
	device = match.arg(device)
	backend = match.arg(backend)
	py = kinf_python(python)
	.kinf_check_graph(gg)
	if (length(gg$nodes) > 200)
		warning('large graph (', length(gg$nodes),
			' nodes): the search may need more steps than ', steps,
			' to converge; check whether trace$best is still falling at the end',
			call. = FALSE)
	if (!is.null(truth) && !inherits(truth, 'gWalk')) stop('truth must be a gWalk on gg')
	if (is.null(target_region)) target_region = streduce(gg$nodes$gr)
	if (is.null(workdir))
		workdir = if (backend == 'slurm') tempfile('kinf_',
			tmpdir = .kinf_runs_dir()) else tempfile('kinf_')
	if (backend == 'slurm' && .is_node_local(workdir))
		warning('workdir ', workdir,
			' is probably node-local; the Slurm job may not see it')

	h = .kinf_read_hic(hic, gg, pix.size, target_region, depth, ploidy, verbose,
		conserve, alpha)
	hic = h$hic
	depth = h$depth

	cpu_likely = device == 'cpu' ||
		(backend == 'local' && device == 'auto' && identical(kinf_config()$build, 'cpu'))
	if (cpu_likely && chains * steps >= 2e5)
		message('note: ', chains, ' x ', steps,
			' proposals on CPU; expect roughly 20x the GPU time')

	workdir = normalizePath(workdir, mustWork = FALSE)
	pdir = file.path(workdir, 'problem')
	dir.create(pdir, recursive = TRUE, showWarnings = FALSE)
	prep_data_for_py(gg = gg, gm = hic, depth = depth, pix.size = pix.size,
		target_region = target_region, write.to.folder = pdir, truth = truth,
		mask = mask, conserve = conserve, alpha = h$alpha)
	init_file = .kinf_init_file(init, workdir)
	job = .kinf_launch(problem = pdir, workdir = workdir, python = py,
		args = list(method = method, chains = chains, steps = steps, block = block,
			seed = seed, topk = topk, history = as.integer(history_every),
			init = init_file,
			`init-random` = if (!is.null(init_file)) as.integer(init_random),
			conserve = as.integer(isTRUE(conserve)), diag = as.integer(isTRUE(diag)),
			device = if (backend == 'slurm' && device == 'auto') 'gpu' else device),
		truth = !is.null(truth), backend = backend, slurm = slurm, wait = wait, gpu = gpu,
		cores = cores, verbose = verbose)
	job$graph = gg
	if (backend == 'slurm' && !wait) return(job)
	.kinf_read_results(job)
}

## -----------------------------------------------------------------------------
## 5. Results
## -----------------------------------------------------------------------------

.kinf_read_results = function(job){
	odir = file.path(job$workdir, 'out')
	out = list(gw = read_kinf_gwalks(file.path(odir, 'gwalks.json'), job$graph),
		summary = jsonlite::read_json(file.path(odir, 'summary.json'),
			simplifyVector = TRUE),
		trace = data.table::fread(file.path(odir, 'trace.tsv')),
		workdir = job$workdir)
	if (file.exists(file.path(odir, 'history.tsv')))
		out$history = data.table::fread(file.path(odir, 'history.tsv'))
	if (file.exists(file.path(odir, 'topk.json')))
		out = c(out, read_kinf_topk(file.path(odir, 'topk.json'), job$graph))
	out
}

#' Read a gwalks.json written by cli.py (signed snode ids + circular flags) as a gWalk on graph
#' (the gGraph that was exported), or as a plain list when graph is NULL.
read_kinf_gwalks = function(path, graph = NULL){
	.parse_walks(jsonlite::read_json(path, simplifyVector = FALSE), graph)
}

#' Read a topk.json written by cli.py --topk: list(kars = gWalks on graph (or plain walk lists when
#' graph is NULL), best first, nlls).
read_kinf_topk = function(path, graph = NULL){
	x = jsonlite::read_json(path, simplifyVector = FALSE)
	list(kars = lapply(x, .parse_walks, graph = graph),
		nlls = vapply(x, function(k) as.numeric(k$nll), numeric(1)))
}

# one karyotype of the two files above (lists, so that walks of one node stay walks)
.parse_walks = function(x, graph){
	snode.id = lapply(x$snode.ids, function(walk) as.integer(unlist(walk)))
	circular = as.logical(unlist(x$circular))
	if (is.null(graph)) return(list(snode.id = snode.id, circular = circular))
	gW(graph = graph, snode.id = snode.id, circular = circular)
}

# Write a gWalk in the same format. kinf wants one entry per copy: a walk with cn k is written k
# times.
.write_walks_json = function(walks, path){
	copies = rep(seq_along(walks), if (is.null(walks$dt$cn)) 1 else walks$dt$cn)
	x = list(snode.ids = lapply(walks$snode.id[copies], as.integer),
		circular = as.logical(walks$circular[copies]))
	writeLines(jsonlite::toJSON(x, auto_unbox = FALSE), path)
}

#' Collect a Slurm kinf job submitted with infer_karyotype(..., backend = 'slurm', wait = FALSE).
#'
#' @param job the kinf_job handle.
#' @return the infer_karyotype() result when the job completed; otherwise reports the state and
#'   returns the handle invisibly (pending/running) or stops with the tail of the Slurm log
#'   (failed).
kinf_collect = function(job){
	if (!inherits(job, 'kinf_job'))
		stop('job must be a kinf_job handle from infer_karyotype(wait = FALSE)')
	done = file.exists(file.path(job$workdir, 'out', 'summary.json'))
	state = NA_character_
	if (!is.na(job$job_id) && nzchar(Sys.which('sacct'))){
		st = suppressWarnings(system2('sacct',
			c('-j', job$job_id, '-X', '-n', '-P', '-o', 'State'), stdout = TRUE,
			stderr = FALSE))
		if (length(st) && nzchar(st[1])) state = trimws(sub(' .*', '', st[1]))
	}
	if (is.na(state) && !is.na(job$job_id) && nzchar(Sys.which('squeue'))){
		st = suppressWarnings(system2('squeue', c('-j', job$job_id, '-h', '-o', '%T'),
			stdout = TRUE, stderr = FALSE))
		if (length(st) && nzchar(st[1])) state = trimws(st[1])
	}
	if (state %in% c('PENDING', 'RUNNING', 'CONFIGURING', 'COMPLETING', 'REQUEUED',
		'SUSPENDED')){
		message('job ', job$job_id, ' is ', state)
		return(invisible(job))
	}
	if (done && (is.na(state) || state == 'COMPLETED')) return(.kinf_read_results(job))
	if (is.na(state) && !is.na(job$job_id)){
		message('Slurm does not list job ', job$job_id, ' (just submitted, or long gone) and ',
			'there are no results yet')
		return(invisible(job))
	}
	stop('job ', job$job_id, ' ended as ', state, ' without results:\n', .kinf_logtail(job))
}

#' @export
print.kinf_job = function(x, ...){
	cat('kinf job', x$job_id, '(', x$backend, ') in', x$workdir, '\n')
	invisible(x)
}

# warm-start file for cli.py --init, copied into workdir (visible to Slurm jobs): from a previous
# result / kinf_job (topk.json if present, else gwalks.json), a .npy / .json path, or a gWalk
# (written as gwalks.json)
.kinf_init_file = function(init, workdir){
	if (is.null(init)) return(NULL)
	if (inherits(init, 'gWalk')){
		f = file.path(workdir, 'init_gwalks.json')
		.write_walks_json(init, f)
		return(f)
	}
	if (is.list(init) && !is.null(init$workdir)){
		od = file.path(init$workdir, 'out')
		src = c(file.path(od, 'topk.json'), file.path(od, 'gwalks.json'))
		src = src[file.exists(src)]
		if (!length(src)) stop('init: no gwalks.json in ', od)
		init = src[1]
	}
	if (!is.character(init) || length(init) != 1 || !file.exists(init))
		stop('init must be a previous result, a kinf_job, a gWalk, ',
			'or an existing .npy / .json file')
	ext = tools::file_ext(init)
	if (!ext %in% c('npy', 'json')) stop('init file must be .npy or .json')
	f = file.path(workdir, paste0('init.', ext))
	if (normalizePath(init) != normalizePath(f, mustWork = FALSE))
		file.copy(init, f, overwrite = TRUE)
	f
}

# The model check values stored in inst/python/kinf/data/fastkar_model.json, recomputed from the
# current package (used by scripts/export_kinf_model.R and the sync test).
.kinf_model_check = function(){
	fg = splineobj$diag_spline
	dist = c(1, 10, 100, 1e3, 5e3, 1e4, 3e4, 1e5, 1e6, 1e7, 1e8)
	wp = c(1e2, 1e4, 1e6, 1e8, 2.5e9, 1e10, 1e11)
	list(dist = dist, dens = distance_density(dist), wp = wp, diag = exp(unname(fg(log(wp)))))
}
