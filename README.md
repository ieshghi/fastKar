```
  __          _   _   __
 / _|        | | | | / /
| |_ __ _ ___| |_| |/ /  __ _ _ __
|  _/ _` / __| __|    \ / _` | '__|
| || (_| \__ \ |_| |\  \ (_| | |
|_| \__,_|___/\__\_| \_/\__,_|_|
```

**Simulate Hi-C data for any rearranged karyotype — fast!**

`fastKar` is an R package for sampling and analysing **karyotype walks** through structurally
rearranged cancer genomes, plus forward-modeling Hi-C and long-read data from those karyotypes. It
builds on the [gGnome](https://github.com/mskilab-org/gGnome) framework.

A genome graph, inferred from short-read sequencing, holds the copy number of each segment of a
cancer genome and the junctions between segments. A karyotype is a set of walks through this graph,
one per chromosome. Many different karyotypes usually fit the same graph, and `fastKar` finds out
which one is right: it samples candidates, predicts the Hi-C map of each, and searches for the
karyotype that best explains the observed map.

![Predicted Hi-C of two karyotypes with the same genome graph](man/figures/two_karyotypes.png)

*Two karyotypes of the same genome graph (bottom), and the Hi-C maps fastKar predicts for them (top).
Left: three derivative chromosomes. Right: normal chromosomes and a small circle. Rearranged
chromosomes are orange.*

**Start with the [tutorial](vignettes/tutorial.Rmd)**, which works through this toy genome and then
the pancreatic cancer cell line HG008. To read it with its figures, clone the repository and render
it (about 2 minutes, no GPU needed; requires `rmarkdown` and pandoc):

```r
rmarkdown::render('vignettes/tutorial.Rmd')
```

## Install

```r
remotes::install_github('ieshghi/fastKar')
```

Simulating and scoring karyotypes needs only the R package. Searching for the best karyotype
(`infer_karyotype()`) also needs a Python (JAX) environment, installed once:

```r
library(fastKar)
install_kinf(build = 'cuda12')   # NVIDIA GPU, ~5 GB; build = 'cpu' is ~1 GB but ~20x slower
kinf_check()                     # self test: must recover a known karyotype
```

On a cluster, set `envdir` to a folder the compute nodes can see, and store the Slurm defaults:

```r
install_kinf(envdir = '/shared/envs/fastkar_kinf', build = 'cuda12',
	slurm = list(partition = 'gpu', gres = 'gpu:1', time = '2:00:00', account = 'mylab'))
```

`infer_karyotype(..., backend = 'slurm')` then runs as a job. See `?install_kinf` and
`?infer_karyotype` for all options. The Claude Code skill
[`fastkar-kinf-install`](.claude/skills/fastkar-kinf-install/SKILL.md) can do the setup for you.

## Main functions

| Function | Purpose |
|---|---|
| `sample.gwalks()` | draw random karyotypes from a genome graph |
| `forward_simulate()` | predict the Hi-C map of a karyotype |
| `compmaps()` | likelihood of a Hi-C map, or KL divergence between two |
| `longread_kl()` | KL divergence between two karyotypes with long reads |
| `estimate.alpha()` | depth and background fraction of a Hi-C library |
| `infer_karyotype()` | search for the karyotype that best fits a Hi-C map |
| `karyogram_gw()` | plot a karyotype as chromosomes |

## Tests

`R CMD INSTALL . && cd tests && R_PROFILE_USER=/dev/null Rscript testthat.R`. The tests of the Python
code take about 13 minutes and only run with `FASTKAR_TEST_KINF=true`.

## References

The contact model is calibrated on the GM12878 Hi-C map of
[Rao et al. (2014)](https://pubmed.ncbi.nlm.nih.gov/25497547/).
