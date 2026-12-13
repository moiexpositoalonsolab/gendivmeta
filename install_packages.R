## Install the R packages needed to knit the supplement, the appendix and Text S8,
## to draw the figures (fig-*.R) and to run nullgeneticloss/R/*.R, model-*.R and analysis-*.R.
## Versions below are those used for the reported results (R 4.5.2).
## Usage: Rscript install_packages.R
pkgs <- c(
  "here", "dplyr", "tidyr", "stringr", "data.table",
  "ggplot2", "ggrepel", "ggside", "cowplot", "scales", "RColorBrewer", "latex2exp",
  "showtext",              # Times New Roman via font_add(); needs the TTF on disk
  "knitr", "kableExtra", "rmarkdown", "tinytex",
  "MCMCglmm", "coda",
  "lme4", "purrr",         # model, test and null scripts (analysis-b4-tests.R, model-mcmc-*.R, nullgeneticloss/R/29)
  "patchwork", "png", "ragg"   # figure scripts (fig-main-figures.R, fig-fig2-*.R, fig-fig3-*.R)
)
tested <- c(here="1.0.2", dplyr="1.2.0", tidyr="1.3.2", stringr="1.6.0", data.table="1.18.2.1",
            ggplot2="4.0.2", ggrepel="0.9.6", ggside="0.4.1", cowplot="1.2.0", scales="1.4.0",
            RColorBrewer="1.1.3", latex2exp="0.9.6", showtext="0.9.7", knitr="1.51",
            kableExtra="1.4.0", rmarkdown="2.30", tinytex="0.58", MCMCglmm="2.36", coda="0.19.4.1",
            lme4="1.1.38", purrr="1.2.1", patchwork="1.3.2", png="0.1.8", ragg="1.5.1")
missing <- setdiff(pkgs, rownames(installed.packages()))
if (length(missing)) install.packages(missing, repos = "https://cloud.r-project.org")
## knitr is pinned: knitr 1.52 (CRAN, Oct 2026) breaks the LaTeX table captions and cross-references of the supplement
## (6 "Table S??" references, literal \label/\% in captions); 1.51 is the tested version.
if (packageVersion("knitr") != "1.51") { if (!requireNamespace("remotes", quietly = TRUE)) install.packages("remotes", repos = "https://cloud.r-project.org"); remotes::install_version("knitr", version = "1.51", repos = "https://cloud.r-project.org", upgrade = "never") }
cat(sprintf("%-14s %-10s %s\n", "package", "installed", "tested"))
for (p in pkgs) cat(sprintf("%-14s %-10s %s\n", p, as.character(packageVersion(p)), tested[[p]]))
## Optional, exact reproduction: renv::init(); renv::snapshot()  (commit renv.lock)
## LaTeX: install TinyTeX (tinytex::install_tinytex()) or MacTeX; xelatex is required.
