# Build the supplement (Texts S1-S9) and the mathematical appendix.
#   make              both PDFs
#   make supplement   Supplemental-Materials.pdf only (about 70 s from the cached objects in tmp/)
#   make appendix     Mathematical-Appendix.pdf only
#   make figures      main-text Fig. 1 and Fig. 2, and Fig. S40 (figs/*.pdf, figs/*.png)
#   make packages     install the R packages (install_packages.R)
#   make data         download the large simulation tables from Zenodo (see README, "Large files")
# Needs R >= 4.5, pandoc >= 3.1 and xelatex on PATH. Run from the repository root.
RSCRIPT ?= Rscript
RENDER   = $(RSCRIPT) -e "rmarkdown::render('$<', output_format='pdf_document')"
CACHED   = functions-gendivmeta.R $(wildcard tmp/*.rda tmp/*.csv tmp/ablation/*.csv tmp/popgen_null/*.csv nullgeneticloss/tmp/*.csv)

all: supplement appendix

supplement: Supplemental-Materials.pdf
appendix:   Mathematical-Appendix.pdf

Supplemental-Materials.pdf: Supplemental-Materials.Rmd $(CACHED)
	$(RENDER)
Mathematical-Appendix.pdf: Mathematical-Appendix.Rmd FORCE
	$(RENDER)

# fig-main-figures.R: figs/fig1_main.*; fig-fig2-candidate-triage.R: figs/fig2_candidate_triage.* (main-text Fig. 2);
# fig-fig3-candidate-decline-sources.R: figs/fig3_candidate_decline_sources.* (Fig. S40, included by the supplement).
figures:
	$(RSCRIPT) fig-main-figures.R
	$(RSCRIPT) fig-fig2-candidate-triage.R
	$(RSCRIPT) fig-fig3-candidate-decline-sources.R

packages:
	$(RSCRIPT) install_packages.R
data:
	bash nullgeneticloss/scripts/download_sim_data.sh

# Removes knit byproducts only; the PDFs are kept (they are committed deliverables).
clean:
	rm -f *.log *.aux *.toc *.lof *.lot *.out *.knit.md *.tex
	rm -rf *_files

FORCE:
.PHONY: all supplement appendix figures packages data clean FORCE
