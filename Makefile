# Build the supplement (Texts S1-S8) and the mathematical appendix.
#   make              both PDFs
#   make supplement   Response-GlobalMetaAnalysisGenetics.pdf only (about 70 s from the cached objects in tmp/)
#   make appendix     Response-Mathematical-Appendix.pdf only
#   make packages     install the R packages (install_packages.R)
#   make data         download the large simulation tables from Zenodo (see README, "Large files")
# Needs R >= 4.5, pandoc >= 3.1 and xelatex on PATH. Run from the repository root.
RSCRIPT ?= Rscript
RENDER   = $(RSCRIPT) -e "rmarkdown::render('$<', output_format='pdf_document')"
CACHED   = Response-functions.R $(wildcard tmp/*.rda tmp/*.csv tmp/ablation/*.csv tmp/popgen_null/*.csv nullgeneticloss/tmp/*.csv)

all: supplement appendix

supplement: Response-GlobalMetaAnalysisGenetics.pdf
appendix:   Response-Mathematical-Appendix.pdf

Response-GlobalMetaAnalysisGenetics.pdf: Response-GlobalMetaAnalysisGenetics.Rmd $(CACHED)
	$(RENDER)
Response-Mathematical-Appendix.pdf: Response-Mathematical-Appendix.Rmd FORCE
	$(RENDER)

packages:
	$(RSCRIPT) install_packages.R
data:
	bash nullgeneticloss/scripts/download_sim_data.sh

# Removes knit byproducts only; the PDFs are kept (they are committed deliverables).
clean:
	rm -f *.log *.aux *.toc *.lof *.lot *.out *.knit.md *.tex
	rm -rf *_files

FORCE:
.PHONY: all supplement appendix packages data clean FORCE
