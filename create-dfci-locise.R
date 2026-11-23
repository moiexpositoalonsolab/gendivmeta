## create-dfci-locise.R  (side task E0, 2026-10-25)
## Builds tmp/dfpici_locise.csv and tmp/dfmci_locise.csv: identical to tmp/dfpici.csv / tmp/dfmci.csv
## (same rows, same order, same non-SE columns) but with every SE-derived column recomputed by
## compute_diversity_change_locise() (loci-based SE; see functions-gendivmeta-locise.R).
## Also writes tmp/dp_locise.csv (all data, as dp in the Rmd / model-mcmc-logt.R).
suppressPackageStartupMessages(library(dplyr))
source("functions-gendivmeta.R"); source("functions-gendivmeta-locise.R")
d <- read.csv("Supporting Data 3 (systematic review dataset)- Final Dataset.csv") %>%
  dplyr::mutate(Common.Name = ifelse(Common.Name == "maize", "Maize", Common.Name))
for (c in c("Early.Sample.N","Recent.Sample.N","Gen.interval","Interval","N.Loci")) d[[c]] <- as.numeric(d[[c]])
d$observation <- 1:nrow(d)
filt <- function(x) x %>% dplyr::filter(Statistical.Method == 2) %>% dplyr::filter(is.na(Domestic.Pest.Pathogen.Status)) %>%
  dplyr::filter(Genome == "Nuclear") %>% dplyr::filter(is.na(Extreme.Value))
dfm  <- d %>% dplyr::filter(Diversity.Type == "AR" | Diversity.Type == "A") %>% filt()
dfpi <- rbind(d %>% dplyr::filter(Diversity.Type == "pi") %>% filt(),
              d %>% dplyr::filter(Diversity.Type == "He") %>% dplyr::filter(Error.Type %in% c("SD","SE")) %>% filt())
swap <- function(old_file, sub, out_file) {
  old <- read.csv(old_file, check.names = FALSE)
  stopifnot(nrow(old) == nrow(sub), all(old$observation == sub$observation))
  new <- compute_diversity_change_locise(sub)
  stopifnot(max(abs(new$Percent.Change - old$Percent.Change), na.rm = TRUE) < 1e-8)
  for (cn in names(new)) old[[cn]] <- new[[cn]]
  old$Error.Type <- sub$Error.Type
  if ("X" %in% names(old)) old$X <- NULL; if ("" %in% names(old)) old[[""]] <- NULL
  write.csv(old, out_file, row.names = FALSE)
  o <- read.csv(old_file)
  cat(sprintf("%s: n=%d | median SE%% old %.2f -> new %.2f | finite SE old %d new %d | SE.source: %s | SE<5%%: old %d new %d\n",
      out_file, nrow(old), median(o$SE.Percent.Change, na.rm=TRUE), median(new$SE.Percent.Change, na.rm=TRUE),
      sum(is.finite(o$SE.Percent.Change)), sum(is.finite(new$SE.Percent.Change)),
      paste(names(table(new$SE.source, useNA="a")), table(new$SE.source, useNA="a"), collapse=" "),
      sum(o$SE.Percent.Change < 5, na.rm=TRUE), sum(new$SE.Percent.Change < 5, na.rm=TRUE)))
  # agreement R1 vs R2
  r2 <- se_from_error_type(sub$Early.Error, new$L.Early, sub$Error.Type)
  cat("   median ratio Early.SE (R1 ES-based) / (R2 Error.Type-based):", median(new$Early.SE / r2, na.rm = TRUE),
      " | share within 1%:", mean(abs(new$Early.SE / r2 - 1) < 0.01, na.rm = TRUE), "\n")
  print(table(sub$Error.Type, is.finite(new$SE.Percent.Change), dnn = c("Error.Type", "finite new SE")))
  print(table(sub$Error.Type, is.finite(o$SE.Percent.Change), dnn = c("Error.Type", "finite old SE")))
  invisible(old)
}
swap("tmp/dfpici.csv", dfpi, "tmp/dfpici_locise.csv")
swap("tmp/dfmci.csv",  dfm,  "tmp/dfmci_locise.csv")
dp <- compute_diversity_change_locise(d)
for (col in c("PaperID","Gen.interval","Z.Year.Midpoint","Year.Midpoint","HedgesG","HedgesG.err","Diversity.Type","Error.Type","observation")) dp[[col]] <- d[[col]]
write.csv(dp, "tmp/dp_locise.csv", row.names = FALSE)
cat("all data: finite SE old", sum(is.finite(compute_diversity_change(d)$SE.Percent.Change)), "new", sum(is.finite(dp$SE.Percent.Change)), "\n")
