## 04c_power_loci_based.R
## Per-study detection floor, version 3: loci-based standard error only.
##
## SE of a study's mean diversity at each time point = SD across loci / sqrt(L),
## using Shaw et al.'s effect-size columns ES.Early.SD / ES.Recent.SD and the
## n they paired with them (ES.Early.N / ES.Recent.N; = N.Loci for 81% of rows,
## otherwise the number of datapoints the SD was computed over). The SD across
## loci is the coalescent (genealogical) + mutational variance of diversity among
## independent loci plus the within-locus sampling of individuals; for n beyond
## ~10-20 gene copies the first term dominates (Tajima 1983; Nei 1978), so this
## SE is set mainly by the number of loci. It is the error model behind Shaw et
## al.'s Hedges' g (unpaired across loci) and behind the errors the studies report.
##
## Replaces, for the per-study floor, the ad hoc 04 form SE = sqrt(D(1-D)/(N sqrt L)),
## whose main dependence is on individuals (N^-1/2 vs L^-1/4).
## Floor (80% power, alpha 0.05 two-sided): 2.8 * sqrt(SE_e^2 + SE_r^2) / D0 * 100.
## Lower bound kept alongside: paired, sampling-only SMM null (11_smm_perrow_null_tails.R,
## tmp/smm_perrow_null_quantiles.csv): floor = 2.8 * sd_null.
##
## Run from nullgeneticloss/:  Rscript R/04c_power_loci_based.R
## Outputs: tmp/power_by_metric_v3_loci.csv, tmp/power_by_metric_marker_v3_loci.csv,
##          tmp/per_row_power_v3_loci.csv

suppressPackageStartupMessages(library(dplyr))
NGL <- if (file.exists("R/04c_power_loci_based.R")) getwd() else file.path(here::here(), "nullgeneticloss")
DATA <- file.path(dirname(NGL), "Supporting Data 3 (systematic review dataset)- Final Dataset.csv")
stopifnot(file.exists(DATA))
Z80 <- 2.8

d <- read.csv(DATA, check.names = TRUE, stringsAsFactors = FALSE)
for (c in c("ES.Early.N", "ES.Recent.N", "ES.Early.SD", "ES.Recent.SD", "N.Loci",
            "Early.Diversity", "Early.Sample.N", "Recent.Sample.N"))
  d[[c]] <- suppressWarnings(as.numeric(d[[c]]))
d$RowID <- as.character(d$RowID)
d$D0 <- ifelse(!is.na(d$Early.Diversity) & d$Early.Diversity > 0, d$Early.Diversity, NA)

## metric groups; AR/A restricted to per-locus allele counts as in 04b
d$metric <- dplyr::case_when(
  d$Diversity.Type.Group == "Group2" ~ "He/pi",
  d$Diversity.Type.Group == "Group3" ~ "Ho",
  d$Diversity.Type.Group == "Group1" & d$Diversity.Type %in% c("A", "AR") &
    !is.na(d$D0) & d$D0 > 1 & d$D0 <= 50 ~ "AR/A",
  TRUE ~ NA_character_)

x <- d %>% filter(!is.na(metric), !is.na(D0), is.finite(ES.Early.SD), is.finite(ES.Recent.SD),
                  ES.Early.N > 0, ES.Recent.N > 0)
## primary: SD / sqrt(n the SD was computed over)
x$se_e <- x$ES.Early.SD / sqrt(x$ES.Early.N)
x$se_r <- x$ES.Recent.SD / sqrt(x$ES.Recent.N)
x$floor_loci <- Z80 * sqrt(x$se_e^2 + x$se_r^2) / x$D0 * 100
## sensitivity: L = N.Loci for both time points
L <- ifelse(is.na(x$N.Loci) | x$N.Loci <= 0, NA, x$N.Loci)
x$floor_loci_NLoci <- Z80 * sqrt(x$ES.Early.SD^2 + x$ES.Recent.SD^2) / sqrt(L) / x$D0 * 100
x$sd_is_across_loci <- !is.na(x$N.Loci) & x$ES.Early.N == x$N.Loci

## paired sampling-only SMM null (lower bound)
q <- read.csv(file.path(NGL, "tmp", "smm_perrow_null_quantiles.csv"), stringsAsFactors = FALSE)
q$RowID <- as.character(q$RowID)
x <- x %>% left_join(q %>% transmute(RowID, floor_smm_paired = Z80 * sd_null), by = "RowID")

summ <- function(g) g %>% summarise(
  N = n(), median_L = median(ES.Early.N), median_N_ind = median(Early.Sample.N, na.rm = TRUE),
  median_floor = median(floor_loci), p25_floor = quantile(floor_loci, .25), p75_floor = quantile(floor_loci, .75),
  pct_detect_6 = 100 * mean(floor_loci < 6), pct_detect_10 = 100 * mean(floor_loci < 10),
  median_floor_NLoci = median(floor_loci_NLoci, na.rm = TRUE),
  median_floor_strict_loci = median(floor_loci[sd_is_across_loci]), N_strict_loci = sum(sd_is_across_loci),
  N_smm = sum(!is.na(floor_smm_paired)),
  median_floor_smm_paired = median(floor_smm_paired, na.rm = TRUE),
  pct_detect_6_smm_paired = 100 * mean(floor_smm_paired < 6, na.rm = TRUE),
  pct_detect_10_smm_paired = 100 * mean(floor_smm_paired < 10, na.rm = TRUE),
  .groups = "drop")

by_metric <- summ(x %>% group_by(metric))
by_mm <- summ(x %>% group_by(metric, Marker.Type.Grouped)) %>% arrange(metric, desc(N))
ord <- c("He/pi", "Ho", "AR/A")
by_metric <- by_metric[match(ord, by_metric$metric), ]
print(as.data.frame(by_metric), digits = 3)
print(as.data.frame(by_mm), digits = 3)
write.csv(by_metric, file.path(NGL, "tmp", "power_by_metric_v3_loci.csv"), row.names = FALSE)
write.csv(by_mm, file.path(NGL, "tmp", "power_by_metric_marker_v3_loci.csv"), row.names = FALSE)
write.csv(x %>% select(RowID, metric, Diversity.Type, Marker.Type.Grouped, D0, Early.Sample.N, Recent.Sample.N,
                       N.Loci, ES.Early.N, ES.Recent.N, ES.Early.SD, ES.Recent.SD, se_e, se_r,
                       floor_loci, floor_loci_NLoci, sd_is_across_loci, floor_smm_paired),
          file.path(NGL, "tmp", "per_row_power_v3_loci.csv"), row.names = FALSE)
