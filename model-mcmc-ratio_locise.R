## model-mcmc-ratio_locise.R (E0, 2026-10-25): copy of model-mcmc-ratio.R on the loci-based SE inputs (SE.Log.Change recomputed), seed 20261024, _locise outputs.
library(dplyr)
library(purrr)
library(tidyr)
library(MCMCglmm)
source("functions-gendivmeta.R")

d<-read.csv("tmp/d.csv") 
dfpici<-read.csv("tmp/dfpici_locise.csv")
dfmci<-read.csv("tmp/dfmci_locise.csv")

set.seed(20261024)
iterations=10000

# Step 1: Define models
model_specs <- load_mcmc_model_designs()


#####*********************************************************************######
#####* ratio change pi ####

# Step 2: Fit models and store
model_list <- model_specs %>%
  mutate(model = pmap(list(fixed_effects, random_effects, prior), function(fe, re, pr) {
    metamcmc(dfpici,
             variable = "Log.Change",
             se = "SE.Log.Change",
             fixed_effects = fe,
             random_effects = re,
             prior = pr,
             nitt=iterations
    )
  }))


# Step 3 (replacing full summary parsing):
model_results <- model_list %>%
  dplyr::mutate(posterior = map(model, posteriormcmc)) %>%
  dplyr::mutate(
    DIC = map_dbl(posterior, ~.x$DIC),
    center = map_dbl(posterior, ~.x$center),
    se = map_dbl(posterior, ~.x$se),
    hpi_lower = map_dbl(posterior, ~.x$hpi_lower),
    hpi_upper = map_dbl(posterior, ~.x$hpi_upper),
    hpi_half_width = map_dbl(posterior, ~.x$hpi_half_width),
    significant = hpi_lower > 0 | hpi_upper < 0,
    summary_string = map_chr(posterior, ~.x$summary_string),
    # Convert fixed/random/prior to character strings
    fixed_str = map_chr(fixed_effects, ~ if (is.null(.x)) "none" else as.character(.x)),
    random_str = map_chr(random_effects, ~ if (is.null(.x)) "none" else paste(.x, collapse = " + ")),
    prior_str = map_chr(prior, function(p) {
      if (is.null(p)) return("none")
      components <- c()
      if (!is.null(p$R)) components <- c(components, paste0("R(nu=", p$R$nu, ")"))
      if (!is.null(p$G)) {
        g_terms <- paste0(names(p$G), "(nu=", sapply(p$G, `[[`, "nu"), ")")
        components <- c(components, g_terms)
      }
      paste(components, collapse = "; ")
    })
  ) %>%
  dplyr::select(
    label, fixed_str, random_str, prior_str,
    DIC, center, se, hpi_lower, hpi_upper, hpi_half_width,
    significant, summary_string
  )

# Step 4: View ranked modelsmodel_results %>%
model_results<-
  model_results %>%
  arrange(DIC)

write.csv(file = "tmp/metareg_model_results_logratio_locise.csv",model_results)
model_results_pi<-read.csv("tmp/metareg_model_results_logratio_locise.csv")

#####*********************************************************************######
#####* ratio change M ####

# Step 2: Fit models and store
model_list <- model_specs %>%
  mutate(model = pmap(list(fixed_effects, random_effects, prior), function(fe, re, pr) {
    metamcmc(dfmci,
             variable = "Log.Change",
             se = "SE.Log.Change",
             fixed_effects = fe,
             random_effects = re,
             prior = pr,
             nitt=iterations
    )
  }))


# Step 3 (replacing full summary parsing):
model_results <- model_list %>%
  dplyr::mutate(posterior = map(model, posteriormcmc)) %>%
  dplyr::mutate(
    DIC = map_dbl(posterior, ~.x$DIC),
    center = map_dbl(posterior, ~.x$center),
    se = map_dbl(posterior, ~.x$se),
    hpi_lower = map_dbl(posterior, ~.x$hpi_lower),
    hpi_upper = map_dbl(posterior, ~.x$hpi_upper),
    hpi_half_width = map_dbl(posterior, ~.x$hpi_half_width),
    significant = hpi_lower > 0 | hpi_upper < 0,
    summary_string = map_chr(posterior, ~.x$summary_string),
    # Convert fixed/random/prior to character strings
    fixed_str = map_chr(fixed_effects, ~ if (is.null(.x)) "none" else as.character(.x)),
    random_str = map_chr(random_effects, ~ if (is.null(.x)) "none" else paste(.x, collapse = " + ")),
    prior_str = map_chr(prior, function(p) {
      if (is.null(p)) return("none")
      components <- c()
      if (!is.null(p$R)) components <- c(components, paste0("R(nu=", p$R$nu, ")"))
      if (!is.null(p$G)) {
        g_terms <- paste0(names(p$G), "(nu=", sapply(p$G, `[[`, "nu"), ")")
        components <- c(components, g_terms)
      }
      paste(components, collapse = "; ")
    })
  ) %>%
  dplyr::select(
    label, fixed_str, random_str, prior_str,
    DIC, center, se, hpi_lower, hpi_upper, hpi_half_width,
    significant, summary_string
  )

# Step 4: View ranked modelsmodel_results %>%
model_results<-
  model_results %>%
  arrange(DIC)

write.csv(file = "tmp/metareg_model_results_logratio_m_locise.csv",model_results)
model_results_m<-read.csv("tmp/metareg_model_results_logratio_m_locise.csv")

#####*********************************************************************######
#####* Present results

model_results_pi<-read.csv("tmp/metareg_model_results_logratio_locise.csv")
model_results_m<-read.csv("tmp/metareg_model_results_logratio_m_locise.csv")
# knit the table pi
model_results_pi %>%
  dplyr::mutate(significant = ifelse(significant, "*", "ns")) %>%
  dplyr::mutate(summary_string = gsub(" (95% HPI)", "", summary_string, fixed = TRUE)) %>%
  dplyr::mutate(summary_string = paste(summary_string, significant)) %>%
  dplyr::mutate(DIC = round(10 * DIC) / 10) %>%
  arrange(label) %>% 
  arrange(center) %>% 
  mutate(Percent.Change=-100*(exp(-center)-1)) %>% 
  mutate(Percent.Change=paste0(format(Percent.Change,digits=2) ,"%"))%>% 
  dplyr::select(label, DIC, summary_string, fixed_str, random_str,Percent.Change) %>%  # View
  print

# knit the table
model_results_m %>%
  dplyr::mutate(significant = ifelse(significant, "*", "ns")) %>%
  dplyr::mutate(summary_string = gsub(" (95% HPI)", "", summary_string, fixed = TRUE)) %>%
  dplyr::mutate(summary_string = paste(summary_string, significant)) %>%
  dplyr::mutate(DIC = round(10 * DIC) / 10) %>%
  arrange(label) %>% 
  arrange(center) %>% 
  mutate(Percent.Change=-100*(exp(-center)-1)) %>% 
  mutate(Percent.Change=paste0(format(Percent.Change,digits=2) ,"%"))%>% 
  dplyr::select(label, DIC, summary_string, fixed_str, random_str,Percent.Change) %>%
  # View
  print

  
  
