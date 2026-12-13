# archive/

Scripts kept for provenance; none is used by the knit of the supplement or the appendix.

- `2025-individuals-SE/`: the first-submission versions of the model-ensemble, ablation and log-generation scripts. They computed the per-study error of the percentage change as SD/√individuals. The current pipeline (`*_locise.R` at the repository root) uses SD_across_loci/√L with L = Shaw's per-locus counts (`ES.Early.N`, `ES.Recent.N`); see README, "Error convention".
- `2025-first-version/`: `Response-Test-He-Pi.Rmd` and its PDF, the test of the averages with He and π kept apart that was added to the first version of the repository in August 2025. It reads the helper file and paths of that version (`Response-functions.R`), which were renamed since, so it does not knit as it stands; the first-version code is in the history up to commit b524043.
- `audit-2026-10/`: one-off checks written during the 2026-10-25 audit (SE-convention comparison, old-vs-new comparison, the drift-inversion patch, an independent re-derivation of the headline numbers from the raw CSV). Their findings are in the audit record of the manuscript folder.
