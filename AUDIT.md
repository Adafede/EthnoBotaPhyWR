# Audit

Audit of scientific consistency and code quality at `f2303d5` (baseline), fixes in the commits listed below. Baseline: `air`, `jarl`, `lintr` (0), `spelling` (0) clean; 145 tests pass (3 encoding warnings from an ASCII session locale). Final: same checks clean, 170 tests pass, `R CMD check --no-manual --as-cran` on a `git archive` copy gives 1 NOTE (system clock could not be verified offline).

## Specification and glossary

Sources: `README.qmd`, `vignettes/articles/*.qmd`, roxygen docs, `.agents/architecture-and-pitfalls.md`. The package has no paper or formal method description; definitions below are taken from code and docs and used as the reference for this audit.

| Term | Meaning in this package |
|---|---|
| `taxon` | Wikidata QID of a taxon at any rank |
| `taxon_id_ott` | Open Tree Taxonomy ID, character, normalized by `normalize_ott_ids()` |
| connectivity layer | first InChIKey block (constitution; no stereo, isotope, or protonation layer) |
| `compounds_count` | distinct InChIKey connectivity layers; for genera, over the genus and its species and varieties (F16) |
| `species_count` | species with an OTT ID in Wikidata under the genus; 0 = none known |
| `ethnobotanical_count` | genus: species with a use record; species: 0/1 indicator |
| `ethnobotanical_rate_eb`, `eb_rate` | Beta-Binomial EB posterior mean of `ethnobotanical_count / species_count` (`eb_beta_binomial_rate()`) |
| `phylo_asr` | Brownian-motion ML ancestral state (two-pass pruning) on given or Grafen (`power = 1`) branch lengths |
| hot node | internal node with BH `q < 0.05` for the hypergeometric upper tail of use-bearing species (or tips) in its clade |
| `K` | Blomberg et al. (2003) K of `log1p(ethnobotanical_count)` on finite tips |
| `shannon_diversity`, `hill_q1` | H = -sum p ln p over NPClassifier superclass counts per genus; `hill_q1 = exp(H)` |
| `compounds_residual` | OLS residual of log10(compounds + 1) on log10(species + 1) across genera |

## Findings

Severity: CRITICAL = wrong results; MAJOR = wrong in edge cases or misleading; MINOR = naming/docs.

| ID | Sev. | Cat. | Location | Description | Evidence | Fix | Commit |
|---|---|---|---|---|---|---|---|
| F01 | CRITICAL | math | `R/ethnobotafever_tree.R` EB block; `R/calculate_branches_values.R`; `R/plot_trees.R` | `species_count` floored at 1, so taxa with no known species entered the Beta-Binomial as one observed species without use. Their posterior was half the prior mean, and the phantom trials entered the moment estimates. 455 of 1271 *Orchidaceae* genera affected. | `data-raw/orchids_table_counts.tsv`: every `species_count = 0` row had 0.00916 = m/2; test "Beta-Binomial EB gives the prior mean to taxa without known species" | Moments on `n > 0`; `n = 0` gets the prior mean; plotting keeps 0 | `0f42a98` |
| F02 | MAJOR | math | `calculate_branches_values()` hot nodes | Species pool added one phantom species per tip (`pmax(..., 1)`), inflating N and clade sizes. | test "zero-species tips are not counted ..." checks the clade p-value against `phyper(2, 4, 7, 5)` | Drop the floor | `0f42a98` |
| F03 | MAJOR | impl | same | Two copies of the EB estimator with different degenerate fallbacks (improper Beta(0, 2) prior in the pipeline). | code diff | Single `eb_beta_binomial_rate()` | `0f42a98` |
| F04 | MAJOR | impl | `R/get_trees.R` | A failed OTL request produced a star tree that `get_trees_cached()` wrote to disk; later runs reused it, so ASR, K, and hot nodes were computed on a tree without topology. | test "get_trees_cached does not persist star-tree fallbacks" | `attr(, "otl_failed")`; not cached | `f0c74eb` |
| F05 | MAJOR | math | `R/ethnobotafever_tree.R` enrichment | In the 2×2 table, `a` counted only taxa mapped to genus/species/variety, while N counted all family taxa, so carriers at other ranks were counted in `c`. | test compares against `stats::fisher.test(alternative = "greater")` | `connectivity_enrichment()` with `a` and N from the same taxa | `39dc926` |
| F06 | MAJOR | impl | `R/ethnobotafever_tree.R` | Representative compound per (taxon, connectivity) and exemplar species per genus were the first rows in SPARQL result order. | permutation-invariance test | Sort by InChIKey/QID and by numeric OTT ID | `01d2114` |
| F07 | MAJOR | impl | `R/get_npclassifier_taxonomy.R` | Failed requests silently became NA rows, then pathway "Other". | test expects warning "1 of 3 SMILES ... HTTP error 500" | Single warning with count and first error | `b80d41d` |
| F08 | MAJOR | impl/test | `R/ethnobotafever_tree.R`, pipeline test | Exemplar OTL check silently accepted all IDs on error. This hid that the "offline" pipeline test called api.opentreeoflife.org. | warning surfaced "Proxy CONNECT aborted" in the test run | Log warning; mock `fetch_otl_induced_subtree` in the test | `b80d41d` |
| F09 | MINOR | impl | `calculate_branches_values()` | `tryCatch` around `compute.brlen`, `reorder.phylo`, and K fell back to unit lengths / unordered edges / `K = NA` silently | code | Wrappers removed | `b80d41d` |
| F10 | MAJOR | semantic | iTOL export, README, vignette | `DATASET_GRADIENT` values are log10(1 + n), but the label and docs said log10(n) | `sprintf("%s\t%.4f", id, log10(1 + n))`; test checks the label and the value 0.3010 for n = 1 | Label and docs corrected in 6 bundled files; values unchanged | `8cfac61` |
| F11 | MINOR | semantic | `calculate_branches_values()` docs | Undocumented: K uses `log1p`, 199 permutations with seed 42; branch value = tip value or node/parent midpoint | — | Documented with DOI | `8cfac61` |
| F12 | MINOR | docs | `ethnobotafever_tree()`, `R/data.R`, `get_trees_cache_key()` | Figure paths documented as PDF (they are SVG plus `.pdf`/`.html`); `local_cache = NULL` behavior undocumented; `orchids_compounds$taxon` said "species" (also genera and varieties); cache-key doc titled "Get trees" | `grepl(" ", taxon_name)` false for 5 taxa | Docs corrected | `8cfac61` |
| F13 | MINOR | slop | `prepare_hierarchy()`, `get_trees()`, `query_wikidata()`, `.onAttach()` | Parameters with no effect (`type`, `detector`, `rescale`, `batch_delay`), legacy positional shims without callers, unbacked speed claims, startup banner | grep for callers | Removed | `e3e71d8` |
| F14 | MINOR | slop | see Slop removal | Narrating/changelog comments, chatty log lines, emoji prints, duplicate test | — | Removed | `70a906d` |
| F15 | MINOR | docs | `.agents/architecture-and-pitfalls.md` | Claimed unplaced taxa are grafted at their congeneric MRCA; no such code exists | `grep -rn graft R` empty | Corrected | `57440e4` |
| F16 | MAJOR | semantic | `R/ethnobotafever_tree.R` genus counts | Genus `compounds_count` counted distinct compound QIDs, while each taxon had already been collapsed to one compound per connectivity layer and species counts were per layer. Stereoisomers reported in different species of one genus were counted separately. This also fed the `n_compounds_count_min` filter and `compounds_residual`. | pipeline test: two stereoisomers (same layer) in two species of one genus must count 1; the old method reproduces the bundled counts for 1265/1271 genera, including all 6 affected genera exactly | Count connectivity layers at both levels | `2b80ab1` |
| F17 | MAJOR | math | `eb_beta_binomial_rate()` | The moment estimator treated var(k/n) as the Beta variance, so binomial noise inflated it and the prior concentration was underestimated | test checks the identity `Var(k/n) = m(1-m)(rho + (1-rho) mean(1/n))` | Kleinman (1973) estimator, doi:10.1080/01621459.1973.10481332; clamps documented | `9ed955a` |
| F18 | MAJOR | math | `compounds_residual()` | Genera with `species_count = 0` (unknown, true count ≥ 1) were fitted at x = 0 | test compares with `lm()` on known-species genera | Excluded from the fit; residual `NA` | `9ed955a` |
| F19 | MINOR | semantic | `get_trees()`, `plot_trees()` | `ethnobotanical_count` was renamed `ethnobotanical_species_count` in `taxa_not_in_tree` | test checks the column name | One name | `9ed955a` |
| F20 | MAJOR | impl | `ethnobotafever_tree()` | Genus use counts joined use records on (QID, OTT ID), species flags on OTT ID only, so a record with a mismatched QID counted at species but not genus level | pipeline test with a record under another QID | Join on OTT ID at both levels | `9ed955a` |
| F21 | MINOR | impl | `query_wikidata_with_retry()` | Retried any error containing "HTTP", including permanent 4xx | test counts calls for 400, 404, 429, 503, timeout | Retry 429, 5xx, timeouts only | `9ed955a` |
| F22 | MINOR | impl | `calculate_branches_values()` | Rows mapping to an already matched tip were dropped silently | `expect_warning` | Warning | `9ed955a` |

Verified without change: two-pass pruning ASR equals the closed-form Brownian-motion ML estimate (matches `ape::ace(method = "ML")` within its optimizer tolerance, ≤ 4.4e-5 on random trees; the root equals `ape::ace(method = "pic")` to 1e-15). Blomberg's K equals the GLS formula from `vcv.phylo` (existing test, 1e-10). The hot-node tail equals one-sided Fisher. Shannon and Hill values are hand-checked in the pipeline test. All cited DOIs resolve to the stated papers: 10.1111/j.0014-3820.2003.tb00285.x, 10.1073/pnas.1202242109, 10.7554/eLife.70780, 10.3897/BDJ.5.e12581, 10.1021/acs.jnatprod.1c00399. Dataset sizes in README (3055, 1574, 419) and "847 placed genera" in the vignette match the bundled data and cache.

## Behavior changes

| Output | Before | After | Cause |
|---|---|---|---|
| `orchids_table_counts.tsv` `ethnobotanical_rate_eb`, 455 genera with `species_count = 0` | 0.00916 | 0.0186 (prior mean) | F01 |
| same column, other 816 genera | — | changed by at most 1.4e-4 (prior mean 0.01832 → 0.01860) | F01 |
| tip/internal `eb_rate` on cached full genus tree (847 tips) | — | max internal change 0.0093 | F01 |
| hot nodes on cached phyto (144 tips) / full (847 tips) genus trees | 26 / 52 | 26 / 52 | F02 (no change) |
| Blomberg's K, phyto / full genus tree | 0.0307713 / 0.00594278 | unchanged | — |
| `ethnobotanical_rate_eb` when no genus has a use (m = 0) | Beta(0, 2) prior, rate 0 | Beta(1e-3, 2) prior | F03 |
| logged enriched connectivities | `a` from rank-mapped taxa | `a` from all family taxa; BH over all family layers | F05 (not recomputable offline) |
| representative SMILES per taxon/layer; exemplar OTT IDs | first in SPARQL order | smallest InChIKey; lowest OTT IDs | F06 (changes the tree cache key on the next live run) |
| iTOL gradient label | `Ethnobotanical species (log10)` | `log10(1 + ethnobotanical species)` | F10 |
| genus `compounds_count` | Dendrobium 559, Bulbophyllum 207, Pleione 56, Nervilia 50, Anoectochilus 26, Phalaenopsis 8 | 529, 206, 55, 46, 25, 6 | F16 |
| `compounds_residual` (refit) | — | 6 genera above change by 0.0007 to 0.108; the other genera by at most 0.0014 | F16 |
| species-level selection (`n_compounds_count_min = 50`) | 19 genera incl. *Nervilia* | 18 genera (confirmed by the live run) | F16 |
| genus tree cache | `trees_dec344ba7ea88a268b3feac0403844a3` | renamed offline, then replaced by the live run | F16 |

Before/after values come from `data-raw/orchids_table_counts.tsv` and from running the old (`HEAD~` of `0f42a98`) and new `calculate_branches_values()` on the genus cache `data/trees_dec344ba7ea88a268b3feac0403844a3.rda` (renamed by F16).

### Live regeneration (2026-11-27)

`inst/scripts/ethnobotafever_tree.R` was run at `9ed955a` against QLever, Open Tree of Life and NPClassifier. It regenerated `data-raw/*.tsv`, `data-raw/Orchidaceae_log.txt`, `data-raw/itol/`, `inst/extdata/itol/`, `man/figures/`, and both tree caches. The differences from the 2026-11-14 outputs combine the fixes above with 13 days of Wikidata edits and new exemplar choices (F06), so they cannot be attributed to individual fixes.

| Logged result | 2026-11-14 | 2026-11-27 |
|---|---|---|
| genera with OTT ID / with a use record | 1271 / 129 | 1271 / 137 |
| Fisher OR, uses vs compounds across genera | 55.30 (29.19–110.58), p = 2.62e-46 | 49.60 (26.31–99.16), p = 1.66e-44 |
| enriched widespread connectivities | 9 | 9 |
| species in selected genera / with a compound or use | 6415 / 371 | 6334 / 367 (*Nervilia* no longer selected) |
| Blomberg's K, full genus tree (846 contrasts) | 0.005, p = 0.480 | 0.005, p = 0.380 |
| Blomberg's K, phyto genus tree | 0.030, p = 0.295 (143 contrasts) | 0.026, p = 0.330 (151 contrasts) |
| hot nodes (q < 0.05) | 23 | 29 |
| genus / species tree cache | `trees_dec344…` / `trees_9f61da75…` | `trees_cbf1dc616d74ddce64fe477ad5643eb8` / `trees_ea286a4c532492ec3f77674a13985b38` |

The log shows no Open Tree of Life star-tree fallback and no NPClassifier failure. Three transient QLever errors were retried successfully (F21).

## Renames

| Old | New | Scope |
|---|---|---|
| closure `add_connectivity()` | internal `collapse_to_connectivity()` | `R/ethnobotafever_tree.R` |
| inline candidate selection | internal `exemplar_candidates()` | `R/ethnobotafever_tree.R` |
| inline enrichment block | internal `connectivity_enrichment()` | `R/ethnobotafever_tree.R` |
| inline EB blocks | internal `eb_beta_binomial_rate()` | `R/calculate_branches_values.R` |
| `quickfix` | `uncolored` | `prepare_plot()` |
| `prepare_hierarchy(dataframe, type, detector, rescale)` | `prepare_hierarchy(dataframe)` | internal; tests updated |

The public API (`ethnobotafever_tree()`, datasets) is unchanged.

## Open questions

- **OQ1 Compound identity differs by level.** Fixed as F16.
- **OQ2 EB estimator.** Fixed as F17.
- **OQ3 Zero-species genera in `compounds_residual`.** Fixed as F18.
- **OQ4 BH over nested clades.** Hot-node p-values are positively dependent (nested clades). BH validity relies on PRDS, which is plausible but unproven here.
- **OQ5 Branch value rule.** Tips take their own value and internal edges the midpoint of node and parent. This is a display choice; terminal edges are not smoothed like internal ones.
- **OQ6 `ethnobotanical_count` vs `ethnobotanical_species_count`.** Fixed as F19.
- **OQ7 Ethnobotanical join keys.** Fixed as F20.
- **OQ8 Retry predicate.** Fixed as F21.
- **OQ9 Duplicate tip matches.** Fixed as F22.
- **OQ10 NPClassifier multi-label results** are truncated to the first pathway, superclass, and class (now documented).
- **OQ11 Collapsed tips** in the rectangular overview enter ASR with terminal length `b / tip_weight`, i.e. as `tip_weight` independent zero observations.

## Residual risk

- **R1 Input datasets not rebuilt.** `data/orchids_compounds.rda` (3055 rows) was built by `data-raw/orchids_compounds.R` from an earlier export of `data-raw/orchids_table_unique_connectivity_classified.tsv`. The regenerated export has 2826 rows (one compound per taxon and connectivity layer after F06; 49 taxon-compound pairs differ). Rebuilding the input from it would drop stereoisomer rows from a curated input, so the datasets are unchanged; this is a maintainer decision.
- **R2 Snapshot reproducibility.** Outputs depend on the live state of Wikidata, the OTL synthetic tree, and NPClassifier at run time. Tree caches pin the topology only for identical inputs.
- `R/plot_trees.R` layout and ggplot constants were reviewed for data transforms only. Vendored `prepare_plot()` color fallbacks were not audited for visual correctness.
- CI workflows were read, not executed. `R CMD check` ran on macOS / R 4.6.2 only.
- The F05 and F06 effects on live *Orchidaceae* outputs are not quantified (no network).

## Slop removal

| Item | Proof of non-use / reason | Commit |
|---|---|---|
| `tests/testthat/test-cache-key.R` | same assertion (key invariant to OTT ID order) as `test-get-trees.R` first test | `70a906d` |
| `prepare_hierarchy()` `type`, `detector`, `rescale` | not read in the body (`type` only validated) | `e3e71d8` |
| `get_trees()` `batch_delay` | not read in the body; no caller passes it | `e3e71d8` |
| `query_wikidata()` legacy positional shims | all callers pass `endpoint`/`sparql_query` by name (`grep -rn "query_wikidata("`) | `e3e71d8` |
| `.onAttach()` welcome banner | startup noise | `e3e71d8` |
| `query_wikidata()` doc claims "3-5x less data", "zero R memory use", "multi-threaded" | no benchmark in repo | `e3e71d8` |
| ASCII banner comments in `R/cascade_query_wikidata.R` | section dividers | `e3e71d8` |
| log text "These should definitely be shared!" / "Good job!" | chatter | `70a906d` |
| comments restating code or refactor history (`O(G + S + V) rather than ...`, step comments in `R/ethnobotafever_tree.R`, `R/calculate_branches_values.R`, `R/get_trees.R`) | narration | `70a906d` |
| `cat("✓ ...")` blocks and step comments in `data-raw/orchids_*.R` | emoji / verbose success output | `70a906d` |
| vignette chunk comment on formerly sourcing cascade colors | changelog in docs | `70a906d` |
| vignette "At the moment ... Ideally, you should share these precious data." | hedging; rewritten | `70a906d` |

Banned-term sweep (`git grep -inE` over the list in the task) has remaining hits only in third-party titles (CITATION.cff, README references, codemeta "Comprehensive R Archive Network"), the AGPL text (LICENSE.md), `NEWS.md` ("Hardened", historical entry), the HTML `placeholder` attribute of the search box in `R/plot_trees.R`, the internal `build_placeholder_tree()` (star tree standing in for a missing OTL tree), and `grateful-refs.bib` (package titles).

## Coverage ledger

Every file tracked at baseline, plus deletions. "0" findings means reviewed with no defect found; notes give the review scope for generated or binary files.

| File | Reviewed | Findings | IDs / note |
|---|---|---|---|
| `.Rbuildignore` | y | 0 |  |
| `.agents/architecture-and-pitfalls.md` | y | 1 | F15 |
| `.air.toml` | y | 0 |  |
| `.github/.gitignore` | y | 0 |  |
| `.github/FUNDING.yml` | y | 0 |  |
| `.github/workflows/R-CMD-check.yaml` | y | 0 |  |
| `.github/workflows/altdoc.yaml` | y | 0 |  |
| `.github/workflows/archive-github-pages.yml` | y | 0 |  |
| `.github/workflows/external-use.yaml` | y | 0 |  |
| `.github/workflows/format-check.yaml` | y | 0 |  |
| `.github/workflows/r-license-report.yml` | y | 0 |  |
| `.github/workflows/test-coverage.yaml` | y | 0 |  |
| `.github/workflows/update-citation-cff.yaml` | y | 0 |  |
| `.gitignore` | y | 0 |  |
| `.lintr` | y | 0 |  |
| `AGENTS.md` | y | 0 |  |
| `CITATION.cff` | y | 0 | generated metadata |
| `CONTRIBUTING.md` | y | 0 |  |
| `DESCRIPTION` | y | 0 |  |
| `LICENSE.md` | y | 0 | license text |
| `NAMESPACE` | y | 0 |  |
| `NEWS.md` | y | 0 |  |
| `R/EthnoBotaPhyWR-package.R` | y | 1 | F13 |
| `R/calculate_branches_values.R` | y | 3 | F01 F02 F03 F09 F11 |
| `R/cascade_colors.R` | y | 0 |  |
| `R/cascade_prepare_hierarchy.R` | y | 1 | F13 |
| `R/cascade_prepare_plot.R` | y | 1 | F14 |
| `R/cascade_query_wikidata.R` | y | 1 | F13 |
| `R/cascade_taxon_name_to_qid.R` | y | 0 |  |
| `R/data.R` | y | 1 | F12 |
| `R/ethnobotafever_tree.R` | y | 7 | F01 F03 F05 F06 F08 F12 F14 F16 |
| `R/get_npclassifier_taxonomy.R` | y | 1 | F07 |
| `R/get_results_wd.R` | y | 0 | OQ8 |
| `R/get_trees.R` | y | 3 | F04 F12 F13 |
| `R/globals.R` | y | 0 |  |
| `R/normalize_ott_ids.R` | y | 0 |  |
| `R/plot_trees.R` | y | 2 | F01 F10 |
| `README.md` | y | 1 | F10 (generated) |
| `README.qmd` | y | 1 | F10 |
| `altdoc/quarto_website.yml` | y | 0 |  |
| `codecov.yml` | y | 0 |  |
| `codemeta.json` | y | 0 | generated metadata |
| `data-raw/Orchidaceae_log.txt` | y | 1 | was stale vs code; regenerated 2026-11-27 |
| `data-raw/Species_medicinal_output_with_ott_id.tsv` | y | 0 |  |
| `data-raw/itol/Orchidaceae_full_genera_itol_compounds_multibar.txt` | y | 0 |  |
| `data-raw/itol/Orchidaceae_full_genera_itol_ethnobotany.txt` | y | 1 | F10 (label line) |
| `data-raw/itol/Orchidaceae_full_genera_itol_species_richness.txt` | y | 0 |  |
| `data-raw/itol/Orchidaceae_full_genera_tree.tre` | y | 0 |  |
| `data-raw/itol/Orchidaceae_phyto_genera_itol_compounds_multibar.txt` | y | 0 |  |
| `data-raw/itol/Orchidaceae_phyto_genera_itol_ethnobotany.txt` | y | 1 | F10 (label line) |
| `data-raw/itol/Orchidaceae_phyto_genera_itol_species_richness.txt` | y | 0 |  |
| `data-raw/itol/Orchidaceae_phyto_genera_tree.tre` | y | 0 |  |
| `data-raw/itol/Orchidaceae_phyto_species_itol_compounds_multibar.txt` | y | 0 |  |
| `data-raw/itol/Orchidaceae_phyto_species_itol_ethnobotany.txt` | y | 1 | F10 (label line) |
| `data-raw/itol/Orchidaceae_phyto_species_itol_species_richness.txt` | y | 0 |  |
| `data-raw/itol/Orchidaceae_phyto_species_tree.tre` | y | 0 |  |
| `data-raw/orchids_compound_classes.R` | y | 1 | F14 |
| `data-raw/orchids_compounds.R` | y | 1 | F14 |
| `data-raw/orchids_compounds_classes.tsv` | y | 0 |  |
| `data-raw/orchids_ethnobotanical.R` | y | 1 | F14 |
| `data-raw/orchids_table_counts.tsv` | y | 2 | F01 (EB column), F16 (`compounds_count`, `compounds_residual`) |
| `data-raw/orchids_table_counts_sub.tsv` | y | 1 | F16 (Nervilia rows removed) |
| `data-raw/orchids_table_unique_connectivity_classified.tsv` | y | 0 |  |
| `data/orchids_compound_classes.rda` | y | 0 | binary dataset; class/shape verified |
| `data/orchids_compounds.rda` | y | 0 | binary dataset; class/shape verified |
| `data/orchids_ethnobotanical.rda` | y | 0 | binary dataset; class/shape verified |
| `data/trees_9f61da756dff1e09426c110eefce3824.rda` | y | 1 | superseded by live regeneration: `data/trees_ea286a4c532492ec3f77674a13985b38.rda` |
| `data/trees_dec344ba7ea88a268b3feac0403844a3.rda` | y | 1 | F16; superseded by live regeneration: `data/trees_cbf1dc616d74ddce64fe477ad5643eb8.rda` |
| `grateful-refs.bib` | y | 0 | generated bibliography |
| `inst/CITATION` | y | 0 |  |
| `inst/WORDLIST` | y | 0 |  |
| `inst/extdata/itol/Orchidaceae_full_genera_itol_compounds_multibar.txt` | y | 0 |  |
| `inst/extdata/itol/Orchidaceae_full_genera_itol_ethnobotany.txt` | y | 1 | F10 (label line) |
| `inst/extdata/itol/Orchidaceae_full_genera_itol_species_richness.txt` | y | 0 |  |
| `inst/extdata/itol/Orchidaceae_full_genera_tree.tre` | y | 0 |  |
| `inst/extdata/itol/Orchidaceae_phyto_genera_itol_compounds_multibar.txt` | y | 0 |  |
| `inst/extdata/itol/Orchidaceae_phyto_genera_itol_ethnobotany.txt` | y | 1 | F10 (label line) |
| `inst/extdata/itol/Orchidaceae_phyto_genera_itol_species_richness.txt` | y | 0 |  |
| `inst/extdata/itol/Orchidaceae_phyto_genera_tree.tre` | y | 0 |  |
| `inst/extdata/itol/Orchidaceae_phyto_species_itol_compounds_multibar.txt` | y | 0 |  |
| `inst/extdata/itol/Orchidaceae_phyto_species_itol_ethnobotany.txt` | y | 1 | F10 (label line) |
| `inst/extdata/itol/Orchidaceae_phyto_species_itol_species_richness.txt` | y | 0 |  |
| `inst/extdata/itol/Orchidaceae_phyto_species_tree.tre` | y | 0 |  |
| `inst/scripts/ethnobotafever_tree.R` | y | 0 |  |
| `man/EthnoBotaPhyWR-package.Rd` | y | 0 | roxygen output; regenerated |
| `man/calculate_branches_values.Rd` | y | 0 | roxygen output; regenerated |
| `man/ethnobotafever_tree.Rd` | y | 0 | roxygen output; regenerated |
| `man/export_itol_files.Rd` | y | 0 | roxygen output; regenerated |
| `man/export_tree_bundle.Rd` | y | 0 | roxygen output; regenerated |
| `man/figures/logo.svg` | y | 0 | logo |
| `man/figures/tree_orchids_full.html` | y | 0 | generated figures; regenerated 2026-11-27 |
| `man/figures/tree_orchids_full.pdf` | y | 0 | generated figures; regenerated 2026-11-27 |
| `man/figures/tree_orchids_full.svg` | y | 0 | generated figures; regenerated 2026-11-27 |
| `man/figures/tree_orchids_full_circular_si.html` | y | 0 | generated figures; regenerated 2026-11-27 |
| `man/figures/tree_orchids_full_circular_si.pdf` | y | 0 | generated figures; regenerated 2026-11-27 |
| `man/figures/tree_orchids_full_circular_si.svg` | y | 0 | generated figures; regenerated 2026-11-27 |
| `man/figures/tree_orchids_phyto.html` | y | 0 | generated figures; regenerated 2026-11-27 |
| `man/figures/tree_orchids_phyto.pdf` | y | 0 | generated figures; regenerated 2026-11-27 |
| `man/figures/tree_orchids_phyto.svg` | y | 0 | generated figures; regenerated 2026-11-27 |
| `man/figures/tree_orchids_phyto_sub.html` | y | 0 | generated figures; regenerated 2026-11-27 |
| `man/figures/tree_orchids_phyto_sub.pdf` | y | 0 | generated figures; regenerated 2026-11-27 |
| `man/figures/tree_orchids_phyto_sub.svg` | y | 0 | generated figures; regenerated 2026-11-27 |
| `man/get_compounds_wd.Rd` | y | 0 | roxygen output; regenerated |
| `man/get_lotus_wd.Rd` | y | 0 | roxygen output; regenerated |
| `man/get_npclassifier_taxonomy.Rd` | y | 0 | roxygen output; regenerated |
| `man/get_ott_ids_wd.Rd` | y | 0 | roxygen output; regenerated |
| `man/get_subtaxa_wd.Rd` | y | 0 | roxygen output; regenerated |
| `man/get_trees.Rd` | y | 0 | roxygen output; regenerated |
| `man/get_trees_cache_key.Rd` | y | 0 | roxygen output; regenerated |
| `man/get_trees_cached.Rd` | y | 0 | roxygen output; regenerated |
| `man/get_uses_wd.Rd` | y | 0 | roxygen output; regenerated |
| `man/normalize_ott_ids.Rd` | y | 0 | roxygen output; regenerated |
| `man/orchids_compound_classes.Rd` | y | 0 | roxygen output; regenerated |
| `man/orchids_compounds.Rd` | y | 0 | roxygen output; regenerated |
| `man/orchids_ethnobotanical.Rd` | y | 0 | roxygen output; regenerated |
| `man/plot_trees.Rd` | y | 0 | roxygen output; regenerated |
| `man/prepare_hierarchy.Rd` | y | 0 | roxygen output; regenerated |
| `man/prepare_plot.Rd` | y | 0 | roxygen output; regenerated |
| `man/query_wikidata.Rd` | y | 0 | roxygen output; regenerated |
| `man/query_wikidata_with_retry.Rd` | y | 0 | roxygen output; regenerated |
| `man/taxon_name_to_qid.Rd` | y | 0 | roxygen output; regenerated |
| `man/trees_9f61da756dff1e09426c110eefce3824.Rd` | y | 0 | replaced by `man/trees_ea286a4c532492ec3f77674a13985b38.Rd` |
| `man/trees_dec344ba7ea88a268b3feac0403844a3.Rd` | y | 1 | replaced by `man/trees_cbf1dc616d74ddce64fe477ad5643eb8.Rd` |
| `prek.toml` | y | 0 |  |
| `tests/spelling.R` | y | 0 |  |
| `tests/testthat.R` | y | 0 |  |
| `tests/testthat/helper-internal.R` | y | 0 |  |
| `tests/testthat/test-calculate-branches-values.R` | y | 0 |  |
| `tests/testthat/test-cascade-hierarchy.R` | y | 0 |  |
| `tests/testthat/test-ethnobotafever-pipeline.R` | y | 1 | F08 |
| `tests/testthat/test-ethnobotafever-tree-validation.R` | y | 0 |  |
| `tests/testthat/test-get-trees.R` | y | 0 |  |
| `tests/testthat/test-normalize-ott-ids.R` | y | 0 |  |
| `tests/testthat/test-package-invariants.R` | y | 0 |  |
| `tests/testthat/test-pipeline-helpers.R` | y | 0 |  |
| `tests/testthat/test-plot-trees-offline.R` | y | 0 |  |
| `tests/testthat/test-wikidata-and-npclassifier.R` | y | 0 |  |
| `vignettes/articles/ethnobota_fever_tree.qmd` | y | 2 | F10 F14 |
| `vignettes/articles/orchids.qmd` | y | 0 |  |
| `tests/testthat/test-cache-key.R` | y | 1 | F14 (deleted) |
