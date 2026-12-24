# Architecture & Pitfalls

## Flow

`ethnobotafever_tree()` runs four steps, all in `R/ethnobotafever_tree.R`:

1. `fetch_pipeline_data()` --- Wikidata via QLever (`get_results_wd.R`,
   `cascade_query_wikidata.R`), merged with local tables (`pipeline_inputs.R`).
2. `compute_pipeline_tables()` --- counts, diversity, enrichment
   (`pipeline_metrics.R`); NPClassifier (`get_npclassifier_taxonomy.R`).
3. `analyze_and_plot_trees()` --- Open Tree subtrees (`get_trees*.R`),
   statistics (`calculate_branches_values.R`, `phylo_comparative.R`), figures
   (`plot_trees*.R`).
4. `export_pipeline_outputs()` --- tables, figures, iTOL files
   (`pipeline_exports.R`, `plot_trees_export.R`).

## Semantics that must hold

- **Compound counts** are distinct InChIKey connectivity layers. Genus counts
  cover the genus, its species and its infraspecific taxa.
- **Species-level table** (`taxa_known_sub`): `species_count = 1L`,
  `ethnobotanical_count` in `{0L, 1L}`, never the parent genus totals. Compound
  joins use `taxon.y`, because `taxon` is `NA` for species without a use.
- **Classification**: the API returns unordered multi-label lists without
  scores. `npclassifier_lineage()` reports each level only where all returned
  candidates agree, `NA` below. Never take the first element of a list.
- **Trees**: tips are matched by the `ott<ID>` label suffix, which follows `_`
  or, in qualified labels, a space. With `family_ott_id`, a taxon outside the
  family's Open Tree taxonomy is swapped for its exemplar species, and
  `drop_tips_outside_family()` removes what is still outside or attached above
  the family. Missing taxa go to `taxa_not_in_tree`; nothing is grafted.
- **Statistics**: `eb_rate` is tip-only. Blomberg's `K` uses the logit `eb_rate`
  of tips with known species, on the full genus tree only; its null draws use
  from the Beta-Binomial prior given species counts, not by shuffling tips,
  because the rate varies with species count. `compute_blombergs_k()` applies no
  transform. All genus trees and the table share one `eb_prior`. Hot clades are
  tested once, on the full uncollapsed genus tree; `transfer_clade_tests()`
  copies results to the derived genus trees. Species-level trees get no rate, no
  `K`, no hot clades.
- **Tree cache**: the key hashes OTT IDs, `df_counted` counts and
  `family_ott_id`. A failed Open Tree call yields a star tree flagged
  `otl_failed`, which is never cached.

## Pitfalls

1. `tidytable::distinct()` is tidyselect: no function calls inside it.
2. Keep `with_fruit_geom` in `R/plot_trees_theme.R` and its comment:
   `ggtreeExtra` resolves geoms by name in its own namespace.
3. Postorder edge matrices repeat parents. Take internal nodes with
   `unique(edges[, 1L], fromLast = TRUE)`.
4. `compute_blombergs_k()` uses finite tips only and restores `.Random.seed`.
   Never impute missing tips.
5. Encode SMILES with `curl::curl_escape()`. `utils::URLencode()` breaks `%10`
   ring closures and `+` charges.
6. `match()` on OTT IDs or tip labels needs `incomparables = NA_character_`.
   Count filters in `get_trees.R` need `is.finite()`.
7. `normalize_ott_ids()` warns on prefixed strings such as `"ott123"` by design.
8. `prek.toml` exempts `.tsv` and `inst/extdata/` from `trailing-whitespace`:
   empty trailing columns must survive.
9. `R/cascade_prepare_hierarchy.R` conserves counts across `"Other"` and
   multi-label compounds; `test-cascade-hierarchy.R` pins the totals.
10. `roxygen2::roxygenise()` may rewrite `Config/roxygen2/version` in
    `DESCRIPTION`; restore it.

## Regenerating the *Orchidaceae* outputs

Needs `qlever.dev`, `api.opentreeoflife.org` and `npclassifier.gnps2.org`.

1. `R CMD INSTALL` into a temporary library and run
   `inst/scripts/ethnobotafever_tree.R` with `R_LIBS` set to it: the script
   loads the installed package. QLever allows 600 s of query time per hour and
   IP; on HTTP 429, wait and rerun.
2. Run `data-raw/orchids_compounds.R` (and the other `data-raw/orchids_*.R`
   after editing their TSVs).
3. New cache names: `git rm` the old `data/trees_*.rda` and `man/trees_*.Rd`,
   update the names and tip counts in `R/data.R`, `README.qmd`, `NEWS.md`,
   `altdoc/quarto_website.yml` and the tests, then `roxygenise()`.
4. `README.md` is rendered from `README.qmd` with Quarto.
