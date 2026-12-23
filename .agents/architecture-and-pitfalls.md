# Architecture & Verified Pitfalls

## Architecture & Module Boundaries

`EthnoBotaPhyWR` exposes one public function (`ethnobotafever_tree()`) and
lazy-loaded *Orchidaceae* datasets:

1. **Query, Coercion & ID Resolution** (`utils_coercion.R`,
   `cascade_query_wikidata.R`, `get_results_wd.R`):
   - QLever SPARQL queries retrieve family subtaxa, Open Tree of Life (OTT) IDs,
     Wikidata compounds (`compound_smiles_canonical`, `compound_inchikey`,
     `connectivity_layer`), ethnobotanical use claims, and LOTUS background
     frequencies.
   - `query_wikidata()` delegates transport, handle setup, URL stripping, and
     CSV/JSON execution to `sparql_*` helpers (`sparql_build_url()`,
     `sparql_make_handle()`, `sparql_strip_wd_dt()`, `sparql_execute_csv()`,
     `sparql_execute_json()`, `sparql_execute_with_fallback()`).
   - `taxon_name_to_qid()` escapes quotes/backslashes cleanly;
     `validate_taxon_qid()` enforces `^Q[1-9][0-9]*$`.
   - `parse_numeric_clean()` / `parse_integer_clean()` validate and coerce
     inputs without `suppressWarnings()`. `escape_html()` escapes HTML text for
     tooltips and search-bar titles; `restore_log_appender()` restores captured
     `logger` appenders cleanly.
2. **Chemical Taxonomy** (`get_npclassifier_taxonomy.R`):
   - Queries GNPS2 NPClassifier (`/classify`) using `curl::curl_escape()`,
     deduplicating unique non-blank SMILES before HTTP requests and preserving
     input order and length. Returns a list of 5-column `data.frame` rows
     (`query`, `pathway`, `superclass`, `class`, `glycoside`). The API result
     lists are unordered multi-label sets without scores:
     `npclassifier_lineage()` rebuilds lineages from `npclassifier_index`
     (`R/sysdata.rda`, built by `data-raw/npclassifier_index.R`) and reports
     each level only where all returned candidates agree (`NA` below). Never
     take the first element of each list, and never pick one of several classes.
     A deepest-level name missing from the ontology is an error for that SMILES.
3. **Tree Building & Caching** (`get_trees.R`, `get_trees_cache.R`):
   - `get_trees()` queries Open Tree of Life `induced_subtree` in batch
     (short-circuiting the phyto query when IDs match the full query), collapses
     unary nodes with `ape::collapse.singles()`, substitutes `exemplar_ott_id`
     for paraphyletic genera (lowest-OTT-ID species per genus), and matches tips
     by anchored `(?:^|[_ ])ott([0-9]+)$` suffix (disambiguated labels carry a
     space before `ott`). Taxa absent from the induced subtree are returned in
     `taxa_not_in_tree`, not grafted. A failed OTL query emits a structured
     warning and yields a star tree flagged `attr(, "otl_failed")`, which
     `get_trees_cached()` does not write to disk. With `family_ott_id`,
     `fetch_otl_taxonomy_ids()` fetches the family's OTT taxonomy
     (`taxonomy/subtree`): a taxon whose OTT ID is outside it (a homonym) is
     swapped for its exemplar species, and `drop_tips_outside_family()` drops
     tips still outside it and lineages hanging off a labeled node above the
     family that hold no labeled node of the family; such taxa go to
     `taxa_not_in_tree`.
   - `get_trees_cache_key()` computes `"tree-v3"` MD5 over sorted OTT IDs plus
     `df_counted` (`taxon_id_ott`, `taxon_name`, `compounds_count`,
     `ethnobotanical_count`, `exemplar_ott_id`) and `family_ott_id`,
     reading/writing `data/trees_<hash>.rda` atomically via temp file +
     `file.rename()`.
   - Changing `df_counted` counts (genus or species) changes the MD5 hash:
     regenerate `data/trees_*.rda`, `git rm` superseded `.rda`/`.Rd` files,
     update `R/data.R`, and run `roxygen2::roxygenise()`.
4. **Comparative Methods, Pipeline, Visualization & Exports**
   (`phylo_comparative.R`, `calculate_branches_values.R`,
   `cascade_prepare_hierarchy.R`, `cascade_prepare_plot.R`, `pipeline_inputs.R`,
   `pipeline_metrics.R`, `pipeline_exports.R`, `plot_trees.R`,
   `plot_trees_theme.R`, `plot_trees_data.R`, `plot_trees_export.R`):
   - `calculate_branches_values()` delegates to `phylo_comparative.R` for
     `phylo_asr` (`felsenstein_asr()`, two-pass Felsenstein pruning on Grafen
     branch lengths), tip-only `eb_rate` (`eb_beta_binomial_rate()`, shared with
     genus-level `ethnobotanical_rate_eb`; `species_count = 0` means no
     observation and yields the prior mean), clade totals
     (`clade_count`/`clade_species`), `hot_node_pval`/`hot_node_qval`
     (`compute_hot_nodes()`, clade hypergeometric BH FDR), and exact analytical
     Blomberg's `K` on the logit `eb_rate` of tips with known species
     (`compute_blombergs_k()` applies no transform, collapsing unary nodes
     before `ape::multi2di()`, precomputing postorder contrast specs via
     `prepare_binary_pic()`, and evaluating observed/permuted tip matrices via
     `eval_pic_mse_matrix()`).
   - `analyze_tree_traits()` (`calculate_branches_values.R`) computes enriched
     `tree_data` and `phylo_signal` before plotting; `plot_trees()` accepts the
     precomputed `analysis` bundle (or computes it when `NULL`). Hot clades are
     tested once on the full uncollapsed genus tree; `transfer_clade_tests()`
     copies each derived-tree clade's totals and p/q from the full-tree MRCA of
     its taxa. Species-level trees (`genus = FALSE`) get no `eb_rate`, hot
     nodes, or `K`: their tips are selected on having a record.
   - `ethnobotafever_tree()` orchestrates `fetch_pipeline_data()`,
     `compute_pipeline_tables()`, `analyze_and_plot_trees()`, and
     `export_pipeline_outputs()`. Family scaffold enrichment reporting lives in
     `summarize_family_enrichment()` (`pipeline_metrics.R`), genus-level
     count/Fisher 2x2 logging in `log_genus_summary_and_fisher()`
     (`pipeline_exports.R`), bar layer assembly in `add_tree_tip_layers()` /
     `add_bar_axis_layers()` (`plot_trees.R`), display count attachment in
     `attach_display_counts()` (`plot_trees_data.R`), and static/interactive
     exports plus 12 Newick/iTOL v6 files (`*_full_genera`, `*_phyto_genera`,
     `*_phyto_species`) in `plot_trees_export.R`.
   - `estimate_tree_layout()` computes tree depth via `compute_tree_span()`
     (`plot_trees_theme.R`, with hoisted `VISUAL_CHAR_WEIGHTS`), and
     `plot_trees()` computes compound-bar tick/grid/label coordinates via
     `compute_bar_axis_geometry()` (`plot_trees_data.R`).

## Ten Verified Pitfalls

1. **`tidytable::distinct()` uses `tidyselect`**: Never call helper transforms
   such as `blank_to_na(pathway)` inside `tidytable::distinct(...)`. Rename
   plain columns in `distinct()`, then transform inside
   `tidytable::mutate(...)`.
2. **`with_fruit_geom` in `R/plot_trees.R`**:
   `ggtreeExtra:::ggplot_add.fruit_plot` uses NSE and `do.call()` in
   `namespace:ggtreeExtra` without importing `geom_col` or
   `geom_col_interactive`. Keep `with_fruit_geom` and its comment intact when
   editing geom rings.
3. **`ape::reorder(tree, "postorder")` repeated parents**: Postorder edge
   matrices list each internal parent once per child edge. Always extract
   internal nodes via `unique(edges[, 1L], fromLast = TRUE)` so descendants
   strictly precede ancestors (both `calculate_branches_values.R` and
   `plot_trees.R`), and scale terminal tip variance in `felsenstein_asr()` by
   `b_ch / tip_w`.
4. **Exact Blomberg's `K` & RNG hygiene**: `compute_blombergs_k()` computes
   closed-form PIC + postorder GLS MSE0/MSE on finite (`!is.na`) tips only and
   restores `.Random.seed` with `on.exit()` around permutations. Never impute
   missing trait tips to zero.
5. **Species-level joins in `R/pipeline_metrics.R` /
   `R/ethnobotafever_tree.R`**: `taxa_known_sub` must keep per-species
   `species_count = 1L` and `ethnobotanical_count` in `{0L, 1L}` rather than
   inheriting parent-genus totals. `taxa_compounds_classes_sub` must join on
   `taxon = taxon.y` (all species QIDs) because `taxon` comes from
   ethnobotanical records and is `NA` for non-medicinal phytochemical species
   (57 of 142 *Orchidaceae* species).
6. **SMILES URL encoding**: Always use `curl::curl_escape()` in
   `get_npclassifier_taxonomy()`. `utils::URLencode(..., reserved = TRUE)`
   leaves `%10`/`%11` ring closures unescaped and corrupts formal charge `+`
   signs.
7. **Plain `data.frame` serialization**: Serialize `data/orchids_*.rda` strictly
   with `class(x) <- "data.frame"` (`compress = "xz"`). Saving
   `tidytable`/`data.table` classes breaks downstream plain-`data.frame`
   assumptions and r-universe exports.
8. **Protect TSVs and iTOL files from `trailing-whitespace`**: `prek.toml`
   excludes `(\.tsv$|^inst/extdata/)` from `trailing-whitespace` so empty
   trailing tab columns are never truncated (which previously broke
   `data.table::fread()` without `fill = TRUE`).
9. **`normalize_ott_ids()` numeric contract**: `normalize_ott_ids()` parses
   numeric/integer strings via `as.integer()` and intentionally warns
   (`NAs introduced by coercion`) on prefixed strings like `"ott12345"`. Do not
   alter without updating callers and `test-normalize-ott-ids.R`.
10. **`NA`-safe OTT matching & finite count masking**: Always pass
    `incomparables = NA_character_` to `match()` when matching OTT IDs or tip
    labels (`calculate_branches_values.R`, `get_trees.R`) so `NA` rows never
    cross-match `NA` tip slots; wrap `compounds_count` / `ethnobotanical_count`
    filters in `is.finite()` in `get_trees.R` so partial `NA` counts never
    create phantom `NA` rows in `taxa_not_in_tree`.

## Do Not Touch Without Verification

- `R/cascade_prepare_hierarchy.R` mass-conservation rollup logic
  (`test-cascade-hierarchy.R` pins exact counts across `"Other"` and multi-label
  compounds).
- `tests/testthat/test-package-invariants.R` source/installed invariants and
  `.lintr` linter suppressions owned by `air`/`jarl`.
- `inst/scripts/ethnobotafever_tree.R`: note it calls `library(EthnoBotaPhyWR)`,
  which loads the *installed* library; during development run
  `pkgload::load_all()` in an interactive session or `R CMD INSTALL` into a temp
  library first.

## Cheap Verification Loop

1. After R edits:
   `air format . && jarl check . && Rscript -e "testthat::test_local(filter = '<relevant>')"`
2. Before commit:
   `Rscript -e "stopifnot(length(lintr::lint_package()) == 0L, nrow(spelling::spell_check_package()) == 0L); testthat::test_local()"`
