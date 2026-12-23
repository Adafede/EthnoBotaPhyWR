# EthnoBotaPhyWR 0.0.0.9001

## Public API and datasets

- Exports `ethnobotafever_tree()` as the package's main pipeline entry point.
- Bundles curated *Orchidaceae* datasets (`orchids_compounds`,
  `orchids_compound_classes`, `orchids_ethnobotanical`) as plain `data.frame`
  objects alongside precomputed tree caches
  (`trees_bea1a08977d727d1179d37e3ed617dd4`,
  `trees_294e418b45a7abf61a381a7468424af8`) and iTOL v6 exports in
  `inst/extdata/itol/`.

## Fixes and improvements

- Trees hold only taxa placed within the family. The family's taxonomy is
  fetched from Open Tree of Life: a taxon whose Wikidata OTT ID names a taxon
  outside it (a homonym) is represented by its exemplar species or left out, and
  taxa that the synthetic tree attaches above the family are left out. Those
  with records are listed with the taxa not in the tree. The *Orchidaceae* genus
  tree goes from 847 to 686 tips and the tree caches are renamed.
- Tips that Open Tree of Life labels with a qualified name of the form "Genus
  (genus in kingdom ...)" were not matched to their taxon and stayed in the tree
  under that label, without data. Four *Orchidaceae* genera were affected.
- Blomberg's $K$ is computed on the logit empirical Bayes ethnobotanical rate of
  genera with known species instead of `log1p` of the number of used species,
  which carried the signal of genus size. For *Orchidaceae*, $K = 0.009$
  ($p = 0.005$) on the full genus tree, previously $K = 0.006$ ($p = 0.225$).
- Hot clades are tested once, on the full genus tree and against all known
  species of the family. Clades of the tree of genera with records and of the
  collapsed tree take the result of the full-tree clade they span instead of a
  test against their own tips. Species-level trees, which hold only species with
  a record, no longer show rates or hot clades. For *Orchidaceae*, 52 clades are
  enriched.
- Clade tooltips show the used and known species of the clade instead of a
  Brownian reconstruction of tip rates labeled as an empirical Bayes rate, and
  no longer print 0 or $q = 1$ for missing values.
- NPClassifier returns every class, superclass and pathway it retains for a
  structure, as unordered lists without scores. The first element of each list
  was kept, which could pair a pathway with a superclass of another pathway and
  presented one of several candidate classes as the classification. A compound
  now gets the lineage of the NPClassifier ontology on which the results agree:
  the full lineage when one class is returned, otherwise the superclass and
  pathway that the returned classes share, and `NA` where they differ.
  `orchids_compound_classes` is reclassified and holds one row per SMILES (1,454
  rows, previously 1,574); 94 compounds with several candidate classes have no
  class, 38 of them no superclass and 8 no pathway.
- Genus `compounds_count` includes compounds reported for subspecies and forms,
  as it did for varieties. No *Orchidaceae* count changes.
- `shannon_diversity` and `hill_q1` are `NA` for genera without a classified
  compound instead of 0, which is the Shannon entropy of a genus with a single
  superclass. For *Orchidaceae*, 1,204 genera change.
- `orchids_compounds` is rebuilt from the current classified table and holds one
  row per taxon and connectivity layer (2,826 rows); 229 taxon-compound pairs
  were repeated with a second NPClassifier class.
- The log line "... of which N are not on Wikidata" after merging local compound
  or ethnobotanical tables counted taxa with at least one local record missing
  from Wikidata, not taxa absent from Wikidata. The pipeline now logs the number
  of local taxa absent from Wikidata and, separately, the number of local
  records not on Wikidata and the taxa they come from.
- Empirical Bayes rates (`ethnobotanical_rate_eb`, tree `eb_rate`) treated taxa
  with `species_count = 0` as one observed species without use; they now receive
  the prior mean, and the hot-node species pool no longer adds a species per
  tip. For *Orchidaceae*, 455 genera change from 0.00916 to 0.0186.
- Genus `compounds_count` counts distinct InChIKey connectivity layers, as
  species-level counts already did, instead of distinct compound QIDs. For
  *Orchidaceae*, 6 genera change (*Dendrobium* 559 to 529); *Nervilia* (50 to
  46) no longer meets `n_compounds_count_min = 50` and its species leave the
  species-level outputs.
- The Beta-Binomial prior uses the Kleinman (1973) moment estimator, which
  removes binomial sampling noise from the variance of `k / n`.
- `compounds_residual` is fitted on genera with known species only; genera with
  `species_count = 0` get `NA`.
- Genus-level and species-level ethnobotanical counts join use records on the
  OTT ID alike.
- `taxa_not_in_tree` keeps the column name `ethnobotanical_count`.
- Wikidata queries are retried on HTTP 429, 5xx and timeouts only.
- `calculate_branches_values()` warns when several rows map to one tip.
- *Orchidaceae* tables, figures, iTOL files, log, and tree caches were
  regenerated from Wikidata (QLever), Open Tree of Life and NPClassifier.
- A failed Open Tree of Life request no longer writes its star-tree fallback to
  the tree cache.
- The family-vs-LOTUS connectivity enrichment counts carriers over all family
  taxa, matching the family total.
- Representative compounds per connectivity layer and exemplar species per genus
  no longer depend on SPARQL row order.
- NPClassifier and exemplar-lookup failures are reported as warnings.
- iTOL ethnobotany gradients are labeled `log10(1 + ethnobotanical species)`,
  matching their values.
- Replaced permutation-MSE Blomberg's $K$ heuristic and missing-tip zero
  imputation in internal `calculate_branches_values()` with exact analytical
  PIC/GLS Blomberg's $K$ restricted to finite tips, preserving `.Random.seed`
  across permutation tests.
- Fixed internal postorder node ordering (`unique(..., fromLast = TRUE)`) in
  `calculate_branches_values()` and `plot_trees()`, and scaled Felsenstein
  pruning tip variance consistently.
- Fixed species-level `ethnobotafever_tree()` outputs so
  `Orchidaceae_phyto_species_itol_species_richness.txt` uses per-species
  richness (`1`) rather than parent-genus totals, `ethnobotany` uses per-species
  counts (`{0, 1}`), and non-medicinal phytochemical species are retained in
  species-level compound exports.
- Restricted `hill_by_genus` diversity calculations in `ethnobotafever_tree()`
  to valid NPClassifier superclasses, excluding blank strings.
- Switched NPClassifier SMILES query encoding in internal
  `get_npclassifier_taxonomy()` to `curl::curl_escape()`, recovering
  classifications for SMILES containing `%10`/`%11` ring closures and formal
  charges; repaired the 19 affected rows in `data-raw/` TSVs and updated tree
  caches and iTOL outputs.
- Hardened input path validation, SPARQL literal escaping in internal
  `taxon_name_to_qid()`, strict QID regex validation, edge guards around `lm()`
  compound-richness residuals, HTML title escaping in `plot_trees()`, and
  guarded `log10()` of zero ethnobotanical counts.
- Added automated offline test suites, `.lintr` configuration, `jarl` and
  coverage CI workflows, and synced citation/package metadata.
- Decomposed `ethnobotafever_tree()`, `plot_trees()`,
  `collapse_unstudied_clades()`, and `query_wikidata()` into focused internal
  modules and helper functions across `pipeline_*`, `plot_trees_*`,
  `phylo_comparative`, `utils_coercion`, and SPARQL transport helpers.
- Hardened SPARQL JSON and Open Tree of Life JSON payload parsing against
  malformed payloads, non-list JSON bodies, and missing binding fields.
- Fixed `plot_trees()` so empty `df_classes` tables render cleanly without
  failing `ggtreeExtra::geom_fruit()`.
- Documented internal branch midpoint display rules, nested-clade
  Benjamini-Hochberg (PRDS) interpretation for `is_hot_node`, and species-level
  richness and count semantics.
- Optimized phylogenetic layout estimation via direct `ape` depth calculations,
  vectorized Blomberg's $K$ permutation contrasts in postorder, and reduced
  SPARQL JSON binding extraction to a single pass per column.
- Preserved caller `.Random.seed` across the entire `compute_blombergs_k()` call
  and fixed `get_trees_cache_key()` when optional `taxon_name` is omitted.
- Removed unreachable fallback branches in SPARQL format negotiation and bar
  axis geometry, and sped up Felsenstein pruning ancestral state reconstruction,
  clade hot-node enrichment, and postorder subtree indexing.
