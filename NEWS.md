# EthnoBotaPhyWR 0.0.0.9001

## Public API and datasets

- Exports `ethnobotafever_tree()` as the package's main pipeline entry point.
- Bundles curated *Orchidaceae* datasets (`orchids_compounds`,
  `orchids_compound_classes`, `orchids_ethnobotanical`) as plain `data.frame`
  objects alongside precomputed tree caches
  (`trees_39cf1e4e3aac0dd89b86899eae0fce5d`,
  `trees_d357d1a212fc02381651ebba157c6823`) and iTOL v6 exports in
  `inst/extdata/itol/`.

## Trees

- Trees hold only taxa placed within the family. The family's taxonomy is
  fetched from Open Tree of Life: a taxon whose Wikidata OTT ID names a taxon
  outside it (a homonym) is represented by its exemplar species or left out, and
  taxa that the synthetic tree attaches above the family are left out. Those
  with records are listed with the taxa not in the tree. The *Orchidaceae* genus
  tree goes from 847 to 686 tips.
- Tips that Open Tree of Life labels with a qualified name of the form "Genus
  (genus in kingdom ...)" are matched to their taxon instead of staying in the
  tree under that label, without data. Four *Orchidaceae* genera were affected.
- Taxa not in a cached tree are listed with the counts of the current run.
- `taxa_missing_from_tree()` matches tips by `taxon_id_ott` as well as label,
  and `resolve_otl_subtree()` prefers a `taxon_name` matching the Open Tree of
  Life tip label when synonyms share an OTT ID.
- `aggregate_species_subset()` aggregates species-level compounds and uses by
  `taxon_id_ott` (one row per OTT species), and species-level compound
  classification joins on `taxon_id_ott` with deterministic ordering before
  collapsing duplicate connectivity layers so compounds attached to synonym
  Wikidata IDs are retained.
- `build_compound_classes()` preserves `connectivity_layer` and collapses
  duplicate stereoisomers sharing a connectivity layer per taxon.
- `classify_smiles_cached()` returns a typed empty 5-column `data.frame` when
  there are no classifications, and single-tip trees render without crashing
  `ladderize`.
- `clean_clade_node_label()` strips enclosing quotes, `[_ ]ott<ID>`,
  underscores, and parenthetical qualifiers before filtering higher-taxon
  labels.
- Circular tree plots match `ggtreeExtra::geom_fruit()` bar offsets
  (`0.026 * (max_r - min_r)`) and bar widths (`0.20 * max_r`), drawing dashed
  circular grid lines at the plotted tick radii.
- `inst/scripts/ethnobotafever_tree.R` passes the raw classification cache TSV
  to `path_classes`.
- A failed Open Tree of Life request no longer writes its star-tree fallback to
  the tree cache.
- Exemplar species per genus no longer depend on SPARQL row order.

## Statistics

- Blomberg's $K$ is the exact PIC/GLS statistic on tips with data, and its test
  leaves `.Random.seed` untouched. It is computed on the logit empirical Bayes
  ethnobotanical rate of genera with known species rather than on the number of
  used species, which carried the signal of genus size. As the rate still varies
  with species count, the null distribution draws uses from the prior given the
  species count of each genus instead of permuting genera. For *Orchidaceae*,
  $K = 0.008$ ($p = 0.001$) on the full genus tree. $K$ is no longer reported
  for the tree of genera with records, which are selected for their use.
- Hot clades are tested once, on the full genus tree and against all known
  species of the family. Clades of the tree of genera with records and of the
  collapsed tree take the result of the full-tree clade they span. Species-level
  trees, which hold only species with a record, show neither rates nor hot
  clades. For *Orchidaceae*, 52 clades are enriched.
- Clade tooltips show the used and known species of the clade, and no value
  where there is none.
- Empirical Bayes rates (`ethnobotanical_rate_eb`) use the Kleinman (1973)
  moment estimator, with the mean and the dispersion of the prior both weighted
  by species count, and taxa with `species_count = 0` receive the prior mean
  instead of counting as one species without use. For *Orchidaceae*, 455 genera
  change from 0.00916 to 0.0197, and genera with few species are shrunk more:
  *Ischnogyne*, whose only species is used, has a rate of 0.092. All genus trees
  show the rates of the table.
- `species_count` counts species by Open Tree ID, as `ethnobotanical_count`
  does, instead of by Wikidata ID. For *Orchidaceae*, 60 genera change.
- The association of uses and compounds across genera is also tested among
  genera of similar species count, as species-rich genera are more likely to
  have both. For *Orchidaceae*, the odds ratio is 16.1 instead of 27.6 across
  all genera with known species. Neither accounts for research effort.
- `shannon_diversity` and `hill_q1` are `NA` for genera without a classified
  compound instead of 0, which is the entropy of a genus with a single
  superclass. For *Orchidaceae*, 1,204 genera change.
- `compounds_residual` is fitted on genera with known species only; genera with
  `species_count = 0` get `NA`.
- The connectivity enrichment of the family against all other taxa in Wikidata,
  previously described as LOTUS, counts carriers over all family taxa, matching
  the family total.
- Ancestral states are reconstructed with descendants visited before their
  ancestors and tip variances scaled consistently.

## Compounds and classification

- NPClassifier returns every class, superclass and pathway it retains for a
  structure, as unordered lists without scores. A compound gets the lineage of
  the NPClassifier ontology on which these results agree: the full lineage when
  one class is returned, otherwise the superclass and pathway that the returned
  classes share, and `NA` where they differ. Previously the first element of
  each list was kept.
- SMILES with `%10`/`%11` ring closures or formal charges are classified
  correctly.
- Genus `compounds_count` counts distinct InChIKey connectivity layers, as
  species-level counts already did, over the genus and its species, varieties,
  subspecies and forms. For *Orchidaceae*, 6 genera change (*Dendrobium* 559 to
  529); *Nervilia* (50 to 46) no longer meets `n_compounds_count_min = 50` and
  its species leave the species-level outputs.
- Compounds of species without an Open Tree ID count towards their genus. For
  *Orchidaceae*, 4 genera change (*Eulophia* 6 to 20, *Vanda* 16 to 19,
  *Calanthe* 41 to 43, *Cryptochilus* 0 to 1).
- Representative compounds per connectivity layer no longer depend on SPARQL row
  order.

## Species-level outputs

- Species carry their own richness (1) and use (0 or 1) instead of the totals of
  their genus, and species with compounds but no reported use are kept in the
  compound exports.
- Genus-level and species-level ethnobotanical counts join use records on the
  OTT ID alike.

## Bundled data

- `orchids_compound_classes` is reclassified and holds one row per SMILES (1,468
  rows, previously 1,574), including the 14 SMILES from `orchids_compounds`
  classified via NPClassifier; compounds with disagreeing candidate classes have
  `NA` at the disagreeing ranks (364 rows with `NA` class, 286 with `NA`
  superclass and 135 with `NA` pathway).
- `orchids_compounds` holds one row per taxon and connectivity layer (2,826
  rows).
- `orchids_ethnobotanical` has corrected identifiers for six species (*Coelogyne
  cantonensis*, *Dendrobium transparens*, *Eulophia hians*, *Hetaeria obliqua*,
  *Luisia trichorrhiza* and *Ophrys holosericea*).
- *Orchidaceae* tables, figures, iTOL files, log, and tree caches are
  regenerated from Wikidata (QLever), Open Tree of Life and NPClassifier
  (`orchids_table_counts_sub.tsv` holds 368 unique species,
  `trees_d357d1a212fc02381651ebba157c6823` has 0 missing species, and
  `tree_orchids_full_circular_si` reflects the aligned bar geometry and dashed
  circular grid lines).

## Logging and robustness

- After merging local tables, the log reports the number of local taxa absent
  from Wikidata and, separately, the number of local records not on Wikidata.
- NPClassifier and exemplar-lookup failures are reported as warnings, as are
  several table rows mapping to one tree tip.
- Wikidata queries are retried on HTTP 429, 5xx and timeouts only.
- iTOL ethnobotany gradients are labeled `log10(1 + ethnobotanical species)`,
  matching their values.
- Trees render when no compound class is available.
