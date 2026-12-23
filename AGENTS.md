# EthnoBotaPhyWR Agent Guidelines

Agent docs (`AGENTS.md`, `.agents/`) stay separate from human-facing files:
never mention them in `README.qmd`, `README.md`, `CONTRIBUTING.md`, `NEWS.md`,
`DESCRIPTION`, `inst/`, `man/`, `R/`, or `vignettes/`. Commit them alone, as
`chore(agents):`.

## Checks

Cheapest first while iterating; all of them before committing:

```bash
air format . --check
jarl check .
tombi lint .
panache format --check . && panache lint .
Rscript -e "testthat::test_local(filter = '<file>')"
Rscript -e "stopifnot(length(lintr::lint_package()) == 0L)"
Rscript -e "stopifnot(nrow(spelling::spell_check_package()) == 0L)"
Rscript -e "testthat::test_local()"
Rscript -e "roxygen2::roxygenise()"
```

Release check, in a `git archive` copy:

```bash
R CMD build --no-manual .
R CMD check --no-manual --as-cran EthnoBotaPhyWR_*.tar.gz
```

## Map

- `R/` --- one export, `ethnobotafever_tree()`, plus dataset docs (`data.R`);
  every other function is `@noRd`. `sysdata.rda` holds the NPClassifier
  ontology.
- `data/` --- `orchids_*.rda` datasets and `trees_<md5>.rda` Open Tree caches.
- `data-raw/` --- input TSVs, dataset build scripts, regenerated tables and log.
- `inst/extdata/itol/` --- bundled *Orchidaceae* Newick and iTOL v6 files.
- `inst/scripts/ethnobotafever_tree.R` --- regenerates every *Orchidaceae*
  output from the live services.
- `tests/testthat/` --- offline only; network calls are mocked.
- `vignettes/articles/` --- Quarto articles built by `altdoc`, not shipped.

## Invariants

1. No new `Imports`, no new exports, without explicit approval.
2. No `<<-`; keep state in `new.env(parent = emptyenv())`.
3. `.Rbuildignore` and `inst/WORDLIST` stay sorted (`LC_ALL=C sort -u`).
4. `data/orchids_*.rda` are plain `data.frame`s saved with `compress = "xz"`.
5. Tests stay offline and are never skipped or relaxed to get green; coverage
   stays at or above 99%.
6. Done means every check above passes after the last edit.

Read `.agents/architecture-and-pitfalls.md` before touching trees, statistics,
classification, or bundled data.
