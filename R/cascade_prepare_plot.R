## Vendored from cascade (https://github.com/adafede/cascade)
## Maintainer: Adriano Rutz <adafede@gmail.com>
##
## This function was adapted from cascade's hierarchy plotting utilities to
## avoid pulling in the full cascade dependency tree.

microshades <- list(
  c("#4E7705", "#6D9F06", "#97CE2F", "#BDEC6F", "#DDFFA0"),
  c("#9D654C", "#C17754", "#F09163", "#FCB076", "#FFD5AF"),
  c("#098BD9", "#56B4E9", "#7DCCFF", "#BCE1FF", "#E7F4FF"),
  c("#148F77", "#009E73", "#43BA8F", "#48C9B0", "#A3E4D7"),
  c("#7D3560", "#A1527F", "#CC79A7", "#E794C1", "#EFB6D6"),
  c("#6a51a3", "#807dba", "#9e9ac8", "#bcbddc", "#dadaeb"),
  c("#ff7f00", "#fe9929", "#fdae6b", "#fec44f", "#feeda0"),
  c("#4292c6", "#6baed6", "#9ecae1", "#c6dbef", "#eff3ff"),
  c("#238b45", "#41ab5d", "#74c476", "#a1d99b", "#c7e9c0"),
  c("#7D3200", "#9E5C00", "#B78560", "#CAA995", "#D8C7BE")
)
microshades_grey <- list(
  c("#616161", "#8B8B8B", "#B7B7B7", "#D6D6D6", "#F5F5F5")
)

#' @title Prepare plot
#'
#' @description
#' Prepares hierarchical compound classification data for plotting by assigning
#' group ranks, microshades palettes, and ordered factor levels.
#'
#' @param dataframe Data.frame. Output of `prepare_hierarchy()`.
#' @param organism Character. Column name identifying the organism or species.
#'
#' @return A `tidytable` prepared for plotting.
#'
#' @section EDAM:
#' - Topic: `http://edamontology.org/topic_2258` (Cheminformatics)
#' - Operation: `http://edamontology.org/operation_0337` (Visualisation)
#'
#' @noRd
prepare_plot <- function(dataframe, organism = "species") {
  fct_reorder2_base <- function(f, x, y, desc = TRUE) {
    f <- as.factor(f)
    if (nlevels(f) <= 1L) {
      return(f)
    }
    summary_vals <- tapply(seq_along(x), f, function(i) {
      xi <- x[i]
      yi <- y[i]
      keep <- !(is.na(xi) | is.na(yi))
      if (!any(keep)) {
        return(yi[NA_integer_])
      }
      yi[keep][[order(xi[keep], decreasing = TRUE)[[1L]]]]
    })
    factor(f, levels = levels(f)[order(summary_vals, decreasing = desc)])
  }

  df_ug <- dataframe |>
    tidytable::ungroup()
  lvl1_ids <- unique(df_ug$ids[is.na(df_ug$parents) | !nzchar(df_ug$parents)])
  lvl1_ids <- lvl1_ids[!is.na(lvl1_ids) & nzchar(lvl1_ids)]
  is_lvl2 <- if (length(lvl1_ids) > 0L) {
    !is.na(df_ug$parents) &
      nzchar(df_ug$parents) &
      df_ug$parents %in% lvl1_ids
  } else {
    !is.na(df_ug$parents) &
      nzchar(df_ug$parents) &
      !grepl(pattern = "-", x = df_ug$parents, fixed = TRUE)
  }

  presamples <- df_ug[is_lvl2, , drop = FALSE] |>
    tidytable::filter(!is.na(get(organism))) |>
    tidytable::mutate(species = get(organism)) |>
    tidytable::group_by(parents) |>
    tidytable::mutate(valuez = sum(values)) |>
    tidytable::ungroup() |>
    tidytable::arrange(
      tidytable::desc(valuez),
      parents,
      tidytable::desc(values),
      ids
    ) |>
    tidytable::mutate(
      group = factor(parents, levels = unique(parents)) |>
        as.integer()
    ) |>
    tidytable::group_by(group) |>
    tidytable::mutate(
      subgroup = factor(x = ids, levels = unique(ids)) |>
        as.integer() |>
        tidytable::dense_rank()
    ) |>
    tidytable::group_by(sample) |>
    tidytable::mutate(tot = sum(values)) |>
    tidytable::ungroup()

  tempval <- presamples |>
    tidytable::filter(parents == "Other") |>
    tidytable::distinct(group) |>
    tidytable::pull()

  samples <- if (length(tempval) != 0L) {
    presamples |>
      tidytable::mutate(
        group = {
          adj_group <- ifelse(group > tempval, group - 1, group)
          ifelse(group == tempval, 666, adj_group)
        }
      )
  } else {
    presamples
  }

  shade_mat <- do.call(rbind, microshades)
  grey_vec <- microshades_grey[[1L]]
  is_other <- samples$parents == "Other"
  s_idx <- ifelse(
    samples$subgroup >= 1L & samples$subgroup <= ncol(shade_mat),
    as.integer(samples$subgroup),
    NA_integer_
  )
  g_idx <- ifelse(
    samples$group >= 1L & samples$group <= nrow(shade_mat),
    as.integer(samples$group),
    NA_integer_
  )
  samples$color <- ifelse(
    is_other,
    grey_vec[s_idx],
    shade_mat[cbind(g_idx, s_idx)]
  )

  samples <- samples |>
    tidytable::mutate(relative = ifelse(tot > 0, values / tot, 0)) |>
    tidytable::ungroup() |>
    tidytable::arrange(subgroup) |>
    tidytable::arrange(group) |>
    tidytable::mutate(idz = paste(group, subgroup))

  uncolored <- samples |>
    tidytable::filter(is.na(color)) |>
    tidytable::group_by(group, subgroup) |>
    tidytable::mutate(subsub = tidytable::cur_group_id()) |>
    tidytable::mutate(color = paste0("#00", sprintf("%04d", subsub))) |>
    tidytable::select(-subsub) |>
    tidytable::ungroup()

  samples <- tidytable::bind_rows(
    samples |> tidytable::filter(!is.na(color)),
    uncolored
  )

  samples$ids <- fct_reorder2_base(
    f = samples$ids,
    x = samples$group,
    y = samples$idz,
    desc = FALSE
  )

  samples$color <- fct_reorder2_base(
    f = samples$color,
    x = samples$group,
    y = samples$idz,
    desc = FALSE
  )

  samples$sample <- fct_reorder2_base(
    f = samples$sample,
    x = samples$valuez,
    y = samples$sample,
    desc = TRUE
  )

  samples
}
