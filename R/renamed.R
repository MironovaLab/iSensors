#' Panels Renamed or Removed in iSensors 1.4.0
#'
#' iSensors 1.4.0 renamed several shipped panels and removed others. This table
#' lists each old name with what became of it, so that scripts written for
#' earlier versions can be updated.
#'
#' Old panel names still work in \code{InspectSensorPanel()} and in the
#' \code{srcPanels} of meta panels: a renamed panel is used under its new name
#' with a warning. A replaced or removed panel gives an error that names the
#' successor, because its genes are not the same. The old hormone code
#' \code{"cyt"} is read as \code{"ck"} with a warning.
#'
#' @return A data frame with one row per old panel and the columns
#'   \code{old_name}, \code{new_name}, \code{change} and \code{note}.
#'   \code{change} is \code{"renamed"} (same genes, new name),
#'   \code{"replaced"} (a successor panel with different genes, in
#'   \code{new_name}) or \code{"removed"} (no successor).
#'
#' @examples
#' renamed <- RenamedSensorPanels()
#' table(renamed$change)
#' renamed[renamed$change != "renamed", ]
#'
#' @export
RenamedSensorPanels <- function() {
  f <- system.file("extdata", "renamed_panels.csv", package = "iSensors")
  utils::read.csv(f, stringsAsFactors = FALSE, na.strings = "")
}

# Old hormone codes and their replacements
renamed_hormones <- c(cyt = "ck")

#' @keywords internal
resolve_hormone <- function(hormone) {
  if (is.null(hormone)) return(NULL)
  old <- hormone %in% names(renamed_hormones)
  for (h in unique(hormone[old])) {
    warning(sprintf('Hormone code "%s" was renamed "%s" in iSensors 1.4.0; using "%s".',
                    h, renamed_hormones[[h]], renamed_hormones[[h]]), call. = FALSE)
  }
  hormone[old] <- renamed_hormones[hormone[old]]
  unique(hormone)
}

#' @keywords internal
resolve_panel_names <- function(panels) {
  table <- RenamedSensorPanels()
  hit <- match(panels, table$old_name)
  for (k in which(!is.na(hit))) {
    row <- table[hit[k], ]
    if (row$change == "renamed") {
      warning(sprintf('Panel "%s" was renamed "%s" in iSensors 1.4.0 (same genes); using the new name.',
                      row$old_name, row$new_name), call. = FALSE)
      panels[k] <- row$new_name
    } else if (row$change == "replaced") {
      stop(sprintf('Panel "%s" was replaced by "%s" in iSensors 1.4.0; %s. Use the new name.',
                   row$old_name, row$new_name, row$note), call. = FALSE)
    } else {
      stop(sprintf('Panel "%s" was removed in iSensors 1.4.0: %s.',
                   row$old_name, row$note), call. = FALSE)
    }
  }
  panels
}
