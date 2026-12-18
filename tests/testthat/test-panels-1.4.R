# Panel set of iSensors 1.4.0

panel_files <- ListSensorPanels()$default
panel_names <- sub("\\.rda$", "", panel_files)
genes_of <- function(name) {
  suppressWarnings(InspectSensorPanel(paste0(name, ".rda"), verbose = FALSE))$genes
}

test_that("the package ships 682 panels for eight hormones", {
  expect_length(panel_files, 682)
  hormones <- unique(vapply(strsplit(panel_names, "-"), `[`, "", 2))
  expect_setequal(hormones, c("aba", "aux", "br", "ck", "et", "ga", "ja", "sa"))
})

test_that("reg panels are induced panels without an up/down suffix", {
  reg <- grep("-reg-", panel_names, value = TRUE)
  expect_length(reg, 26)                         # 16 auxin, 10 cytokinin
  expect_false(any(grepl("(up|down)$", reg)))
  expect_length(genes_of("ATH-aux-reg-DR5-TGTCNN"), 56)
  expect_length(genes_of("ATH-aux-reg-DR5-ARF5-1"), 127)
  expect_length(genes_of("ATH-aux-reg-IR8-ARF1"), 10)
})

test_that("Arabidopsis auxin trans panels are named like those of other species", {
  ath <- sub("^ATH-aux-trans-", "", grep("^ATH-aux-trans-", panel_names, value = TRUE))
  expect_setequal(ath, c("A-ARF", "ARF", "ConjugationDeconjugation", "IAA", "PAT",
                         "receptors", "synthesis", "transport"))
  expect_true("OSA-aux-trans-PAT" %in% panel_names)
})

test_that("all panels have the same structure and metadata layout", {
  for (f in panel_files) {
    p <- InspectSensorPanel(f, verbose = FALSE)
    type <- strsplit(p$name, "-")[[1]][3]
    expect_s3_class(p, "GenePanel")
    expect_named(p, c("genes", "genes_metadata", "panel_metadata", "name"))
    expect_identical(p$panel_metadata$PanelType, type, info = f)
    expect_true(all(c("GeneID", "GeneName", "GeneFullName") %in% names(p$genes_metadata)), info = f)
    expect_true(all(p$genes %in% p$genes_metadata$GeneID), info = f)
  }
})

test_that("ARR13 is in the type-B and not the type-A ARR panel", {
  expect_true("AT2G27070" %in% genes_of("ATH-ck-trans-B-ARR"))
  expect_false("AT2G27070" %in% genes_of("ATH-ck-trans-A-ARR"))
  expect_length(genes_of("ATH-ck-trans-A-ARR"), 10)
  expect_length(genes_of("ATH-ck-trans-B-ARR"), 11)
})

test_that("corrected gene IDs are in the other-hormone panels", {
  response <- genes_of("ATH-aba-trans-Response")
  expect_true(all(c("AT4G34000", "AT3G19290", "AT2G40220") %in% response))  # ABF3, ABF4, ABI4
  expect_false(any(c("AT2G46830", "AT1G25490") %in% response))              # CCA1, RCN1
  expect_true("AT1G69850" %in% genes_of("ATH-aba-trans-Transport"))         # AIT1/NRT1.2
  expect_true("AT1G12010" %in% genes_of("ATH-et-trans-Biosynthesis"))       # ACO3
  expect_true("AT1G64280" %in% genes_of("ATH-sa-trans-Signaling"))          # NPR1
})

test_that("the table of renamed panels matches the shipped panels", {
  tab <- RenamedSensorPanels()
  expect_named(tab, c("old_name", "new_name", "change", "note"))
  expect_true(all(tab$change %in% c("renamed", "replaced", "removed")))
  expect_false(any(tab$old_name %in% panel_names))
  expect_true(all(tab$new_name[tab$change != "removed"] %in% panel_names))
  expect_true(all(is.na(tab$new_name[tab$change == "removed"])))
})

test_that("old panel names give the renamed panel with a warning", {
  expect_warning(p <- InspectSensorPanel("ATH-aux-reg-DR5-TGTCNN-up.rda", verbose = FALSE),
                 "renamed \"ATH-aux-reg-DR5-TGTCNN\"")
  expect_identical(p$name, "ATH-aux-reg-DR5-TGTCNN")
  expect_warning(p <- InspectSensorPanel("ATH-aux-trans-PolarAuxinTransport.rda", verbose = FALSE),
                 "renamed")
  expect_identical(p$name, "ATH-aux-trans-PAT")
})

test_that("removed and replaced panels stop with a message", {
  expect_error(InspectSensorPanel("ATH-aux-reg-DR5-TGTCNN-down.rda", verbose = FALSE),
               "removed in iSensors 1.4.0")
  expect_error(InspectSensorPanel("ATH-cyt-trans-Synthesis.rda", verbose = FALSE),
               "replaced by \"ATH-ck-trans-Biosynthesis\"")
})

test_that("the old cytokinin code still selects the cytokinin panels", {
  expect_warning(ps <- LoadSensors(setName = "t", species = "ATH", hormone = "cyt", random = FALSE),
                 "\"cyt\" was renamed \"ck\"")
  expect_length(ps$panels, 26)
  expect_true(all(startsWith(names(ps$panels), "ATH-ck-")))
})

test_that("meta panels accept old source panel names", {
  expect_warning(
    ps <- LoadSensors(setName = "t", species = "ATH", hormone = "aux", random = FALSE,
                      metaPanels = list(m = list(srcPanels = c("ATH-aux-reg-DR5-TGTCNN-up",
                                                               "ATH-aux-trans-ARF"),
                                                 rule = mean))),
    "renamed")
  expect_identical(ps$additional$meta$m$srcPanels, c("ATH-aux-reg-DR5-TGTCNN", "ATH-aux-trans-ARF"))
})

test_that("an unknown hormone code lists the available ones", {
  expect_error(LoadSensors(setName = "t", hormone = "auxin"), "available: aba, aux, br, ck")
})
