# Panel changes for iSensors 1.4.0
#
# Run once, from the package root, on the 1.3.0 panel set (676 panels):
#   Rscript data-raw/panels_1.4.0.R <path to DigitalSensor-Toolbox/Hormosensor>
# The Hormosensor panels were read at DigitalSensor-Toolbox commit f816bd4.
#
# 1. Reg panels: the repressed ("down") panels are removed and the "up" suffix
#    is dropped from the induced ones, for auxin and cytokinin.
# 2. Cytokinin panels use the hormone code "ck" (was "cyt"). The four cytokinin
#    trans panels are replaced by the six Hormosensor cytokinin panels.
# 3. The Arabidopsis auxin trans panels take the names used for the other
#    species (PolarAuxinTransport -> PAT, Receptors -> receptors, ...).
# 4. 30 trans panels for six more hormones (ABA, BR, ET, GA, JA, SA) are added
#    from Hormosensor. Gene IDs that did not match the intended gene are
#    corrected (`gene_fixes`). Strigolactone panels are not added (unfinished).
# 5. All panels get one metadata layout, the one written by
#    iSensorsTransPanelCreate() and iSensorsCisTransPanelCreate().
#
# Writes inst/extdata/renamed_panels.csv (old name -> new name) and checks that
# every renamed or kept panel has the same genes as before.

args <- commandArgs(trailingOnly = TRUE)
hs_dir <- if (length(args)) args[1] else "../DigitalSensor-Toolbox/Hormosensor"
pdir <- "inst/extdata/geneSensors"
stopifnot(dir.exists(pdir), dir.exists(hs_dir))
files0 <- list.files(pdir, "[.]rda$")
if (length(files0) != 676 || !"ATH-aux-reg-DR5-TGTCNN-down.rda" %in% files0) {
  stop("Run this script on the 1.3.0 panel set (676 panels).")
}

ld <- function(f) { e <- new.env(); n <- load(f, envir = e); e[[n]] }
old <- setNames(lapply(file.path(pdir, files0), ld), sub("[.]rda$", "", files0))
genes_of <- function(p) sort(unique(as.character(p$genes)))

# ---- Canonical layout --------------------------------------------------------
trans_gm <- c("GeneID", "GeneName", "GeneFullName")
cis_gm   <- c("GeneID", "Chromosome", "SiteStart", "SiteEnd", "Strand", "Site",
              "ToTSS", "GeneName", "GeneFullName")
trans_pm <- c("Species", "PanelType", "PanelDescription", "DateCreated")
cis_pm   <- c("Species", "PromoterLength", "MotifModelName", "PanelType",
              "TranscriptomesExperimentInfo", "DateCreated")

fmt_date <- function(d) {
  if (is.numeric(d)) d <- as.Date(d, origin = "1970-01-01")
  as.character(as.Date(as.character(d)))
}

# Old layouts differ only in column names (same columns, same order), so the
# columns are renamed by position.
standardise <- function(p, name) {
  type <- strsplit(name, "-", fixed = TRUE)[[1]][3]
  gm <- as.data.frame(if (!is.null(p$genes_metadata)) p$genes_metadata else p$gene_metadata)
  pm <- as.data.frame(p$panel_metadata)
  names(gm) <- switch(as.character(ncol(gm)), "3" = trans_gm, "9" = cis_gm,
                      stop(name, ": unexpected gene metadata layout"))
  names(pm) <- switch(as.character(ncol(pm)), "4" = trans_pm, "6" = cis_pm,
                      stop(name, ": unexpected panel metadata layout"))
  pm$PanelType <- type
  pm$DateCreated <- fmt_date(pm$DateCreated)
  pm$Species[pm$Species == "Arabidopsis Thaliana"] <- "Arabidopsis thaliana"
  rownames(gm) <- NULL
  out <- list(genes = unique(as.character(p$genes)), genes_metadata = gm,
              panel_metadata = pm, name = name)
  class(out) <- "GenePanel"
  out
}

new <- list()
renames <- data.frame(old_name = character(), new_name = character(),
                      change = character(), note = character())
log_change <- function(old_name, new_name, change, note = "") {
  renames[nrow(renames) + 1, ] <<- list(old_name, new_name, change, note)
}

# ---- 1. Auxin reg panels -----------------------------------------------------
aux_reg_info <- paste("Induced in at least one of four RNA-seq datasets:",
                      "Chaiwanon and Wang 2015; Mozgová et al. 2017;",
                      "Simonini et al. 2017; Freire-Rios et al. 2020")
for (n in grep("^ATH-aux-reg-.*-up$", names(old), value = TRUE)) {
  nn <- sub("-up$", "", n)
  p <- standardise(old[[n]], nn)
  p$panel_metadata$TranscriptomesExperimentInfo <- aux_reg_info
  new[[nn]] <- p
  log_change(n, nn, "renamed")
}
for (n in grep("^ATH-aux-reg-.*-down$", names(old), value = TRUE)) {
  log_change(n, NA, "removed", "repressed reg panels were never evaluated")
}

# ---- 2. Cytokinin cis and reg panels: code ck ---------------------------------
for (n in grep("^ATH-cyt-cis-", names(old), value = TRUE)) {
  nn <- sub("^ATH-cyt-", "ATH-ck-", n)
  new[[nn]] <- standardise(old[[n]], nn)
  log_change(n, nn, "renamed")
}
for (n in grep("^ATH-cyt-reg-.*up$", names(old), value = TRUE)) {
  nn <- sub("up$", "", sub("^ATH-cyt-", "ATH-ck-", n))
  new[[nn]] <- standardise(old[[n]], nn)
  log_change(n, nn, "renamed")
}
for (n in grep("^ATH-cyt-reg-.*down$", names(old), value = TRUE)) {
  log_change(n, NA, "removed", "repressed reg panels were never evaluated")
}

# ---- 3. Arabidopsis auxin trans panels ---------------------------------------
aux_trans <- c(  # new name = description
  "ATH-aux-trans-ARF" = "All 23 AUXIN RESPONSE FACTOR genes of Arabidopsis.",
  "ATH-aux-trans-A-ARF" = "Activator (class A) ARFs: ARF5, ARF6, ARF7, ARF8 and ARF19.",
  "ATH-aux-trans-IAA" = "Aux/IAA genes: auxin co-receptors that repress ARF activity.",
  "ATH-aux-trans-PAT" = "Polar auxin transport: PIN and AUX/LAX genes.",
  "ATH-aux-trans-transport" = "Auxin transport: PIN, AUX/LAX, ABCB and PILS genes.",
  "ATH-aux-trans-receptors" = "Auxin perception: TIR1/AFB, TMK and ABP/ABL genes.",
  "ATH-aux-trans-synthesis" = "Auxin biosynthesis: TAA/TAR and YUCCA genes.",
  "ATH-aux-trans-ConjugationDeconjugation" =
    "Auxin conjugation and deconjugation: GH3, DAO, NIT, IBR and other enzymes."
)
aux_trans_old <- c(
  "ATH-aux-trans-PAT" = "ATH-aux-trans-PolarAuxinTransport",
  "ATH-aux-trans-transport" = "ATH-aux-trans-Transport",
  "ATH-aux-trans-receptors" = "ATH-aux-trans-Receptors",
  "ATH-aux-trans-synthesis" = "ATH-aux-trans-Synthesis"
)
for (nn in names(aux_trans)) {
  n <- if (nn %in% names(aux_trans_old)) aux_trans_old[[nn]] else nn
  p <- standardise(old[[n]], nn)
  p$panel_metadata$PanelDescription <- aux_trans[[nn]]
  new[[nn]] <- p
  if (n != nn) log_change(n, nn, "renamed")
}

# ---- 4. Panels from Hormosensor ----------------------------------------------
# Gene symbols and full names from the shipped Arabidopsis panels
lk <- do.call(rbind, lapply(old[grepl("^ATH-", names(old))], function(p) {
  gm <- if (!is.null(p$genes_metadata)) p$genes_metadata else p$gene_metadata
  data.frame(id = gm[[1]], sym = gm[[ncol(gm) - 1]], full = gm[[ncol(gm)]])
}))
lk <- lk[order(lk$sym == "none"), ]
lk <- lk[!duplicated(lk$id), ]
lk <- rbind(lk, data.frame(id = "AT1G12010", sym = "ACO3", full = "ACC oxidase 3"))

# Gene IDs that did not match the gene named in the Hormosensor build scripts
gene_fixes <- list(
  "ATH-aba-trans-Response" = list(
    remove = c("AT2G46830", "AT1G25490", "AT2G04050"),
    add    = c("AT4G34000", "AT3G19290", "AT2G40220"),
    note   = "ABF3, ABF4 and ABI4 had been entered as CCA1, RCN1 and AT2G04050"),
  "ATH-aba-trans-Signaling" = list(
    remove = c("AT4G33000", "AT1G06975", "AT5G60460", "AT1G67920", "AT1G17550"),
    add    = c("AT5G08590", "AT1G10940", "AT5G63650", "AT1G60940", "AT2G29380"),
    note   = paste("SnRK2.1, 2.4, 2.5, 2.10 and HAI3 had been entered as other genes",
                   "(CBL10, AT1G06975, AT5G60460, AT1G67920, HAB2)")),
  "ATH-aba-trans-Transport" = list(
    remove = c("AT2G04040", "AT5G18670"),
    add    = c("AT1G69850", "AT1G71960"),
    note   = paste("AIT1/NRT1.2 (one gene, AT1G69850) had been entered as AT2G04040",
                   "and BMY3; the exporter ABCG25 added to keep 3 genes")),
  "ATH-et-trans-Biosynthesis" = list(
    remove = "AT2G05710", add = "AT1G12010",
    note   = "ACO3 had been entered as aconitase 3 (AT2G05710)"),
  "ATH-sa-trans-Signaling" = list(
    remove = "AT4G26120", add = "AT1G64280",
    note   = "NPR1 had been entered as NPR2 (AT4G26120)"),
  "ATH-ck-trans-A-ARR" = list(
    remove = "AT2G27070", add = character(),
    note   = "ARR13 is a type-B ARR"),
  "ATH-ck-trans-B-ARR" = list(
    remove = character(), add = "AT2G27070",
    note   = "ARR13 is a type-B ARR")
)

desc_fixes <- c(
  "ATH-aba-trans-Biosynthesis" = paste(
    "ABA biosynthesis genes: ABA1 (zeaxanthin epoxidase), ABA4, NCED3",
    "(9-cis-epoxycarotenoid dioxygenase, rate-limiting) and ABA2 (xanthoxin",
    "dehydrogenase). Score increases with ABA synthetic capacity."),
  "ATH-aba-trans-Metabolism" = paste(
    "ABA metabolism: biosynthesis (ABA1, ABA2, ABA4, NCED3) and catabolism",
    "(CYP707A1-4). Score reflects overall ABA turnover."),
  "ATH-aba-trans-Perception" = paste(
    "ABA receptors of the PYR/PYL/RCAR family: PYR1, PYL4, PYL5, PYL7, PYL8 and",
    "PYL9. They bind ABA and inhibit clade A PP2Cs. Score increases with ABA",
    "perception capacity."),
  "ATH-aba-trans-Response" = paste(
    "ABA-responsive transcription factors: the bZIPs ABF1-4 and ABI5, the",
    "AP2-domain factor ABI4 and the homeodomain factor HB6. Score reflects",
    "ABA-driven transcriptional output."),
  "ATH-aba-trans-Signaling" = paste(
    "ABA signal transduction: the SnRK2 kinases SnRK2.1-2.10 and the clade A PP2C",
    "phosphatases ABI1, ABI2, HAB1, HAI1-3, PP2CA and AHG1 (negative regulators).",
    "Score reflects ABA signaling activity."),
  "ATH-aba-trans-Transport" = paste(
    "ABA transporters: ABCG40 and AIT1/NRT1.2 (NPF4.6) import ABA, ABCG25 exports",
    "it. Score reflects ABA transport activity."),
  "ATH-ck-trans-A-ARR" = paste(
    "Type-A Arabidopsis response regulators ARR3-9 and ARR15-17: cytokinin-induced",
    "negative feedback regulators without a DNA-binding domain. Score reflects",
    "cytokinin-driven negative feedback."),
  "ATH-ck-trans-B-ARR" = paste(
    "Type-B Arabidopsis response regulators ARR1, ARR2, ARR10-14 and ARR18-21:",
    "transcriptional activators of cytokinin target genes with a GARP DNA-binding",
    "domain, activated by AHP-mediated phosphorylation. Score increases with",
    "cytokinin transcriptional output."),
  "ATH-et-trans-Biosynthesis" = paste(
    "Ethylene biosynthesis: ACC synthases (ACS1, 2, 4, 6, 7, 8 and 11) convert",
    "S-adenosylmethionine to ACC, and ACC oxidases (ACO1-5) oxidize ACC to",
    "ethylene. Score increases with ethylene synthetic capacity."),
  "ATH-et-trans-NegativeRegulation" = paste(
    "Negative regulators of ethylene biosynthesis and signaling: ETO1, EOL1 and",
    "EOL2 (target ACC synthases for degradation), RTE1, EBF1-2 (EIN3-binding F-box",
    "proteins), ETP1-2 (EIN2-targeting F-box proteins) and EER4-5, with the",
    "ethylene response DNA-binding factors EDF1, EDF3 and EDF4 and EBP (RAP2.3).",
    "Score reflects attenuation of ethylene responses."),
  "ATH-ga-trans-Catabolism" = paste(
    "Gibberellin inactivation by 2-beta-hydroxylation: GA2ox1-4 and GA2ox6-8",
    "(2-oxoglutarate-dependent dioxygenases). Score reflects GA catabolic activity."),
  "ATH-sa-trans-Biosynthesis" = paste(
    "Salicylic acid biosynthesis: isochorismate synthases ICS1 (SID2) and ICS2,",
    "PBS3 (GH3.12, conjugates isochorismate to glutamate) and phenylalanine",
    "ammonia-lyases PAL1-4. Score increases with SA synthetic capacity."),
  "ATH-sa-trans-Signaling" = paste(
    "Salicylic acid perception and signaling: the SA receptors NPR1, NPR3 and NPR4,",
    "and EDS1, EDS5 (SID1), PAD4 and SAG101. Score reflects SA perception and",
    "signal transduction.")
)

hs_files <- Sys.glob(file.path(hs_dir, "*Sensors", "iSensors", "ATH-*-trans-*.rda"))
hs_files <- hs_files[!grepl("SLSensors", hs_files)]
stopifnot(length(hs_files) == 36)
hs_fixed <- list()
for (f in hs_files) {
  nn <- sub("[.]rda$", "", basename(f))
  p <- ld(f)
  g <- unique(as.character(p$genes))
  if (nn %in% names(gene_fixes)) {
    fx <- gene_fixes[[nn]]
    stopifnot(all(fx$remove %in% g), !any(fx$add %in% g))
    g <- c(setdiff(g, fx$remove), fx$add)
    hs_fixed[[nn]] <- fx
  }
  i <- match(g, lk$id)
  p$genes <- g
  p$genes_metadata <- data.frame(GeneID = g,
                                 GeneName = ifelse(is.na(i), "none", lk$sym[i]),
                                 GeneFullName = ifelse(is.na(i), "none", lk$full[i]))
  p <- standardise(p, nn)
  if (nn %in% names(desc_fixes)) p$panel_metadata$PanelDescription <- desc_fixes[[nn]]
  new[[nn]] <- p
}

# The cytokinin trans panels of 1.3.0
log_change("ATH-cyt-trans-A-ARR", "ATH-ck-trans-A-ARR", "renamed")
log_change("ATH-cyt-trans-B-ARR", "ATH-ck-trans-B-ARR", "renamed")
log_change("ATH-cyt-trans-Synthesis", "ATH-ck-trans-Biosynthesis", "replaced",
           "the new panel adds CYP735A1 and CYP735A2")
log_change("ATH-cyt-trans-Receptors", "ATH-ck-trans-TwoComponent", "replaced",
           "the new panel leaves out AHK1, AHK5 and AHP6")

# ---- 5. All other panels: same name, standard layout ---------------------------
handled <- c(renames$old_name, names(aux_trans))
for (n in setdiff(names(old), handled)) new[[n]] <- standardise(old[[n]], n)

# ---- Checks --------------------------------------------------------------------
stopifnot(!anyDuplicated(names(new)))
for (i in which(renames$change == "renamed")) {
  o <- renames$old_name[i]; n <- renames$new_name[i]
  if (!identical(genes_of(old[[o]]), genes_of(new[[n]]))) stop("genes differ: ", o, " -> ", n)
}
for (n in intersect(names(old), names(new))) {
  if (!identical(genes_of(old[[n]]), genes_of(new[[n]]))) stop("genes differ: ", n)
}
stopifnot(!any(grepl("-reg-.*(up|down)$", names(new))),
          !any(grepl("^ATH-cyt-", names(new))),
          length(new$`ATH-aux-reg-DR5-TGTCNN`$genes) == 56,
          length(new$`ATH-aux-reg-DR5-ARF5-1`$genes) == 127,
          length(new$`ATH-aux-reg-IR8-ARF1`$genes) == 10,
          all(lengths(lapply(new, `[[`, "genes")) >= 3))

# ---- Write ---------------------------------------------------------------------
# Remove the old files first: on a case-insensitive file system a case-only
# rename (Receptors -> receptors) would otherwise keep the old spelling.
unlink(file.path(pdir, files0))
for (p in new) {
  e <- new.env()
  assign(p$name, p, envir = e)
  save(list = p$name, envir = e, file = file.path(pdir, paste0(p$name, ".rda")))
}
renames$note[renames$note == ""] <- NA
write.csv(renames, "inst/extdata/renamed_panels.csv", row.names = FALSE, na = "")

cat(length(new), "panels written;", sum(renames$change == "renamed"), "renamed,",
    sum(renames$change == "replaced"), "replaced,", sum(renames$change == "removed"),
    "removed\n")
cat("Gene fixes in Hormosensor panels:\n")
for (n in names(hs_fixed)) cat(" ", n, ":", hs_fixed[[n]]$note, "\n")
print(table(sapply(strsplit(names(new), "-"), `[`, 2)))
