# iSensors 1.4.0

## New panels

* 30 *Arabidopsis* trans panels for six more hormones: abscisic acid (`aba`,
  7 panels), brassinosteroids (`br`, 7), ethylene (`et`, 4), gibberellins
  (`ga`, 4), jasmonate (`ja`, 4) and salicylic acid (`sa`, 4). They were tested
  less thoroughly than the auxin panels.
* Six cytokinin trans panels replace the four of earlier versions: `A-ARR`,
  `B-ARR`, `Biosynthesis`, `CRF`, `Homeostasis` and `TwoComponent`.
* While these panels were added, gene IDs that did not belong to the gene
  intended were corrected: in `ATH-aba-trans-Response` (ABF3, ABF4, ABI4),
  `ATH-aba-trans-Signaling` (SnRK2.1, 2.4, 2.5, 2.10 and HAI3),
  `ATH-aba-trans-Transport` (AIT1/NRT1.2; the exporter ABCG25 added),
  `ATH-et-trans-Biosynthesis` (ACO3) and `ATH-sa-trans-Signaling` (NPR1). ARR13,
  a type-B response regulator, is in `ATH-ck-trans-B-ARR` and not in `A-ARR`.

## Breaking changes: panel names

`RenamedSensorPanels()` lists every old name with its replacement. Old names
still work in `InspectSensorPanel()` and in the `srcPanels` of meta panels: a
renamed panel is used under its new name with a warning, and a replaced or
removed panel stops with a message that names its successor.

* The 26 repressed reg panels (`-down`; 16 auxin, 10 cytokinin) were removed.
  They were never evaluated. The induced reg panels lost their suffix:
  `ATH-aux-reg-DR5-TGTCNN-up` is now `ATH-aux-reg-DR5-TGTCNN`.
* Cytokinin panels use the hormone code `ck` (was `cyt`), so
  `ATH-cyt-reg-ARR1-1up` is now `ATH-ck-reg-ARR1-1`. `hormone = "cyt"` is read
  as `"ck"` with a warning. `ATH-cyt-trans-Synthesis` is replaced by
  `ATH-ck-trans-Biosynthesis` (adds CYP735A1 and CYP735A2) and
  `ATH-cyt-trans-Receptors` by `ATH-ck-trans-TwoComponent` (without AHK1, AHK5
  and AHP6).
* The *Arabidopsis* auxin trans panels are named like those of the other
  species: `PolarAuxinTransport` is now `PAT`, and `Receptors`, `Synthesis` and
  `Transport` are now `receptors`, `synthesis` and `transport`.
* Scores keep the panel names, so scripts that select scores by the old names,
  for example in `FeaturePlot()`, need the new names.
* 682 panels (was 676). The genes of every renamed panel are unchanged.

## Panel metadata

* All panels have the layout written by `iSensorsTransPanelCreate()` and
  `iSensorsCisTransPanelCreate()`: the fields `genes`, `genes_metadata`,
  `panel_metadata` and `name`, with columns such as `GeneID` and `PanelType`.
  109 panels used other names (`gene_metadata`, `Panel type`, ...).
* `PanelType` is `cis`, `reg` or `trans`, as in the file name. Reg panels said
  `cis-trans`, and `iSensorsCisTransPanelCreate()` wrote `CisTrans` for both
  cis and reg panels.
* The auxin reg panels name their four source datasets instead of time points
  (`0.5h,1h,4h,55h`). The *Arabidopsis* auxin trans panels have descriptions;
  they repeated the old panel name.
* `data-raw/panels_1.4.0.R` records all panel changes of this release.

## Documentation

* `iSensorsCisTransPanelCreate()`: `panel_type` and the reg-panel example are
  documented with the new naming.
* `LoadSensors()` lists the hormone codes; an unknown hormone or type code gives
  an error that lists the available ones.

# iSensors 1.3.0

## Breaking changes

* The `"mean_normed"` and `"median_normed"` signals and the `normBy` argument of
  `CalcSensors()` were removed. They belonged to an earlier scoring approach and,
  with `normBy = "cols"`, divided by the wrong cell's mean or median. Asking for
  them gives an error that names the replacement.
* `CalcSensors()` now computes `signals = "mean"` by default (was
  `"mean_normed"`).
* Panels must contain at least 3 genes. `iSensorsTransPanelCreate()` and
  `iSensorsCisTransPanelCreate()` refuse to create a smaller panel,
  `LoadSensors()` refuses to load one, and random panels must be at least 3
  genes. `CalcSensors()` skips panels with fewer than 3 genes detected in the
  data, with a warning that names them.
* Five shipped panels with 2 genes were removed: `AAG-aux-trans-IAA`,
  `CBR-aux-trans-IAA`, `MPO-aux-trans-IAA`, `SHI-aux-trans-IAA` and
  `SHI-aux-trans-PAT`. 676 panels remain; all 100 species keep other panels.

## Panel fixes

* `ATH-aux-trans-ARF` (Arabidopsis *trans* ARF panel) now contains all 23
  members of the Arabidopsis ARF family. ARF1 (AT1G59750) was missing from the
  1.2.3 panel (22 genes); `gene_metadata` gains the corresponding row. The
  activator-only `ATH-aux-trans-A-ARF` panel and all non-Arabidopsis
  `*-aux-trans-ARF` panels are unchanged. This fix was first built locally as
  1.2.4 and is released here.

## Bug fixes

* A panel of which only one gene was found in the data (after genes with zero
  variance are left out) got that gene's mean over all cells, the same value in
  every cell. Such panels are now skipped (see the 3-gene minimum above).
* `iSensorsTransPanelCreate()` and `iSensorsCisTransPanelCreate()` work when
  called from inside a function (a script's own function, a loop in a function,
  a test). They previously failed with "object not found" and saved no file.
  They no longer overwrite and then delete an object of the same name as the
  panel in the calling environment, and they return the panel invisibly.
* `iSensorsCisTransPanelCreate()` works without attaching `universalmotif`
  first; it gives a clear error if the package is not installed.

## Documentation

* `main` is the default branch again and holds the current release, so
  `install_github("MironovaLab/iSensors")` installs it (it previously installed
  the old 1.1 release).
* README rewritten, with the iSensors logo and a link to the online tutorial:
  working installation, quick start, how the scores are calculated, a catalogue
  of the 676 panels and 100 species codes.
* `CalcSensors()`: the `seurLayer` default is documented as `"data"` (it was
  described as `"RNA"`) and the examples run.
* `LoadSensors()`: filter examples use the codes in the panel file names
  (`species = "ATH"`, `hormone = "aux"`); they previously used `"AT"` and
  `"auxin"`, which match no panels.

## Clean-up

* Comments translated to English; commented-out code removed. No change in
  behaviour.
* The test suite now runs with `R CMD check` (the runner was in the wrong folder
  and disabled), with new tests for the scores and the panel fixes.
* Removed developer scratch scripts (`scripts/`) and the outdated `tutorial/`
  folder (script, notebook and 34 MB of test data); the tutorial now lives at
  <https://mironovalab.github.io/isensors-tutorial.html>, with its scripts in
  the iSensors-supplementary repository.

## Known issues

* Random control panels are re-drawn for each requested signal type.
