#' Real spatial experiments for the vignettes
#'
#' Three SpatialExperiment demonstrators from checksum-verified SpaMTPData 1.1.0
#' resources are installed in \code{extdata}. Read one with
#' \code{readRDS(system.file("extdata", "bladder_demo.rds", package = "SpaMTP"))},
#' substituting the desired filename below.
#'
#' \describe{
#'   \item{\code{bladder_demo.rds}}{2,210 mouse urinary bladder locations,
#' sampling every fourth pixel along x and y. All 79 features from the archived
#'     annotated panel,
#'     their processed intensities, coordinates and \code{ssc} labels are retained.
#'     \code{compartment} gives the archived interpretation of SSC classes 2, 5
#'     and 6 (adventitia, muscle, urothelium); other classes, including
#'     background, are grouped as \code{"Other SSC classes"}.
#'     \code{sample_id} identifies the section (\code{"mouse_bladder"}).
#'     \code{archived_lipid_candidates} preserves historical candidate names.
#'     The source workflow applies TIC normalization before peak integration.}
#'   \item{\code{pig_demo.rds}}{All 4,959 locations from the PIGII_206 pig fetal
#'     section, acquired by DESI on a Thermo LTQ. Three prespecified windows,
#'     centred at m/z 187.36, 537.08 and 840.43 with a 0.5 m/z half-width, sum
#' original profile-bin intensities. These windows support ion-image display;
#'     compound identification requires additional chemical evidence.}
#'   \item{\code{human_demo.rds}}{240 paired locations nearest the coordinate-wise
#'     median of one aligned low-grade glioma section. All 574 processed MSI
#'     features and 339 targeted Xenium genes are retained. Archived
#'     \code{cout_labels} comprise Astro, Mesenchymal, Neuronal, Oligo and
#'     Progenitor groups; the exact assignment procedure is unavailable in
#'     the resource. \code{sample_id} identifies the archived section.
#'     Locations retain Xenium cell positions and cell-level RNA counts.
#' The source study averages registered MSI intensities within 20 micrometres
#'     of each cell; the archive does not retain the averaging weights.
#'     The subset does not pool RNA across cells.}
#' }
#'
#' All files contain a \code{counts} assay; the human file also contains
#' paired RNA counts in \code{altExp(x, "transcriptome")}. Pig \code{logcounts} is
#' \code{log2(1 + window intensity / total ion current * 10000)}, using all 10,200
#' original profile bins for the stored \code{total_ion_current}. Bladder
#' \code{counts} preserves the upstream processed peak intensities. The
#' vignette displays their \code{log2(1 + x)} values and evaluates additional
#' panel normalization separately. Full-spectrum totals are absent from
#' the bundled bladder object. Human MSI values preserve the processed,
#' spatially aligned source abundances; the RNA assay retains integer counts.
#'
#' Bladder \code{metadata(x)$archived_compartments} records the earlier SpaMTP
#' interpretation of SSC groups 2, 5 and 6 as adventitia, muscle and urothelium.
#' These labels describe interpreted algorithmic clusters. Archived lipid names
#' remain candidate annotations requiring chemical validation.
#' Pig organ-enrichment descriptions refer to the original Cardinal tutorial,
#' without assigning anatomical labels to individual pixels.
#'
#' \code{metadata(x)$vignette_subset} records selection, source provenance and
#' original dimensions. Bladder grid coordinates are anchored at the source x/y
#' minima; human distance ties are resolved by barcode. These additional grid
#' and
#' distance selections do not use expression or test statistics. These
#' single-section examples support descriptive regional comparisons.
#'
#' Source \code{workflows/prepare_vignette_data.R} to define the preparation
#' functions. \code{prepareVignetteData(outputDir, nativeDir)} recreates the human
#' subset and bladder data in a new directory; individual helpers are
#' \code{prepareBladderVignetteData(outputFile, nativeDir)} and
#' \code{preparePigVignetteData(outputFile, nativeDir)}. The optional directory
#' supplies verified source files for offline preparation. Pig preparation uses
#' \code{pig206.RDS}; the other helpers use native SpatialExperiment resources.
#' The published source files are distributed under CC BY 4.0.
#'
#' Source MD5 checksums are:
#' \describe{
#'   \item{\code{human_brain_integrated_spe.rds}}{\code{95a713223b184b4f9f38780ee5c16917}}
#'   \item{\code{mouse_bladder_annotated_spe.rds}}{\code{f9f34fec8d8e266c0cbb1853e0274ee1}}
#'   \item{\code{pig206.RDS}}{\code{d056b5c31c136b6e64ffb975ebca9100}}
#' }
#' @return This documentation topic describes files containing
#' \code{SpatialExperiment} objects; it does not define a function.
#' @source SpaMTPData native resources, \url{https://zenodo.org/records/22733262};
#' Human study: Drummond et al., Nature Medicine (2025),
#' \doi{10.1038/s41591-025-03884-4}, using positive-mode MALDI imaging
#' (iMScope QT, CHCA matrix) and a 339-gene Xenium panel on aligned serial
#' sections. Paired study data: BioImage Archive, \doi{10.6019/S-BIAD1426};
#' processed SpaMTP archive, \doi{10.5281/zenodo.18282678}.
#' Pig archive, \url{https://doi.org/10.5281/zenodo.17246555}; original bladder
#' study, \doi{10.1002/anie.200905559}, with public raw data at
#' \url{https://www.ebi.ac.uk/pride/archive/projects/PXD001283}.
#' Pig ion selection follows the Cardinal segmentation tutorial,
#' \url{https://bioconductor.org/packages/release/data/experiment/vignettes/CardinalWorkflows/inst/doc/MSI-segmentation.html}.
#' Upstream bladder processing is documented in the Cardinal case study,
#' \url{https://github.com/Vitek-Lab/Cardinal3-vignettes/blob/main/Vignettes/Vignette1/case-study1-vignette.rmd}.
#' Bladder interpretations are archived in the original SpaMTP tutorial,
#' \url{https://genomicsmachinelearning.github.io/SpaMTP/articles/Mouse_Urinary_Bladder.html}.
#' @seealso [bundledResourceFiles] for pathway corrections and mouse-brain
#'   calibration metadata.
#' @name vignetteData
NULL
