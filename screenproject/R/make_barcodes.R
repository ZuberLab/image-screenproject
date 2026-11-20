#' Generate Barcodes
#'
#' Standard Project.
#'
#' @importFrom magrittr "%>%"
#' @export


make_barcodes <- function(pheno, paired_end, outdir = ".", outfile = "barcodes.txt") {
  barcodes <- pheno %>%
    dplyr::select(raw_file, sample_name = sample_id, dplyr::starts_with("barcode"), library_id) %>%
    dplyr::mutate_all(as.character) %>%
    dplyr::rowwise()

  if (paired_end) {
    barcodes <- barcodes %>%
      dplyr::mutate(
        lane = trimws(stringr::str_replace(basename(raw_file), ".bam|.fastq.gz|.tar.gz", "")),
        barcode_R1 = ifelse("barcode_R1" %in% names(.), barcode_R1, barcode),
        barcode_R2 = ifelse("barcode_R2" %in% names(.), barcode_R2, barcode)
      ) %>%
      dplyr::select(lane, sample_name, barcode_R1, barcode_R2, library_id) %>%
      tidyr::drop_na(barcode_R1, barcode_R2)
  } else {
    barcodes <- barcodes %>%
      dplyr::mutate(lane = stringr::str_replace(basename(raw_file), ".bam|.fastq.gz|.tar.gz", "")) %>%
      dplyr::select(lane, sample_name, barcode, library_id) %>%
      tidyr::drop_na(barcode)
  }

  if (nrow(barcodes) > 0) {
    barcodes %>%
      readr::write_tsv(file.path(outdir, outfile))
  }
}
