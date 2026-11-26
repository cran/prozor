## -----------------------------------------------------------------------------
library(prozor)
head(names(load_contaminants("fgcz2021")))
length(load_contaminants("fgcz2021"))
length(load_contaminants("fgcz2021", no_human = TRUE))

## -----------------------------------------------------------------------------
database_dir <- system.file("p1000_db1_example", package = "prozor")
files <- list.files(database_dir, pattern = "\\.(fasta|fa|faa)(\\.gz)?$", full.names = TRUE)
basename(files)
annotation <- readLines(file.path(database_dir, "annotation.txt"))[1]
annotation

## ----message = FALSE----------------------------------------------------------
db <- create_decoy_db(files, contaminants = load_contaminants("fgcz2021"), rev_lab = NULL, header = annotation)
length(db)

## -----------------------------------------------------------------------------
db_file <- file.path(tempdir(), paste0(basename(database_dir), "_", format(Sys.time(), "%Y%m%d"), ".fasta"))
basename(db_file)
write_fasta(db, file = db_file)

## ----message = FALSE----------------------------------------------------------
db_decoy <- create_decoy_db(files, contaminants = load_contaminants("fgcz2021"), rev_lab = "REV_", header = annotation)
db_decoy[[length(db_decoy)]]
length(db_decoy)
anyDuplicated(names(db_decoy))

## -----------------------------------------------------------------------------
db_decoy_file <- file.path(
  tempdir(),
  paste0(basename(database_dir), "_d_", format(Sys.time(), "%Y%m%d"), ".fasta")
)
basename(db_decoy_file)
write_fasta(db_decoy, file = db_decoy_file)

## ----message = FALSE----------------------------------------------------------
res <- create_fgcz_fasta_db(
  database_dir,
  contaminants = load_contaminants("fgcz2021"),
  output_dir = tempdir(),
  make_summary = FALSE
)
cat(res$summary)
unlink(c(db_file, db_decoy_file, res$file_path))

## -----------------------------------------------------------------------------
sessionInfo()

