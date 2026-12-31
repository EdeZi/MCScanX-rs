# Run the pinned GENESPACE serializer, command and parser, unmodified.
suppressPackageStartupMessages(library(data.table))
setDTthreads(1L)
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 4L)
root <- normalizePath(args[1], mustWork = TRUE)
task <- as.integer(args[2])
rounds <- as.integer(args[3])
gaps <- as.integer(args[4])
stopifnot(rounds %in% c(1L, 4L), gaps %in% c(5L, 25L))
source(file.path(root, "GENESPACE/R/run_mcscanx.R"))
source(file.path(root, "GENESPACE/R/utils.R"))
wrapper <- file.path(root, "bin", "MCScanX_h")
Sys.setenv(MC_BIN = file.path(root, "check"))
stopifnot(isTRUE(check_MCScanXhInstall(dirname(wrapper))))
panel <- file.path(root, "panel")
out <- file.path(root, "runs", task)
stopifnot(dir.create(out, recursive = TRUE))
setwd(out)
genes <- fread(file.path(panel, "genes.tsv"), select = c("ofID", "chr", "ord"),
               colClasses = c(ofID = "character", chr = "character"))
x <- fread(file.path(panel, sprintf("%d.tsv", task)), header = FALSE,
           col.names = c("ofID1","ofID2","score"))
# Pooled DIAMOND may contain both search directions and multiple HSPs.
h <- x[, .(score = max(score)), by = .(ofID1, ofID2)]
rm(x)
h[genes, on = .(ofID1 = ofID), `:=`(chr1 = i.chr, ord1 = i.ord)]
h[genes, on = .(ofID2 = ofID), `:=`(chr2 = i.chr, ord2 = i.ord)]
rm(genes)
stopifnot(nrow(h) > 0L, all(complete.cases(h)))
h[, ord1 := frank(ord1, ties.method = "dense"), by = chr1]
h[, ord2 := frank(ord2, ties.method = "dense"), by = chr2]
setorder(h, chr1, chr2, ord1, ord2)
invisible(gc())
engines <- c("upstream", "control", "rust1", "rust4")
stopifnot(file.exists(wrapper))
set.seed(1000L + task)
for (i in seq_len(rounds)) {
  membership <- list()
  for (j in 0:3) {
    engine <- engines[(j + task + i - 1L) %% 4L + 1L]
    stem <- paste(i, engine, sep = "-")
    Sys.setenv(MC_ENGINE = engine, MC_STEM = stem)
    v <- run_mcscanx(hits = h, blkSize = 5L, nGaps = gaps, tmpDir = ".",
                     MCScanX_hCall = wrapper)
    # GENESPACE can silently return NULL after a failed subprocess.
    stopifnot(file.exists(paste0(stem, ".json")))
    if (length(v)) stopifnot(length(names(v)) == length(v), !anyNA(v))
    # synteny.R tests membership in names(v), ignoring numbering and order.
    membership[[engine]] <- unique(as.character(names(v)))
    saveRDS(v, file = "parsed.rds", compress = FALSE, version = 2L)
    record <- data.table(round = i, position = j + 1L, engine = engine, hits = nrow(h),
                         anchors = length(v), parsed = unname(tools::md5sum("parsed.rds")))
    print(record)
    fwrite(record, "parsed.tsv", sep = "\t", append = file.exists("parsed.tsv"))
    unlink("parsed.rds")
  }
  ctrl <- membership[["control"]]
  for (engine in engines) {
    candidate <- membership[[engine]]
    delta <- data.table(round = i, engine = engine, unique_pairs = length(candidate),
                        only_engine = sum(!candidate %chin% ctrl),
                        only_control = sum(!ctrl %chin% candidate))
    fwrite(delta, "membership.tsv", sep = "\t", append = file.exists("membership.tsv"))
  }
}
