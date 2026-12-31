# Fresh orthogroups and the complete GENESPACE pipeline with instrumented MCScanX_h.
suppressPackageStartupMessages(library(GENESPACE))
suppressPackageStartupMessages(library(data.table))
args <- commandArgs(trailingOnly = TRUE)
stopifnot(length(args) == 3L)
root <- normalizePath(args[1], mustWork = TRUE)
inputs <- normalizePath(args[2], mustWork = TRUE)
cores <- as.integer(args[3])
wd <- file.path(root, "full")
bin <- file.path(wd, "bin")
stopifnot(dir.create(wd), dir.create(bin), dir.create(file.path(wd, "bed")),
          dir.create(file.path(wd, "peptide")), dir.create(file.path(wd, "calls")))
wrapper <- file.path(bin, "MCScanX_h")
stopifnot(file.copy(file.path(root, "repo/validation/v11/full-engine.sh"), wrapper))
Sys.chmod(wrapper, mode = "0755")
Sys.setenv(MC_BIN = file.path(root, "check"), MC_CALLS = file.path(wd, "calls"),
           MC_SCRIPT = file.path(root, "repo/validation/v11/replay.py"))
pairs <- fread(file.path(root, "panel/pairs.tsv"))
codes <- sort(unique(c(pairs$left, pairs$right)))
stopifnot(length(codes) >= 2L)
for (code in codes) {
  path <- file.path(inputs, code)
  ann <- fread(paste0(path, ".gff"), sep = "\t", header = FALSE, select = 1:4,
               col.names = c("chr", "gene", "start", "end"))
  stopifnot(all(ann$start >= 1L), all(ann$end >= ann$start), !anyDuplicated(ann$gene),
            all(startsWith(ann$gene, paste0(code, "__"))))
  # 1-based inclusive positions -> 0-based half-open BED4.
  fwrite(ann[, .(chr, start - 1L, end, gene)], file.path(wd, "bed", paste0(code, ".bed")),
         col.names = FALSE, sep = "\t", quote = FALSE)
  stopifnot(file.copy(paste0(path, ".protein.fa"), file.path(wd, "peptide", paste0(code, ".fa"))))
}
print(sessionInfo())
# One primary syntenic placement per genome is a technical baseline.
# This is not a karyotype assignment or biological ploidy inference.
params <- init_genespace(wd = wd, genomeIDs = codes, path2mcscanx = bin, nCores = cores,
                         ploidy = 1L, dotplots = "never", useHOGs = FALSE,
                         orthofinderInBlk = FALSE)
result <- tryCatch(run_genespace(gsParam = params), error = function(err) {
  # GENESPACE's parallel pangene step can obscure a failed orthologue parse.
  files <- list.files(wd, pattern = "__v__.*[.]tsv$", recursive = TRUE, full.names = TRUE)
  for (f in files) {
    tryCatch(GENESPACE:::parse_orthologues(f), error = function(e) {
      message(basename(f), " failed to parse: ", conditionMessage(e))
    })
  }
  stop(err)
})
stopifnot(is.list(result), length(result) > 0)
saveRDS(result, file.path(wd, "finished.rds"))
