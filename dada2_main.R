#!/usr/bin/env Rscript
# dada2_main.R - DADA2 for one dataset in one read orientation.
#
# Same settings as its-novelty/code/dada2_its2.R (no truncLen, maxEE 2 and 2,
# truncQ 2, minLen 50, chimeras by consensus). Called by main_test.py.
#
#   Rscript dada2_main.R filter <in folder> <out folder> <threads>
#   Rscript dada2_main.R infer  <out folder> <out folder> <threads>

suppressMessages(library(dada2))
a <- commandArgs(trailingOnly = TRUE)
step <- a[1]; path <- a[2]; out <- a[3]; threads <- as.integer(a[4])
set.seed(2026)
QT <- "FastqQuality"          # Phred+33, as in all ENA files. Said outright so DADA2 does not have to guess

if (step == "filter") {
  dir.create(file.path(out, "filtered"), showWarnings = FALSE, recursive = TRUE)
  fnFs <- sort(list.files(path, pattern = "_1.fastq.gz$", full.names = TRUE))
  fnRs <- sort(list.files(path, pattern = "_2.fastq.gz$", full.names = TRUE))
  s <- sub("_1.fastq.gz$", "", basename(fnFs))
  stopifnot(length(fnFs) > 0, identical(s, sub("_2.fastq.gz$", "", basename(fnRs))))
  ft <- filterAndTrim(fnFs, file.path(out, "filtered", paste0(s, "_1.fastq.gz")),
                      fnRs, file.path(out, "filtered", paste0(s, "_2.fastq.gz")),
                      truncLen = 0, maxN = 0, maxEE = c(2, 2), truncQ = 2,
                      minLen = 50, rm.phix = TRUE, compress = TRUE, multithread = threads,
                      qualityType = QT)
  write.table(data.frame(sample = s, reads_in = ft[, 1], reads_out = ft[, 2]),
              file.path(out, "filter.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)
} else {
  fF <- sort(list.files(file.path(out, "filtered"), pattern = "_1.fastq.gz$", full.names = TRUE))
  fR <- sub("_1.fastq.gz$", "_2.fastq.gz", fF)
  names(fF) <- names(fR) <- sub("_1.fastq.gz$", "", basename(fF))
  errF <- learnErrors(fF, multithread = threads, qualityType = QT)
  errR <- learnErrors(fR, multithread = threads, qualityType = QT)
  dF <- dada(derepFastq(fF, qualityType = QT), err = errF, multithread = threads)
  dR <- dada(derepFastq(fR, qualityType = QT), err = errR, multithread = threads)
  m <- mergePairs(dF, fF, dR, fR, verbose = TRUE)
  if (is.data.frame(m)) m <- setNames(list(m), names(fF))       # one sample only
  tab <- removeBimeraDenovo(makeSequenceTable(m), method = "consensus",
                            multithread = threads, verbose = TRUE)
  long <- as.data.frame(as.table(tab), stringsAsFactors = FALSE)
  names(long) <- c("sample", "sequence", "reads")
  write.table(long[long$reads > 0, ], file.path(out, "asvs.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)
}
