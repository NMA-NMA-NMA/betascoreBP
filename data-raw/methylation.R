# Creates data/methylation.rda from the series matrix of the accession GSE30870 of the Gene
# Expression Omnibus. The sites are those of data-raw/methylation_sites.txt, a random sample
# of the sites without missing values plus the sites cg05995465 and cg06027620.

gz <- "GSE30870_series_matrix.txt.gz"
if (!file.exists(gz)) {
  options(timeout = 3600)
  download.file("https://ftp.ncbi.nlm.nih.gov/geo/series/GSE30nnn/GSE30870/matrix/GSE30870_series_matrix.txt.gz",
                gz, mode = "wb")
}
con <- gzfile(gz, "rt")
head.lines <- character(0)
repeat {
  l <- readLines(con, n = 1)
  if (length(l) == 0 || grepl("^!series_matrix_table_begin", l)) break
  head.lines <- c(head.lines, l)
}
close(con)
field <- function(key) gsub('^"|"$', "", strsplit(head.lines[grepl(key, head.lines)][1], "\t")[[1]][-1])
x <- read.delim(gzfile(gz), skip = length(head.lines) + 1, header = TRUE, quote = "\"", comment.char = "!",
                na.strings = c("", "NA", "null", "NULL"), check.names = FALSE, stringsAsFactors = FALSE)
b <- as.matrix(x[, -1])
rownames(b) <- x[[1]]
storage.mode(b) <- "numeric"
cell <- apply(do.call(rbind, lapply(head.lines[grepl("^!Sample_characteristics_ch1", head.lines)],
                                    function(l) gsub('^"|"$', "", strsplit(l, "\t")[[1]][-1]))), 2, paste, collapse = " ")
mononuclear <- grepl("PBMNC", cell)
sites <- readLines("data-raw/methylation_sites.txt")
methylation <- list(b = round(b[sites, mononuclear], 4),
                    group = factor(field("^!Sample_source_name_ch1")[mononuclear], levels = c("Newborns", "Nonagenarians")))
save(methylation, file = "data/methylation.rda", compress = "xz", version = 2)
