# Gene IDs and exon-union lengths come from the annotation used in the analysis.
# Supply a tab-separated gene-pair design with WK21_geneid, NB_geneid,
# is_1to1 (0 or 1), len_G and len_S (bp) using the F1_PAIR_DESIGN variable.
# The counts for the two copies are read directly from the gene count matrix.
read_pairs <- function(path = "inputs/matrices") {
  design <- Sys.getenv("F1_PAIR_DESIGN", "inputs/pairs.tsv")
  if (!file.exists(design)) stop("Provide a gene-pair design as described in pair_input.R.")
  a <- read.delim(design, check.names = FALSE, stringsAsFactors = FALSE)
  fields <- c("WK21_geneid", "NB_geneid", "is_1to1", "len_G", "len_S")
  stopifnot(all(fields %in% names(a)))
  a <- a[,fields]
  counts <- read.delim(file.path(path, "counts_gene_newUTR.tsv"), check.names = FALSE)
  stopifnot(!anyDuplicated(counts$Geneid))
  s <- match(a$NB_geneid, counts$Geneid)
  g <- match(a$WK21_geneid, counts$Geneid)
  ok <- !is.na(s) & !is.na(g)
  for (lib in setdiff(names(counts), "Geneid")) {
    a[[paste0(lib, "_Os")]] <- counts[[lib]][s]
    a[[paste0(lib, "_Og")]] <- counts[[lib]][g]
  }
  a[ok, , drop = FALSE]
}

screen_pairs <- function(a, mask = "original") {
  ss <- paste0("SS-", 1:3)
  gg <- paste0("GG-", 1:3)
  ss4 <- paste0("SSSS-", 1:3)
  gg4 <- paste0("GGGG-", 1:3)
  bad <- function(side, sn) {
    x <- rowSums(a[,paste0(sn,"_Os")])
    y <- rowSums(a[,paste0(sn,"_Og")])
    count <- if (side=="S") y else x
    (x + y >= 20 & count / pmax(1, x+y) >= .1)
  }
  sp <- if (mask=="diploid") ss else c(ss, setdiff(ss4, paste0("SSSS-", sub("no","",mask))))
  gp <- if (mask=="diploid") gg else c(gg,gg4)
  keep <- a$is_1to1==1 & !bad("S",sp) & !bad("G",gp)
  keep[is.na(keep)] <- FALSE
  d <- a[keep, , drop = FALSE]
  stopifnot(nrow(d)>0, !anyDuplicated(d$NB_geneid), !anyDuplicated(d$WK21_geneid))
  d
}
