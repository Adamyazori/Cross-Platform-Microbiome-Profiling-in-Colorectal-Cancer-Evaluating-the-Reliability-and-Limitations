# Builds intermediate/relabun_all_platforms.rds from the phyloseq relative-abundance objects
# (same objects that produced the prediction input CSVs). Percent relative abundance per sample.
suppressMessages(library(phyloseq))
d <- Sys.getenv("PHYLOSEQ_DIR", "/mnt/user-data/folders/Cleaned Datasets and Compressed Files/")
prep <- function(file, objname, lib){ e <- new.env(); load(file.path(d, file), e); ps <- get(objname, e)
  X <- as(otu_table(ps), "matrix"); if (taxa_are_rows(ps)) X <- t(X)
  X <- X / rowSums(X) * 100
  m <- data.frame(sample_data(ps)); m$Study <- trimws(as.character(m$Study))   # removes 'PRJNA913584 ' trailing space
  if (lib == "WGS") m$Study[m$Study == "PRJNA995580"] <- "PRJNA941834"          # corrected accession of the WGS FF tumors
  m <- m[!is.na(m$Condition) & m$Condition %in% c("Normal","Tumor"), ]; X <- X[rownames(m), ]
  list(X = X, meta = m, tax = as.data.frame(as(tax_table(ps), "matrix")), lib = lib) }
dat <- list(WGS = prep("wgs_complete_RelAbun.RData", "wgs_complete", "WGS"),
            RNAseq = prep("rna_complete_RelAbun.RData", "rna_complete", "RNA-Seq"),
            S16 = prep("16S_complete_RelAbun.RData", "amp_complete", "AMPLICON"))
dir.create("reviewer2_validation/intermediate", recursive = TRUE, showWarnings = FALSE)
saveRDS(dat, "reviewer2_validation/intermediate/relabun_all_platforms.rds")
