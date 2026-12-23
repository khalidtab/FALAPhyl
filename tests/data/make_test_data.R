# Generates the deterministic test fixture used by every tests/test_*.R.
#   Rscript tests/data/make_test_data.R   (run from anywhere)
# Outputs (tests/data/): test.tsv/test.txt (60 samples), test_decontam.tsv/test_decontam.txt (60 + 4 blanks).
# test.tsv follows `biom convert --to-tsv`: a comment line, then "#OTU ID" + sample IDs.
#
# Planted signals (feature numbers are row positions):
#   1-10   enriched 4x in condition B
#   11,12  contaminants: weight ~ 1/dna_conc, dominant in the 4 blanks (decontam fixture)
#   13-17  log-linear effect of probing_depth (beta = +/-0.6 per SD, alternating sign)
#   21-120 environment-specific profiles (saliva/plaque/tongue); sinks are mixtures of their st_id's sources
#   subject effect on all features is mild; batch run1/run2 is partially confounded with condition
set.seed(42)

args <- commandArgs(trailingOnly = FALSE)
f <- sub("^--file=", "", args[grep("^--file=", args)])
out_dir <- if (length(f)) dirname(normalizePath(f)) else "tests/data"

n_feat <- 120; n_subj <- 20
cond <- c("A", "B", "C")
size <- 2  # NB dispersion

# ---- metadata ---------------------------------------------------------------
meta <- expand.grid(subject = seq_len(n_subj), condition = cond, stringsAsFactors = FALSE)
meta <- meta[order(meta$condition, meta$subject), ]
meta$`#SampleID` <- sprintf("S%02d", seq_len(nrow(meta)))
meta$subject_ID <- sprintf("subj%02d", meta$subject)
meta$visit <- match(meta$condition, cond)           # visit nested in condition
subj_smoke <- sample(rep(c("yes", "no"), n_subj / 2))
meta$smoking <- subj_smoke[meta$subject]             # constant within subject
subj_age <- round(rnorm(n_subj, 45, 12))
meta$age <- subj_age[meta$subject]
meta$age[sample(nrow(meta), 3)] <- NA
run1_n <- c(A = 16, B = 6, C = 11)                   # partial confounding
meta$batch <- NA_character_
for (cc in cond) {
  i <- which(meta$condition == cc)
  meta$batch[i] <- sample(rep(c("run1", "run2"), c(run1_n[[cc]], 20 - run1_n[[cc]])))
}
meta$probing_depth <- round(pmax(1, rnorm(nrow(meta), 3.5, 1)), 2)

# SourceSink: 30 sources (10 st_id x 3 env), 30 sinks (10 st_id x 3)
envs <- c("saliva", "plaque", "tongue")
ss <- sample(rep(c("source", "sink"), each = 30))
meta$SourceSink <- ss
meta$Env <- "sink"
meta$st_id <- NA_character_
src <- which(ss == "source"); snk <- which(ss == "sink")
slots <- expand.grid(st = sprintf("st%02d", 1:10), env = envs, stringsAsFactors = FALSE)
slots <- slots[sample(nrow(slots)), ]
meta$Env[src] <- slots$env; meta$st_id[src] <- slots$st
meta$st_id[snk] <- sample(rep(sprintf("st%02d", 1:10), 3))
meta$neg_control <- "no"
meta$dna_conc <- round(exp(rnorm(nrow(meta), log(10), 0.6)), 2)

# ---- composition ------------------------------------------------------------
da <- 1:10; contam <- 11:12; pd_feat <- 13:17
base <- rlnorm(n_feat, 0, 1.2)
base[da] <- 0.008 / 0.92 * sum(base[-da]) * rlnorm(10, 0, 0.2)  # moderate abundance (~0.8% each)
base[contam] <- 0
base <- base / sum(base)
# environment profiles differ only on features 21-120 (features 1-20 shared)
env_prof <- sapply(envs, function(e) {
  w <- base; w[21:n_feat] <- w[21:n_feat] * rlnorm(n_feat - 20, 0, 1.5); w / sum(w)
})
subj_eff <- matrix(rnorm(n_subj * n_feat, 0, 0.15), n_subj, n_feat)

mix_weights <- function(n) { g <- rgamma(n, 2); g / sum(g) }  # Dirichlet(2, ..., 2) weights of n sources

compose <- function(m) {  # returns proportions matrix (samples x features)
  n <- nrow(m)
  P <- matrix(0, n, n_feat)
  for (i in seq_len(n)) {
    if (m$SourceSink[i] == "sink") {
      s <- which(m$SourceSink == "source" & m$st_id == m$st_id[i])
      wts <- mix_weights(length(s))
      p <- as.numeric(env_prof[, m$Env[s]] %*% wts)
    } else p <- env_prof[, m$Env[i]]
    p <- p * exp(subj_eff[m$subject[i], ])
    if (m$condition[i] == "B") p[da] <- p[da] * 4
    z <- (m$probing_depth[i] - 3.5) / 1
    p[pd_feat] <- p[pd_feat] * exp(0.6 * z * c(1, -1, 1, -1, 1))
    p <- p / sum(p)
    P[i, ] <- p
  }
  P
}
add_contam <- function(P, dna) {  # contaminants 11-12 at a weight of 0.3 / dna_conc, then renormalised
  P[, contam] <- 0.3 / dna
  P / rowSums(P)
}

P <- add_contam(compose(meta), meta$dna_conc)
depth <- round(runif(nrow(meta), 10000, 30000))
mu <- P * depth
cnt <- matrix(rnbinom(length(mu), mu = mu, size = size), nrow(mu), ncol(mu))

# ---- blanks (decontam fixture only) -----------------------------------------
nb <- 4
bl <- data.frame(`#SampleID` = sprintf("BLANK%d", 1:nb), neg_control = "yes",
                 dna_conc = round(runif(nb, 0.1, 0.3), 2), check.names = FALSE,
                 stringsAsFactors = FALSE)
Pb <- matrix(rep(base, nb), nb, byrow = TRUE) * 0.01
Pb[, contam] <- 0.3 / bl$dna_conc
Pb <- Pb / rowSums(Pb)
cnt_b <- matrix(rnbinom(length(Pb), mu = Pb * round(runif(nb, 5000, 10000)), size = size), nb)

# ---- write ------------------------------------------------------------------
feat <- c(sprintf("k__Bacteria; p__Firmicutes; c__Bacilli; o__Lactobacillales; f__Family%d; g__Genus%d", 1:20, 1:20),
          sprintf("feat%03d", 21:n_feat))
meta$condition_color <- unname(c(A = "#1B9E77", B = "#D95F02", C = "#7570B3")[meta$condition])   # for the plots of condition (config key color)
cols <- c("#SampleID", "condition", "age", "smoking", "subject_ID", "visit", "batch",
          "probing_depth", "SourceSink", "Env", "st_id", "neg_control", "dna_conc", "condition_color")
main <- meta[, cols]
blank_rows <- cbind(bl[1], setNames(as.data.frame(matrix(NA, nb, length(cols) - 1)), cols[-1]))
blank_rows$neg_control <- "yes"; blank_rows$dna_conc <- bl$dna_conc
blank_rows$batch <- "run2"
blank_rows[] <- lapply(blank_rows, function(x) if (is.logical(x)) as.character(x) else x)
dec <- rbind(transform(main, age = as.numeric(age)), transform(blank_rows, age = as.numeric(age),
              visit = as.integer(visit), probing_depth = as.numeric(probing_depth)))

write_tsv <- function(counts, ids, file) {
  df <- data.frame(`#OTU ID` = feat, t(matrix(counts, ncol = n_feat)) , check.names = FALSE)
  colnames(df)[-1] <- ids
  writeLines("# Constructed from biom file", file)
  suppressWarnings(write.table(df, file, sep = "\t", quote = FALSE, row.names = FALSE, append = TRUE))
}
write_map <- function(d, file) write.table(d, file, sep = "\t", quote = FALSE, row.names = FALSE, na = "NA")

write_tsv(cnt, main$`#SampleID`, file.path(out_dir, "test.tsv"))
write_map(main, file.path(out_dir, "test.txt"))
write_tsv(rbind(cnt, cnt_b), dec$`#SampleID`, file.path(out_dir, "test_decontam.tsv"))
write_map(dec, file.path(out_dir, "test_decontam.txt"))
cat("wrote fixture to", out_dir, "\n")
