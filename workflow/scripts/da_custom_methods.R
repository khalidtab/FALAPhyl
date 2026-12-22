# Differential-abundance methods that FALAPhyl runs inside DAtest (as DAtest "zzz" methods).
#
# Sourced by DA_test.R, DA_effectsize.R, DApair_test.R, DApair_effectsize.R, DApaired_test.R
# and testDA_subject.R. Built-in DAtest codes do not use this file. DApair_design.R sources it too, in the
# checkpoint makeBiomForEffectSizePaired, which runs on R 3.6.3 (the phyloseq_vegan_tidyverse environment):
# this file must parse there, so no native pipe, backslash lambda or raw string (see da_paired.R's header;
# tests/test_da_paired.R part 4a checks it).
#
# falaphyl_custom_methods: named list of functions with DAtest's FUN signature
#   function(count_table, predictor, paired = NULL, covars = NULL)
# count_table is features x samples. Each returns data.frame(Feature, pval, pval.adj, Method, logFC)
# with exactly nrow(count_table) rows, in the input row order. Features a method drops or cannot
# test get pval = 1 and pval.adj = 1.
#
# run_custom_DA(df, vec, code, paired)              -> the per-feature table for one method
# run_custom_testDA(df, vec, code, effectSize, paired, R) -> AUC/FPR/FDR/Power per spike-in run (R runs, default 20)
#
# Method packages are loaded only when their method runs, so built-in-only runs do not need them.

.tweedie_codes <- c("CPLM", "ZICP", "ZSCP", "ZACP")
.removed_codes <- c(abc = "abc was replaced by abc2 (ANCOM-BC2)")
.kru_label <- "Kruskal-Wallis (kru)"  # DAtest's Method label for kru, which runs alongside custom methods

# Config key reference_levels (Task 11e) for the group column of one comparison: list(vec, listed). When
# --reference_levels (`encoded`) lists `column`, its level must be a value of the column in the analysis' mapping file
# `map_file` (read as the DA scripts read mapping files), else the job stops (`where` ends the message); vec, the
# comparison's groups (a factor), then gets it first, or keeps its order in a comparison of two other levels, as
# without the key. model_utils.R is sourced only then: without the key nothing else happens.
da_reference <- function(vec, column, encoded, map_file, scripts_dir, where = "diff") {
  if (is.null(encoded) || !nzchar(encoded)) return(list(vec = vec, listed = FALSE))
  source(file.path(scripts_dir, "model_utils.R"))
  refs <- reference_levels_arg(encoded)
  if (!column %in% names(refs)) return(list(vec = vec, listed = FALSE))
  full <- utils::read.csv(map_file, sep = "\t", check.names = FALSE, na.strings = c("", "NA"))   # typed as the DA scripts type them; blank cells missing
  if (!column %in% colnames(full)) stop("Config key reference_levels names column '", column, "', which is not in the mapping file ", map_file, ".", call. = FALSE)
  ref <- reference_order(full[[column]], column, refs, where, within = paste("the mapping file", map_file))[1]
  if (ref %in% levels(vec)) vec <- factor(as.character(vec), levels = c(ref, setdiff(levels(vec), ref)))
  message("Reference level of ", column, " (config key reference_levels): ", ref,
          if (levels(vec)[1] != ref) paste0("; this comparison does not include it, so the effects are relative to ", levels(vec)[1]) else "")
  list(vec = vec, listed = TRUE)
}

# A DA table of a column listed in reference_levels gets the column `reference`: the level its effects are relative to.
da_name_reference <- function(tab, ref) {
  if (ref$listed) tab$reference <- rep(levels(ref$vec)[1], nrow(tab))
  tab
}

# DAtest's adx gives ALDEx2 the group as text, which ALDEx2 sorts itself, but labels `ordering` with the factor's levels:
# when the factor's first level (a reference level) is not the first in sort order, the signs are turned to the factor's.
da_adx_sign <- function(res, vec) {
  lv <- levels(vec)
  if (length(lv) != 2 || levels(factor(as.character(vec)))[1] == lv[1]) return(res)
  for (k in intersect(c("diff.btw", "effect"), colnames(res))) res[[k]] <- -res[[k]]
  if ("ordering" %in% colnames(res)) res$ordering <- ifelse(is.na(res$effect) | res$effect == 0, NA,
                                                            ifelse(res$effect > 0, paste0(lv[2], ">", lv[1]), paste0(lv[1], ">", lv[2])))
  res
}

# Stop on DA codes that FALAPhyl no longer supports.
check_da_method <- function(code) {
  if (code %in% names(.removed_codes)) stop(.removed_codes[[code]], call. = FALSE)
  invisible(TRUE)
}

# Shared input preparation. Feature and sample names are replaced by safe ids (F1.., S1..) so that
# packages which rewrite names (make.names, formula parsing) cannot break the mapping back.
.da_prep <- function(count_table, predictor, paired = NULL) {
  m <- as.matrix(count_table)
  storage.mode(m) <- "numeric"
  features <- rownames(m)
  if (is.null(features)) features <- as.character(seq_len(nrow(m)))
  safe <- paste0("F", seq_len(nrow(m)))
  samples <- paste0("S", seq_len(ncol(m)))
  dimnames(m) <- list(safe, samples)
  predictor <- droplevels(as.factor(predictor))
  # sample_id keeps meta two columns wide: ANCOMBC's sanity check drops a one-column data.frame
  meta <- data.frame(predictor = predictor, sample_id = samples, row.names = samples)
  if (!is.null(paired)) meta$paired <- droplevels(as.factor(paired))
  list(counts = m, meta = meta, features = features, safe = safe,
       nlev = nlevels(predictor), paired = !is.null(paired))
}

# Shared output builder: aligns a method's per-feature results (keyed by safe id) to the input rows.
.da_result <- function(x, ids, pval, pval.adj, logFC, method) {
  i <- match(x$safe, as.character(ids))
  pick <- function(v) if (is.null(v)) rep(NA_real_, length(i)) else as.numeric(v)[i]
  p <- pick(pval); q <- pick(pval.adj)
  p[is.na(p)] <- 1; q[is.na(q)] <- 1
  out <- data.frame(Feature = x$features, pval = pmin(pmax(p, 0), 1), pval.adj = pmin(pmax(q, 0), 1),
                    Method = method, logFC = pick(logFC), stringsAsFactors = FALSE)
  rownames(out) <- out$Feature
  out
}

# For predictors with more than two levels, methods that only report per-contrast p-values are
# combined per feature as min(p) * number of contrasts (Bonferroni), then BH-adjusted.
.min_bonferroni <- function(pmat) {
  pmat <- as.matrix(pmat)
  pmin(apply(pmat, 1, function(r) if (all(is.na(r))) NA_real_ else min(r, na.rm = TRUE)) * ncol(pmat), 1)
}

# ---- abc2: ANCOM-BC2 -------------------------------------------------------------------------
.da_abc2 <- function(count_table, predictor, paired = NULL, covars = NULL) {
  x <- .da_prep(count_table, predictor, paired)
  fit <- suppressWarnings(suppressMessages(ANCOMBC::ancombc2(
    data = x$counts, taxa_are_rows = TRUE, meta_data = x$meta,
    fix_formula = "predictor", rand_formula = if (x$paired) "(1|paired)" else NULL,
    p_adj_method = "BH", pseudo_sens = TRUE, prv_cut = 0, lib_cut = 0, struc_zero = FALSE,
    group = if (x$nlev > 2) "predictor" else NULL, global = x$nlev > 2, n_cl = 1, verbose = FALSE)))
  if (x$nlev > 2) {
    r <- fit$res_global
    miss <- setdiff(c("taxon", "p_val", "q_val", "passed_ss"), colnames(r))
    if (length(miss)) stop("abc2: ancombc2() res_global lacks ", paste(miss, collapse = ", "), " (ANCOMBC ",
                           as.character(utils::packageVersion("ANCOMBC")), ")", call. = FALSE)
    q <- r$q_val; q[!r$passed_ss] <- 1
    return(.da_result(x, r$taxon, r$p_val, q, NULL, "ANCOM-BC2 (abc2)"))
  }
  r <- fit$res
  wanted <- c("p_", "q_", "passed_ss_", "lfc_")
  found <- sapply(wanted, function(p) any(grepl(paste0("^", p, "predictor"), colnames(r))))
  if (!all(found)) {
    stop("abc2: ancombc2() result lacks the column(s) ", paste0(wanted[!found], "predictor*", collapse = ", "),
         " (ANCOMBC ", as.character(utils::packageVersion("ANCOMBC")), "); columns are: ",
         paste(colnames(r), collapse = ", "), call. = FALSE)
  }
  col <- function(prefix) r[[grep(paste0("^", prefix, "predictor"), colnames(r), value = TRUE)[1]]]
  q <- col("q_"); ss <- col("passed_ss_")
  q[!is.na(ss) & !ss] <- 1
  .da_result(x, r$taxon, col("p_"), q, col("lfc_"), "ANCOM-BC2 (abc2)")
}

# ---- lin: LinDA (MicrobiomeStat) -------------------------------------------------------------
.da_lin <- function(count_table, predictor, paired = NULL, covars = NULL) {
  x <- .da_prep(count_table, predictor, paired)
  fit <- suppressWarnings(suppressMessages(MicrobiomeStat::linda(
    feature.dat = x$counts, meta.dat = x$meta,
    formula = if (x$paired) "~predictor + (1|paired)" else "~predictor",
    feature.dat.type = "count", prev.filter = 0, verbose = FALSE)))
  outs <- fit$output
  ids <- rownames(outs[[1]])
  if (length(outs) == 1) {
    return(.da_result(x, ids, outs[[1]]$pvalue, outs[[1]]$padj, outs[[1]]$log2FoldChange, "LinDA (lin)"))
  }
  p <- .min_bonferroni(sapply(outs, function(o) o[ids, "pvalue"]))
  .da_result(x, ids, p, p.adjust(p, "BH"), NULL, "LinDA (lin)")
}

# ---- ma3a / ma3p: MaAsLin3 abundance and prevalence models -------------------------------------
.da_maaslin3 <- function(model) {
  label <- if (model == "abundance") "MaAsLin3 abundance (ma3a)" else "MaAsLin3 prevalence (ma3p)"
  function(count_table, predictor, paired = NULL, covars = NULL) {
    x <- .da_prep(count_table, predictor, paired)
    out_dir <- tempfile("maaslin3_")
    on.exit(unlink(out_dir, recursive = TRUE), add = TRUE)
    meta <- x$meta
    meta$predictor <- as.character(meta$predictor)
    fit <- suppressWarnings(suppressMessages(maaslin3::maaslin3(
      input_data = as.data.frame(t(x$counts)), input_metadata = meta, output = out_dir,
      fixed_effects = "predictor", reference = paste0("predictor,", levels(x$meta$predictor)[1]),
      random_effects = if (x$paired) "paired" else NULL,
      min_abundance = 0, min_prevalence = 0, plot_summary_plot = FALSE, plot_associations = FALSE,
      save_models = FALSE, cores = 1, verbosity = "ERROR")))
    r <- fit[[paste0("fit_data_", model)]]$results
    r <- r[r$metadata == "predictor", ]
    if (x$nlev == 2) {
      return(.da_result(x, r$feature, r$pval_individual, r$qval_individual, r$coef, label))
    }
    pm <- tapply(r$pval_individual, list(r$feature, r$value), function(v) v[1])
    p <- .min_bonferroni(pm)
    .da_result(x, rownames(pm), p, p.adjust(p, "BH"), NULL, label)
  }
}

# ---- zic: ZicoSeq (GUniFrac) -----------------------------------------------------------------
.da_zic <- function(count_table, predictor, paired = NULL, covars = NULL) {
  x <- .da_prep(count_table, predictor, paired)
  fit <- suppressWarnings(suppressMessages(GUniFrac::ZicoSeq(
    meta.dat = x$meta, feature.dat = x$counts, grp.name = "predictor", feature.dat.type = "count",
    prev.filter = 0, perm.no = 99, strata = if (x$paired) "paired" else NULL,
    verbose = FALSE, return.feature.dat = FALSE)))
  ids <- names(fit$p.raw)
  # ZicoSeq's coefficients are on its link scale (sqrt of proportions), not a log fold change
  .da_result(x, ids, fit$p.raw, fit$p.adj.fdr, NULL, "ZicoSeq (zic)")
}

# ---- adxs: ALDEx2 with a scale model (gamma = 0.5) -------------------------------------------
.da_adxs <- function(count_table, predictor, paired = NULL, covars = NULL) {
  x <- .da_prep(count_table, predictor, paired)
  counts <- round(x$counts)
  conds <- as.character(x$meta$predictor)
  paired_test <- FALSE
  if (x$paired && x$nlev == 2) {
    # ALDEx2's paired t-test pairs samples by position within each condition
    tab <- table(x$meta$paired, x$meta$predictor)
    if (all(tab == 1)) {
      ord <- order(factor(conds), x$meta$paired)   # the sorted text, as ALDEx2 orders it: the same columns whatever level is first
      counts <- counts[, ord]; conds <- conds[ord]; paired_test <- TRUE
    } else {
      warning("adxs: paired test needs one sample per subject in each group; running unpaired")
    }
  }
  two <- x$nlev == 2
  # ALDEx2's built-in scale model (scalar gamma) only handles two groups; with more groups the same
  # uncertainty (gamma = 0.5, no shift between groups) is given as an explicit scale matrix.
  gamma <- if (two) 0.5 else
    ALDEx2::aldex.makeScaleMatrix(gamma = 0.5, mu = rep(1, length(conds)), conditions = conds, mc.samples = 128)
  fit <- suppressWarnings(suppressMessages(ALDEx2::aldex(
    counts, conds, mc.samples = 128, test = if (two) "t" else "kw", effect = two,
    paired.test = paired_test, gamma = gamma, verbose = FALSE)))
  if (two && levels(factor(conds))[1] != levels(x$meta$predictor)[1]) fit$diff.btw <- -fit$diff.btw   # ALDEx2 sorts the text itself (Task 11e)
  if (two) {
    .da_result(x, rownames(fit), fit$we.ep, fit$we.eBH, fit$diff.btw, "ALDEx2 scale model (adxs)")
  } else {
    .da_result(x, rownames(fit), fit$kw.ep, fit$kw.eBH, NULL, "ALDEx2 scale model (adxs)")
  }
}

# ---- CPLM / ZICP / ZSCP / ZACP: Tweedieverse models (input is relative abundance) ---------------
# Paired fit (subject as random intercept), done here because Tweedieverse 5b45cd7 cannot do it: its
# fit.CPLM/ZICP/ZSCP/ZACP rebuild the mixed-model formula from all.vars() (fit_CPLM.R:54-56), which turns
# the offset(log(offset)) term into a plain covariate called "offset", and the results step then stops
# at `if (x == y)` (fit_CPLM.R:227). This fits the model Tweedieverse means to fit, per feature:
#   glmmTMB(expr ~ predictor + offset(log(offset)) + (1 | paired), family = tweedie(link = "log"))
# with zero inflation ~0 (CPLM), ~1 (ZICP), ~1 only above 30% zeros (ZSCP), or the lower-BIC fit of the
# two (ZACP). Then a Wald test per predictor level, BH, and Tweedieverse's median comparison, with
# Tweedieverse 5b45cd7's defaults. The Tweedie power is held in [1.01, 1.99], the range cpglm uses in
# the unpaired fit. Never raises: a failure returns list(table = NULL, error = <reason>).
.tweedie_bound_p <- c(1.01, 1.99)
.tweedie_paired <- function(x, base_model) {
  fail <- function(reason) list(table = NULL, error = reason)
  if (!requireNamespace("glmmTMB", quietly = TRUE)) return(fail("glmmTMB is not installed"))
  if (utils::packageVersion("glmmTMB") < "1.1.5") {
    return(fail("glmmTMB >= 1.1.5 is needed (it names the Tweedie power 'psi')"))
  }
  if (!is.function(get0("median_comparison_tweedie", envir = asNamespace("Tweedieverse"), inherits = FALSE))) {
    return(fail(paste0("Tweedieverse ", utils::packageVersion("Tweedieverse"), " has no median_comparison_tweedie()")))
  }
  feats <- t(x$counts)                                            # samples x features
  feats <- feats[, colSums(feats > 0) > 0, drop = FALSE]          # Tweedieverse's filters at the thresholds
  feats <- feats[, apply(feats, 2, stats::sd) > 0, drop = FALSE]  # FALAPhyl passes (abd, prev, var = 0)
  if (ncol(feats) == 0) return(fail("no feature varies across samples"))
  md <- data.frame(predictor = as.character(x$meta$predictor), paired = x$meta$paired,
                   offset = rowSums(feats))                       # Tweedieverse's default offset
  fml <- expr ~ predictor + offset(log(offset)) + (1 | paired)
  probe <- tryCatch(glmmTMB::fitTMB(glmmTMB::glmmTMB(fml, data = cbind(expr = feats[, 1], md),
                                                     family = glmmTMB::tweedie(link = "log"), doFit = FALSE),
                                    doOptim = FALSE), error = function(e) e)
  if (inherits(probe, "error")) return(fail(paste("glmmTMB could not set up the model:", conditionMessage(probe))))
  if (sum(names(probe$par) == "psi") != 1) {
    return(fail(paste0("glmmTMB ", utils::packageVersion("glmmTMB"), " has no Tweedie power parameter named 'psi'")))
  }
  fit_one <- function(dat, zi) {
    tryCatch({
      fam <- glmmTMB::tweedie(link = "log")
      obj <- glmmTMB::fitTMB(glmmTMB::glmmTMB(fml, data = dat, family = fam, ziformula = zi, doFit = FALSE),
                             doOptim = FALSE)
      is_psi <- names(obj$par) == "psi"                           # power = 1 + plogis(psi)
      ctrl <- glmmTMB::glmmTMBControl(optArgs = list(
        lower = ifelse(is_psi, stats::qlogis(.tweedie_bound_p[1] - 1), -Inf),
        upper = ifelse(is_psi, stats::qlogis(.tweedie_bound_p[2] - 1), Inf)))
      suppressWarnings(glmmTMB::glmmTMB(fml, data = dat, family = fam, ziformula = zi, control = ctrl))
    }, error = function(e) NULL)
  }
  rows <- lapply(colnames(feats), function(j) {
    dat <- cbind(expr = feats[, j], md)
    fit <- switch(base_model,
      CPLM = fit_one(dat, ~0),
      ZICP = fit_one(dat, ~1),
      ZSCP = fit_one(dat, if (mean(dat$expr == 0) <= 0.3) ~0 else ~1),
      ZACP = {
        a <- fit_one(dat, ~0); b <- fit_one(dat, ~1)
        # as Tweedieverse: a failed fit loses, else which.min(BIC), so an NA BIC loses too
        w <- if (is.null(a) || is.null(b)) integer(0) else which.min(c(stats::BIC(a), stats::BIC(b)))
        if (is.null(a) || (length(w) == 1 && w == 2)) b else a
      })
    if (is.null(fit)) return(NULL)
    cf <- tryCatch(suppressWarnings(coef(summary(fit))$cond), error = function(e) NULL)
    if (is.null(cf)) return(NULL)
    cf <- cf[startsWith(rownames(cf), "predictor"), , drop = FALSE]
    data.frame(feature = j, metadata = "predictor", value = sub("^predictor", "", rownames(cf)),
               coef = cf[, 1], stderr = cf[, 2], pval = cf[, 4], stringsAsFactors = FALSE)
  })
  tab <- do.call(rbind, rows)
  if (is.null(tab)) return(fail("the mixed model failed for every feature"))
  tab$qval <- stats::p.adjust(tab$pval, method = "BH")
  tab <- tab[!is.na(tab$qval), , drop = FALSE]
  if (nrow(tab) == 0) return(fail("no feature gave a p-value"))
  tab <- tab[order(tab$qval), , drop = FALSE]
  mc <- tryCatch(Tweedieverse::median_comparison_tweedie(
    data.frame(taxon = tab$feature, metadata = tab$metadata, effect_size = tab$coef, stderr = tab$stderr,
               pval = tab$pval, qval = tab$qval),
    p_cutoff = 0.95, subtract_median = FALSE, n_sims = 10000, median_threshold = 0), error = function(e) e)
  if (inherits(mc, "error")) return(fail(paste("Tweedieverse's median comparison failed:", conditionMessage(mc))))
  if (!is.data.frame(mc) || nrow(mc) != nrow(tab) || !all(c("coef_median", "pval_median") %in% names(mc)) ||
      !identical(as.character(mc$taxon), as.character(tab$feature))) {
    return(fail("Tweedieverse's median comparison did not return coef_median and pval_median for each feature in order"))
  }
  tab$coef <- mc$coef_median
  tab$pval <- mc$pval_median
  tab$qval <- stats::p.adjust(tab$pval, method = "BH")
  list(table = tab[order(tab$qval), , drop = FALSE], error = NULL)
}

.da_tweedie <- function(base_model) {
  function(count_table, predictor, paired = NULL, covars = NULL) {
    x <- .da_prep(count_table, predictor, paired)
    predictor_df <- data.frame(metadata = as.character(x$meta$predictor), row.names = rownames(x$meta))
    # One Tweedieverse run in a fresh temp folder. Returns list(table, error): table is NULL when the
    # run failed, and error is then a non-empty reason.
    run_once <- function(metadata) {
      output_dir <- tempfile(paste0("tweedieverse_", base_model, "_"))
      dir.create(output_dir, recursive = TRUE)
      on.exit(unlink(output_dir, recursive = TRUE), add = TRUE)
      args <- list(input_features = as.data.frame(x$counts), input_metadata = metadata,
                   output = output_dir, base_model = base_model,
                   abd_threshold = 0, prev_threshold = 0.0, var_threshold = 0, entropy_threshold = 0)
      err <- NULL
      tryCatch(do.call(Tweedieverse::Tweedieverse, args),
               error = function(e) err <<- conditionMessage(e))
      if (!is.null(err) && !nzchar(trimws(err))) err <- "no error message (see Tweedieverse log above)"
      fail <- function(reason) list(table = NULL, error = reason)
      # A problem with all_results.tsv; an error Tweedieverse also raised is added to the reason.
      fail_results <- function(reason) fail(if (is.null(err)) reason else paste0(reason, "; it also raised: ", err))
      results_file <- file.path(output_dir, "all_results.tsv")
      if (!file.exists(results_file)) return(fail(if (is.null(err)) "no all_results.tsv was written" else err))
      tab <- tryCatch(utils::read.delim(results_file, check.names = FALSE, stringsAsFactors = FALSE),
                      error = function(e) e)
      if (inherits(tab, "error")) return(fail_results(paste("could not read all_results.tsv:", conditionMessage(tab))))
      if (!all(c("feature", "pval") %in% colnames(tab))) {
        return(fail_results("all_results.tsv has an unexpected structure (no feature and pval columns)"))
      }
      if (nrow(tab) == 0) return(fail_results("Tweedieverse returned no results (every feature failed)"))
      list(table = tab, error = err)
    }
    label <- base_model
    paired_error <- NULL
    if (x$paired) {
      print(paste("Running", base_model, "with the subject as random effect (glmmTMB)"))
      run <- tryCatch(.tweedie_paired(x, base_model),   # an unforeseen error falls back too, with its reason
                      error = function(e) list(table = NULL, error = paste0("unexpected error: ",
                        if (nzchar(trimws(conditionMessage(e)))) conditionMessage(e) else "no error message")))
      if (is.null(run$table)) {
        paired_error <- run$error
        message("WARNING: the paired ", base_model, " fit (glmmTMB, subject as random effect) failed (",
                paired_error, "); refitting with Tweedieverse without the random effect. Method is labelled '",
                base_model, " (unpaired fallback)'.")
        label <- paste0(base_model, " (unpaired fallback)")
        run <- run_once(predictor_df)
      }
    } else {
      print(paste("Running Tweedieverse", base_model))
      run <- run_once(predictor_df)
    }
    if (is.null(run$table)) {
      stop("Tweedieverse ", base_model, " failed: ", run$error,
           if (!is.null(paired_error)) paste0(" (the paired fit had failed first: ", paired_error, ")"),
           call. = FALSE)
    }
    myTable <- run$table
    # all_results.tsv is ordered by q-value; the first row per feature is kept
    myTable <- myTable[!duplicated(myTable$feature), ]
    lfc <- if ("coef" %in% colnames(myTable)) myTable$coef else NULL
    if (!is.null(lfc) && x$nlev == 2 && "value" %in% colnames(myTable))   # the level of each coefficient: Tweedieverse and glmmTMB
      lfc <- ifelse(myTable$value == levels(x$meta$predictor)[1], -lfc, lfc)   # sort the text themselves (Task 11e)
    out <- .da_result(x, myTable$feature, myTable$pval, NULL, lfc, label)
    # features Tweedieverse did not report stay at pval = 1; FDR over all features as before
    out$pval.adj <- p.adjust(out$pval, method = "fdr")
    out
  }
}

falaphyl_custom_methods <- list(
  abc2 = .da_abc2,
  lin  = .da_lin,
  ma3a = .da_maaslin3("abundance"),
  ma3p = .da_maaslin3("prevalence"),
  zic  = .da_zic,
  adxs = .da_adxs,
  CPLM = .da_tweedie("CPLM"),
  ZICP = .da_tweedie("ZICP"),
  ZSCP = .da_tweedie("ZSCP"),
  ZACP = .da_tweedie("ZACP")
)

# Tweedieverse codes work on relative abundances; the others on counts.
.custom_input <- function(df, code) {
  if (code %in% .tweedie_codes) {
    print("Creating relative abundances of the samples.")
    return(apply(df, 2, function(x) x / sum(x)))
  }
  df
}

# Run one custom method on the real data (the "diff" output table).
run_custom_DA <- function(df, vec, code, paired = NULL) {
  check_da_method(code)
  if (!code %in% names(falaphyl_custom_methods)) stop("Unknown custom DA method: ", code, call. = FALSE)
  print(paste0("Running ", code))
  res <- falaphyl_custom_methods[[code]](.custom_input(df, code), vec, paired, NULL)
  if (!all(c("pval", "Feature", "Method") %in% colnames(res))) {
    stop("The following columns has to be present in output: pval, Feature and Method")
  }
  res
}

# Spike-in evaluation of one custom method with DAtest::testDA (the effect-size output table).
# The table is DAtest's own testDA()$table (Method, AUC, FPR, FDR, Power, Run), computed exactly as
# for the built-in methods: pROC AUC on raw p-values, FPR as the share of non-spiked features with
# raw p <= 0.05, FDR and Power at pval.adj <= 0.1, where pval.adj is the BH adjustment DA.zzz applies
# to every zzz method.
#
# kru runs alongside the custom method. testDA() skips its pruneTests() step when "zzz" is among the
# tests, so kru stays even for a two-level predictor (every pairwise comparison FALAPhyl makes). The
# built-in codes are not like this: for them DA_effectsize.R and DApair_effectsize.R call
# testDA(tests = c("kru", code)), and pruneTests() drops kru for a two-level predictor, so they run alone.
# DAtest turns an error in one run of one test into a NULL result and drops it, but a run with no
# surviving test at all makes testDA itself abort ("task N failed - non-numeric argument to binary
# operator"). With kru present, a run where the custom method failed simply has no row for it. The kru
# rows are then removed, so the output holds only the custom method. Each failure is reported on
# stderr with the method's own error, since DAtest discards it.
#
# cores = 1 is required, so never pass a `cores` argument through. It keeps every call of the method
# in this R process, where the wrapper's `<<-` updates land: the failure reports, and `labels`, the
# method's own Method labels, which decide the rows that are kept. Under a parallel backend those
# updates would happen in the workers: failures would go unreported, `labels` would stay empty, and
# every row would be dropped (the job would then stop with "failed in all 0 spike-in runs").
run_custom_testDA <- function(df, vec, code, effectSize, paired = NULL, R = 20) {
  check_da_method(code)
  if (!code %in% names(falaphyl_custom_methods)) stop("Unknown custom DA method: ", code, call. = FALSE)
  fun <- falaphyl_custom_methods[[code]]
  calls <- 0
  errors <- character()
  labels <- character()
  logged <- function(count_table, predictor, paired = NULL, covars = NULL) {
    calls <<- calls + 1
    tryCatch({
      r <- fun(count_table, predictor, paired, covars)
      if (!all(c("pval", "Feature", "Method") %in% colnames(r))) {
        stop("output lacks the pval, Feature and Method columns")
      }
      labels <<- union(labels, as.character(r$Method[1]))
      r
    }, error = function(e) {
      msg <- conditionMessage(e)
      if (!nzchar(trimws(msg))) msg <- "no error message (see the log above)"
      errors <<- c(errors, msg)
      # leading newline: DAtest's progress bar leaves the cursor mid-line
      message("\nWARNING: ", code, " failed in spike-in run ", calls, " (", msg, "); DAtest drops this run.")
      stop(e)
    })
  }
  res <- DAtest::testDA(data = .custom_input(df, code), predictor = vec, paired = paired,
                        tests = c("kru", "zzz"), args = list(zzz = list(FUN = logged)),
                        relative = !(code %in% .tweedie_codes), cores = 1, effectSize = effectSize, R = R)
  # The method's rows are told apart from kru's by their Method label alone
  if (.kru_label %in% labels) {
    stop(code, " labels its results '", .kru_label, "', which is DAtest's own label for kru (run alongside it), ",
         "so its rows can't be told apart from kru's. Give the method another Method label.", call. = FALSE)
  }
  tab <- as.data.frame(res$table)
  tab <- tab[tab$Method %in% labels, , drop = FALSE]
  if (nrow(tab) == 0) {
    stop(code, " failed in all ", calls, " spike-in runs; first error: ",
         if (length(errors)) errors[1] else "unknown (no error was caught)", call. = FALSE)
  }
  if (length(errors)) {
    message("WARNING: ", code, " failed in ", length(errors), " of ", calls,
            " spike-in runs; the table has ", nrow(tab), " runs.")
  }
  rownames(tab) <- NULL
  tab
}
