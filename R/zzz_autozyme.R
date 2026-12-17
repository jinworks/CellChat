# AutoZyme replacement for computeCommunProb.
#
# computeCommunProb below replaces the CellChat function of the same name.
# This file is collated last, so its definition wins; the original function in
# R/modeling.R stays as the fallback.
#
# The code is the kept AutoZyme implementation (task test_cellchat),
# unchanged apart from packaging: calls go to this package's functions
# directly, the thread budget and the on/off switch use this package's
# option names, and the opt-in scBLAS outer-product path is left out. Inputs
# the implementation was not built for (type other than "triMean",
# population.size = TRUE, spatial data) go to the original function. C++
# kernels are in src/CellChat_autozyme.cpp.
#
# For datatype = "RNA" with type = "triMean" the fast path:
#   (a) computes the per-group trimean with the C++ kernel
#       cpp_aggregate_triMean (type-7 quantile via nth_element),
#   (b) computes the nboot permutation averages in one batched, OpenMP-
#       parallel call (cpp_aggregate_triMean_boot) from the same
#       set.seed(seed.use) permutation matrix as upstream,
#   (c) precomputes ligand/receptor/complex/cofactor row indices once and
#       restricts the data to genes some L-R pair references,
#   (d) computes the probability outer product (cpp_outer_Pnull) and the
#       per-pair, per-permutation comparisons (cpp_unified_inner) in C++.

# Upstream version still needed as the fallback.
.upstream_computeCommunProb <- computeCommunProb

# options(CellChat.fast = FALSE), or the environment variable
# CELLCHAT_FAST=0, sends every call to the upstream implementation.
.cellchat_fast_enabled <- function() {
  opt <- getOption("CellChat.fast", NULL)
  if (!is.null(opt)) return(isTRUE(opt))
  env <- tolower(Sys.getenv("CELLCHAT_FAST", unset = ""))
  !(env %in% c("0", "false", "no", "off"))
}

# Thread budget for the OpenMP kernels: options(CellChat.threads = n),
# else OMP_NUM_THREADS, else min(4, physical cores).
.cellchat_fast_threads <- function() {
  opt <- suppressWarnings(as.integer(getOption("CellChat.threads", NA)))
  if (!is.na(opt) && opt >= 1L) return(opt)
  env <- suppressWarnings(as.integer(Sys.getenv("OMP_NUM_THREADS", unset = "")))
  if (!is.na(env) && env >= 1L) return(env)
  cores <- tryCatch(parallel::detectCores(logical = FALSE),
                    error = function(e) NA_integer_)
  if (is.na(cores) || cores < 1L) cores <- 1L
  max(1L, min(4L, as.integer(cores)))
}

.cellchat_fast_enter_threads <- function() {
  vars <- c("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS",
            "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS")
  old_env <- Sys.getenv(vars, unset = NA_character_)
  old_blas <- NULL
  if (requireNamespace("RhpcBLASctl", quietly = TRUE)) {
    old_blas <- list(
      blas = tryCatch(RhpcBLASctl::blas_get_num_procs(), error = function(e) NA_integer_),
      omp  = tryCatch(RhpcBLASctl::omp_get_max_threads(), error = function(e) NA_integer_)
    )
  }
  n <- .cellchat_fast_threads()
  args <- as.list(rep(as.character(n), length(vars)))
  names(args) <- vars
  do.call(Sys.setenv, args)
  if (requireNamespace("RhpcBLASctl", quietly = TRUE)) {
    RhpcBLASctl::blas_set_num_threads(n)
    RhpcBLASctl::omp_set_num_threads(n)
  }
  list(vars = vars, env = old_env, blas = old_blas)
}

.cellchat_fast_exit_threads <- function(state) {
  restore_env <- as.list(state$env[!is.na(state$env)])
  unset_env <- state$vars[is.na(state$env)]
  if (length(restore_env) > 0L) do.call(Sys.setenv, restore_env)
  if (length(unset_env) > 0L) Sys.unsetenv(unset_env)
  if (!is.null(state$blas) && requireNamespace("RhpcBLASctl", quietly = TRUE)) {
    if (!is.na(state$blas$blas)) RhpcBLASctl::blas_set_num_threads(state$blas$blas)
    if (!is.na(state$blas$omp))  RhpcBLASctl::omp_set_num_threads(state$blas$omp)
  }
}

# -- fast_aggregate_triMean (Rcpp dispatcher) ------------------------------
.cellchat_fast_aggregate_triMean <- function(data, group) {
  lvls <- levels(group)
  ng <- length(lvls)
  m <- cpp_aggregate_triMean(data, as.integer(group), ng)
  dimnames(m) <- list(rownames(data), lvls)
  m
}

# -- fast_computeCommunProb ------------------------------------------------
computeCommunProb <- function(object,
                                   type = c("triMean", "truncatedMean",
                                            "thresholdedMean", "median"),
                                   trim = 0.1, LR.use = NULL,
                                   raw.use = TRUE, population.size = FALSE,
                                   distance.use = TRUE,
                                   interaction.range = 250,
                                   scale.distance = 0.01,
                                   k.min = 10,
                                   contact.dependent = TRUE,
                                   contact.range = NULL,
                                   contact.knn.k = NULL,
                                   contact.dependent.forced = FALSE,
                                   do.symmetric = TRUE,
                                   nboot = 100, seed.use = 1L,
                                   Kh = 0.5, n = 1) {
  # Switch for sending every call to upstream (see .cellchat_fast_enabled).
  if (!.cellchat_fast_enabled()) {
    return(.upstream_computeCommunProb(
      object = object, type = type, trim = trim, LR.use = LR.use,
      raw.use = raw.use, population.size = population.size,
      distance.use = distance.use, interaction.range = interaction.range,
      scale.distance = scale.distance, k.min = k.min,
      contact.dependent = contact.dependent, contact.range = contact.range,
      contact.knn.k = contact.knn.k,
      contact.dependent.forced = contact.dependent.forced,
      do.symmetric = do.symmetric, nboot = nboot, seed.use = seed.use,
      Kh = Kh, n = n))
  }

  .cellchat_thread_state <- .cellchat_fast_enter_threads()
  on.exit(.cellchat_fast_exit_threads(.cellchat_thread_state), add = TRUE)

  type <- match.arg(type)
  # The fast bootstrap aggregator computes the permutation null with triMean
  # regardless of `type` (only the non-bootstrap aggregator dispatches FunMean),
  # so a non-triMean type yields a correct net$prob but a WRONG net$pval.
  # Delegate any non-triMean averaging fn to upstream.
  if (type != "triMean") {
    return(.upstream_computeCommunProb(
      object = object, type = type, trim = trim, LR.use = LR.use,
      raw.use = raw.use, population.size = population.size,
      distance.use = distance.use, interaction.range = interaction.range,
      scale.distance = scale.distance, k.min = k.min,
      contact.dependent = contact.dependent, contact.range = contact.range,
      contact.knn.k = contact.knn.k,
      contact.dependent.forced = contact.dependent.forced,
      do.symmetric = do.symmetric, nboot = nboot, seed.use = seed.use,
      Kh = Kh, n = n))
  }
  cat(type, "is used for calculating the average gene expression per cell group.", "\n")
  FunMean <- switch(type,
                    triMean         = triMean,
                    truncatedMean   = function(x) mean(x, trim = trim, na.rm = TRUE),
                    thresholdedMean = function(x) thresholdedMean(x, trim = trim, na.rm = TRUE),
                    median          = function(x) stats::median(x, na.rm = TRUE))

  if (raw.use) {
    data <- as.matrix(object@data.signaling)
  } else {
    data <- as.matrix(object@data.smooth)
  }
  if (is.null(LR.use)) {
    pairLR.use <- object@LR$LRsig
  } else {
    if (length(unique(LR.use$annotation)) > 1) {
      LR.use$annotation <- factor(LR.use$annotation,
                                  levels = c("Secreted Signaling", "ECM-Receptor",
                                             "Non-protein Signaling",
                                             "Cell-Cell Contact"))
      LR.use <- LR.use[order(LR.use$annotation), , drop = FALSE]
      LR.use$annotation <- as.character(LR.use$annotation)
    }
    pairLR.use <- LR.use
  }
  complex_input  <- object@DB$complex
  cofactor_input <- object@DB$cofactor

  ptm <- Sys.time()

  pairLRsig  <- pairLR.use
  group      <- object@idents
  geneL      <- as.character(pairLRsig$ligand)
  geneR      <- as.character(pairLRsig$receptor)
  nLR        <- nrow(pairLRsig)
  numCluster <- nlevels(group)
  if (numCluster != length(unique(group))) {
    stop("Please check `unique(object@idents)` and ensure factor levels match the data.")
  }

  data.use <- data / max(data)

  # Round 31: filter data.use to only the genes referenced by some LR
  # (L, R, complex subunits, cofactor cofactors). Unreferenced rows do not
  # contribute to Prob/Pval, so the aggregator can skip them. At the large
  # tier this drops ngenes from 1409 → ~1000 (~30% aggregator savings).
  {
    .all_orig_rows <- rownames(data.use)
    .ref <- character(0)
    .ref <- c(.ref, geneL[geneL %in% .all_orig_rows])
    .ref <- c(.ref, geneR[geneR %in% .all_orig_rows])
    .subcols <- grepl("^subunit", colnames(complex_input))
    .complex_genes <- unique(c(geneL[!geneL %in% .all_orig_rows],
                               geneR[!geneR %in% .all_orig_rows]))
    .complex_genes <- .complex_genes[.complex_genes %in% rownames(complex_input)]
    if (length(.complex_genes) > 0L) {
      .blk <- as.matrix(complex_input[.complex_genes, .subcols, drop = FALSE])
      .subs <- unique(as.character(.blk))
      .ref <- c(.ref, .subs[.subs != "" & .subs %in% .all_orig_rows])
    }
    .cofcols <- grepl("^cofactor", colnames(cofactor_input))
    .lkps <- unique(c(pairLRsig$co_A_receptor, pairLRsig$co_I_receptor,
                      pairLRsig$agonist, pairLRsig$antagonist))
    .lkps <- .lkps[!is.na(.lkps) & .lkps != "" & .lkps %in% rownames(cofactor_input)]
    if (length(.lkps) > 0L) {
      .blk <- as.matrix(cofactor_input[.lkps, .cofcols, drop = FALSE])
      .cof <- unique(as.character(.blk))
      .ref <- c(.ref, .cof[.cof != "" & .cof %in% .all_orig_rows])
    }
    .ref <- unique(.ref)
    if (length(.ref) > 0L && length(.ref) < length(.all_orig_rows)) {
      data.use <- data.use[.ref, , drop = FALSE]
    }
  }

  # Round 4/12: Rcpp triMean kernel; fall through to upstream slow path for
  # non-triMean modes (R-level aggregator + per-bootstrap aggregate calls).
  if (type == "triMean") {
    data.use.avg <- .cellchat_fast_aggregate_triMean(data.use, group)
  } else {
    data.use.avg <- stats::aggregate(t(data.use), list(group), FUN = FunMean)
    data.use.avg <- t(data.use.avg[, -1])
    colnames(data.use.avg) <- levels(group)
  }

  # Round 19/21: precompute simple-gene row indices for L and R, and the
  # complex-gene subunit row indices once. Reused by fast_outer_LR_early and
  # by the inner-kernel sub lists below.
  L_idx <- match(geneL, rownames(data.use.avg))
  R_idx <- match(geneR, rownames(data.use.avg))
  .subunit_cols_local <- grepl("^subunit", colnames(complex_input))
  .complex_subs_helper <- function(gn) {
    if (!gn %in% rownames(complex_input)) return(NULL)
    v <- unlist(complex_input[gn, .subunit_cols_local, drop = FALSE], use.names = FALSE)
    v[v != ""]
  }
  complex_L_subs <- vector("list", nLR)
  complex_R_subs <- vector("list", nLR)
  for (i in seq_len(nLR)) {
    if (is.na(L_idx[i])) complex_L_subs[[i]] <- .complex_subs_helper(geneL[i])
    if (is.na(R_idx[i])) complex_R_subs[[i]] <- .complex_subs_helper(geneR[i])
  }
  rownames_dav <- rownames(data.use.avg)
  complex_L_idx <- vector("list", nLR)
  complex_R_idx <- vector("list", nLR)
  for (i in seq_len(nLR)) {
    if (!is.null(complex_L_subs[[i]])) {
      idx <- match(complex_L_subs[[i]], rownames_dav)
      complex_L_idx[[i]] <- idx[!is.na(idx)]
    }
    if (!is.null(complex_R_subs[[i]])) {
      idx <- match(complex_R_subs[[i]], rownames_dav)
      complex_R_idx[[i]] <- idx[!is.na(idx)]
    }
  }

  # Inline computeExpr_LR replacement, length-1 form.
  fast_outer_LR_early <- function(geneLR, data, simple_idx, complex_idx_list) {
    nLR_in <- length(geneLR)
    nC_in  <- ncol(data)
    out <- matrix(NA_real_, nrow = nLR_in, ncol = nC_in)
    not_na <- !is.na(simple_idx)
    if (any(not_na)) out[not_na, ] <- data[simple_idx[not_na], ]
    for (i in which(!not_na)) {
      avail_idx <- complex_idx_list[[i]]
      # geometricMean() also for one-subunit complexes, as upstream does.
      if (length(avail_idx) >= 1L) {
        out[i, ] <- geometricMean(data[avail_idx, , drop = FALSE])
      }
    }
    out
  }
  dataLavg <- fast_outer_LR_early(geneL, data.use.avg, L_idx, complex_L_idx)
  dataRavg <- fast_outer_LR_early(geneR, data.use.avg, R_idx, complex_R_idx)
  dataRavg.co.A.receptor <- computeExpr_coreceptor(
    cofactor_input, data.use.avg, pairLRsig, type = "A")
  dataRavg.co.I.receptor <- computeExpr_coreceptor(
    cofactor_input, data.use.avg, pairLRsig, type = "I")
  dataRavg <- dataRavg * dataRavg.co.A.receptor / dataRavg.co.I.receptor

  index.agonist    <- which(!is.na(pairLRsig$agonist)    & pairLRsig$agonist    != "")
  index.antagonist <- which(!is.na(pairLRsig$antagonist) & pairLRsig$antagonist != "")

  if (!is.null(object@options$datatype) && object@options$datatype != "RNA") {
    # spatial / contact branches not in the fast rewrite — defer to upstream.
    return(.upstream_computeCommunProb(
      object = object, type = type, trim = trim, LR.use = LR.use,
      raw.use = raw.use, population.size = population.size,
      distance.use = distance.use, interaction.range = interaction.range,
      scale.distance = scale.distance, k.min = k.min,
      contact.dependent = contact.dependent, contact.range = contact.range,
      contact.knn.k = contact.knn.k,
      contact.dependent.forced = contact.dependent.forced,
      do.symmetric = do.symmetric, nboot = nboot, seed.use = seed.use,
      Kh = Kh, n = n))
  }
  print(paste0(">>> Run CellChat on sc/snRNA-seq data <<< [", Sys.time(), "]"))

  nC <- ncol(data.use)
  Prob <- array(0, dim = c(numCluster, numCluster, nLR))
  Pval <- array(0, dim = c(numCluster, numCluster, nLR))

  set.seed(seed.use)
  permutation <- replicate(nboot, sample.int(nC, size = nC))

  # Round 12: batched bootstrap aggregator. One C++ call → tensor directly.
  if (type == "triMean") {
    boot_tensor <- cpp_aggregate_triMean_boot(
      data.use, as.integer(group), nlevels(group), permutation)
    dim(boot_tensor) <- c(nrow(data.use), nlevels(group), nboot)
    data.use.avg.boot <- NULL
  } else {
    data.use.avg.boot <- vector("list", nboot)
    for (nE in seq_len(nboot)) {
      data.use.avg.boot[[nE]] <- .cellchat_fast_aggregate_triMean(
        data.use, group[permutation[, nE]])
    }
    boot_tensor <- NULL
  }

  has_coA <- !is.na(pairLRsig$co_A_receptor) & pairLRsig$co_A_receptor != ""
  has_coI <- !is.na(pairLRsig$co_I_receptor) & pairLRsig$co_I_receptor != ""
  is_agonist    <- logical(nLR); is_agonist[index.agonist]       <- TRUE
  is_antagonist <- logical(nLR); is_antagonist[index.antagonist] <- TRUE

  # Cofactor-subunit name vectors per LR, pre-cached for the agonist/
  # antagonist outer factors below (matches upstream's
  # computeExpr_coreceptor / _agonist / _antagonist).
  .cofactor_cols <- grepl("^cofactor", colnames(cofactor_input))
  fast_coreceptor_subs <- function(coreceptor_name) {
    if (is.na(coreceptor_name) || coreceptor_name == "" ||
        !coreceptor_name %in% rownames(cofactor_input)) return(NULL)
    v <- unlist(cofactor_input[coreceptor_name, .cofactor_cols, drop = FALSE],
                use.names = FALSE)
    v <- v[v != ""]
    if (length(v) == 0L) NULL else v
  }
  cofactor_A_subs <- vector("list", nLR)
  cofactor_I_subs <- vector("list", nLR)
  for (i in seq_len(nLR)) {
    if (has_coA[i]) cofactor_A_subs[[i]] <- fast_coreceptor_subs(pairLRsig$co_A_receptor[i])
    if (has_coI[i]) cofactor_I_subs[[i]] <- fast_coreceptor_subs(pairLRsig$co_I_receptor[i])
  }
  agonist_subs    <- vector("list", nLR)
  antagonist_subs <- vector("list", nLR)
  for (i in seq_len(nLR)) {
    if (is_agonist[i])    agonist_subs[[i]]    <- fast_coreceptor_subs(pairLRsig$agonist[i])
    if (is_antagonist[i]) antagonist_subs[[i]] <- fast_coreceptor_subs(pairLRsig$antagonist[i])
  }
  ones_1xclus <- matrix(1, nrow = 1L, ncol = numCluster)
  Kh_n_outer  <- Kh^n
  fast_agonist_vec <- function(data, cached_subs, Kh_n, n, numCluster) {
    if (is.null(cached_subs)) return(ones_1xclus)
    avail <- intersect(cached_subs, rownames(data))
    if (length(avail) == 0L) return(ones_1xclus)
    da <- data[avail, , drop = FALSE]
    if (n == 1) hill <- da / (Kh_n + da) else { dn <- da^n; hill <- dn / (Kh_n + dn) }
    if (length(avail) == 1L) {
      matrix(1 + hill, nrow = 1L, ncol = numCluster)
    } else {
      matrix(apply(1 + hill, 2, prod), nrow = 1L, ncol = numCluster)
    }
  }
  fast_antagonist_vec <- function(data, cached_subs, Kh_n, n, numCluster) {
    if (is.null(cached_subs)) return(ones_1xclus)
    avail <- intersect(cached_subs, rownames(data))
    if (length(avail) == 0L) return(ones_1xclus)
    da <- data[avail, , drop = FALSE]
    if (n == 1) anti <- Kh_n / (Kh_n + da) else { dn <- da^n; anti <- Kh_n / (Kh_n + dn) }
    if (length(avail) == 1L) {
      matrix(anti, nrow = 1L, ncol = numCluster)
    } else {
      matrix(apply(anti, 2, prod), nrow = 1L, ncol = numCluster)
    }
  }

  # Subunit-index lists (0-indexed) per LR for the unified inner kernel.
  to_idx_vec <- function(name_vec) {
    if (is.null(name_vec) || length(name_vec) == 0L) return(integer(0))
    idx <- match(name_vec, rownames_dav)
    idx <- idx[!is.na(idx)]
    as.integer(idx - 1L)
  }
  Lsubs_list   <- vector("list", nLR)
  Rsubs_list   <- vector("list", nLR)
  coAsubs_list <- vector("list", nLR)
  coIsubs_list <- vector("list", nLR)
  agsubs_list  <- vector("list", nLR)
  antsubs_list <- vector("list", nLR)
  for (i in seq_len(nLR)) {
    Lsubs_list[[i]]  <- if (!is.na(L_idx[i])) as.integer(L_idx[i] - 1L) else as.integer(complex_L_idx[[i]] - 1L)
    Rsubs_list[[i]]  <- if (!is.na(R_idx[i])) as.integer(R_idx[i] - 1L) else as.integer(complex_R_idx[[i]] - 1L)
    coAsubs_list[[i]] <- if (has_coA[i])      to_idx_vec(cofactor_A_subs[[i]]) else integer(0)
    coIsubs_list[[i]] <- if (has_coI[i])      to_idx_vec(cofactor_I_subs[[i]]) else integer(0)
    agsubs_list[[i]]  <- if (is_agonist[i])   to_idx_vec(agonist_subs[[i]])    else integer(0)
    antsubs_list[[i]] <- if (is_antagonist[i]) to_idx_vec(antagonist_subs[[i]]) else integer(0)
  }

  if (population.size) {
    return(.upstream_computeCommunProb(
      object = object, type = type, trim = trim, LR.use = LR.use,
      raw.use = raw.use, population.size = population.size,
      distance.use = distance.use, interaction.range = interaction.range,
      scale.distance = scale.distance, k.min = k.min,
      contact.dependent = contact.dependent, contact.range = contact.range,
      contact.knn.k = contact.knn.k,
      contact.dependent.forced = contact.dependent.forced,
      do.symmetric = do.symmetric, nboot = nboot, seed.use = seed.use,
      Kh = Kh, n = n))
  }

  # Round 17: Pnull (= Prob) via OMP-parallel outer product.
  agonist_T_outer    <- matrix(1, nrow = numCluster, ncol = nLR)
  antagonist_T_outer <- matrix(1, nrow = numCluster, ncol = nLR)
  for (i in seq_len(nLR)) {
    if (is_agonist[i])    agonist_T_outer[, i]    <- as.numeric(fast_agonist_vec(   data.use.avg, agonist_subs[[i]],    Kh_n_outer, n, numCluster))
    if (is_antagonist[i]) antagonist_T_outer[, i] <- as.numeric(fast_antagonist_vec(data.use.avg, antagonist_subs[[i]], Kh_n_outer, n, numCluster))
  }
  dataLavg_T <- t(dataLavg)
  dataRavg_T <- t(dataRavg)
  Prob_flat <- cpp_outer_Pnull(dataLavg_T, dataRavg_T,
                               agonist_T_outer, antagonist_T_outer,
                               nLR, numCluster, Kh, n)
  Prob <- array(Prob_flat, dim = c(numCluster, numCluster, nLR))
  Pnull_arr <- Prob

  ngenes_sig <- nrow(data.use.avg)
  if (is.null(boot_tensor)) {
    boot_tensor <- array(0, dim = c(ngenes_sig, numCluster, nboot))
    for (nE in seq_len(nboot)) boot_tensor[, , nE] <- data.use.avg.boot[[nE]]
  }

  flatten_subs <- function(lst) {
    sizes <- lengths(lst)
    list(flat = as.integer(unlist(lst)),
         off  = as.integer(c(0, cumsum(sizes))))
  }
  L_fo   <- flatten_subs(Lsubs_list)
  R_fo   <- flatten_subs(Rsubs_list)
  coA_fo <- flatten_subs(coAsubs_list)
  coI_fo <- flatten_subs(coIsubs_list)
  ag_fo  <- flatten_subs(agsubs_list)
  ant_fo <- flatten_subs(antsubs_list)

  nR_flat <- cpp_unified_inner(boot_tensor, ngenes_sig, numCluster, nboot,
                               L_fo$flat,   L_fo$off,
                               R_fo$flat,   R_fo$off,
                               as.integer(is.na(L_idx)), as.integer(is.na(R_idx)),
                               coA_fo$flat, coA_fo$off,
                               coI_fo$flat, coI_fo$off,
                               ag_fo$flat,  ag_fo$off,
                               ant_fo$flat, ant_fo$off,
                               Pnull_arr, nLR, Kh, n)
  nR_arr <- array(nR_flat, dim = c(numCluster, numCluster, nLR))
  Pval <- nR_arr / nboot
  Pval[Prob == 0] <- 1
  dimnames(Prob) <- list(levels(group), levels(group), rownames(pairLRsig))
  dimnames(Pval) <- dimnames(Prob)
  net <- list("prob" = Prob, "pval" = Pval)
  execution.time <- Sys.time() - ptm
  object@options$run.time <- as.numeric(execution.time, units = "secs")
  object@options$parameter <- list(
    type.mean = type, trim = trim, raw.use = raw.use,
    population.size = population.size, nboot = nboot, seed.use = seed.use,
    Kh = Kh, n = n,
    # Upstream records these as NULL for datatype = "RNA".
    distance.use = NULL, interaction.range = NULL,
    ratio = NULL, tol = NULL, k.min = NULL,
    contact.dependent = FALSE, contact.range = NULL,
    contact.knn.k = NULL, contact.dependent.forced = FALSE)
  object@net <- net
  print(paste0(">>> CellChat inference is done. Parameter values are stored in `object@options$parameter` <<< [", Sys.time(), "]"))
  object
}
