# The C++ path of computeCommunProb() (R/zzz_autozyme.R) against the original
# R code it replaces, which options(CellChat.fast = FALSE) selects.
make_cellchat <- function(seed = 42, n_cells = 200L, n_groups = 4L, n_genes = 400L) {
  DB <- CellChat::CellChatDB.human
  set.seed(seed)
  genes <- unique(c(DB$interaction$ligand, DB$interaction$receptor,
                    unlist(DB$complex), unlist(DB$cofactor)))
  genes <- sample(genes[nzchar(genes) & genes %in% DB$geneInfo$Symbol], n_genes)
  grp <- factor(paste0("G", sample.int(n_groups, n_cells, replace = TRUE)))
  lam <- matrix(rgamma(n_genes * n_groups, 0.4, 0.5), n_genes, n_groups)
  cnt <- matrix(rpois(n_genes * n_cells, lam[, as.integer(grp)]), n_genes, n_cells,
                dimnames = list(genes, paste0("c", seq_len(n_cells))))
  x <- Matrix::Matrix(log1p(t(t(cnt) / pmax(colSums(cnt), 1)) * 1e4), sparse = TRUE)
  meta <- data.frame(labels = grp, samples = factor("sample1"), row.names = colnames(x))
  cc <- suppressMessages(createCellChat(object = x, meta = meta, group.by = "labels"))
  cc@DB <- DB
  cc <- subsetData(cc)
  cc <- suppressMessages(identifyOverExpressedGenes(cc))
  suppressMessages(identifyOverExpressedInteractions(cc))
}

run_both <- function(cc, ...) {
  run <- function(fast) {
    old <- options(CellChat.fast = fast)
    on.exit(options(old))
    invisible(capture.output(out <- computeCommunProb(cc, ...)))
    list(net = out@net, param = out@options$parameter, rng = .Random.seed)
  }
  list(fast = run(TRUE), orig = run(FALSE))
}

expect_same_result <- function(r) {
  expect_identical(r$fast$net, r$orig$net)
  expect_identical(r$fast$param, r$orig$param)
  expect_identical(r$fast$rng, r$orig$rng)
}

cc <- make_cellchat()

test_that("fast path matches the original code with default settings", {
  expect_same_result(run_both(cc, nboot = 20))
})

test_that("fast path matches with another seed and Hill parameters", {
  expect_same_result(run_both(cc, nboot = 20, seed.use = 7L, Kh = 1, n = 2))
})

test_that("fast path matches with 1 and 2 threads", {
  for (th in 1:2) {
    old <- options(CellChat.threads = th)
    expect_same_result(run_both(cc, nboot = 20))
    options(old)
  }
})

test_that("non-triMean types run the original code", {
  r <- run_both(cc, type = "truncatedMean", nboot = 10)
  expect_identical(r$fast$net, r$orig$net)
})
