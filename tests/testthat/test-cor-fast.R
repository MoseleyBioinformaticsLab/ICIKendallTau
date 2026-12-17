test_that("other correlations work", {
  set.seed(1234)
  x = matrix(rnorm(400), nrow = 100, ncol = 4)
  colnames(x) = paste0("s", seq(1, ncol(x)))

  p_res = cor_fast(x, method = "pearson")
  s_res = cor_fast(x, method = "spearman")

  expect_gt(s_res$pvalue[2, 1], p_res$pvalue[2, 1])

  expect_equal(ncol(p_res$pvalue), 4)

  base_pearson = cor(x, method = "pearson")
  test_pearson = stats::cor.test(x[, 1], x[, 2], method = "pearson")

  expect_equal(p_res$rho, base_pearson)
  expect_equal(p_res$rho[2, 1], test_pearson[["estimate"]][[1]])
  expect_equal(p_res$pvalue[2, 1], test_pearson[["p.value"]])

  base_spearman = cor(x, method = "spearman")
  test_spearman = stats::cor.test(x[, 1], x[, 2], method = "spearman")
  expect_equal(s_res$rho, base_spearman)
  expect_equal(s_res$pvalue[2, 1], test_spearman[["p.value"]])
})

test_that("cor_fast warnings and errors come up", {
  set.seed(1234)
  x = matrix(rnorm(400), nrow = 100, ncol = 4)
  colnames(x) = paste0("s", seq(1, ncol(x)))

  expect_error(
    cor_fast(x, use = "na.or.complete"),
    "is not a valid value for the parameter"
  )

  colnames(x) = NULL
  expect_error(cor_fast(x), 'Colnames of `x` must be be specified.')
  colnames(x) = c("s1", "s1", "s2", "s2")
  expect_error(cor_fast(x), 'Colnames of `x` must be unique.')
  x_vec = x[, 1]
  expect_error(
    cor_fast(x_vec),
    '`x_vec` and `y` should both be provided as vectors, or `x_vec` should be matrix-like.'
  )

  colnames(x) = paste0("s", seq(1, ncol(x)))
  y = x
  expect_error(cor_fast(x, y), 'Both `x` and `y` must be vectors.')

  x_vec = x[, 1]
  y_vec = y[, 2]

  tmp = cor_fast(x_vec, y_vec)
  expect_equal(colnames(tmp$rho), c("x_vec", "y_vec"))
})

test_that("na values are handled correctly by cor_fast", {
  set.seed(1234)
  x = matrix(rnorm(400), nrow = 100, ncol = 4)
  colnames(x) = paste0("s", seq(1, ncol(x)))

  na_locs = sample(400, 40)
  x[na_locs] = NA

  cor_base_complete = cor.test(
    x[, 1],
    x[, 2],
    method = "pearson",
    use = "complete.obs"
  )
  cor_fast_complete = cor_fast(
    x = x[, 1],
    y = x[, 2],
    method = "pearson",
    use = "complete.obs",
    return_matrix = FALSE
  )
  expect_equal(
    cor_base_complete$estimate[["cor"]],
    cor_fast_complete$rho$rho[1]
  )
  expect_equal(cor_fast_complete$rho$n_values[1], 84)
  cor_fast_pairwise_1 = cor_fast(
    x = x[, 1],
    y = x[, 2],
    method = "pearson",
    use = "pairwise.complete.obs",
    return_matrix = FALSE
  )
  cor_fast_pairwise_all = cor_fast(
    x,
    method = "pearson",
    use = "pairwise.complete.obs",
    return_matrix = FALSE
  )
  expect_equal(cor_fast_pairwise_1$rho$rho[1], cor_fast_pairwise_all$rho$rho[1])

  cor_base_pairwise_2 = cor.test(
    x[, 1],
    x[, 3],
    method = "pearson",
    use = "pairwise.complete.obs"
  )
  expect_equal(
    cor_fast_pairwise_all$rho$rho[2],
    cor_base_pairwise_2$estimate[["cor"]]
  )
})

test_that("equal values return correlation of 1", {
  x = 1:5
  x_rho = rep(1, 4) |> matrix(nrow = 2, ncol = 2)
  rownames(x_rho) = colnames(x_rho) = c("x", "x.1")

  x_res = cor_fast(x, x)
  expect_equal(x_rho, x_res$rho)
})

test_that("number of complete cases is reported correctly", {
  x = cbind(a = 1:4, b = c(1, 4, 2, 3), c = c(NA, NA, 1, 2))
  x_cor_df = cor_fast(
    x,
    use = "pairwise.complete.obs",
    return_matrix = FALSE
  )$rho
  cases_expected = mapply(
    function(a, b) sum(complete.cases(x[, c(a, b)])),
    x_cor_df$s1,
    x_cor_df$s2
  )
  expect_equal(x_cor_df$n_values, cases_expected, ignore_attr = TRUE)
})

test_that("incorrect parameters cause errors", {
  x = rnorm(20)
  y = rev(x)

  expect_error(
    cor_fast(x, y, use = "na.or.complete"),
    "is not a valid value for the parameter"
  )
  expect_error(
    cor_fast(x, y, alternative = "two-sided"),
    "is not a valid value for the parameter"
  )
  expect_error(
    cor_fast(x, y, continuity = "none"),
    "is not a valid value for the parameter"
  )
  expect_error(
    cor_fast(x, y, method = "none"),
    "is not a valid value for the parameter"
  )
})
