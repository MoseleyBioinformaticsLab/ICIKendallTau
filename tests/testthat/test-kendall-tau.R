run_long_kendallt = as.logical(Sys.getenv("run_long_kendallt"))
if (is.na(run_long_kendallt)) {
  run_long_kendallt = FALSE
}
test_that("basic kendall-tau matches base R", {
  x = seq(1, 10)
  y = seq(1, 10)
  expect_equal(ici_kt(x, y)[[1]], cor(x, y, method = "kendall"))

  y[2] = 15
  expect_equal(ici_kt(x, y)[[1]], cor(x, y, method = "kendall"))

  y = seq(10, 1) # should give -1
  expect_equal(ici_kt(x, y)[[1]], cor(x, y, method = "kendall"))

  y[2] = 15
  expect_equal(ici_kt(x, y)[[1]], cor(x, y, method = "kendall"))

  # check p-values using other tests
  expect_equal(
    ici_kt(x, y, alternative = "two.sided")[[2]],
    cor.test(
      x,
      y,
      method = "kendall",
      alternative = "two.sided",
      exact = FALSE
    )$p.value
  )
  expect_equal(
    ici_kt(x, y, alternative = "less")[[2]],
    cor.test(
      x,
      y,
      method = "kendall",
      alternative = "less",
      exact = FALSE
    )$p.value
  )
  expect_equal(
    ici_kt(x, y, alternative = "greater")[[2]],
    cor.test(
      x,
      y,
      method = "kendall",
      alternative = "greater",
      exact = FALSE
    )$p.value
  )

  # check completeness
  y[2] = NA
  expect_equal(ici_kt(x, y)[[4]], 0.9)
  x[8] = NA
  expect_equal(ici_kt(x, y)[[4]], 0.8)
  x[2] = NA
  expect_equal(ici_kt(x, y)[[4]], (1 - (1 / 9)))
  expect_equal(ici_kt(x, y, perspective = "global")[[4]], 0.8)

  x = c(1, 2, 3)
  y = seq_len(6)
  expect_error(ici_kt(x, y), "Lengths of `x` and `y` don't match!")
})

test_that("discordant pair counts beyond the integer range are correct", {
  # within integer range
  check_kendall_discordant = function(n_things) {
    x = seq_len(n_things)
    expect_equal(ici_kt(x, rev(x))[[1]], -1)
    expect_equal(ici_kt(x, x)[[1]], 1)
    expect_equal(
      ICIKendallTau:::kendall_discordant(x, rev(x)),
      choose(n_things, 2)
    )
  }
  check_kendall_discordant(65536)
  check_kendall_discordant(65537)
})

test_that("large tie groups do not overflow", {
  check_tie_groups_pvalue = function(k_value) {
    x = c(rep(1, k_value), 2)
    y = seq_along(x)
    expect_equal(
      ici_kt(x, y)[[2]],
      cor.test(x, y, method = "kendall", exact = FALSE)$p.value
    )
  }

  check_tie_groups_pvalue(1023)

  check_tie_groups_pvalue(1024)

  k = 50000
  x = c(rep(1, k), 2, 3)
  y = c(rep(1, k), 3, 2)
  expect_equal(ici_kt(x, y)[[1]], (2 * k - 1) / (2 * k + 1))
})

test_that("difference and reference match - short", {
  x = sort(rnorm(100))
  y = x + 1
  y[1:20] = NA

  expect_equal(
    ici_kt(x, y, perspective = "global")[c(1, 2)],
    ICIKendallTau:::ici_kt_pairs(x, y, "global")
  )
})

test_that("bad values passed error or return NA", {
  x = sort(rnorm(100))
  y = rep(NA, 100)
  result = numeric(4)
  result[1] = NA
  result[2] = NA
  result[3] = NA
  result[4] = NA
  names(result) = c("tau", "pvalue", "tau_max", "completeness")
  expect_equal(ici_kt(x, y), result)

  y = x[1:99]
  expect_error(ici_kt(x, y), "Lengths of `x` and `y` don't match")

  expect_warning(ici_kt(x[2], y[2]), "vectors only have a single value")
  y2 = rep(1, 100)
  expect_warning(ici_kt(x, y2), "have only a single unique value")
})

test_that("matrix kendall works", {
  x = sort(rnorm(100))
  y = x + 1
  y[1:20] = NA

  test_mat = cbind(x, y)
  matrix_cor = ici_kendalltau(
    test_mat,
    global_na = c(NA),
    perspective = "global",
    scale_max = FALSE
  )
  expect_equal(ici_kt(x, y, "global")[[1]], matrix_cor$raw[2, 1])
})

test_that("large kendall returns correct", {
  set.seed(1234)
  x = rnorm(50000)
  y = rnorm(50000)
  ici_val = ici_kt(x, y, perspective = "global")
  expect_snapshot(ici_val)
})

test_that("big kendall works", {
  skip_if_not(run_long_kendallt)
  x = sort(rnorm(50000))
  y = x + 1
  x[1:5000] = NA

  t1 = ici_kt(x, y, perspective = "global")
  t2 = ICIKendallTau:::ici_kt_pairs(x, y, perspective = "global")
  expect_equal(t1[c(1, 2)], t2)
})

test_that("lots of kendall works", {
  skip_if_not(run_long_kendallt)
  x = matrix(rnorm(500000), 5000, 100)
  colnames(x) = paste0('s', seq_len(ncol(x)))

  t1 = ici_kendalltau(x)
  expect_lt(t1$run_time, 9)
})


test_that("include_only works as intended", {
  set.seed(1234)
  x = matrix(rnorm(5000), nrow = 50, ncol = 100)
  colnames(x) = paste0("s", seq(1, ncol(x)))

  include_test = "s1"
  small_include = ici_kendalltau(x, include_only = include_test)
  expect_equal(sum(small_include$cor == 0), 9702)

  include_test = c("s1", "s3")
  small_include2 = ici_kendalltau(x, include_only = include_test)
  expect_equal(sum(small_include2$cor == 0), 9506)

  include_test = list(s1 = "s1", s2 = c("s2", "s3"))
  small_include3 = ici_kendalltau(x, include_only = include_test)
  expect_equal(sum(small_include3$cor == 0), 9896)

  # transform to a data.frame and make sure it runs the same
  include_df = as.data.frame(include_test)
  small_include4 = ici_kendalltau(x, include_only = include_df)
  expect_equal(small_include4$cor, small_include3$cor)

  # turn off self-comparisons and see if it gets smaller
  small_include5 = ici_kendalltau(
    x,
    include_only = include_test,
    diag_good = FALSE
  )
  expect_equal(sum(small_include5$cor == 0), 9996)

  small_include6 = ici_kendalltau(
    x,
    include_only = include_test,
    diag_good = FALSE,
    return_matrix = FALSE
  )
  expect_equal(nrow(small_include6$cor), 2)

  include_3 = list(s1 = "s1", s2 = c("s2", "s3"), s3 = "s4")
  expect_error(
    ici_kendalltau(
      x,
      include_only = include_3,
      diag_good = FALSE,
      return_matrix = FALSE
    ),
    "list of two vectors"
  )

  include_none = list(s1 = "s102", s2 = "s105")
  expect_error(
    ici_kendalltau(
      x,
      include_only = include_none,
      diag_good = FALSE,
      return_matrix = FALSE
    ),
    "No comparisons to do."
  )
})

test_that("completeness works correctly", {
  set.seed(1234)
  x = matrix(rnorm(5000), nrow = 50, ncol = 100, byrow = TRUE)
  colnames(x) = paste0("s", seq(1, ncol(x)))

  x[sample(5000, 40)] = NA
  x_cor = ici_kendalltau(x, perspective = "global", return_matrix = FALSE)
  x_comp = pairwise_completeness(x, return_matrix = FALSE)
  expect_equal(nrow(x_cor$cor), nrow(x_comp))

  expect_equal(x_cor$cor$completeness, x_comp$completeness)

  expect_snapshot(x_comp[4:6, ])
})

test_that("kt_fast works properly", {
  set.seed(1234)
  x = matrix(rnorm(400), nrow = 100, ncol = 4)
  colnames(x) = paste0("s", seq(1, ncol(x)))

  fast_vals = kt_fast(x)
  base_vals = cor(x, method = "kendall")
  expect_equal(fast_vals$tau, base_vals)

  x_na = x
  x_na[, 1] = NA
  na_complete_1 = kt_fast(x_na, use = "complete.obs")
  expect_true(all(is.na(na_complete_1$tau)))

  x_na2 = x
  x_na2[10, 1] = NA

  na_pairs_everything = kt_fast(x_na2[, 1], x_na2[, 2])
  expect_equal(
    na_pairs_everything$tau[1, ],
    c('x_na2...1.' = NA_real_, 'x_na2...2.' = NA_real_)
  )
  expect_snapshot(na_pairs_everything[c("tau", "pvalue")])
  na_pairs_complete = kt_fast(x_na2[, 1], x_na2[, 2], use = "complete.obs")
  expect_snapshot(na_pairs_complete[c("tau", "pvalue")])
  expect_gt(fast_vals$tau[1, 2], na_pairs_complete$tau[1, 2])

  na_pairs_pairwise = kt_fast(
    x_na2[, 1],
    x_na2[, 2],
    use = "pairwise.complete.obs"
  )
  expect_equal(
    na_pairs_pairwise[c("tau", "pvalue")],
    na_pairs_complete[c("tau", "pvalue")]
  )

  na_matrix_everything = kt_fast(x_na2, use = "everything")
  expect_equal(na_matrix_everything$tau[1, 1], NA_real_)
  expect_equal(na_matrix_everything$pvalue[1, 1], NA_real_)

  na_matrix_complete = kt_fast(x_na2, use = "complete.obs")
  expect_snapshot(na_matrix_complete[c("tau", "pvalue")])
  expect_lt(na_matrix_complete$tau[1, 2], fast_vals$tau[1, 2])

  na_matrix_pairwise = kt_fast(x_na2, use = "pairwise.complete.obs")
  expect_snapshot(na_matrix_pairwise[c("tau", "pvalue")])
  expect_equal(na_matrix_pairwise$tau[, 1], na_matrix_complete$tau[, 1])
  expect_equal(na_matrix_pairwise$tau[2, 1], na_pairs_complete$tau[2, 1])

  df_vals = kt_fast(as.data.frame(x))
  expect_equal(df_vals[c("tau", "pvalue")], fast_vals[c("tau", "pvalue")])

  df_out = kt_fast(x, return_matrix = FALSE)
  expect_equal(df_out$tau[4, "tau"], fast_vals$tau["s2", "s3"])

  x = 1:6
  y = c(1, 3, 2, 4, 5, 6)

  check_fast_2_ici = function(x, y, alt, cont) {
    fast_ver = kt_fast(x, y, alternative = alt, continuity = cont)$pvalue[1, 2]
    ici_ver = ici_kt(x, y, alternative = alt, continuity = cont)[["pvalue"]]
    expect_equal(fast_ver, ici_ver)
  }

  check_fast_2_ici(x, y, "two.sided", TRUE)
  check_fast_2_ici(x, y, "two.sided", FALSE)
  check_fast_2_ici(x, y, "less", TRUE)
  check_fast_2_ici(x, y, "less", FALSE)
  check_fast_2_ici(x, y, "greater", TRUE)
  check_fast_2_ici(x, y, "greater", FALSE)
})

test_that("kt_fast warnings and errors come up", {
  set.seed(1234)
  x = matrix(rnorm(400), nrow = 100, ncol = 4)
  colnames(x) = paste0("s", seq(1, ncol(x)))

  expect_error(kt_fast(x, use = "na.or.complete"), "is not a valid value")

  colnames(x) = NULL
  expect_error(kt_fast(x), 'Colnames of `x` must be be specified.')
  x_vec = x[, 1]
  expect_error(
    kt_fast(x_vec),
    '`x_vec` and `y` should both be provided as vectors, or `x_vec` should be matrix-like.'
  )

  colnames(x) = paste0("s", seq(1, ncol(x)))
  y = x
  expect_error(kt_fast(x, y), 'Both `x` and `y` must be vectors.')

  x_vec = x[, 1]
  y_vec = y[, 2]

  tmp = kt_fast(x_vec, y_vec)
  expect_equal(colnames(tmp$tau), c("x_vec", "y_vec"))
})

test_that("big data kendall works", {
  x = sort(rnorm(100))
  y = x + 1
  y[1:20] = NA

  test_mat = cbind(x, y)
  matrix_cor = ici_kendalltau(
    test_mat,
    global_na = c(NA),
    perspective = "global",
    scale_max = FALSE
  )
  long_cor = ici_kendalltau(
    test_mat,
    global_na = c(NA),
    perspective = "global",
    scale_max = FALSE,
    return_matrix = FALSE
  )

  expect_equal(nrow(long_cor$cor), 3)
  expect_equal(long_cor$cor$raw[1], matrix_cor$raw[2, 1])
  expect_equal(long_cor$cor$raw[3], matrix_cor$raw[2, 2])
  expect_equal(ici_kt(x, y, "global")[[1]], matrix_cor$raw[2, 1])
})

test_that("errors and messages appear", {
  x = matrix(rnorm(200), 20, 10)
  expect_error(ici_kendalltau(x), 'Colnames of `x` must be be specified.')
  expect_error(
    pairwise_completeness(x),
    'Colnames of `x` must be be specified.'
  )

  x_char = matrix(as.character(x), 20, 10)
  colnames(x_char) = paste0("S", seq_len(ncol(x)))
  expect_error(ici_kendalltau(x_char), '`x_char` must be a numeric type.')
  expect_error(
    pairwise_completeness(x_char),
    '`x_char` must be a numeric type.'
  )

  x_df = as.data.frame(x)
  expect_message(
    ici_kendalltau(x_df),
    '`x_df` is a data.frame, converting to matrix ...'
  )
  expect_message(
    pairwise_completeness(x_df),
    '`x_df` is a data.frame, converting to matrix ...'
  )
})

test_that("check timing works", {
  set.seed(1234)
  x = matrix(rnorm(4000), nrow = 100, ncol = 40)
  colnames(x) = paste0("s", seq(1, ncol(x)))

  small_check = ici_kendalltau(x, check_timing = TRUE)
  expect_equal(small_check$value[1], 5)
  expect_equal(small_check$value[2], 780)
  expect_lt(small_check$value[7], 0.05)
})

test_that("incorrect parameters cause errors", {
  x = rnorm(20)
  y = rev(x)

  expect_error(
    ici_kt(x, y, perspective = "loclal"),
    "is not a valid value for the parameter"
  )
  expect_error(
    ici_kt(x, y, alternative = "two-sided"),
    "is not a valid value for the parameter"
  )
  expect_error(
    ici_kt(x, y, continuity = "none"),
    "is not a valid value for the parameter"
  )
  expect_error(
    ici_kt(x, y, output = "test"),
    "is not a valid value for the parameter"
  )

  x = rnorm(20) |> matrix(nrow = 10, ncol = 2)
  colnames(x) = c("s1", "s2")
  expect_error(
    ici_kendalltau(x, perspective = "loclal"),
    "is not a valid value for the parameter"
  )
  expect_error(
    ici_kendalltau(x, alternative = "two-sided"),
    "is not a valid value for the parameter"
  )
  expect_error(
    ici_kendalltau(x, continuity = "none"),
    "is not a valid value for the parameter"
  )
  expect_error(
    ici_kendalltau(x, scale_max = "test"),
    "is not a valid value for the parameter"
  )
})

test_that("missing values rank below observations at any scale", {
  x = c(NA, 1, 2, NA, 3, 4, NA)
  y = c(NA, 2, 1, 3, 4, 6, 5)

  expect_equal(
    ici_kt(x * 1e16, y, perspective = "global"),
    ici_kt(x, y, perspective = "global")
  )
  expect_equal(
    ici_kt(x * 1e16, y, perspective = "local"),
    ici_kt(x, y, perspective = "local")
  )
})

test_that("dashes in column names cause an error", {
  x = matrix(rnorm(20), nrow = 10, ncol = 2)
  colnames(x) = c("x-1", "x-2")

  expect_error(ici_kendalltau(x), "Colnames of `x` cannot contain")
})
