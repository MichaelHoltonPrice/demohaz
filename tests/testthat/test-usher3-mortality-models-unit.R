library(testthat)
library(demohaz)

# Shared baseline Siler, Gompertz-Makeham, and pure Gompertz parameter vectors.
# Reduced models keep the active Siler slot positions rather than renumbering:
#   - Siler (length 7):            [k1, k2, b1, b2, b3, b4, b5]
#   - Gompertz-Makeham (length 5): [k1, k2, b3, b4, b5]
#   - Pure Gompertz (length 4):    [k1, k2, b4, b5]
b_siler_base <- c(0.175, 1.40, 0.368 * 0.01,
                  log(0.917 * 0.1 / (0.075 * 0.001)) / (0.917 * 0.1),
                  0.917 * 0.1)
k1_base <- 2e-2
k2_base <- 1.2

th_siler <- c(k1_base, k2_base, b_siler_base)
th_gm <- c(k1_base, k2_base, b_siler_base[3:5])
th_gomp <- c(k1_base, k2_base, b_siler_base[4:5])

# Expanded 7-element Siler equivalents of the two reduced vectors (inactive
# juvenile slots use b1 = 0, b2 = 1 so chsiler's -b1/b2 evaluates to 0, not NaN)
th_gm_as_siler <- c(k1_base, k2_base, 0, 1, b_siler_base[3:5])
th_gomp_as_siler <- c(k1_base, k2_base, 0, 1, 0, b_siler_base[4:5])
th_gomp_as_gm <- c(k1_base, k2_base, 0, b_siler_base[4:5])

test_that("usher3_b_siler expands all three mortality models onto Siler slots cleanly", {
  expect_identical(
    usher3_b_siler(th_siler, mortality_model = "siler"),
    b_siler_base
  )
  expect_identical(
    usher3_b_siler(th_gm, mortality_model = "gompertz_makeham"),
    c(0, 1, b_siler_base[3:5])
  )
  expect_identical(
    usher3_b_siler(th_gomp, mortality_model = "gompertz"),
    c(0, 1, 0, b_siler_base[4:5])
  )

  # Placeholder b2 = 1 avoids 0/0 in chsiler
  b_g <- usher3_b_siler(th_gomp, mortality_model = "gompertz")
  expect_false(anyNA(chsiler(c(0, 10, 50), b_g)))

  # Strips names from named theta
  th_named <- setNames(th_gomp, c("k1", "k2", "b4", "b5"))
  expect_null(names(usher3_b_siler(th_named, mortality_model = "gompertz")))

  # Rejects negative values and NA
  expect_error(
    usher3_b_siler(c(0.02, 1.2, -10, 0.09), mortality_model = "gompertz"),
    "No element of theta can be negative"
  )
  expect_error(
    usher3_b_siler(c(0.02, 1.2, NA, 0.09), mortality_model = "gompertz"),
    "theta must be numeric without NA"
  )
})

test_that("nll_usher3 on reduced models is identical to 'siler' on expanded 7-vectors", {
  x <- c(2, 5, 12, 25, 40, 55, 70)
  ill_obs <- c(0, 1, 0, 1, 0, 1, 1)
  ill_na <- c(0, NA, 1, 0, NA, 1, 0)

  for (x0 in c(0, 1.5)) {
    for (x_cut in c(Inf, 6)) {
      for (ill in list(ill_obs, ill_na)) {
        # Gompertz-Makeham vs expanded Siler
        expect_identical(
          nll_usher3(th_gm, x, ill, x0 = x0, x_cut = x_cut,
                     mortality_model = "gompertz_makeham"),
          nll_usher3(th_gm_as_siler, x, ill, x0 = x0, x_cut = x_cut,
                     mortality_model = "siler")
        )

        # Pure Gompertz vs expanded Siler and Gompertz-Makeham with b3 = 0
        nll_g <- nll_usher3(th_gomp, x, ill, x0 = x0, x_cut = x_cut,
                            mortality_model = "gompertz")
        expect_identical(
          nll_g,
          nll_usher3(th_gomp_as_siler, x, ill, x0 = x0, x_cut = x_cut,
                     mortality_model = "siler")
        )
        expect_identical(
          nll_g,
          nll_usher3(th_gomp_as_gm, x, ill, x0 = x0, x_cut = x_cut,
                     mortality_model = "gompertz_makeham")
        )
      }
    }
  }

  # Negative or infinite parameter returns Inf when length matches mortality_model
  expect_equal(
    nll_usher3(c(-0.01, 1.2, 38.1, 0.09), x, ill_obs, mortality_model = "gompertz"),
    Inf
  )
  expect_equal(
    nll_usher3(c(0.02, 1.2, -38.1, 0.09), x, ill_obs, mortality_model = "gompertz"),
    Inf
  )
  expect_equal(
    nll_usher3(c(0.02, 1.2, Inf, 0.09), x, ill_obs, mortality_model = "gompertz"),
    Inf
  )
})

test_that("usher3_gradient and usher3_hessian match active sub-blocks and log chain rule", {
  x <- c(3, 8, 15, 28, 45, 62, 75)
  ill <- c(0, 1, 0, NA, 1, 0, 1)

  # Gompertz-Makeham active indices in 7-element Siler vector: c(1, 2, 5, 6, 7)
  gm_idx <- c(1, 2, 5, 6, 7)
  g_gm_nat <- usher3_gradient(th_gm, x, ill, x_cut = 6, mortality_model = "gompertz_makeham")
  H_gm_nat <- usher3_hessian(th_gm, x, ill, x_cut = 6, mortality_model = "gompertz_makeham")
  expect_equal(
    g_gm_nat,
    usher3_gradient(th_gm_as_siler, x, ill, x_cut = 6, mortality_model = "siler")[gm_idx],
    tolerance = 1e-8
  )
  expect_equal(
    H_gm_nat,
    usher3_hessian(th_gm_as_siler, x, ill, x_cut = 6, mortality_model = "siler")[gm_idx, gm_idx],
    tolerance = 1e-6
  )
  # Log-scale chain rules (second finite differences across stats::integrate's
  # default rel.tol ~ 1.2e-4 on natural vs log grids agree within ~1e-3):
  #   d(NLL)/d(log theta)       = theta * g_nat
  #   d^2(NLL)/d(log theta)^2   = (theta %o% theta) * H_nat + diag(theta * g_nat)
  expect_equal(
    usher3_gradient(log(th_gm), x, ill, x_cut = 6, log_transform = TRUE,
                    mortality_model = "gompertz_makeham"),
    th_gm * g_gm_nat,
    tolerance = 1e-7
  )
  expect_equal(
    usher3_hessian(log(th_gm), x, ill, x_cut = 6, log_transform = TRUE,
                   mortality_model = "gompertz_makeham"),
    (th_gm %o% th_gm) * H_gm_nat + diag(th_gm * g_gm_nat),
    tolerance = 1e-3
  )

  # Pure Gompertz active indices in 7-element Siler vector: c(1, 2, 6, 7)
  gomp_idx <- c(1, 2, 6, 7)
  g_gomp_nat <- usher3_gradient(th_gomp, x, ill, x_cut = 6, mortality_model = "gompertz")
  H_gomp_nat <- usher3_hessian(th_gomp, x, ill, x_cut = 6, mortality_model = "gompertz")
  expect_equal(
    g_gomp_nat,
    usher3_gradient(th_gomp_as_siler, x, ill, x_cut = 6, mortality_model = "siler")[gomp_idx],
    tolerance = 1e-8
  )
  expect_equal(
    H_gomp_nat,
    usher3_hessian(th_gomp_as_siler, x, ill, x_cut = 6, mortality_model = "siler")[gomp_idx, gomp_idx],
    tolerance = 1e-6
  )
  expect_equal(
    usher3_gradient(log(th_gomp), x, ill, x_cut = 6, log_transform = TRUE,
                    mortality_model = "gompertz"),
    th_gomp * g_gomp_nat,
    tolerance = 1e-7
  )
  expect_equal(
    usher3_hessian(log(th_gomp), x, ill, x_cut = 6, log_transform = TRUE,
                   mortality_model = "gompertz"),
    (th_gomp %o% th_gomp) * H_gomp_nat + diag(th_gomp * g_gomp_nat),
    tolerance = 1e-3
  )
})

test_that("length mismatches and removed use_gompertz throw clear errors with hints", {
  x <- c(10, 20, 30, 40, 50)
  ill <- c(0, 1, 0, 1, 0)

  # Raw 5-element Siler b vector passed mistakenly as theta to default 'siler'
  expect_error(
    nll_usher3(b_siler_base, x, ill),
    "theta has length 5, expected length 7 for mortality_model = 'siler' \\(length 5 matches mortality_model = 'gompertz_makeham'\\)"
  )

  # 4-element Gompertz vector passed without mortality_model = 'gompertz'
  expect_error(
    nll_usher3(th_gomp, x, ill),
    "theta has length 4, expected length 7 for mortality_model = 'siler' \\(length 4 matches mortality_model = 'gompertz'\\)"
  )
  expect_error(
    usher3_gradient(th_gomp, x, ill, mortality_model = "gompertz_makeham"),
    "theta has length 4, expected length 5 for mortality_model = 'gompertz_makeham' \\(length 4 matches mortality_model = 'gompertz'\\)"
  )
  expect_error(
    usher3_hessian(th_siler, x, ill, mortality_model = "gompertz"),
    "theta has length 7, expected length 4 for mortality_model = 'gompertz' \\(length 7 matches mortality_model = 'siler'\\)"
  )
  expect_error(
    usher3_errors(th_gm, x, ill, mortality_model = "gompertz"),
    "theta has length 5, expected length 4 for mortality_model = 'gompertz' \\(length 5 matches mortality_model = 'gompertz_makeham'\\)"
  )
  expect_error(
    sample_usher3(10, th_gomp, 0.01, 120),
    "th has length 4, expected length 7 for mortality_model = 'siler' \\(length 4 matches mortality_model = 'gompertz'\\)"
  )
  expect_error(
    usher3_b_siler(c(1, 2, 3, 4, 5, 6), mortality_model = "gompertz"),
    "theta has length 6, expected length 4 for mortality_model = 'gompertz'$"
  )

  # Unambiguous partial matching works; NULL, NA, factor, ambiguous prefix, and
  # multi-element or unknown strings are rejected with 'mortality_model' named
  expect_identical(
    nll_usher3(th_gm, x, ill, mortality_model = "gompertz_m"),
    nll_usher3(th_gm, x, ill, mortality_model = "gompertz_makeham")
  )
  expect_error(nll_usher3(th_siler, x, ill, mortality_model = NULL), "'mortality_model'")
  expect_error(nll_usher3(th_siler, x, ill, mortality_model = NA_character_), "'mortality_model'")
  expect_error(nll_usher3(th_gomp, x, ill, mortality_model = factor("gompertz")), "'mortality_model'")
  expect_error(
    nll_usher3(th_siler, x, ill, mortality_model = c("siler", "gompertz")),
    "'mortality_model' must be a single character string"
  )
  expect_error(
    nll_usher3(th_gomp, x, ill, mortality_model = "gomp"),
    "'mortality_model' should be one of"
  )
  expect_error(
    nll_usher3(th_siler, x, ill, mortality_model = "weibull"),
    "'mortality_model' should be one of"
  )

  # Invalid log_transform values rejected cleanly
  expect_error(
    usher3_hessian(th_gomp, x, ill, log_transform = NA, mortality_model = "gompertz"),
    "'log_transform' must be TRUE or FALSE"
  )
  expect_error(
    usher3_gradient(th_gomp, x, ill, log_transform = "TRUE", mortality_model = "gompertz"),
    "'log_transform' must be TRUE or FALSE"
  )
  expect_error(
    usher3_errors(th_gomp, x, ill, log_transform = c(TRUE, FALSE), mortality_model = "gompertz"),
    "'log_transform' must be TRUE or FALSE"
  )

  # Passing log(theta) with negative entries while forgetting log_transform = TRUE
  expect_error(
    usher3_errors(log(th_gomp), x, ill, mortality_model = "gompertz"),
    "No element of theta can be negative"
  )
  expect_error(
    usher3_hessian(log(th_gomp), x, ill, mortality_model = "gompertz"),
    "No element of theta can be negative"
  )
  expect_error(
    usher3_gradient(log(th_gomp), x, ill, mortality_model = "gompertz"),
    "No element of theta can be negative"
  )

  # Non-finite or non-positive starting values rejected cleanly
  expect_error(
    usher3_b_siler(c(0.02, 1.2, Inf, 0.09), mortality_model = "gompertz"),
    "All elements of theta must be finite"
  )
  expect_error(
    temper_and_tune_usher3(c(0.02, 1.2, Inf, 0.09), x = x, ill = ill,
                           mortality_model = "gompertz"),
    "All elements of th0 must be finite"
  )
  expect_error(
    temper_and_tune_usher3(c(0.02, 1.2, 0, 0.09), x = x, ill = ill,
                           mortality_model = "gompertz"),
    "All elements of th0 must be strictly positive"
  )
  expect_error(
    temper_and_tune_usher3(c(0.02, 1.2, -5, 0.09), x = x, ill = ill,
                           mortality_model = "gompertz"),
    "All elements of th0 must be strictly positive"
  )

  # Removed use_gompertz argument caught immediately in temper_and_tune_usher3
  expect_error(
    temper_and_tune_usher3(th_gm, x = x, ill = ill, use_gompertz = TRUE),
    "`use_gompertz` has been removed"
  )
  expect_error(
    temper_and_tune_usher3(th_siler, x = x, ill = ill, use_gompertz = FALSE),
    "`use_gompertz` has been removed"
  )

  # 7-element th0 with NA only in an inactive slot is still rejected before subsetting
  th0_inactive_na <- th_siler
  th0_inactive_na[3] <- NA_real_
  expect_error(
    temper_and_tune_usher3(th0_inactive_na, x = x, ill = ill,
                           mortality_model = "gompertz"),
    "th0 must be numeric without NA"
  )

  # Wrong th0 length for pure Gompertz (neither 4 nor 7)
  expect_error(
    temper_and_tune_usher3(th_gm, x = x, ill = ill, mortality_model = "gompertz"),
    "th0 has length 5, expected length 4 or 7 for mortality_model = 'gompertz' \\(length 5 matches mortality_model = 'gompertz_makeham'\\)"
  )
})

test_that("usher3_errors has expected row names, against, and sideAdj across 3 models x 2 scales", {
  x <- c(1, 5, 10, 15, 20, 25, 30, 35, 40, 45, 50, 55, 60, 65, 70, 75, 80)
  ill <- c(0, 1, 0, 1, 0, 0, 1, 0, 1, 0, 1, 0, 0, 1, 0, 1, 0)

  specs <- list(
    siler = list(
      th = c(0.0114965218773805, 6.1254633647817265, 0.0195351928164556,
             0.9244073032291462, 0.0136577490228522, 79.2911787960141652,
             0.5551230837354401),
      names = c("k1", "k2", "b1", "b2", "b3", "b4", "b5"),
      against_nat = c(NA_real_, 1, NA_real_, NA_real_, 0, NA_real_, NA_real_),
      side_nat = c(NA_real_, 2, NA_real_, NA_real_, 1, NA_real_, NA_real_)
    ),
    gompertz_makeham = list(
      th = th_gm,
      names = c("k1", "k2", "b3", "b4", "b5"),
      against_nat = c(NA_real_, 1, 0, NA_real_, NA_real_),
      side_nat = c(NA_real_, 2, 1, NA_real_, NA_real_)
    ),
    gompertz = list(
      th = th_gomp,
      names = c("k1", "k2", "b4", "b5"),
      against_nat = c(NA_real_, 1, NA_real_, NA_real_),
      side_nat = c(NA_real_, 2, NA_real_, NA_real_)
    )
  )

  for (model_name in names(specs)) {
    th_curr <- specs[[model_name]]$th
    expected_names <- specs[[model_name]]$names
    expected_against_nat <- specs[[model_name]]$against_nat
    expected_side_nat <- specs[[model_name]]$side_nat
    untested_nat <- is.na(expected_against_nat)
    n_p <- length(expected_names)

    # Natural scale: k2 is tested against 1 (two-sided), and b3 (when present)
    # is tested against 0 (one-sided); suppress potential sqrt(negative) NaN
    # warnings on non-MLE test vectors while checking table shape and masks.
    suppressWarnings({
      err_nat <- usher3_errors(th_curr, x, ill, log_transform = FALSE,
                               mortality_model = model_name)
    })
    expect_equal(rownames(err_nat), expected_names)
    expect_equal(names(err_nat), c("Estimate", "StandErr", "z", "pval", "against", "sideAdj"))
    expect_equal(err_nat$against, expected_against_nat)
    expect_equal(err_nat$sideAdj, expected_side_nat)
    expect_true(all(is.na(err_nat$z[untested_nat])))
    expect_true(all(is.na(err_nat$pval[untested_nat])))

    # Log scale: row names gain "log_" prefix and only log_k2 is tested (against 0, two-sided)
    suppressWarnings({
      err_log <- usher3_errors(log(th_curr), x, ill, log_transform = TRUE,
                               mortality_model = model_name)
    })
    expect_equal(rownames(err_log), paste0("log_", expected_names))
    expect_equal(err_log$against, c(NA_real_, 0, rep(NA_real_, n_p - 2L)))
    expect_equal(err_log$sideAdj, c(NA_real_, 2, rep(NA_real_, n_p - 2L)))
    expect_true(all(is.na(err_log$z[-2])))
    expect_true(all(is.na(err_log$pval[-2])))
  }
})

test_that("usher3_errors tests b3 = 0 one-sided cleanly at an interior Gompertz-Makeham MLE", {
  # Simulate data from Gompertz-Makeham with substantial Makeham hazard b3 > 0
  set.seed(4242)
  th_true_gm <- c(0.18, 1.4, 0.012, 55.0, 0.075)
  samp_gm <- sample_usher3(350, th_true_gm, dx = 0.01, xmax = 120, x_cut = 6,
                           mortality_model = "gompertz_makeham")

  fit_gm <- temper_and_tune_usher3(
    th0 = th_true_gm * c(0.9, 1.1, 0.85, 1.05, 0.95),
    x = samp_gm$x, ill = samp_gm$ill,
    x_cut = 6, mortality_model = "gompertz_makeham",
    num_cyc = 3, samps_per_cyc = 5, tune = TRUE,
    control = list(maxit = 2000, reltol = 1e-12, abstol = 1e-12)
  )
  expect_equal(fit_gm$optim_result$convergence, 0)
  # Derivative-free Nelder-Mead with reltol = 1e-12 on NLL ~ 1e3 stops once
  # |grad| ~ sqrt(2 * H * reltol * NLL) ~ 1e-3
  grad_gm_log <- usher3_gradient(
    fit_gm$th_bar, samp_gm$x, samp_gm$ill, x_cut = 6,
    log_transform = TRUE, mortality_model = "gompertz_makeham"
  )
  expect_lt(max(abs(grad_gm_log)), 1e-2)

  err_gm <- usher3_errors(fit_gm$th, samp_gm$x, samp_gm$ill, x_cut = 6,
                          mortality_model = "gompertz_makeham")
  expect_equal(rownames(err_gm), c("k1", "k2", "b3", "b4", "b5"))
  expect_true(all(is.finite(err_gm$StandErr) & err_gm$StandErr > 0))

  # Verify b3 one-sided test (against = 0, sideAdj = 1, pval = pnorm(-z))
  expect_equal(err_gm["b3", "against"], 0)
  expect_equal(err_gm["b3", "sideAdj"], 1)
  expect_true(is.finite(err_gm["b3", "z"]) && err_gm["b3", "z"] > 0)
  expect_equal(err_gm["b3", "pval"], pnorm(-err_gm["b3", "z"]))

  # Verify k2 two-sided test and NA on untested rows (k1, b4, b5)
  expect_equal(err_gm["k2", "against"], 1)
  expect_equal(err_gm["k2", "sideAdj"], 2)
  expect_equal(err_gm["k2", "pval"], 2 * pnorm(-abs(err_gm["k2", "z"])))
  expect_true(all(is.na(err_gm[c("k1", "b4", "b5"), "pval"])))
  expect_true(all(is.na(err_gm[c("k1", "b4", "b5"), "sideAdj"])))

  # On the log scale, log_b3 is NA and only log_k2 is tested
  err_gm_log <- usher3_errors(fit_gm$th_bar, samp_gm$x, samp_gm$ill, x_cut = 6,
                              log_transform = TRUE,
                              mortality_model = "gompertz_makeham")
  expect_true(is.na(err_gm_log["log_b3", "against"]))
  expect_true(is.na(err_gm_log["log_b3", "sideAdj"]))
  expect_true(is.na(err_gm_log["log_b3", "z"]))
  expect_true(is.na(err_gm_log["log_b3", "pval"]))
  expect_true(is.finite(err_gm_log["log_k2", "pval"]))

  # Exact boundary b3 = 0 under "gompertz_makeham" produces NaN SEs (as finite
  # differences cross 0) without crashing, while keeping untested rows as NA
  th_b3_zero <- c(fit_gm$th[1:2], 0, fit_gm$th[4:5])
  err_b3_zero <- suppressWarnings(
    usher3_errors(th_b3_zero, samp_gm$x, samp_gm$ill, x_cut = 6,
                  mortality_model = "gompertz_makeham")
  )
  expect_true(all(is.nan(err_b3_zero$StandErr)))
  expect_true(all(is.nan(c(err_b3_zero["k2", "z"], err_b3_zero["b3", "z"]))))
  expect_true(all(is.na(err_b3_zero[c("k1", "b4", "b5"), "against"])))
  expect_true(all(is.na(err_b3_zero[c("k1", "b4", "b5"), "z"]) &
                    !is.nan(err_b3_zero[c("k1", "b4", "b5"), "z"])))
})

test_that("usher3_errors computes exact z-scores at k2 = 1 and negative z for k2 < 1", {
  # Simulate at k2 = 1.0 so H is positive definite right at the null point
  set.seed(2026)
  th_at_null <- c(0.25, 1.0, 45.0, 0.06)
  samp_null <- sample_usher3(300, th_at_null, dx = 0.01, xmax = 120,
                             x_cut = 6, mortality_model = "gompertz")
  err_null_nat <- usher3_errors(th_at_null, samp_null$x, samp_null$ill, x_cut = 6,
                                mortality_model = "gompertz")
  expect_true(all(is.finite(err_null_nat$StandErr) & err_null_nat$StandErr > 0))
  expect_equal(err_null_nat["k2", "z"], 0)
  expect_equal(err_null_nat["k2", "pval"], 1)

  # Simulate at k2 = 0.7 < 1: z must be negative and match (Estimate - against) / StandErr
  set.seed(777)
  th_below_one <- c(0.25, 0.7, 45.0, 0.06)
  samp_low <- sample_usher3(250, th_below_one, dx = 0.01, xmax = 120,
                            x_cut = 6, mortality_model = "gompertz")
  err_low_nat <- usher3_errors(th_below_one, samp_low$x, samp_low$ill, x_cut = 6,
                               mortality_model = "gompertz")
  expect_lt(err_low_nat["k2", "z"], 0)
  expect_equal(
    err_low_nat["k2", "z"],
    (0.7 - 1) / err_low_nat["k2", "StandErr"]
  )
  expect_equal(
    err_low_nat["k2", "pval"],
    2 * pnorm(-abs((0.7 - 1) / err_low_nat["k2", "StandErr"]))
  )

  err_low_log <- usher3_errors(log(th_below_one), samp_low$x, samp_low$ill, x_cut = 6,
                               log_transform = TRUE, mortality_model = "gompertz")
  expect_lt(err_low_log["log_k2", "z"], 0)
  expect_equal(
    err_low_log["log_k2", "z"],
    log(0.7) / err_low_log["log_k2", "StandErr"]
  )
  expect_equal(
    err_low_log["log_k2", "pval"],
    2 * pnorm(-abs(log(0.7) / err_low_log["log_k2", "StandErr"]))
  )
})

test_that("sample_usher3 with fixed seed gives identical draws to expanded Siler vector", {
  set.seed(20261208)
  samp_gm <- sample_usher3(40, th_gm, dx = 0.01, xmax = 120, x_cut = 6,
                           mortality_model = "gompertz_makeham")
  set.seed(20261208)
  samp_gm_siler <- sample_usher3(40, th_gm_as_siler, dx = 0.01, xmax = 120,
                                 x_cut = 6, mortality_model = "siler")
  expect_identical(samp_gm, samp_gm_siler)

  set.seed(87654321)
  samp_g <- sample_usher3(40, th_gomp, dx = 0.01, xmax = 120, x_cut = 6,
                          mortality_model = "gompertz")
  set.seed(87654321)
  samp_g_siler <- sample_usher3(40, th_gomp_as_siler, dx = 0.01, xmax = 120,
                                x_cut = 6, mortality_model = "siler")
  expect_identical(samp_g, samp_g_siler)
})

test_that("temper_and_tune_usher3 supports mortality_model = 'gompertz' and yields invertible Hessian", {
  # Simulate data from pure Gompertz (b1 = 0, b3 = 0) with finite x_cut = 6
  set.seed(5150)
  th_true_gomp <- c(0.25, 1.3, 45.0, 0.06)
  samp <- sample_usher3(300, th_true_gomp, dx = 0.01, xmax = 120, x_cut = 6,
                        mortality_model = "gompertz")

  # Full 7-element Siler th0 (and the formal default th0 when omitted) are
  # subsetted automatically to [k1, k2, b4, b5]
  fit_sub <- temper_and_tune_usher3(
    th0 = th_siler, x = samp$x, ill = samp$ill,
    x_cut = 6, mortality_model = "gompertz",
    num_cyc = 2, samps_per_cyc = 5, tune = FALSE
  )
  expect_equal(fit_sub$mortality_model, "gompertz")
  expect_equal(fit_sub$th0, th_siler[c(1, 2, 6, 7)])
  expect_equal(length(fit_sub$th), 4)

  default_th0 <- eval(formals(temper_and_tune_usher3)$th0)
  fit_def <- temper_and_tune_usher3(
    x = samp$x, ill = samp$ill,
    x_cut = 6, mortality_model = "gompertz",
    num_cyc = 1, samps_per_cyc = 3, tune = FALSE
  )
  expect_equal(fit_def$th0, default_th0[c(1, 2, 6, 7)])
  expect_equal(length(fit_def$th), 4)

  # Legacy fn_plot callback signature without `mortality_model` in formals works
  plot_calls <- list()
  legacy_fn_plot <- function(th_bar, x, ill, x_cut) {
    plot_calls[[length(plot_calls) + 1L]] <<- list(
      len = length(th_bar), n_x = length(x), n_ill = length(ill), x_cut = x_cut
    )
  }
  invisible(capture.output({
    fit_plot <- temper_and_tune_usher3(
      th0 = th_true_gomp, x = samp$x, ill = samp$ill,
      x_cut = 6, mortality_model = "gompertz",
      fn_plot = legacy_fn_plot, verbose = TRUE, report_period = 1,
      num_cyc = 2, samps_per_cyc = 3, tune = FALSE
    )
  }))
  expect_gte(length(plot_calls), 3L)
  expect_true(all(vapply(plot_calls, function(item) item$len == 4L, logical(1))))
  # Returned obj_fun works both without and with an explicit mortality_model
  expect_identical(
    fit_plot$obj_fun(log(th_true_gomp), x = samp$x, ill = samp$ill, x_cut = 6),
    nll_usher3(th_true_gomp, samp$x, samp$ill, x_cut = 6, mortality_model = "gompertz")
  )
  expect_identical(
    fit_plot$obj_fun(log(th_true_gomp), x = samp$x, ill = samp$ill, x_cut = 6,
                     mortality_model = "gompertz"),
    nll_usher3(th_true_gomp, samp$x, samp$ill, x_cut = 6, mortality_model = "gompertz")
  )

  # Full fit with Nelder-Mead tuning starting from jittered 4-vector
  th_start <- th_true_gomp * c(0.8, 1.15, 0.9, 1.1)
  fit_gomp <- temper_and_tune_usher3(
    th0 = th_start, x = samp$x, ill = samp$ill,
    x_cut = 6, mortality_model = "gompertz",
    num_cyc = 3, samps_per_cyc = 5, tune = TRUE,
    control = list(maxit = 2000, reltol = 1e-12, abstol = 1e-12)
  )
  expect_equal(fit_gomp$mortality_model, "gompertz")
  expect_equal(length(fit_gomp$th), 4)
  expect_false(anyNA(fit_gomp$th))
  expect_equal(fit_gomp$optim_result$convergence, 0)
  grad_gomp_log <- usher3_gradient(
    fit_gomp$th_bar, samp$x, samp$ill, x_cut = 6,
    log_transform = TRUE, mortality_model = "gompertz"
  )
  expect_lt(max(abs(grad_gomp_log)), 1e-2)

  # Hessian at the pure-Gompertz MLE is finite and invertible, yielding positive real SEs
  H_nat <- usher3_hessian(fit_gomp$th, samp$x, samp$ill, x_cut = 6,
                          mortality_model = "gompertz")
  expect_equal(dim(H_nat), c(4, 4))
  expect_false(anyNA(H_nat))
  expect_true(all(is.finite(H_nat)))

  err_nat <- usher3_errors(fit_gomp$th, samp$x, samp$ill, x_cut = 6,
                           mortality_model = "gompertz")
  expect_equal(rownames(err_nat), c("k1", "k2", "b4", "b5"))
  expect_true(all(is.finite(err_nat$StandErr) & err_nat$StandErr > 0))
  expect_true(is.finite(err_nat["k2", "z"]) && is.finite(err_nat["k2", "pval"]))

  err_log <- usher3_errors(fit_gomp$th_bar, samp$x, samp$ill, x_cut = 6,
                           log_transform = TRUE, mortality_model = "gompertz")
  expect_equal(rownames(err_log), c("log_k1", "log_k2", "log_b4", "log_b5"))
  expect_true(all(is.finite(err_log$StandErr) & err_log$StandErr > 0))
  expect_true(is.finite(err_log["log_k2", "z"]) && is.finite(err_log["log_k2", "pval"]))
})
