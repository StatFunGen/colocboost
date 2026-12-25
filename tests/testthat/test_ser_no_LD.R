library(testthat)

# Mode without LD (summary statistics without an LD matrix): single-effect regression (SER) weights and grouping.

ser_trait <- function(z = 0, index = 10L, p = 100L, n = 1000) {
  x <- data.frame(variant = paste0("rs", seq_len(p)), z = 0, n = n)
  x$z[index] <- z
  x
}
ser_fit <- function(ss, ...) {
  expect_warning(
    fit <- suppressMessages(colocboost(sumstat = ss, outcome_names = names(ss), output_level = 3, ...)),
    "Without LD"
  )
  fit
}
ser_filter <- function(fit, ...) suppressMessages(get_robust_colocalization(fit, ...))
ser_npc <- function(x, outcome) {
  u <- x$ucos_details$ucos_outcomes_npc
  unlist(u[u$outcome == outcome, c("relative_logLR", "npc_outcome")])
}

# the model written out: outcome k has one causal variant, uniform over its observed variants (finite log BF); a shared variant has the
# product of the members' priors, normalised
ser_ml <- function(lbf, g) {
  prior <- apply(is.finite(lbf[, g, drop = FALSE]), 1, all) *
    Reduce(`*`, lapply(g, function(k) is.finite(lbf[, k]) / sum(is.finite(lbf[, k]))))
  if (sum(prior) == 0) return(0)
  sum(prior / sum(prior) * exp(rowSums(lbf[, g, drop = FALSE])), na.rm = TRUE)
}
ser_random_lbf <- function(P, m) {
  z <- matrix(rnorm(P * m), P, m)
  top <- sample(P, 2)
  z[top[1], ] <- z[top[1], ] + runif(m, 2, 6)
  z[top[2], ] <- z[top[2], ] + runif(m, 0, 5)
  lbf <- apply(z, 2, get_ser_lbf)
  for (k in 1:m) lbf[sample(P, round(0.4 * P)), k] <- -Inf
  lbf
}

test_that("no-LD trait weights are the SER posterior", {
  a <- ser_trait(c(8, 7, 2), c(10L, 11L, 20L))
  b <- ser_trait(c(7.5, 6, 3), c(10L, 11L, 30L))
  fit <- ser_fit(list(A = a, B = b))
  expect_equal(length(fit$cos_details$cos_weights), 1)
  w <- fit$cos_details$cos_weights[[1]]
  for (j in 1:2) {
    lbf <- get_ser_lbf(list(a, b)[[j]]$z)
    expect_equal(unname(w[, j]), exp(lbf - max(lbf)) / sum(exp(lbf - max(lbf))), tolerance = 1e-10)
  }
})

test_that("grouping probabilities equal the explicit model with partly overlapping variants", {
  set.seed(10)
  for (r in 1:60) {
    m <- sample(2:4, 1)
    lbf <- ser_random_lbf(sample(6:12, 1), m)
    g <- seq_len(m)
    if (ser_ml(lbf, g) == 0) next
    coloc <- stats::plogis(log(ser_ml(lbf, g)) - sum(sapply(g, function(k) log1p(ser_ml(lbf, k)))))
    share <- sapply(g, function(l) stats::plogis(log(ser_ml(lbf, g)) - log(ser_ml(lbf, g[-l])) - log1p(ser_ml(lbf, g[l]))))
    expect_equal(get_coloc_prob(lbf)[1], coloc, tolerance = 1e-10)
    expect_equal(get_share_prob(lbf), share, tolerance = 1e-10)
  }
})

test_that("variants missing for every compared outcome change nothing", {
  set.seed(11)
  for (r in 1:30) {
    m <- sample(2:4, 1)
    lbf <- ser_random_lbf(sample(6:12, 1), m)
    pad <- rbind(lbf, matrix(-Inf, sample(1:50, 1), m))
    expect_identical(get_coloc_prob(pad), get_coloc_prob(lbf))
    expect_identical(get_share_prob(pad), get_share_prob(lbf))
    expect_identical(group_outcomes_no_LD(pad), group_outcomes_no_LD(lbf))
  }
  lbf <- cbind(c(5, -Inf, -Inf), c(-Inf, 5, 5))
  expect_equal(get_coloc_prob(lbf), c(0, 0))
  expect_equal(length(join_outcomes_no_LD(lbf)), 2)
})

test_that("variants observed only in a third trait do not change whether two traits share", {
  a <- b <- ser_trait()
  a$z[10:15] <- 10 - 0.005 * (0:5)
  b$z[10:15] <- 10 - 0.004 * (0:5)
  for (p in c(100, 120, 1000)) {
    m <- rbind(cbind(get_ser_lbf(a$z), get_ser_lbf(b$z)), matrix(-Inf, p - 100, 2))
    expect_equal(get_coloc_prob(m)[1], 0.94370, tolerance = 1e-5)
    ss <- list(A = a, B = b, C = ser_trait(8, 80L, p))
    expect_equal(NROW(ser_fit(ss)$cos_summary), NROW(ser_fit(ss, overlap_variables = TRUE)$cos_summary))
  }
})

test_that("relative_logLR of a no-LD CoS is the log Bayes factor of sharing", {
  fit <- ser_fit(list(A = ser_trait(10), B = ser_trait(3.5)), pvalue_cutoff = NULL)
  ev <- fit$cos_details$cos_outcomes_npc[[1]]
  expect_equal(ev$relative_logLR, stats::qlogis(ev$npc_outcome) + log(2), tolerance = 1e-12)
})

test_that("a CoS reduced to one outcome is scored like a native uCoS (one variant)", {
  ss <- list(A = ser_trait(8), B = ser_trait(4.5), C = ser_trait(8, 80L))
  native <- ser_filter(ser_fit(ss[c("A", "C")], pvalue_cutoff = NULL), pvalue_cutoff = 1e-8)
  converted <- ser_filter(ser_fit(ss, pvalue_cutoff = NULL), pvalue_cutoff = 1e-8)
  expect_equal(ser_npc(converted, "A"), ser_npc(native, "A"), tolerance = 1e-10)
  expect_equal(unname(ser_npc(converted, "A")["npc_outcome"]), 0.47322237, tolerance = 1e-5)
  for (cut in c(0.2, 0.5)) {
    kept_native <- get_robust_ucos(native, npc_outcome_cutoff = cut)$ucos_details$ucos_outcomes_npc$outcome
    kept_converted <- get_robust_ucos(converted, npc_outcome_cutoff = cut)$ucos_details$ucos_outcomes_npc$outcome
    expect_equal("A" %in% kept_converted, "A" %in% kept_native)
  }
})

test_that("a converted no-LD uCoS uses the surviving trait's reference scale", {
  ss <- list(A = ser_trait(8, n = 1e5), B = ser_trait(4.5), C = ser_trait(8, 80L))
  native <- ser_fit(ss[c("A", "C")], pvalue_cutoff = NULL)
  converted <- ser_filter(ser_fit(ss, pvalue_cutoff = NULL), pvalue_cutoff = 1e-8)
  expect_equal(ser_npc(converted, "A"), ser_npc(native, "A"), tolerance = 1e-10)
  expect_equal(ser_npc(converted, "A"), ser_npc(ser_fit(list(A = ser_trait(8))), "A"))
  expect_true("A" %in% get_robust_ucos(converted, npc_outcome_cutoff = 0.2)$ucos_details$ucos_outcomes_npc$outcome)
})

test_that("a CoS reduced to one outcome is scored on the set it reports (two variants)", {
  ss <- list(A = ser_trait(c(10, 9.95), c(10L, 80L)), B = ser_trait(5, 10L), C = ser_trait(8, 50L))
  native <- ser_filter(ser_fit(ss[c("A", "C")], pvalue_cutoff = NULL), pvalue_cutoff = 1e-8)
  converted <- ser_filter(ser_fit(ss, pvalue_cutoff = NULL), pvalue_cutoff = 1e-8)
  u <- converted$ucos_details
  expect_setequal(u$ucos$ucos_variables[[which(u$ucos_outcomes_npc$outcome == "A")]], c("rs10", "rs80"))
  expect_equal(ser_npc(converted, "A"), ser_npc(native, "A"), tolerance = 1e-10)
  expect_equal(unname(ser_npc(converted, "A")["npc_outcome"]), 0.54883393, tolerance = 1e-5)
  expect_true("A" %in% get_robust_ucos(converted, npc_outcome_cutoff = 0.5)$ucos_details$ucos_outcomes_npc$outcome)
})

test_that("a converted uCoS uses the surviving trait's unsharpened weights", {
  # The leading weight is 0.92, but raising weights to 1.5 would push it above 0.95.
  ss <- list(A = ser_trait(c(10, 9.75), c(10L, 80L)), B = ser_trait(5), C = ser_trait(8, 50L))
  native <- ser_fit(ss[c("A", "C")], pvalue_cutoff = NULL)
  fit <- ser_fit(ss, pvalue_cutoff = NULL)
  for (factor in c(1.5, 3)) {
    converted <- ser_filter(fit, pvalue_cutoff = 1e-8, weight_fudge_factor = factor)
    u <- converted$ucos_details
    i <- which(u$ucos_outcomes_npc$outcome == "A")
    expect_setequal(u$ucos$ucos_variables[[i]], c("rs10", "rs80"))
    expect_equal(ser_npc(converted, "A"), ser_npc(native, "A"), tolerance = 1e-10)
  }
})

test_that("native and converted uCoS include all ties at the coverage boundary", {
  ss <- list(A = ser_trait(c(10, 9.68, 9.68), c(10L, 80L, 81L)),
             B = ser_trait(5), C = ser_trait(8, 50L))
  native <- ser_fit(ss[c("A", "C")], pvalue_cutoff = NULL)
  converted <- ser_filter(ser_fit(ss, pvalue_cutoff = NULL), pvalue_cutoff = 1e-8)
  for (fit in list(native, converted)) {
    u <- fit$ucos_details
    i <- which(u$ucos_outcomes_npc$outcome == "A")
    expect_setequal(u$ucos$ucos_index[[i]], c(10L, 80L, 81L))
  }
  expect_equal(ser_npc(native, "A"), ser_npc(converted, "A"), tolerance = 1e-10)
  # Exact equality at the leading weight must not pull in the next variant.
  exact <- ser_fit(ss[c("A", "C")], pvalue_cutoff = NULL,
                   coverage = native$ucos_details$ucos_weight[[1]][10, 1])
  expect_equal(exact$ucos_details$ucos$ucos_index[[1]], 10L)
})

test_that("a converted no-LD uCoS scores its final set without renormalizing its weights", {
  ss <- list(A = ser_trait(c(10, 9.95), c(10L, 80L)), B = ser_trait(5, 10L), C = ser_trait(8, 50L))
  fit <- ser_fit(ss, pvalue_cutoff = NULL)
  expect_no_warning(x <- ser_filter(fit, pvalue_cutoff = 1e-8, coverage = 0.5))
  native <- ser_fit(ss[c("A", "C")], coverage = 0.5)
  expect_equal(ser_npc(x, "A"), ser_npc(native, "A"))
  expect_equal(x$ucos_details$ucos$ucos_index[["cos1:y1"]], 10L)
  unchanged <- ser_filter(fit, pvalue_cutoff = 1e-8, coverage = 0.99)
  expect_equal(ser_npc(unchanged, "A"), ser_npc(ser_filter(fit, pvalue_cutoff = 1e-8), "A"))
  kept <- suppressMessages(get_robust_ucos(x, npc_outcome_cutoff = 0))$ucos_details$ucos_outcomes_npc$outcome
  expect_true("A" %in% kept)
  expect_lt(ser_npc(x, "A")["npc_outcome"], ser_npc(unchanged, "A")["npc_outcome"])
})

test_that("a reduced CoS keeps its own evidence after an earlier CoS was removed", {
  ss <- list(A = ser_trait(4.5, 10L), B = ser_trait(4.5, 10L), C = ser_trait(8, 50L), D = ser_trait(4.5, 50L), E = ser_trait(8, 80L))
  converted <- ser_filter(ser_fit(ss, pvalue_cutoff = NULL), pvalue_cutoff = 1e-8)
  native <- ser_filter(ser_fit(ss[c("C", "E")], pvalue_cutoff = NULL), pvalue_cutoff = 1e-8)
  expect_equal(ser_npc(converted, "C"), ser_npc(native, "C"), tolerance = 1e-10)
})

test_that("point-mass weights with use_entropy = TRUE do not fail", {
  ss <- list(A = ser_trait(40, 10L), B = ser_trait(45, 10L), C = ser_trait(8, 50L))
  fit <- ser_fit(ss, use_entropy = TRUE, pvalue_cutoff = NULL)
  expect_equal(unname(unlist(fit$cos_details$cos$cos_variables)), "rs10")
  ss$B <- ser_trait(5, 10L)
  x <- ser_filter(ser_fit(ss, use_entropy = TRUE, pvalue_cutoff = NULL), pvalue_cutoff = 1e-8, use_entropy = TRUE)
  u <- x$ucos_details
  expect_equal(unname(u$ucos$ucos_variables[[which(u$ucos_outcomes_npc$outcome == "A")]]), "rs10")
  expect_gt(unname(ser_npc(x, "A")["npc_outcome"]), 0)
})

test_that("weak Z scores give a zero SER variance and equal variant weights", {
  z <- c(0, -1, 0.75)
  expect_equal(get_ser_lbf(z), rep(0, 3))
  expect_equal(boost_KL_delta(z, NULL, func_simplex = "only_z2z", ref_label = "No_ref"), rep(1/3, 3))
})

test_that("no-LD uCoS use the original outcome count and each outcome's observed variants", {
  # |Z| = 3.6 passes for 100 tests but not 200; 3.8 passes for 200 but not 400.
  single <- ser_fit(list(A = ser_trait(-3.6)), pvalue_cutoff = NULL)
  expect_true(10L %in% single$ucos_details$ucos$ucos_index[[1]])
  pair <- function(z) ser_fit(list(A = ser_trait(z), B = ser_trait(9, 150L, p = 200L)),
                              pvalue_cutoff = NULL)
  expect_equal(pair(-3.6)$ucos_details$ucos_outcomes_npc$outcome, "B")
  expect_setequal(pair(-3.8)$ucos_details$ucos_outcomes_npc$outcome, c("A", "B"))
})

test_that("native no-LD uCoS use a fixed scale and respect explicit NPC cutoffs", {
  ss <- list(A = ser_trait(8, n = 1e6))
  single <- ser_fit(ss)
  expect_equal(single$ucos_details$ucos$ucos_variables[[1]], "rs10")
  b <- 0.01 * exp(31.5) / (exp(31.5) + 99)
  ratio <- b * (16 / sqrt(998 + 8^2) - b) / (0.015 * sqrt(1000 / 999))
  expect_equal(ser_npc(single, "A"), c(relative_logLR = ratio, npc_outcome = 1 - exp(-2 * ratio)))
  expect_equal(ser_npc(ser_fit(ss, check_null_max_ucos = 0.015), "A"), ser_npc(single, "A"))
  expect_equal(ser_npc(ser_fit(list(A = ser_trait(8, n = 3e6))), "A"), ser_npc(single, "A"))

  ss$B <- ser_trait(9, 80L, n = 1e6)
  pair <- ser_fit(ss)
  expect_setequal(pair$ucos_details$ucos_outcomes_npc$outcome, c("A", "B"))
  expect_equal(ser_npc(pair, "A"), ser_npc(single, "A"))
  expect_equal(ser_fit(ss, check_null_max_ucos = 1)$ucos_details, pair$ucos_details)
  expect_equal(ser_fit(ss, npc_outcome_cutoff = 0.5)$ucos_details$ucos_outcomes_npc$outcome, "B")

  ss$B$n <- 1001
  pair <- ser_fit(ss)
  expect_equal(ser_npc(pair, "A"), ser_npc(single, "A"))
  expect_equal(ser_npc(pair, "B"), ser_npc(ser_fit(ss["B"], check_null_max_ucos = 0.015), "B"))
})

test_that("only no-LD uCoS ignore the profile cutoff when scoring", {
  ss <- list(A = ser_trait(8, n = 1e4))
  explicit <- ser_fit(ss, check_null_max_ucos = 0.015)
  expect_equal(ser_npc(explicit, "A"), ser_npc(ser_fit(ss), "A"))
  ld <- diag(100)
  dimnames(ld) <- list(ss$A$variant, ss$A$variant)
  backed <- colocboost(sumstat = ss, LD = list(ld), outcome_names = "A", M = 1, output_level = 3)
  expect_equal(unname(ser_npc(backed, "A")["relative_logLR"]), 9.96608959)
})

test_that("no-LD uCoS use the same reference with or without sample size", {
  ss <- list(A = ser_trait(c(8, 7), c(10L, 11L)))
  observed <- ser_fit(ss)
  ss$A$n <- NULL
  expect_warning(unknown <- ser_fit(ss), "sample size")
  expect_equal(ser_npc(unknown, "A"), ser_npc(observed, "A"))

  ss$B <- ser_trait(8, 80L, n = 1e6)
  known <- ser_fit(ss["B"])
  for (pair in list(ss, rev(ss))) {
    expect_warning(fit <- ser_fit(pair), "sample size")
    expect_setequal(fit$ucos_details$ucos_outcomes_npc$outcome, c("A", "B"))
    expect_equal(ser_npc(fit, "A"), ser_npc(observed, "A"))
    expect_equal(ser_npc(fit, "B"), ser_npc(known, "B"))
  }
})

test_that("converted no-LD uCoS require their own peak across all original traits", {
  x <- ser_fit(list(A = ser_trait(8), B = ser_trait(3.6)), pvalue_cutoff = NULL)
  expect_equal(nrow(x$cos_summary), 1L)
  # Keep only B. Its peak passes for 100 tests, not 200.
  x$cos_details$cos_outcomes_npc[[1]]["A", "npc_outcome"] <- 0
  y <- ser_filter(x, npc_outcome_cutoff = 0.2)
  expect_null(y$cos_details)
  expect_null(y$ucos_details)
})

test_that("screening simultaneous conversions preserves the surviving event indices", {
  ss <- list(A = ser_trait(8), B = ser_trait(3.8), C = ser_trait(9, 40), D = ser_trait(5, 40),
             E = ser_trait(9, 60), F = ser_trait(8, 60), G = ser_trait(9, 90))
  fit <- ser_fit(ss, pvalue_cutoff = NULL)
  # B fails its own peak, C passes, E/F stay shared, G was already a uCoS.
  fit$cos_details$cos_outcomes_npc[[1]]["A", "npc_outcome"] <- 0
  fit$cos_details$cos_outcomes_npc[[2]]["D", "npc_outcome"] <- 0
  x <- ser_filter(fit)
  expect_equal(x$cos_summary$colocalized_outcomes, "E; F")
  expect_equal(x$ucos_details$ucos_outcomes_npc$outcome, c("G", "C"))
  for (m in x$ucos_details$cos_ucos_purity) {
    expect_identical(rownames(m), names(x$cos_details$cos$cos_index))
    expect_identical(colnames(m), names(x$ucos_details$ucos$ucos_index))
  }
})

test_that("the reference denominator includes observed zeros but not missing sites", {
  ref <- list(learning_rate_init = 0.01, dynamic_learning_rate = FALSE)
  b <- 0.01 * plogis(1.5)
  ratio <- b * (4 / sqrt(1002) - b) / (0.015 * sqrt(1000 / 999))
  expect_equal(ucos_reference_ratio(c(2, 0, NA), 1L, 3L, ref), ratio)
  expect_equal(ucos_reference_ratio(c(2, 0, NA), 3L, 3L, ref), 0)
})

test_that("no-LD uCoS reuse the reference step after conversion, even with missing sites", {
  ss <- list(A = ser_trait(-20, n = 1e6), B = ser_trait(-4.5), C = ser_trait(8, 80L, p = 120L))
  for (dynamic in c(TRUE, FALSE)) {
    fit <- function(s) ser_fit(s, pvalue_cutoff = NULL, dynamic_learning_rate = dynamic,
                               learning_rate_init = 0.02, learning_rate_decay = 3)
    step <- if (dynamic) 0.125 else 0.02
    ratio <- step * (40 / sqrt(1398) - step) / (0.015 * sqrt(1000 / 999))
    expected <- c(relative_logLR = ratio, npc_outcome = 1 - exp(-2 * ratio))
    expect_equal(ser_npc(fit(ss[c("A", "C")]), "A"), expected)
    expect_equal(ser_npc(ser_filter(fit(ss), pvalue_cutoff = 1e-8), "A"), expected)
  }
})

test_that("missing N does not bypass the original no-LD CoS screen", {
  a <- ser_trait(8)
  a$n <- NULL
  expect_warning(fit <- ser_fit(list(A = a, B = a)), "sample size")
  expect_null(fit$cos_summary)
  expect_null(fit$ucos_details)
})

test_that("no-LD uCoS still require the regional peak and default marginal P", {
  # For 100 variants, |Z| = 4 passes Bonferroni but not 1e-5.
  ss <- list(A = ser_trait(4, n = 1e5))
  expect_null(ser_fit(ss)$ucos_details)
  expect_equal(ser_fit(ss, pvalue_cutoff = NULL)$ucos_details$ucos_outcomes_npc$outcome, "A")
  ss$A <- ser_trait(3, n = 1e5)
  expect_null(ser_fit(ss, pvalue_cutoff = NULL)$ucos_details)
})

test_that("a no-LD CoS needs a qualifying peak from at least one member", {
  pair <- function(z) ser_fit(list(A = ser_trait(z), B = ser_trait(3.7),
                                   C = ser_trait(9, 80)), pvalue_cutoff = NULL)
  expect_null(pair(3.7)$cos_summary)
  expect_equal(pair(-4)$cos_summary$colocalized_outcomes, "A; B")
})

test_that("LD-backed CoS bypass the no-LD peak screen", {
  ss <- list(A = ser_trait(3.6), B = ser_trait(3.6))
  ld <- diag(100)
  dimnames(ld) <- list(ss$A$variant, ss$A$variant)
  fit <- colocboost(sumstat = ss, LD = list(ld, ld), M = 1, check_null_max = 0,
                    pvalue_cutoff = NULL)
  expect_equal(fit$cos_summary$top_variable, "rs10")
})

test_that("no-LD sharing at fixed Z survives a small objective at large N", {
  pair <- function(n) ser_fit(list(A = ser_trait(8, n = n), B = ser_trait(8, n = n)))
  small <- pair(1000)
  large <- pair(1e6)
  expect_equal(large$cos_summary$colocalized_outcomes, "A; B")
  expect_equal(large$cos_details$cos_npc, small$cos_details$cos_npc)
  expect_equal(large$cos_details$cos_weights, small$cos_details$cos_weights)
})

test_that("LD-backed M = 1 keeps the profile evidence", {
  ss <- list(A = ser_trait(8), B = ser_trait(8))
  ld <- diag(100)
  dimnames(ld) <- list(ss$A$variant, ss$A$variant)
  fit <- colocboost(sumstat = ss, LD = list(ld, ld), M = 1, pvalue_cutoff = NULL)
  ev <- fit$cos_details$cos_outcomes_npc[[1]]
  expect_named(ev, c("outcomes_index", "relative_logLR", "npc_outcome"))
  expect_equal(ev$npc_outcome, 1 - exp(-2 * ev$relative_logLR))
  expect_equal(fit$cos_summary$cos_npc, 0.979)
})

test_that("point masses with residual correlation have a finite entropy fallback", {
  w <- cbind(outcome1 = c(1, 0), outcome2 = c(1, 0))
  rc <- matrix(c(1, 0.3, 0.3, 1), 2)
  expect_equal(get_integrated_weight(w, use_entropy = TRUE, residual_correlation = rc), c(1, 0))
})

test_that("only observed variants contribute to SER weights and sharing", {
  ss <- list(A = ser_trait(8), B = ser_trait(7, p = 105)[6:105, ])
  fit <- ser_fit(ss, pvalue_cutoff = NULL)
  w <- fit$cos_details$cos_weights[[1]]
  expect_equal(w[match("rs105", fit$data_info$variables), "outcome1"], c(outcome1 = 0))
  expect_equal(w[match("rs1", fit$data_info$variables), "outcome2"], c(outcome2 = 0))
  lbf <- cbind(c(get_ser_lbf(ss$A$z), rep(-Inf, 5)), c(rep(-Inf, 5), get_ser_lbf(ss$B$z)))
  ev <- fit$cos_details$cos_outcomes_npc[[1]]
  expect_equal(ev[c("A", "B"), "npc_outcome"], get_share_prob(lbf))
})

test_that("padding both traits with missing Z scores cannot create a no-LD CoS", {
  a <- ser_trait(c(8, 8.06), c(10, 80))
  b <- ser_trait(c(8, 8.06), c(10, 50))
  pad <- data.frame(variant = paste0("rs", 101:130), z = NA_real_, n = 1000)
  expect_null(ser_fit(list(A = a, B = b))$cos_summary)
  expect_warning(
    expect_warning(fit <- ser_fit(list(A = rbind(a, pad), B = rbind(b, pad))), "dataset 1 contains NA"),
    "dataset 2 contains NA"
  )
  expect_identical(fit$data_info$variables, a$variant)
  expect_null(fit$cos_summary)
})

test_that("filtering a no-LD CoS rechecks sharing without the discarded trait", {
  ss <- list(A = ser_trait(c(8, 8.15), c(10, 80)), B = ser_trait(c(8, 8.15), c(10, 50)),
             C = ser_trait(3.2), D = ser_trait(9, 31), E = ser_trait(9, 31), F = ser_trait(9, 97))
  fit <- ser_fit(ss, pvalue_cutoff = NULL)
  expect_equal(fit$cos_summary$colocalized_outcomes, c("A; B; C", "D; E"))
  expect_null(ser_fit(ss[1:2])$cos_summary)
  for (x in list(ser_fit(ss), ser_filter(fit, npc_outcome_cutoff = 0.955))) {
    expect_equal(x$cos_summary$colocalized_outcomes, "D; E")
    expect_equal(x$cos_summary$cos_id, fit$cos_summary$cos_id[2])
    expect_identical(rownames(x$ucos_details$cos_ucos_purity$min_abs_cor), x$cos_summary$cos_id)
    expect_identical(x$cos_details$cos_outcomes_npc, fit$cos_details$cos_outcomes_npc)
    expect_identical(ser_filter(x)$cos_summary, x$cos_summary)
  }
})

test_that("a reduced group must pass the joint criterion even when both sharing scores pass", {
  ss <- list(A = ser_trait(3.5), B = ser_trait(3.5), C = ser_trait(3.2))
  expect_null(ser_fit(ss, pvalue_cutoff = NULL)$cos_summary)
  # Pass the regional peak while keeping A and B below the joint cutoff.
  ss <- list(A = ser_trait(3.8), B = ser_trait(3.3), C = ser_trait(3.2))
  fit <- ser_fit(ss, pvalue_cutoff = NULL)
  expect_equal(fit$cos_summary$colocalized_outcomes, "A; B; C")
  lbf <- sapply(ss[1:2], function(d) get_ser_lbf(d$z))
  expect_gt(min(get_share_prob(lbf)), 0.95)
  expect_lt(get_coloc_prob(lbf)[1], 0.95)
  x <- ser_filter(fit, pvalue_cutoff = 1e-3)
  expect_null(x$cos_summary)
  expect_null(x$cos_details)
  expect_null(x$vcp)
  expect_identical(ser_filter(x), x)
})

test_that("reduced SER scores distinguish missing variants from observed zero Z scores", {
  ss <- list(A = ser_trait(c(8, 7.9), c(10, 80)),
             B = ser_trait(c(8, 7.9), c(10, 50), p = 105)[6:105, ], C = ser_trait(3.2))
  fit <- ser_fit(ss, pvalue_cutoff = NULL)
  pair <- ser_fit(ss[1:2])
  x <- ser_filter(fit, pvalue_cutoff = 1e-6)
  expect_equal(x$cos_details$cos_npc, pair$cos_details$cos_npc, tolerance = 1e-10)
  expect_equal(x$cos_details$cos_min_npc_outcome, pair$cos_details$cos_min_npc_outcome, tolerance = 1e-10)
  expect_identical(x$cos_details$cos_outcomes_npc, fit$cos_details$cos_outcomes_npc)
  expect_null(ser_filter(x, npc_outcome_cutoff = 0.983)$cos_summary)
  expect_null(ser_filter(fit, cos_npc_cutoff = 0.983, pvalue_cutoff = 1e-6)$cos_summary)

  ss$B <- rbind(ser_trait(p = 5, index = 1:5, z = NA_real_), ss$B)
  expect_warning(with_na <- ser_fit(ss, pvalue_cutoff = NULL), "dataset 2 contains NA")
  expect_identical(with_na$cos_details$ser_missing, fit$cos_details$ser_missing)
  expect_equal(with_na$cos_details$cos_weights, fit$cos_details$cos_weights)
  reduced <- ser_filter(with_na, pvalue_cutoff = 1e-6)
  expect_equal(reduced$cos_details$cos_npc, x$cos_details$cos_npc)
  expect_identical(ser_filter(reduced)$cos_summary, x$cos_summary)
})

test_that("a failed reduced SER group keeps its supported subgroup", {
  ss <- list(A = ser_trait(c(8, 7.99), c(10, 80)), B = ser_trait(c(8, 8.02), c(10, 80)),
             C = ser_trait(c(8, 8.1), c(10, 50)), D = ser_trait(3.2))
  fit <- ser_fit(ss, pvalue_cutoff = NULL)
  expect_equal(fit$cos_summary$colocalized_outcomes, "A; B; C; D")
  pair <- ser_fit(ss[1:3])
  expect_equal(pair$cos_summary$colocalized_outcomes, "A; B")
  for (cut in c(0.2, 0.96, 0.97)) {
    x <- ser_filter(fit, pvalue_cutoff = 1e-3, npc_outcome_cutoff = cut)
    expect_equal(x$cos_summary$colocalized_outcomes, "A; B")
    expect_equal(x$cos_details$cos_npc, pair$cos_details$cos_npc)
    expect_equal(x$cos_details$cos_min_npc_outcome, pair$cos_details$cos_min_npc_outcome)
    expect_identical(x$cos_details$cos_outcomes_npc, fit$cos_details$cos_outcomes_npc)
    expect_identical(ser_filter(x)$cos_summary, x$cos_summary)
  }
})

test_that("a zero GLS exponent cannot give mass to a missing variant", {
  rc <- matrix(c(1, 0.5, 0.5, 0.5, 1, 0, 0.5, 0, 1), 3)
  w <- cbind(outcome1 = c(1, 0), outcome2 = c(0.4, 0.6), outcome3 = c(0.4, 0.6))
  # The GLS exponents are proportional to (0, 0.5, 0.5); avoid 0^0 for variant 2.
  expect_equal(get_integrated_weight(w, residual_correlation = rc), c(1, 0))
})

test_that("negative GLS exponents cannot give mass to unsupported variants", {
  rc <- matrix(c(1, 0.6, 0.6, 0.6, 1, 0, 0.6, 0, 1), 3)
  w <- cbind(outcome1 = c(0, 0.7, 0.3), outcome2 = c(0.2, 0.4, 0.4),
             outcome3 = c(0.1, 0.6, 0.3))
  alpha <- solve(rc, rep(1, 3))
  expect_lt(alpha[1], 0)
  supported <- apply(w[2:3, ], 1, function(v) prod(v^(1.5 * alpha / sum(alpha))))
  expect_equal(get_integrated_weight(w, residual_correlation = rc), c(0, supported / sum(supported)))
  disjoint <- diag(3)
  colnames(disjoint) <- colnames(w)
  expect_equal(get_integrated_weight(disjoint, residual_correlation = rc), numeric(3))
  for (z in c(8, 40)) {
    d <- ser_trait(z, p = 101)
    fit <- ser_fit(list(A = d[-90, ], B = d, C = d), residual_correlation = rc)
    expect_equal(fit$cos_summary$top_variable, "rs10")
    expect_equal(unname(fit$vcp["rs90"]), 0)
    expect_true(all(is.finite(fit$vcp)))
    expect_equal(sum(fit$vcp), 1)
  }
})

test_that("filtering refreshes no-LD purity and aligns CoS and uCoS matrices", {
  ss <- list(A = ser_trait(c(8, 7.99), c(10, 80)), B = ser_trait(c(8, 8.02), c(10, 80)),
             C = ser_trait(4.5), D = ser_trait(9, 31), E = ser_trait(4.5, 31), F = ser_trait(6, 97))
  fit <- ser_fit(ss, pvalue_cutoff = NULL)
  expect_equal(fit$cos_summary$purity, c(1, 1))
  x <- ser_filter(fit, pvalue_cutoff = 1e-6)
  expect_equal(x$cos_summary$n_variables, 2)
  expect_equal(x$cos_summary$purity, 0)
  pair <- ser_fit(ss[1:2])
  expect_equal(x$cos_details$cos_purity, pair$cos_details$cos_purity)
  singleton <- ser_filter(pair, coverage = 0.4)
  expect_equal(singleton$cos_summary$n_variables, 1)
  expect_equal(singleton$cos_summary$purity, 1)
  expect_equal(x$ucos_details$ucos_outcomes_npc$outcome, c("F", "D"))
  for (m in x$ucos_details$cos_ucos_purity) {
    expect_identical(rownames(m), names(x$cos_details$cos$cos_index))
    expect_identical(colnames(m), names(x$ucos_details$ucos$ucos_index))
    expect_true(all(m == 0))
  }
  expect_null(ser_filter(x, cos_npc_cutoff = 0.99)$ucos_details$cos_ucos_purity)
  expect_null(ser_filter(fit, pvalue_cutoff = 1e-30)$ucos_details$cos_ucos_purity)
  only_ucos <- ser_filter(fit, pvalue_cutoff = 1e-16)
  expect_null(only_ucos$cos_details)
  kept <- suppressMessages(get_robust_ucos(only_ucos, npc_outcome_cutoff = 0.48))
  expect_equal(kept$ucos_details$ucos_outcomes_npc$outcome, "D")
})

test_that("mixed input uses SER sharing for a group with a no-reference trait", {
  set.seed(21)
  X <- matrix(rnorm(200 * 100), 200, 100)
  colnames(X) <- paste0("rs", 1:100)
  Y <- cbind(0.45 * X[, 10] + rnorm(200), 0.45 * X[, 10] + rnorm(200))
  ss <- list(C = ser_trait(8), D = ser_trait(8, 80))
  # At default tau, zero objective changes for A and B must not erase C's support.
  expect_warning(
    default_fit <- colocboost(X = X, Y = Y, sumstat = ss, outcome_names = LETTERS[1:4],
                              output_level = 3),
    "Without LD"
  )
  expect_equal(default_fit$diagnostic_details$cb_model_para$update_status[, 1], c(1, 1, 1, 0))
  expect_equal(default_fit$cos_summary$colocalized_outcomes, "A; B; C")
  expect_equal(default_fit$ucos_details$ucos_outcomes_npc$outcome, "D")
  expect_equal(unname(ser_npc(default_fit, "D")["npc_outcome"]), 0.47339, tolerance = 1e-5)

  # A no-reference outcome extracted from a mixed fit keeps the absolute gate.
  large <- ss
  large$D$n <- 1e6
  expect_warning(mixed <- colocboost(X = X, Y = Y, sumstat = large, outcome_names = LETTERS[1:4],
                                    output_level = 3), "Without LD")
  expect_null(mixed$ucos_details)
  expect_equal(mixed$cos_summary, default_fit$cos_summary)

  mixed_fit <- function(s) {
    expect_warning(x <- colocboost(X = X, Y = Y, sumstat = s, outcome_names = LETTERS[1:4]),
                   "Without LD")
    x
  }
  missing <- list(C = ser_trait(8, p = 101), D = ser_trait(8, 80, p = 101))
  missing$C$z[90] <- NA_real_
  expect_warning(with_na <- mixed_fit(missing), "dataset 1 contains NA")
  missing$C <- missing$C[-90, ]
  expect_identical(with_na, mixed_fit(missing))

  expect_warning(
    fit <- colocboost(X = X, Y = Y, sumstat = ss, outcome_names = LETTERS[1:4],
                      output_level = 3, tau = 0.5, pvalue_cutoff = NULL),
    "Without LD"
  )
  expect_equal(fit$diagnostic_details$cb_model_para$update_status[, 1], c(1, 1, 1, 0))
  expect_equal(fit$cos_summary$colocalized_outcomes, "A; B; C")
  lbf <- sapply(fit$diagnostic_details$cb_model[1:3], function(m) get_ser_lbf(m$z))
  ev <- fit$cos_details$cos_outcomes_npc[[1]]
  expect_equal(ev[LETTERS[1:3], "npc_outcome"], unname(get_share_prob(lbf)))
  reduced <- ser_filter(fit, pvalue_cutoff = pchisq(6.2^2, 1, lower.tail = FALSE))
  ac <- ev[c("A", "C"), "npc_outcome"]
  expect_equal(reduced$cos_summary$colocalized_outcomes, "A; C")
  expect_equal(unname(reduced$cos_details$cos_npc), 1 - max(ac) * (1 - min(ac)), tolerance = 1e-12)
})
