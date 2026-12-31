library(testthat)

# Utility function to generate a simple colocboost results 
generate_test_result <- function(n = 100, p = 50, L = 2, seed = 42) {
  set.seed(seed)
  
  # Generate X with LD structure
  sigma <- matrix(0, p, p)
  for (i in 1:p) {
    for (j in 1:p) {
      sigma[i, j] <- 0.9^abs(i - j)
    }
  }
  X <- MASS::mvrnorm(n, rep(0, p), sigma)
  colnames(X) <- paste0("SNP", 1:p)
  
  # Generate true effects based on the number of traits
  true_beta <- matrix(0, p, L)
  
  if (L == 1) {
    # Single trait case
    true_beta[5, 1] <- 0.7  # SNP5 affects the trait
    true_beta[40, 1] <- 0.6 # SNP10 also affects the trait
  } else {
    # Multi-trait case
    true_beta[5, 1] <- 0.7  # SNP5 affects trait 1
    true_beta[5, 2] <- 0.6  # SNP5 also affects trait 2 (colocalized)
    true_beta[40, 2] <- 0.8 # SNP10 only affects trait 2
  }
  
  # Generate Y with some noise
  Y <- matrix(0, n, L)
  for (l in 1:L) {
    Y[, l] <- X %*% true_beta[, l] + rnorm(n, 0, 1)
  }
  
  # Prepare input for colocboost based on L
  if (L == 1) {
    # For single trait, Y should be a vector
    Y_input <- Y[,1]
    X_input <- X
  } else {
    # For multiple traits, convert to list format
    Y_input <- lapply(1:L, function(l) Y[,l])
    X_input <- replicate(L, X, simplify = FALSE)
  }
  
  # Run colocboost with minimal parameters to get a model object
  suppressWarnings({
    result <- colocboost(
      X = X_input, 
      Y = Y_input,
      M = 5,  # Small number of iterations for faster testing
      output_level = 3  # Include full model details
    )
  })
  
  return(result)
}


generate_ucos_input_data <- function(n = 300, p = 40, L = 3, seed = 42) {
  set.seed(seed)
  
  # Generate X with LD structure
  sigma <- 0.9^abs(outer(seq_len(p), seq_len(p), "-"))
  X <- MASS::mvrnorm(n, rep(0, p), sigma)
  colnames(X) <- paste0("SNP", seq_len(p))
  
  # Generate true effects with both colocalized and trait-specific effects
  true_beta <- matrix(0, p, L)
  
  # Colocalized effect: SNP8 affects traits 1 and 2
  true_beta[8, 1] <- 1.1
  true_beta[8, 2] <- 1.0
  
  # Strong trait-specific (uncolocalized) effects
  true_beta[18, 1] <- 1.2
  true_beta[28, 2] <- 1.2
  true_beta[36, 3] <- 1.2
  
  Y <- matrix(0, n, L)
  for (l in seq_len(L)) {
    Y[, l] <- X %*% true_beta[, l] + rnorm(n, 0, 0.5)
  }
  
  list(X = X, Y = Y, n = n, p = p, L = L)
}

# Utility function to generate test data with uncolocalized effects
generate_ucos_test_data <- function(n = 300, p = 40, L = 3, seed = 42, output_level = 3) {
  sim_data <- generate_ucos_input_data(n = n, p = p, L = L, seed = seed)

  # Prepare input for colocboost
  Y_input <- lapply(seq_len(L), function(l) sim_data$Y[, l])
  X_input <- replicate(L, sim_data$X, simplify = FALSE)
  
  # Run colocboost with output_level to get ucos_details
  suppressWarnings({
    result <- colocboost(
      X = X_input, 
      Y = Y_input,
      M = 120,
      output_level = output_level,
      cos_npc_cutoff = 0,
      npc_outcome_cutoff = 0,
      pvalue_cutoff = NULL
    )
  })
  
  return(result)
}

generate_cos_test_result <- function(n = 250, p = 30, L = 3, seed = 20260606) {
  set.seed(seed)

  sigma <- 0.9^abs(outer(seq_len(p), seq_len(p), "-"))
  X <- MASS::mvrnorm(n, rep(0, p), sigma)
  colnames(X) <- paste0("SNP", seq_len(p))

  true_beta <- matrix(0, p, L)
  true_beta[8, 1] <- 1.2
  true_beta[8, 2] <- 1.1
  true_beta[22, 3] <- 1.2

  Y <- matrix(0, n, L)
  for (l in seq_len(L)) {
    Y[, l] <- X %*% true_beta[, l] + rnorm(n, 0, 0.6)
  }

  suppressWarnings({
    result <- colocboost(
      X = replicate(L, X, simplify = FALSE),
      Y = lapply(seq_len(L), function(l) Y[, l]),
      M = 80,
      output_level = 3,
      cos_npc_cutoff = 0,
      npc_outcome_cutoff = 0,
      pvalue_cutoff = NULL
    )
  })

  return(result)
}



# Test for get_strong_colocalization
test_that("get_robust_colocalization filters results correctly", {

  # Generate a test colocboost results
  cb_res <- generate_test_result()
  
  # Basic call
  expect_error(suppressWarnings(get_robust_colocalization(cb_res)), NA)
  
  # With stricter thresholds
  expect_error(suppressWarnings(get_robust_colocalization(cb_res, cos_npc_cutoff = 0.8)), NA)
  
  # With p-value threshold
  expect_error(suppressWarnings(get_robust_colocalization(cb_res, pvalue_cutoff = 0.05)), NA)
})

filter_sumstat <- function(z, index = 10L) {
  scores <- numeric(100)
  scores[index] <- z
  data.frame(variant = paste0("rs", seq_along(scores)), z = scores, n = 1000)
}

test_that("repeated filtering preserves all evidence but scores only retained traits", {
  ss <- list(A = filter_sumstat(c(8, 7.9), c(10, 80)),
             B = filter_sumstat(c(8, 7.9), c(10, 50)), C = filter_sumstat(4.5))
  expect_warning(
    fit <- colocboost(sumstat = ss, outcome_names = names(ss), pvalue_cutoff = NULL),
    "Without LD"
  )
  evidence <- fit$cos_details$cos_outcomes_npc
  expect_setequal(rownames(evidence[[1]]), names(ss))
  expect_warning(
    pair <- colocboost(sumstat = ss[1:2], outcome_names = names(ss)[1:2], pvalue_cutoff = NULL),
    "Without LD"
  )
  ab <- pair$cos_details$cos_outcomes_npc[[1]][c("A", "B"), "npc_outcome"]
  expected <- 1 - max(ab) * (1 - min(ab))

  filtered <- get_robust_colocalization(fit, pvalue_cutoff = 1e-6)
  for (res in list(filtered, get_robust_colocalization(filtered))) {
    expect_identical(res$cos_details$cos_outcomes_npc, evidence)
    expect_equal(unname(res$cos_details$cos_npc), expected)
    expect_equal(unname(res$cos_details$cos_min_npc_outcome), min(ab))
    expect_equal(res$cos_summary$colocalized_outcomes, "A; B")
    expect_equal(res$cos_summary$cos_npc, round(expected, 4))
    expect_equal(res$cos_summary$min_npc_outcome, round(min(ab), 4))
  }
})

test_that("removing an earlier CoS preserves the surviving CoS ID and evidence", {
  ss <- list(A = filter_sumstat(5), B = filter_sumstat(5),
             C = filter_sumstat(9, 80), D = filter_sumstat(8, 80))
  expect_warning(
    fit <- colocboost(sumstat = ss, outcome_names = names(ss), pvalue_cutoff = NULL),
    "Without LD"
  )
  expect_equal(fit$cos_summary$colocalized_outcomes, c("A; B", "C; D"))
  filtered <- get_robust_colocalization(fit, pvalue_cutoff = 1e-8)
  again <- get_robust_colocalization(filtered)
  expect_identical(again$cos_details$cos_outcomes_npc, fit$cos_details$cos_outcomes_npc)
  expect_equal(again$cos_summary$cos_id, fit$cos_summary$cos_id[2])
  expect_equal(again$cos_summary$colocalized_outcomes, "C; D")
  expect_equal(again$cos_details$cos_npc, fit$cos_details$cos_npc[2])
  expect_equal(again$cos_summary, filtered$cos_summary)
})

test_that("residual correlation is applied only to surviving CoS", {
  ss <- list(A = filter_sumstat(5), B = filter_sumstat(5),
             C = filter_sumstat(9, 80), D = filter_sumstat(8, 80))
  rc <- 0.3^abs(outer(1:4, 1:4, "-"))
  expect_warning(
    fit <- colocboost(sumstat = ss, outcome_names = names(ss),
                      residual_correlation = rc, pvalue_cutoff = NULL),
    "Without LD"
  )
  expect_equal(fit$cos_summary$colocalized_outcomes, c("A; B", "C; D"))
  filtered <- get_robust_colocalization(fit, residual_correlation = rc, pvalue_cutoff = 1e-8)
  expect_equal(filtered$cos_summary$colocalized_outcomes, "C; D")
  expect_equal(filtered$cos_summary$cos_id, fit$cos_summary$cos_id[2])
  expect_equal(filtered$cos_details$cos_npc, fit$cos_details$cos_npc[2])
  expect_equal(filtered$cos_details$cos_vcp, fit$cos_details$cos_vcp[2])
  expect_identical(filtered$cos_details$cos_outcomes_npc, fit$cos_details$cos_outcomes_npc)
})

test_that("colocboost can remove all CoS with residual correlation", {
  ss <- list(A = filter_sumstat(5), B = filter_sumstat(5))
  expect_warning(
    fit <- colocboost(sumstat = ss, outcome_names = names(ss),
                      residual_correlation = diag(2), pvalue_cutoff = 1e-8),
    "Without LD"
  )
  expect_s3_class(fit, "colocboost")
  expect_null(fit$cos_summary)
  expect_null(fit$cos_details)
  expect_null(fit$vcp)
})

test_that("filtering keeps trait names aligned with indices, not evidence ranks", {
  ss <- list(A = filter_sumstat(7), B = filter_sumstat(9), C = filter_sumstat(9))
  ld <- diag(100)
  dimnames(ld) <- list(ss$A$variant, ss$A$variant)
  fit <- colocboost(sumstat = ss, LD = ld, outcome_names = names(ss), M = 1)
  expect_warning(no_ld <- colocboost(sumstat = ss, outcome_names = names(ss)), "Without LD")
  for (x in list(fit, no_ld)) {
    filtered <- get_robust_colocalization(x)$cos_details
    outcomes <- filtered$cos_outcomes
    expect_equal(outcomes$outcome_index[[1]], 1:3)
    expect_identical(outcomes$outcome_name[[1]], names(ss))
    expect_identical(filtered$cos_outcomes_npc, x$cos_details$cos_outcomes_npc)
  }
})

test_that("a CoS converted to uCoS keeps the surviving trait's evidence", {
  ss <- list(A = filter_sumstat(5), B = filter_sumstat(5),
             C = filter_sumstat(9, 80), D = filter_sumstat(5, 80))
  expect_warning(
    fit <- colocboost(sumstat = ss, outcome_names = names(ss), output_level = 3,
                      pvalue_cutoff = NULL),
    "Without LD"
  )
  # Drop A and B together, and retain C even when its evidence is not the first row.
  evidence <- fit$cos_details$cos_outcomes_npc[[2]]
  fit$cos_details$cos_outcomes_npc[[2]] <- evidence[c("D", "C"), ]
  filtered <- get_robust_colocalization(fit, pvalue_cutoff = 1e-8)
  ucos <- filtered$ucos_details$ucos_outcomes_npc
  expect_equal(ucos$outcome, "C")
  expect_equal(ucos$outcomes_index, 3)
  expect_named(ucos, c("outcome", "outcomes_index", "relative_logLR", "npc_outcome"))
  expect_equal(ucos$relative_logLR, evidence["C", "ucos_relative_logLR"])
  expect_equal(ucos$npc_outcome, evidence["C", "ucos_npc_outcome"])
  expect_lt(ucos$npc_outcome, evidence["C", "npc_outcome"])
  robust <- get_robust_ucos(filtered, npc_outcome_cutoff = 0.5)
  expect_equal(robust$ucos_details$ucos_outcomes_npc$outcome, "C")
})

test_that("tied CoS hits stay with their event when another CoS becomes a uCoS", {
  a <- filter_sumstat(c(9, 9), 10:11)
  ss <- list(A = a, B = a, C = filter_sumstat(9, 50), D = filter_sumstat(5, 50))
  ld <- diag(100)
  dimnames(ld) <- list(a$variant, a$variant)
  ld[10, 11] <- ld[11, 10] <- 1
  fit <- colocboost(sumstat = ss, LD = ld, outcome_names = names(ss), M = 1,
                    output_level = 2, pvalue_cutoff = NULL)
  filtered <- get_robust_colocalization(fit, pvalue_cutoff = 1e-8)
  expect_equal(filtered$cos_details$cos_top_variables$top_index, 10:11)
  expect_equal(filtered$ucos_details$ucos_top_variables$top_index, 50L)
  overlay <- get_input_plot(filtered, plot_ucos = TRUE, show_cos_to_uncoloc = TRUE)$uncoloc
  expect_equal(overlay$cos_uncoloc_texts, c("Uncolocalized effect (CoS)", "Uncolocalized effect (uCoS)"))
})

test_that("CoS purity uses the original draws before sampling the uCoS cache", {
  ld <- matrix(c(1,.9,.8, .9,1,.7, .8,.7,1), 3)
  ref <- list(XtX = ld, XtY = rep(15, 3), YtY = 99, N = 100, ref_label = "LD")
  model <- list(beta = rep(.04, 3), profile_loglike_each = 1, check_null_max = .01, check_null_max_ucos = .01)
  para <- list(variables = paste0("v", 1:3), outcome_names = c("A", "B"), P = 3,
               coverage = .95, min_abs_corr = .5, n_purity = 2, weight_fudge_factor = 1.5, use_entropy = FALSE)
  obj <- list(cb_data = list(dict = 1:2, data = list(ref, ref)), cb_model = list(model, model), cb_model_para = para)
  info <- list(variables = para$variables, outcome_info = list(outcome_names = para$outcome_names))
  w <- c(.4, .35, .25)
  event <- list(cos = list(cos1 = 1:3), coloc_outcomes = list(1:2), avWeight = list(cbind(outcome1 = w, outcome2 = w)))
  set.seed(2)
  draws <- replicate(4, get_purity(1:3, Xcorr = ld, n = 2)[1])
  set.seed(2)
  result <- get_cos_details(obj, event, info)$cos_results
  expect_equal(result$cos_purity$min_abs_cor[1, 1], max(draws[1:2]))
  expect_equal(result$ucos_cache$cos1$min_abs_cor, draws[3:4])

  # A rejected CoS needs only the two CoS purity draws, not the uCoS cache.
  rejected <- obj
  rejected$cb_model_para$min_abs_corr <- .95
  set.seed(2)
  invisible(replicate(2, get_purity(1:3, Xcorr = ld, n = 2)))
  after_purity <- .GlobalEnv$.Random.seed
  set.seed(2)
  expect_identical(get_cos_details(rejected, event, info), list(cos_results = NULL, vcp = NULL))
  expect_identical(.GlobalEnv$.Random.seed, after_purity)

  # Only the second reference lacks v2, which is in the reported set.
  obj$cb_data$data[[2]]$variable_miss <- 2L
  obj$cb_data$data[[2]]$XtX <- ld[-2, -2]
  info$outcome_info$is_focal <- c(FALSE, FALSE)
  out <- get_cos_details(obj, event, info)
  expect_equal(out$cos_results$cos_warnings$cos_missing_info$index[[1]], 2L)
  fit <- structure(list(cos_details = out$cos_results, vcp = out$vcp, data_info = info), class = "colocboost")
  expect_message(get_cos_summary(fit), "cos1:y1_y2.*participating outcome")
})

test_that("missing variants outside the CoS traits do not trigger a CoS warning", {
  a <- filter_sumstat(9)
  b <- rbind(filter_sumstat(9, 50), data.frame(variant = "rs101", z = 0, n = 1000))[-10, ]
  ld <- diag(101)
  dimnames(ld) <- rep(list(paste0("rs", 1:101)), 2)
  fit <- colocboost(sumstat = list(a, a, b), LD = ld, M = 1)
  expect_equal(fit$cos_details$cos_outcomes$outcome_index[[1]], 1:2)
  expect_equal(unname(fit$vcp["rs10"]), 1)
  expect_null(fit$cos_details$cos_warnings)
})

test_that("an LD-backed conversion scores the remaining trait on its own uCoS", {
  ss <- list(B = filter_sumstat(c(5, 4), 10:11), A = filter_sumstat(c(9, 8.9), 10:11),
             C = filter_sumstat(9, 50))
  ld <- diag(100)
  dimnames(ld) <- list(ss$A$variant, ss$A$variant)
  ld[10, 11] <- ld[11, 10] <- 0.9
  for (m in c(1, 500)) {
    fit <- colocboost(sumstat = ss, LD = ld, outcome_names = names(ss), M = m,
                      output_level = 3, pvalue_cutoff = NULL, npc_outcome_cutoff = 0, cos_npc_cutoff = 0)
    expect_equal(fit$cos_details$cos$cos_index[[1]], 10L)
    converted <- get_robust_colocalization(fit, pvalue_cutoff = 1e-8)
    u <- converted$ucos_details
    i <- which(u$ucos_outcomes_npc$outcome == "A")
    expect_equal(u$ucos$ucos_index[[i]], 10:11)
    expect_equal(get_ucos_summary(converted)$purity[i], 0.9)
    for (p in u$ucos_purity) expect_equal(p[i, i], 0.9)

    # Evaluate the fitted trait's profile on rs10 and rs11, not the original rs10 alone.
    model <- fit$diagnostic_details$cb_model[[2]]
    b <- model$beta[10:11]
    z <- ss$A$z[10:11]
    loss <- 1 - 2 * sum(b * z / sqrt(z^2 + 998)) + sum(b * (ld[10:11, 10:11] %*% b))
    ratio <- (max(model$profile_loglike_each) - loss) / model$check_null_max_ucos
    expect_equal(u$ucos_outcomes_npc$relative_logLR[i], ratio)
    expect_equal(u$ucos_outcomes_npc$npc_outcome[i], 1 - exp(-2 * ratio))
    kept <- get_robust_ucos(converted, npc_outcome_cutoff = 0.99)
    expect_true("A" %in% kept$ucos_details$ucos_outcomes_npc$outcome)
  }
})

test_that("within-set max_abs_cor is the largest off-diagonal absolute correlation", {
  ss <- list(A = filter_sumstat(9, 10:12), B = filter_sumstat(c(5, 4, 3), 10:12))
  ld <- diag(100)
  dimnames(ld) <- list(ss$A$variant, ss$A$variant)
  ld[10:12, 10:12] <- matrix(c(1,.9,.8, .9,1,.7, .8,.7,1), 3)
  p <- get_cos_purity(10:12, Xcorr = ld)
  expect_equal(c(p$min_abs_cor, p$max_abs_cor, p$median_abs_cor), c(.7, .9, .8))
  fit <- colocboost(sumstat = ss, LD = ld, outcome_names = names(ss), M = 1,
                    output_level = 2, pvalue_cutoff = NULL)
  u <- get_robust_colocalization(fit, pvalue_cutoff = 1e-8)$ucos_details
  expect_equal(u$ucos$ucos_index[[1]], 10:12)
  expect_equal(u$ucos_purity$max_abs_cor[1, 1], .9)
})

test_that("LD uCoS conversion matches the original CoS and observed LD indices after filtering", {
  # The first pair passes assembly but not p <= 1e-6; E passes only the first filter.
  ss <- list(B = filter_sumstat(4.6, 50), D = filter_sumstat(4.6, 50),
             A = filter_sumstat(c(9, 8.9), 10:11), E = filter_sumstat(c(5, 4), 10:11))
  ss <- lapply(ss, function(x) rbind(x, data.frame(variant = "rs101", z = 0, n = 1000)))
  ss$A <- ss$A[-3, ]
  ld <- diag(101)
  dimnames(ld) <- list(ss$B$variant, ss$B$variant)
  ld[10, 11] <- ld[11, 10] <- 0.9
  fit <- colocboost(sumstat = ss, LD = ld, outcome_names = names(ss), M = 1,
                    output_level = 2, pvalue_cutoff = NULL)
  expect_equal(fit$cos_summary$cos_id, c("cos1:y1_y2", "cos2:y3_y4"))
  first <- get_robust_colocalization(fit, pvalue_cutoff = 1e-6)
  expect_equal(first$cos_summary$cos_id, "cos2:y3_y4")
  expect_identical(first$cos_details$cos_outcomes_npc, fit$cos_details$cos_outcomes_npc)
  second <- get_robust_colocalization(first, pvalue_cutoff = 1e-8)
  expect_equal(get_ucos_summary(second)$purity, 0.9)
  expect_equal(second$ucos_details$ucos_outcomes_npc$outcome, "A")
  expect_warning(other <- get_robust_colocalization(first, pvalue_cutoff = 1e-8, coverage = 0.5),
                 "differs from the set")
  expect_true(is.na(other$ucos_details$ucos_outcomes_npc$npc_outcome))
  expect_equal(get_ucos_summary(other)$purity, 1)
})

test_that("repeated filtering uses the surviving CoS ID for cached uCoS evidence", {
  ss <- list(A = filter_sumstat(4), B = filter_sumstat(4),
             C = filter_sumstat(9, 80), D = filter_sumstat(5, 80))
  expect_warning(
    fit <- colocboost(sumstat = ss, outcome_names = names(ss), pvalue_cutoff = NULL),
    "Without LD"
  )
  first <- get_robust_colocalization(fit, pvalue_cutoff = 1e-6)
  expect_equal(first$cos_summary$colocalized_outcomes, "C; D")
  expect_length(fit$cos_details$cos_outcomes_npc, 2)
  expect_identical(first$cos_details$cos_outcomes_npc, fit$cos_details$cos_outcomes_npc)
  second <- get_robust_colocalization(first, pvalue_cutoff = 1e-8)
  u <- second$ucos_details$ucos_outcomes_npc
  expect_equal(u$outcome, "C")
  expect_equal(u$npc_outcome, fit$cos_details$cos_outcomes_npc[[2]]["C", "ucos_npc_outcome"])
})

test_that("get_cos_summary filters the right CoS after focal ordering", {
  ss <- list(A = filter_sumstat(5), B = filter_sumstat(6),
             C = filter_sumstat(9, 80), D = filter_sumstat(8, 80))
  expect_warning(
    fit <- colocboost(sumstat = ss, outcome_names = names(ss), focal_outcome_idx = 3,
                      pvalue_cutoff = NULL),
    "Without LD"
  )
  expect_equal(get_cos_summary(fit)$colocalized_outcomes, c("C; D", "A; B"))
  expect_equal(get_cos_summary(fit, interest_outcome = "A")$colocalized_outcomes, "A; B")
  expect_equal(get_cos_summary(fit, interest_outcome = "C")$colocalized_outcomes, "C; D")
  expect_equal(get_cos_summary(fit, interest_outcome = c("A", "C"))$colocalized_outcomes,
               c("C; D", "A; B"))
  expect_equal(get_cos_summary(fit, interest_outcome = c("A", "B"))$colocalized_outcomes, "A; B")
  expect_warning(mixed <- get_cos_summary(fit, interest_outcome = c("A", "unknown")),
                 "not in the analysis outcomes")
  expect_equal(mixed$colocalized_outcomes, "A; B")
  expect_warning(absent <- get_cos_summary(fit, interest_outcome = "unknown"),
                 "not in the analysis outcomes")
  expect_equal(nrow(absent), 0L)
  for (label in c("AD", "AD (2026)")) {
    nm <- c("LOAD", "B", label, "D")
    expect_equal(get_cos_summary(fit, nm)$focal_outcome, c(label, "FALSE"))
    expect_equal(get_cos_summary(fit, nm, interest_outcome = label)$cos_id, "cos2:y3_y4")
  }
})

test_that("get_robust_colocalization handles validation and early return branches", {

  cb_res <- generate_cos_test_result()
  expect_false(is.null(cb_res$cos_details))

  expect_error(
    get_robust_colocalization("not_a_colocboost_object"),
    "colocboost object"
  )

  no_cos <- cb_res
  no_cos$cos_details <- NULL
  expect_message(
    no_cos_result <- get_robust_colocalization(no_cos),
    "No colocalization results"
  )
  expect_null(no_cos_result$cos_details)

  expect_warning(
    bad_pvalue_result <- get_robust_colocalization(cb_res, pvalue_cutoff = 1.5),
    "pvalue cutoff"
  )
  expect_equal(bad_pvalue_result, cb_res)

  expect_message(
    all_events_result <- get_robust_colocalization(
      cb_res,
      cos_npc_cutoff = 0,
      npc_outcome_cutoff = 0
    ),
    "All possible colocalization events"
  )
  expect_equal(all_events_result, cb_res)
})

test_that("get_robust_colocalization removes CoS with zero npc_outcome", {

  cb_res <- generate_cos_test_result()
  expect_false(is.null(cb_res$cos_details))

  cb_res$cos_details$cos_outcomes_npc[[1]]$npc_outcome <- 0

  expect_message(
    filtered <- get_robust_colocalization(
      cb_res,
      cos_npc_cutoff = 0.2,
      npc_outcome_cutoff = 0
    ),
    "Extracting colocalization results"
  )

  expect_s3_class(filtered, "colocboost")
  expect_null(filtered$cos_details)
})

# Test for get_hierarchical_clusters
test_that("get_hierarchical_clusters functions correctly", {
  # Test case 1: Simple 2x2 correlation matrix with high correlation
  set.seed(123)
  cormat_high <- matrix(c(1, 0.95, 0.95, 1), nrow = 2)
  result_high <- get_hierarchical_clusters(cormat_high)
  
  # Should return a single cluster since correlation > min_cluster_corr
  expect_equal(ncol(result_high$cluster), 1)
  expect_equal(nrow(result_high$cluster), 2)
  expect_equal(sum(result_high$cluster), 2) # All items in one cluster
  
  # Test case 2: Matrix with two distinct clusters
  set.seed(456)
  N <- 100
  P <- 4
  # Generate correlation structure with two distinct clusters
  sigma <- matrix(0.2, nrow = P, ncol = P)
  diag(sigma) <- 1
  sigma[1:2, 1:2] <- 0.9
  sigma[3:4, 3:4] <- 0.9
  X <- MASS::mvrnorm(N, rep(0, P), sigma)
  cormat_two <- cor(X)
  
  result_two <- get_hierarchical_clusters(cormat_two)
  
  # Should identify two clusters
  expect_equal(ncol(result_two$cluster), 2)
  expect_equal(nrow(result_two$cluster), P)
  
  # Test case 3: Single variable edge case
  cormat_single <- matrix(1, nrow = 1)
  result_single <- get_hierarchical_clusters(cormat_single)
  
  expect_equal(ncol(result_single$cluster), 1)
  expect_equal(nrow(result_single$cluster), 1)
  
  # Test case 4: Larger matrix with multiple clusters
  set.seed(789)
  P <- 10
  sigma_large <- matrix(0.1, nrow = P, ncol = P)
  diag(sigma_large) <- 1
  # Create 3 distinct clusters
  sigma_large[1:3, 1:3] <- 0.8
  sigma_large[4:6, 4:6] <- 0.8
  sigma_large[7:10, 7:10] <- 0.8
  X_large <- MASS::mvrnorm(N, rep(0, P), sigma_large)
  cormat_large <- cor(X_large)
  
  result_large <- get_hierarchical_clusters(cormat_large, min_cluster_corr = 0.7)
  
  # Should identify 3 clusters
  expect_equal(ncol(result_large$cluster), 3)
  expect_equal(nrow(result_large$cluster), P)
  
  # Test case 5: Test with different min_cluster_corr
  result_diff_threshold <- get_hierarchical_clusters(cormat_two, min_cluster_corr = 0.5)
  
  # With lower threshold, might merge clusters
  expect_true(ncol(result_diff_threshold$cluster) <= 2)
  
  # Test get_modularity directly
  # Test case 6: Test modularity calculation
  B <- matrix(c(1, 1, 0, 0, 0, 0, 1, 1), ncol = 2)
  W <- matrix(c(
    1.0, 0.9, 0.2, 0.1,
    0.9, 1.0, 0.3, 0.2,
    0.2, 0.3, 1.0, 0.8,
    0.1, 0.2, 0.8, 1.0
  ), nrow = 4)
  
  modularity <- get_modularity(W, B)
  expect_type(modularity, "double")
  expect_true(!is.na(modularity))
  
  # Test case 7: Edge cases for get_modularity
  # Empty matrix
  W_empty <- matrix(0, nrow = 2, ncol = 2)
  B_empty <- matrix(c(1, 1), ncol = 1)
  mod_empty <- get_modularity(W_empty, B_empty)
  expect_equal(mod_empty, 0)
  
  # Matrix with only positive weights
  W_pos <- matrix(c(1, 0.5, 0.5, 1), nrow = 2)
  B_pos <- matrix(c(1, 1), ncol = 1)
  mod_pos <- get_modularity(W_pos, B_pos)
  expect_true(!is.na(mod_pos))
  
  # Matrix with only negative weights
  W_neg <- matrix(c(1, -0.5, -0.5, 1), nrow = 2)
  B_neg <- matrix(c(1, 1), ncol = 1)
  mod_neg <- get_modularity(W_neg, B_neg)
  expect_true(!is.na(mod_neg))
  
  # Test get_n_cluster
  # Test case 8: Test cluster number determination
  hc <- hclust(as.dist(1 - cormat_two))
  cluster_result <- get_n_cluster(hc, cormat_two)
  
  expect_type(cluster_result, "list")
  expect_true("n_cluster" %in% names(cluster_result))
  expect_true("Qmodularity" %in% names(cluster_result))
  
  # Test case 9: All correlations above threshold
  cormat_all_high <- matrix(0.9, nrow = 3, ncol = 3)
  diag(cormat_all_high) <- 1
  hc_high <- hclust(as.dist(1 - cormat_all_high))
  result_all_high <- get_n_cluster(hc_high, cormat_all_high, min_cluster_corr = 0.85)
  
  expect_equal(result_all_high$n_cluster, 1)
})

test_that("block-sum modularity path matches reference modularity", {
  set.seed(20260525)

  get_modularity_reference <- function(Weight, B) {
    if (dim(Weight)[1] == 1) return(0)
    W_pos <- Weight * (Weight > 0)
    W_neg <- Weight * (Weight < 0)
    K_pos <- colSums(W_pos)
    K_neg <- colSums(W_neg)
    m_pos <- sum(K_pos)
    m_neg <- sum(K_neg)
    m <- m_pos + m_neg
    if (m == 0) return(0)
    cate <- tcrossprod(B)
    if (m_pos == 0 & m_neg == 0) return(0)
    if (m_pos == 0) {
      Q_positive <- 0
      Q_negative <- sum((W_neg - K_neg %*% t(K_neg) / m_neg) * cate) / m_neg
    } else if (m_neg == 0) {
      Q_positive <- sum((W_pos - K_pos %*% t(K_pos) / m_pos) * cate) / m_pos
      Q_negative <- 0
    } else {
      Q_positive <- sum((W_pos - K_pos %*% t(K_pos) / m_pos) * cate) / m_pos
      Q_negative <- sum((W_neg - K_neg %*% t(K_neg) / m_neg) * cate) / m_neg
    }
    m_pos / m * Q_positive - m_neg / m * Q_negative
  }

  get_n_cluster_reference <- function(hc, Sigma, m = ncol(Sigma), min_cluster_corr = 0.8) {
    if (min(Sigma) > min_cluster_corr) {
      return(list(n_cluster = 1, Qmodularity = 1))
    }
    if (ncol(Sigma) < 10) {
      m <- ncol(Sigma)
    }
    Q <- numeric(m)
    for (i in seq_len(m)) {
      index <- cutree(hc, i)
      B <- sapply(seq_len(i), function(t) as.numeric(index == t))
      Q[i] <- get_modularity_reference(Sigma, B)
    }
    IND <- which(Q == max(Q))
    if (length(IND) > 1) IND <- IND[1]
    list(n_cluster = IND, Qmodularity = Q)
  }

  for (p in c(8, 20, 50)) {
    Sigma <- matrix(rnorm(p * p), p, p)
    Sigma <- (Sigma + t(Sigma)) / 2
    diag(Sigma) <- 1
    hc <- hclust(as.dist(1 - Sigma))

    current <- get_n_cluster(hc, Sigma, m = p, min_cluster_corr = 0.999)
    reference <- get_n_cluster_reference(hc, Sigma, m = p, min_cluster_corr = 0.999)

    expect_equal(current$n_cluster, reference$n_cluster)
    expect_equal(current$Qmodularity, reference$Qmodularity, tolerance = 1e-10)

    for (k in c(1, ceiling(p / 3), p)) {
      index <- cutree(hc, k)
      B <- sapply(seq_len(k), function(t) as.numeric(index == t))
      direct <- get_modularity_reference(Sigma, B)
      components <- get_modularity_components(Sigma)
      block_sum <- get_modularity_partition(components, index, k)
      expect_equal(block_sum, direct, tolerance = 1e-10)
      expect_equal(get_modularity(Sigma, B), direct, tolerance = 1e-10)
    }
  }
})


# Test get_ambiguous_colocalization function
test_that("get_ambiguous_colocalization identifies ambiguous colocalizations correctly", {
  # The function expects a specialized test dataset that has ambiguous colocalizations
  # There's a reference in the example to a dataset named "Ambiguous_Colocalization"
  data("Ambiguous_Colocalization", package = "colocboost", envir = environment())
  test_colocboost_results <- Ambiguous_Colocalization$ColocBoost_Results
  
  # Basic call with default parameters
  result <- get_ambiguous_colocalization(test_colocboost_results)
  
  # Check that the returned object is of class "colocboost"
  expect_s3_class(result, "colocboost")
  
  # Check that the ambiguous_cos field exists in the result
  expect_true("ambiguous_cos" %in% names(result))
  
  # If ambiguous colocalizations were found, test their structure
  if (length(result$ambigous_cos) > 0) {
    # There should be fields for the ambiguous UCOs details
    expect_true("ambiguous_cos" %in% names(result$ambigous_ucos[[1]]))
    expect_true("ambiguous_cos_overlap" %in% names(result$ambigous_ucos[[1]]))
    expect_true("ambiguous_cos_union" %in% names(result$ambigous_ucos[[1]]))
    expect_true("ambiguous_cos_outcomes" %in% names(result$ambigous_ucos[[1]]))
    expect_true("ambigous_cos_weight" %in% names(result$ambigous_ucos[[1]]))
    expect_true("ambigous_cos_purity" %in% names(result$ambigous_ucos[[1]]))
    expect_true("recalibrated_cos_vcp" %in% names(result$ambigous_ucos[[1]]))
    expect_true("recalibrated_cos" %in% names(result$ambigous_ucos[[1]]))
  }
  
  # Test with custom correlation thresholds
  result_custom <- get_ambiguous_colocalization(
    test_colocboost_results,
    min_abs_corr_between_ucos = 0.7,
    median_abs_corr_between_ucos = 0.9
  )
  
  # The result should still be a colocboost object
  expect_s3_class(result_custom, "colocboost")
  
  # Test with input that has no ucos_details
  # Create a modified object without ucos_details
  test_no_ucos <- test_colocboost_results
  test_no_ucos$ucos_details <- NULL
  
  # Should show a warning but not error
  expect_warning(get_ambiguous_colocalization(test_no_ucos))
  
  # Test with input that has only one trait-specific effect
  cb_res <- generate_test_result(n=500)
  
  expect_message(
    result <- get_ambiguous_colocalization(cb_res),
    "Only one trait-specific \\(uncolocalized\\) effect in this region!"
  )
  
  # The result should be unchanged from the input
  expect_equal(result, cb_res)
  
  # There should be no ambiguous_cos field added
  expect_false("ambigous_cos" %in% names(result))

})



# Test get_ucos_summary function
test_that("get_ucos_summary functionality", {
  # The function expects a specialized test dataset that has ambiguous colocalizations
  # There's a reference in the example to a dataset named "Ambiguous_Colocalization"
  data("Ambiguous_Colocalization", package = "colocboost", envir = environment())
  test_colocboost_results <- Ambiguous_Colocalization$ColocBoost_Results
  
  # Basic call with default parameters
  summary <- get_ucos_summary(test_colocboost_results)
  
  # Check structure of summary table
  expect_true(is.data.frame(summary))
    
  # Check expected columns exist
  expected_cols <- c(
    "outcomes", "ucos_id", "purity",
    "top_variable", "top_variable_vpa", "n_variables", "ucos_index",
    "ucos_variables", "ucos_variables_vpa"
  )
  for (col in expected_cols) {
    expect_true(col %in% colnames(summary))
  }

  # Basic call with default parameters
  summary_ambiguous <- get_ucos_summary(test_colocboost_results, ambiguous_cos = TRUE)
  expect_true(all.equal(names(summary_ambiguous), c("ucos_summary", "ambiguous_cos_summary")))
    
  # Check expected columns exist
  expected_cols <- c(
    "outcomes", "ucos_id", "min_between_purity", "median_between_purity",
    "overlap_idx", "overlap_variables", "n_recalibrated_variables",
    "recalibrated_index", "recalibrated_variables", "recalibrated_variables_vcp"
  )
  for (col in expected_cols) {
    expect_true(col %in% colnames(summary_ambiguous$ambiguous_cos_summary))
  }

})


test_that("get_colocboost_summary works correctly", {
  # Setup mock data
  set.seed(1)
  N <- 1000
  P <- 100
  # Generate X with LD structure
  sigma <- 0.9^abs(outer(1:P, 1:P, "-"))
  X <- MASS::mvrnorm(N, rep(0, P), sigma)
  colnames(X) <- paste0("SNP", 1:P)
  L <- 3
  true_beta <- matrix(0, P, L)
  true_beta[10, 1] <- 0.5 # SNP10 affects trait 1
  true_beta[10, 2] <- 0.4 # SNP10 also affects trait 2 (colocalized)
  true_beta[50, 2] <- 0.3 # SNP50 only affects trait 2
  true_beta[80, 3] <- 0.6 # SNP80 only affects trait 3
  Y <- matrix(0, N, L)
  for (l in 1:L) {
    Y[, l] <- X %*% true_beta[, l] + rnorm(N, 0, 1)
  }
  
  # Run colocboost
  cb_output <- colocboost(X = X, Y = Y)
  
  # Test summary_level = 1 (default)
  summary1 <- get_colocboost_summary(cb_output)
  
  # Check structure
  expect_type(summary1, "list")
  expect_named(summary1, "cos_summary")
  expect_s3_class(summary1$cos_summary, "data.frame")
  
  # Check required columns in cos_summary
  expected_cols <- c("focal_outcome", "colocalized_outcomes", "cos_id", 
                    "purity", "top_variable", "top_variable_vcp", 
                    "cos_npc", "min_npc_outcome", "n_variables")
  expect_true(all(expected_cols %in% colnames(summary1$cos_summary)))
  
  # Test with outcome_names
  outcome_names <- c("Trait1", "Trait2", "Trait3")
  summary_with_names <- get_colocboost_summary(cb_output, outcome_names = outcome_names)
  coloc_outcome <- strsplit(summary_with_names$cos_summary$colocalized_outcomes, "; ")[[1]]
  expect_true(all( coloc_outcome %in% 
                 c("Trait1", "Trait2", "Trait3", paste(outcome_names, collapse = ", "))))
  
  # Test with region_name
  region_summary <- get_colocboost_summary(cb_output, region_name = "TestRegion")
  expect_true("region_name" %in% colnames(region_summary$cos_summary))
  expect_equal(unique(region_summary$cos_summary$region), "TestRegion")
  
  # Test summary_level = 2
  expect_warning(summary2 <- get_colocboost_summary(cb_output, summary_level = 2),
  "Please run colocboost model with output_level=2")

  cb_output <- colocboost(X = X, Y = Y, output_level = 2)
  summary2 <- get_colocboost_summary(cb_output, summary_level = 2)
  expect_named(summary2, c("cos_summary", "ucos_summary"))
  expect_s3_class(summary2$ucos_summary, "data.frame")
  
  # Test summary_level = 3
  summary3 <- get_colocboost_summary(cb_output, 
                                    summary_level = 3, 
                                    min_abs_corr_between_ucos = 0.4,
                                    median_abs_corr_between_ucos = 0.7)
  expect_named(summary3, c("cos_summary", "ucos_summary", "ambiguous_cos_summary"))
  expect_s3_class(summary3$ucos_summary, "data.frame")
  
  # Test with interest_outcome
  interest_summary <- get_colocboost_summary(cb_output, 
                                           outcome_names = outcome_names,
                                           interest_outcome = c("Trait1"))
  # Should only contain colocalization events involving Trait1
  if(nrow(interest_summary$cos_summary) > 0) {
    expect_true(all(sapply(interest_summary$cos_summary$colocalized_outcomes, 
                         function(x) grepl("Trait1", x))))
  }
  
  # Test error handling
  expect_error(get_colocboost_summary("not_a_colocboost_object"), 
              "Input must be a colocboost output!")
})



# ============================================================================
# Tests for get_robust_ucos
# ============================================================================

test_that("get_robust_ucos basic functionality works", {
  
  # Generate test data with ucos
  cb_res <- generate_ucos_test_data(output_level = 2)
  
  expect_false(is.null(cb_res$ucos_details))
  
  # Basic call with default parameters
  result <- get_robust_ucos(cb_res)
  
  # Should return a colocboost object
  expect_s3_class(result, "colocboost")
  
  # Should have ucos_details (unless all were filtered out)
  expect_true("ucos_details" %in% names(result))
})


test_that("single-trait filtering keeps VPA and uCoS summary in sync", {
  set.seed(1)
  X <- matrix(rnorm(400 * 100), 400, 100, dimnames = list(NULL, paste0("snp", 1:100)))
  Y <- 0.5 * X[, 1] + 0.33 * X[, 20] + 0.2 * X[, 50] + rnorm(400)
  raw <- colocboost(X = X, Y = Y, pvalue_cutoff = NULL, npc_outcome_cutoff = 0)
  expect_length(raw$ucos_details$ucos$ucos_index, 3)
  expect_identical(get_robust_ucos(raw, npc_outcome_cutoff = 0), raw)

  # Only the third signal fails the default uCoS p-value cutoff.
  fit <- colocboost(X = X, Y = Y)
  ids <- names(fit$ucos_details$ucos$ucos_index)
  expect_length(ids, 2)
  expect_identical(fit$ucos_summary$ucos_id, ids)
  w <- raw$ucos_details$ucos_weight[ids]
  expected <- 1 - (1 - as.vector(w[[1]])) * (1 - as.vector(w[[2]]))
  expect_named(fit$vpa, fit$data_info$variables)
  expect_equal(unname(fit$vpa), expected)
  expect_identical(fit$ucos_summary, get_ucos_summary(fit))
  expect_identical(get_robust_ucos(fit, pvalue_cutoff = 1e-5), fit)

  cutoff <- max(fit$ucos_details$ucos_outcomes_npc$npc_outcome)
  one <- get_robust_ucos(fit, npc_outcome_cutoff = cutoff)
  expect_length(one$ucos_details$ucos$ucos_index, 1)
  expect_equal(unname(one$vpa), as.vector(one$ucos_details$ucos_weight[[1]]))
  expect_identical(one$ucos_summary, get_ucos_summary(one))

  empty <- get_robust_ucos(one, pvalue_cutoff = 0)
  expect_named(empty, names(raw))
  expect_null(empty$ucos_details)
  expect_null(empty$vpa)
  expect_null(empty$ucos_summary)
})

test_that("get_robust_ucos filters by npc_outcome_cutoff", {
  
  # Generate test data
  cb_res <- generate_ucos_test_data(output_level = 2)
  
  expect_false(is.null(cb_res$ucos_details))
  
  # Get original number of ucos
  n_ucos_original <- length(cb_res$ucos_details$ucos$ucos_index)
  
  # Apply lenient filtering (should keep most/all)
  result_lenient <- get_robust_ucos(cb_res, npc_outcome_cutoff = 0.1)
  
  # Apply strict filtering (should remove some/all)
  result_strict <- get_robust_ucos(cb_res, npc_outcome_cutoff = 0.8)
  
  # Check that strict filtering removes at least as many as lenient
  n_ucos_lenient <- if(is.null(result_lenient$ucos_details)) 0 else length(result_lenient$ucos_details$ucos$ucos_index)
  n_ucos_strict <- if(is.null(result_strict$ucos_details)) 0 else length(result_strict$ucos_details$ucos$ucos_index)
  
  expect_true(n_ucos_strict <= n_ucos_lenient)
  expect_true(n_ucos_lenient <= n_ucos_original)
})

test_that("get_robust_ucos filters by pvalue_cutoff", {
  
  # Generate test data
  cb_res <- generate_ucos_test_data(output_level = 2)
  
  expect_false(is.null(cb_res$ucos_details))
  
  # Apply lenient p-value filtering
  expect_message(
    result_lenient <- get_robust_ucos(cb_res, npc_outcome_cutoff = 0, pvalue_cutoff = 0.1),
    "Extracting outcome-specific.*pvalue_cutoff = 0.1"
  )
  
  # Apply strict p-value filtering
  expect_message(
    result_strict <- get_robust_ucos(cb_res, npc_outcome_cutoff = 0, pvalue_cutoff = 1e-6),
    "Extracting outcome-specific.*pvalue_cutoff = 1e-06"
  )
  
  # Both should return colocboost objects
  expect_s3_class(result_lenient, "colocboost")
  expect_s3_class(result_strict, "colocboost")
})

test_that("get_robust_ucos filters by both npc_outcome_cutoff and pvalue_cutoff", {
  
  # Generate test data
  cb_res <- generate_ucos_test_data(output_level = 2)
  
  expect_false(is.null(cb_res$ucos_details))
  
  # Apply both filters
  expect_message(
    result <- get_robust_ucos(cb_res, npc_outcome_cutoff = 0.3, pvalue_cutoff = 0.01),
    "Extracting outcome-specific.*pvalue_cutoff = 0.01.*npc_outcome_cutoff = 0.3"
  )
  
  # Should return a colocboost object
  expect_s3_class(result, "colocboost")
})

test_that("get_robust_ucos handles npc_outcome_cutoff = 0 correctly", {
  
  # Generate test data
  cb_res <- generate_ucos_test_data(output_level = 2)
  
  expect_false(is.null(cb_res$ucos_details))
  
  # With npc_outcome_cutoff = 0 and no pvalue_cutoff, should return unchanged
  expect_message(
    result <- get_robust_ucos(cb_res, npc_outcome_cutoff = 0),
    "positive relative evidence"
  )
  
  # Should be essentially unchanged
  expect_equal(
    length(result$ucos_details$ucos$ucos_index),
    length(cb_res$ucos_details$ucos$ucos_index)
  )
})

test_that("get_robust_ucos removes zero npc_outcome even with zero cutoff", {

  # Generate test data
  cb_res <- generate_ucos_test_data(output_level = 2)

  expect_false(is.null(cb_res$ucos_details))

  n_ucos_original <- length(cb_res$ucos_details$ucos$ucos_index)
  cb_res$ucos_details$ucos_outcomes_npc$npc_outcome[1] <- 0

  expect_message(
    result <- get_robust_ucos(cb_res, npc_outcome_cutoff = 0),
    "positive relative evidence"
  )

  if (n_ucos_original == 1) {
    expect_null(result$ucos_details)
  } else {
    expect_equal(
      length(result$ucos_details$ucos$ucos_index),
      n_ucos_original - 1
    )
    expect_false(any(result$ucos_details$ucos_outcomes_npc$npc_outcome == 0))
  }
})

test_that("get_robust_ucos handles missing ucos_details", {
  
  # Generate test data
  cb_res <- generate_ucos_test_data(output_level = 1)  # No ucos_details
  
  # Should warn and return unchanged
  expect_warning(
    result <- get_robust_ucos(cb_res),
    "Please run colocboost model with output_level=2"
  )
  
  # Should return original object
  expect_equal(result, cb_res)
})


test_that("get_robust_ucos validates input object type", {
  
  # Should error with non-colocboost object
  expect_error(
    get_robust_ucos("not_a_colocboost_object"),
    "Input must be a colocboost object!"
  )
  
  expect_error(
    get_robust_ucos(list(some = "data")),
    "Input must be a colocboost object!"
  )
})

test_that("get_robust_ucos validates pvalue_cutoff range", {
  
  # Generate test data
  cb_res <- generate_ucos_test_data(output_level = 2)
  
  expect_false(is.null(cb_res$ucos_details))
  
  # pvalue_cutoff > 1 should warn
  expect_warning(
    result <- get_robust_ucos(cb_res, pvalue_cutoff = 1.5),
    "Please check the pvalue cutoff in \\[0,1\\]"
  )
  
  # pvalue_cutoff < 0 should warn
  expect_warning(
    result <- get_robust_ucos(cb_res, pvalue_cutoff = -0.1),
    "Please check the pvalue cutoff in \\[0,1\\]"
  )
})


test_that("get_robust_ucos correctly removes all ucos when all fail cutoff", {
  
  # Generate test data
  cb_res <- generate_ucos_test_data(output_level = 2)
  
  expect_false(is.null(cb_res$ucos_details))
  
  # Apply impossible cutoff
  result <- get_robust_ucos(cb_res, npc_outcome_cutoff = 1.0)
  
  # Should return colocboost object
  expect_s3_class(result, "colocboost")
  
  # ucos_details should be NULL
  expect_null(result$ucos_details)
  expect_false(any(c("vpa", "ucos_summary") %in% names(result)))
})

test_that("get_robust_ucos maintains data structure integrity", {
  
  # Generate test data
  cb_res <- generate_ucos_test_data(output_level = 2)
  
  expect_false(is.null(cb_res$ucos_details))
  
  # Apply moderate filtering
  result <- get_robust_ucos(cb_res, npc_outcome_cutoff = 0.2)
  
  # Should maintain colocboost structure
  expect_s3_class(result, "colocboost")
  
  # Should have expected fields
  expect_true("data_info" %in% names(result))
  expect_true("model_info" %in% names(result))
  
  # If ucos_details exists, check its structure
  if (!is.null(result$ucos_details)) {
    expect_true("ucos" %in% names(result$ucos_details))
    expect_true("ucos_outcomes" %in% names(result$ucos_details))
    expect_true("ucos_outcomes_npc" %in% names(result$ucos_details))
    expect_true("ucos_weight" %in% names(result$ucos_details))
    expect_true("ucos_purity" %in% names(result$ucos_details))
    
    # Check that all list elements have consistent lengths
    n_ucos <- length(result$ucos_details$ucos$ucos_index)
    expect_equal(length(result$ucos_details$ucos$ucos_variables), n_ucos)
    expect_equal(length(result$ucos_details$ucos_outcomes$outcome_index), n_ucos)
    expect_equal(length(result$ucos_details$ucos_outcomes$outcome_name), n_ucos)
    expect_equal(length(result$ucos_details$ucos_weight), n_ucos)
    expect_equal(nrow(result$ucos_details$ucos_outcomes_npc), n_ucos)
  }
})


test_that("get_robust_ucos preserves names after filtering", {
  
  # Generate test data
  cb_res <- generate_ucos_test_data(output_level = 2)
  
  expect_false(is.null(cb_res$ucos_details))
  
  # Apply filtering
  result <- get_robust_ucos(cb_res, npc_outcome_cutoff = 0.2)
  
  # If ucos remain, check that names don't contain "remove"
  if (!is.null(result$ucos_details)) {
    ucos_names <- names(result$ucos_details$ucos_outcomes$outcome_index)
    
    # Should not have "remove" in names
    expect_false(any(grepl("^remove", ucos_names)))
    
    # Should have proper "ucos" naming pattern
    expect_true(all(grepl("^ucos", ucos_names)))
  }
})


# Utility function to generate test data with exactly ONE uncolocalized effect
generate_single_ucos_test_data <- function(n = 200, p = 40, seed = 123) {
  set.seed(seed)
  
  # Only 2 traits for simplicity
  L <- 2
  
  # Generate X with LD structure
  sigma <- matrix(0, p, p)
  for (i in 1:p) {
    for (j in 1:p) {
      sigma[i, j] <- 0.9^abs(i - j)
    }
  }
  X <- MASS::mvrnorm(n, rep(0, p), sigma)
  colnames(X) <- paste0("SNP", 1:p)
  
  # Generate true effects:
  # - Colocalized effect at SNP10 (affects both traits)
  # - ONE trait-specific effect at SNP25 (affects only trait 2)
  true_beta <- matrix(0, p, L)
  true_beta[10, 1] <- 0.8  # SNP10 affects trait 1
  true_beta[10, 2] <- 0.7  # SNP10 also affects trait 2 (colocalized)
  true_beta[25, 2] <- 0.6  # SNP25 ONLY affects trait 2 (this is the single ucos)
  
  # Generate Y with some noise
  Y <- matrix(0, n, L)
  for (l in 1:L) {
    Y[, l] <- X %*% true_beta[, l] + rnorm(n, 0, 0.8)  # Less noise for clearer signals
  }
  
  # Prepare input for colocboost
  Y_input <- lapply(1:L, function(l) Y[,l])
  X_input <- replicate(L, X, simplify = FALSE)
  
  # Run colocboost with output_level = 2 to get ucos_details
  suppressWarnings({
    result <- colocboost(
      X = X_input, 
      Y = Y_input,
      M = 10,  # More iterations for better detection
      output_level = 2
    )
  })
  
  return(result)
}


test_that("get_robust_ucos handles edge case with single ucos", {
  
  # Generate test data
  cb_res <- generate_single_ucos_test_data()
  
  # Apply lenient filtering (should keep the single ucos)
  result_keep <- get_robust_ucos(cb_res, npc_outcome_cutoff = 0.0)
  
  # Should maintain structure
  expect_s3_class(result_keep, "colocboost")
  expect_true(!is.null(result_keep$ucos_details))
  expect_equal(length(result_keep$ucos_details$ucos$ucos_index), 1)
  
  # Apply strict filtering (should remove the single ucos)
  result_remove <- get_robust_ucos(cb_res, npc_outcome_cutoff = 1.0)
  
  # Should have NULL ucos_details
  expect_null(result_remove$ucos_details)
})


# Helper to generate proper cb_obj structure for testing get_ucos_evidence
# Following test_model.R generate_test_model pattern
generate_test_cb_obj_with_ucos <- function(n = 300, p = 40, L = 3, seed = 42) {
  sim_data <- generate_ucos_input_data(n = n, p = p, L = L, seed = seed)

  # Convert Y to list
  Y_list <- lapply(seq_len(L), function(l) sim_data$Y[, l])
  X_list <- replicate(L, sim_data$X, simplify = FALSE)
  
  # Run colocboost to get diagnostic_details
  suppressWarnings({
    result <- colocboost(
      X = X_list, 
      Y = Y_list,
      M = 120,
      output_level = 3,
      cos_npc_cutoff = 0,
      npc_outcome_cutoff = 0,
      pvalue_cutoff = NULL
    )$diagnostic_details
  })
  
  # Reconstruct cb_data properly following test_model.R pattern
  result$cb_model_para$update_y <- c(1:result$cb_model_para$L)
  Y_list <- lapply(Y_list, as.matrix)
  
  result$cb_data <- colocboost_init_data(
    X = X_list,
    Y = Y_list,
    dict_YX = seq_len(L),
    Z = NULL,
    LD = NULL,
    X_ref = NULL,
    ref_label = NULL,
    N_sumstat = NULL,
    dict_sumstatLD = NULL,
    Var_y = NULL,
    SeBhat = NULL,
    keep_variables = lapply(X_list, colnames)
  )
  
  class(result) <- "colocboost"
  result
}


# ============================================================================
# Tests for get_ucos_evidence (internal function)
# ============================================================================

test_that("get_ucos_evidence returns correct structure", {
  
  # Generate proper cb_obj structure following test_model.R pattern
  cb_obj <- generate_test_cb_obj_with_ucos()
  
  cb_res <- generate_ucos_test_data(output_level = 2)
  expect_false(is.null(cb_res$ucos_details))

  get_ucos_evidence <- get("get_ucos_evidence", envir = asNamespace("colocboost"))

  # Prepare ucoloc_info from the ucos_details
  ucoloc_info <- list(
    ucos = cb_res$ucos_details$ucos$ucos_index,
    outcome = cb_res$ucos_details$ucos_outcomes$outcome_index,
    outcome_name = cb_res$ucos_details$ucos_outcomes$outcome_name
  )

  # Call get_ucos_evidence with the proper cb_obj structure
  result <- get_ucos_evidence(cb_obj, ucoloc_info)

  # Check structure
  expect_true(is.data.frame(result))

  # Check expected columns
  expected_cols <- c("outcome", "outcomes_index", "relative_logLR", "npc_outcome")
  expect_true(all(expected_cols %in% colnames(result)))

  # Check that npc_outcome is in [0, 1]
  expect_true(all(result$npc_outcome >= 0 & result$npc_outcome <= 1))

  # Check that relative_logLR is non-negative
  expect_true(all(result$relative_logLR >= 0))
})

test_that("get_ucos_evidence handles individual-level data", {
  
  # Generate strong test data
  sim_data <- generate_ucos_input_data(seed = 123)
  L <- sim_data$L
  Y_list <- lapply(seq_len(L), function(l) sim_data$Y[, l])
  X_list <- replicate(L, sim_data$X, simplify = FALSE)
  
  # Run colocboost to get ucos_details
  suppressWarnings({
    cb_res <- colocboost(
      X = X_list, 
      Y = Y_list,
      M = 120,
      output_level = 3,
      cos_npc_cutoff = 0,
      npc_outcome_cutoff = 0,
      pvalue_cutoff = NULL
    )
  })
  
  expect_false(is.null(cb_res$ucos_details))
  
  # Build proper cb_obj structure following test_model.R
  cb_obj <- cb_res$diagnostic_details
  cb_obj$cb_model_para$update_y <- c(1:cb_obj$cb_model_para$L)
  Y_list <- lapply(Y_list, as.matrix)
  
  cb_obj$cb_data <- colocboost_init_data(
    X = X_list,
    Y = Y_list,
    dict_YX = seq_len(L),
    Z = NULL,
    LD = NULL,
    X_ref = NULL,
    ref_label = NULL,
    N_sumstat = NULL,
    dict_sumstatLD = NULL,
    Var_y = NULL,
    SeBhat = NULL,
    keep_variables = lapply(X_list, colnames)
  )
  class(cb_obj) <- "colocboost"
  
  get_ucos_evidence <- get("get_ucos_evidence", envir = asNamespace("colocboost"))

  ucoloc_info <- list(
    ucos = cb_res$ucos_details$ucos$ucos_index,
    outcome = cb_res$ucos_details$ucos_outcomes$outcome_index,
    outcome_name = cb_res$ucos_details$ucos_outcomes$outcome_name
  )

  # Should work with individual-level data
  expect_error(
    result <- get_ucos_evidence(cb_obj, ucoloc_info),
    NA
  )

  expect_true(is.data.frame(result))
})

test_that("get_ucos_evidence handles summary statistics data", {
  
  # Generate strong test data
  sim_data <- generate_ucos_input_data(seed = 456)
  n <- sim_data$n
  p <- sim_data$p
  L <- sim_data$L
  X <- sim_data$X
  Y <- sim_data$Y
  
  # Calculate summary statistics
  beta <- matrix(0, p, L)
  se <- matrix(0, p, L)
  for (i in seq_len(L)) {
    for (j in seq_len(p)) {
      fit <- summary(lm(Y[,i] ~ X[,j]))$coef
      if (nrow(fit) == 2) {
        beta[j,i] <- fit[2,1]
        se[j,i] <- fit[2,2]
      }
    }
  }
  
  sumstat_list <- lapply(seq_len(L), function(i) {
    data.frame(
      beta = beta[,i],
      sebeta = se[,i],
      n = n,
      variant = colnames(X)
    )
  })
  
  LD_matrix <- cor(X)
  
  # Run colocboost
  suppressWarnings({
    cb_res <- colocboost(
      sumstat = sumstat_list,
      LD = LD_matrix,
      M = 120,
      output_level = 3,
      cos_npc_cutoff = 0,
      npc_outcome_cutoff = 0,
      pvalue_cutoff = NULL
    )
  })
  
  expect_false(is.null(cb_res$ucos_details))
  
  # Build proper cb_obj structure
  cb_obj <- cb_res$diagnostic_details
  cb_obj$cb_model_para$update_y <- c(1:cb_obj$cb_model_para$L)
  
  Z_list <- lapply(sumstat_list, function(s) s$beta / s$sebeta)
  
  cb_obj$cb_data <- colocboost_init_data(
    X = NULL,
    Y = NULL,
    dict_YX = NULL,
    Z = Z_list,
    LD = list(LD_matrix),
    X_ref = NULL,
    ref_label = "LD",
    N_sumstat = lapply(sumstat_list, function(s) s$n[1]),
    dict_sumstatLD = rep(1, L),
    Var_y = NULL,
    SeBhat = NULL,
    keep_variables = lapply(sumstat_list, function(s) s$variant)
  )
  class(cb_obj) <- "colocboost"
  
  get_ucos_evidence <- get("get_ucos_evidence", envir = asNamespace("colocboost"))

  ucoloc_info <- list(
    ucos = cb_res$ucos_details$ucos$ucos_index,
    outcome = cb_res$ucos_details$ucos_outcomes$outcome_index,
    outcome_name = cb_res$ucos_details$ucos_outcomes$outcome_name
  )

  # Should work with summary statistics
  expect_error(
    result <- get_ucos_evidence(cb_obj, ucoloc_info),
    NA
  )

  expect_true(is.data.frame(result))
})

# ============================================================================
# Integration tests
# ============================================================================

test_that("get_robust_ucos and get_ucos_evidence work together", {
  
  # Generate proper cb_obj
  cb_obj <- generate_test_cb_obj_with_ucos(seed = 555)
  
  # Also generate cb_res from the same strong simulation for filtering
  cb_res <- generate_ucos_test_data(seed = 555, output_level = 2)
  expect_false(is.null(cb_res$ucos_details))
  
  # Apply filtering
  filtered_res <- get_robust_ucos(cb_res, npc_outcome_cutoff = 0.2)
  
  # Check that the result is valid
  expect_s3_class(filtered_res, "colocboost")
  
  expect_false(is.null(filtered_res$ucos_details))

  get_ucos_evidence <- get("get_ucos_evidence", envir = asNamespace("colocboost"))

  ucoloc_info <- list(
    ucos = filtered_res$ucos_details$ucos$ucos_index,
    outcome = filtered_res$ucos_details$ucos_outcomes$outcome_index,
    outcome_name = filtered_res$ucos_details$ucos_outcomes$outcome_name
  )

  expect_error(
    evidence <- get_ucos_evidence(cb_obj, ucoloc_info),
    NA
  )

  # All npc values should meet the cutoff (or be 0 if removed)
  expect_true(all(evidence$npc_outcome >= 0.2 | evidence$npc_outcome == 0))
})

test_that("get_robust_ucos with different cutoffs produces expected ordering", {
  
  # Generate test data
  cb_res <- generate_ucos_test_data(output_level = 2)
  
  expect_false(is.null(cb_res$ucos_details))
  expect_gte(length(cb_res$ucos_details$ucos$ucos_index), 2)
  
  # Apply progressively stricter cutoffs
  cutoffs <- c(0.1, 0.3, 0.5, 0.7, 0.9)
  n_ucos_remaining <- integer(length(cutoffs))
  
  for (i in seq_along(cutoffs)) {
    result <- get_robust_ucos(cb_res, npc_outcome_cutoff = cutoffs[i])
    n_ucos_remaining[i] <- if(is.null(result$ucos_details)) 0 else length(result$ucos_details$ucos$ucos_index)
  }
  
  # The number of remaining ucos should be monotonically non-increasing
  expect_true(all(diff(n_ucos_remaining) <= 0))
})
