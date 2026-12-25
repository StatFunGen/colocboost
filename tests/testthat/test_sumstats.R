library(testthat)

# Copy generate_test_data from test_colocboost.R
generate_test_data <- function(n = 100, p = 20, L = 2, seed = 42) {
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
  
  # Generate true effects - create a shared causal variant
  true_beta <- matrix(0, p, L)
  true_beta[5, 1] <- 0.5  # SNP5 affects trait 1
  true_beta[5, 2] <- 0.4  # SNP5 also affects trait 2 (colocalized)
  true_beta[10, 2] <- 0.3 # SNP10 only affects trait 2
  
  # Generate Y with some noise
  Y <- matrix(0, n, L)
  for (l in 1:L) {
    Y[, l] <- X %*% true_beta[, l] + rnorm(n, 0, 1)
  }
  
  # Prepare LD matrix
  LD <- cor(X)
  
  # Return test objects
  list(
    X = X,
    Y = Y, 
    LD = LD,
    true_beta = true_beta
  )
}

# Use the existing test data generation function
# But extend it to create summary statistics directly
generate_sumstat_test_data <- function(n = 100, p = 20, L = 2, seed = 42) {
  # Get individual level data first
  test_data <- generate_test_data(n, p, L, seed)
  
  # Generate summary statistics from individual data
  X <- test_data$X
  Y <- test_data$Y
  LD <- test_data$LD
  
  # Calculate beta, se, and z-scores
  beta <- matrix(0, ncol(X), ncol(Y))
  se <- matrix(0, ncol(X), ncol(Y))
  z <- matrix(0, ncol(X), ncol(Y))
  
  for (i in 1:ncol(Y)) {
    output = matrix(0,ncol(X),2)
    for (j in 1:ncol(X)) {
      fit = summary(lm(Y[,i] ~ X[,j]))$coef
      if (nrow(fit) == 2)
        output[j,] = as.vector(fit[2,1:2])
      else
        output[j,] = c(0,0)
    }
    beta[,i] <- output[,1]
    se[,i] <- output[,2]
    z[,i] <- beta[,i]/se[,i]
  }
  
  # Create summary statistics data frames
  sumstat_list <- list()
  for (i in 1:ncol(Y)) {
    sumstat_list[[i]] <- data.frame(
      beta = beta[,i],
      sebeta = se[,i],
      z = z[,i],
      n = nrow(X),
      variant = colnames(X)
    )
  }
  
  # Add effect matrices for HyPrColoc format
  rownames(beta) <- rownames(se) <- colnames(X)
  colnames(beta) <- colnames(se) <- paste0("Y", 1:ncol(Y))
  
  # Return all formats
  list(
    X = X,
    Y = Y,
    LD = LD,
    sumstat = sumstat_list,
    effect_est = beta,
    effect_se = se,
    effect_n = rep(n, ncol(Y))
  )
}

# Create summary statistics test data
test_sumstat_data <- generate_sumstat_test_data()

make_validation_x <- function(n = 6, p = 4) {
  X <- matrix(seq_len(n * p), nrow = n, ncol = p)
  colnames(X) <- paste0("SNP", seq_len(p))
  X
}

make_validation_ld <- function(p = 4) {
  LD <- diag(p)
  colnames(LD) <- rownames(LD) <- paste0("SNP", seq_len(p))
  LD
}

make_validation_sumstat <- function(p = 4) {
  data.frame(
    z = seq(0.1, 0.4, length.out = p),
    n = 100,
    variant = paste0("SNP", seq_len(p))
  )
}

# Test 1: Basic summary statistics input
test_that("colocboost runs with basic summary statistics format", {
  # Run colocboost with sumstat and single LD matrix
  warnings <- capture_warnings({
    result <- colocboost(
        sumstat = test_sumstat_data$sumstat,
        LD = test_sumstat_data$LD,
        M = 10,  # Small number of iterations for testing
        output_level = 2  # More detailed output for testing
    )
  })

  # Check if any of the expected warning patterns are present
  expect_true(
    any(grepl("did not converge", warnings))
  )
  
  # Test that we get a colocboost object
  expect_s3_class(result, "colocboost")
  
  # Check structure of results
  expect_type(result$data_info, "list")
  expect_type(result$model_info, "list")
  
  # Check dimensions
  expect_equal(length(result$data_info$variables), ncol(test_sumstat_data$X))
  expect_equal(result$data_info$n_outcomes, 2)
})

# Test 2: HyPrColoc compatible format
test_that("colocboost runs with HyPrColoc compatible format", {
  # Run colocboost with effect matrices
  warnings <- capture_warnings({
    result <- colocboost(
        effect_est = test_sumstat_data$effect_est,
        effect_se = test_sumstat_data$effect_se,
        effect_n = test_sumstat_data$effect_n,
        LD = test_sumstat_data$LD,
        M = 10,  # Small number of iterations for testing
        output_level = 2  # More detailed output for testing
    )
  })

  # Check if any of the expected warning patterns are present
  expect_true(
    any(grepl("did not converge", warnings))
  )
  
  # Test that we get a colocboost object
  expect_s3_class(result, "colocboost")
  
  # Check dimensions
  expect_equal(length(result$data_info$variables), ncol(test_sumstat_data$X))
  expect_equal(result$data_info$n_outcomes, 2)
})

# Test 3: Multiple LD matrices with summary statistics
test_that("colocboost runs with matched LD matrices", {
  # Create a list of identical LD matrices for demonstration
  LD_list <- list(test_sumstat_data$LD, test_sumstat_data$LD)
  
  # Run colocboost with summary statistics and multiple LD matrices
  warnings <- capture_warnings({
    result <- colocboost(
        sumstat = test_sumstat_data$sumstat,
        LD = LD_list,
        M = 10,  # Small number of iterations for testing
        output_level = 2  # More detailed output for testing
    )
  })

  # Check if any of the expected warning patterns are present
  expect_true(
    any(grepl("did not converge", warnings))
  )
  
  # Test that we get a colocboost object
  expect_s3_class(result, "colocboost")
  
  # Check dimensions
  expect_equal(length(result$data_info$variables), ncol(test_sumstat_data$X))
  expect_equal(result$data_info$n_outcomes, 2)
})

# Test 4: Arbitrary LD matrices with dictionary mapping
test_that("colocboost runs with dictionary-mapped LD matrices", {
  # Create a list of identical LD matrices for demonstration
  LD_list <- list(test_sumstat_data$LD, test_sumstat_data$LD)
  
  # Create a dictionary mapping sumstat indices to LD indices
  # First sumstat uses first LD, second sumstat uses second LD
  dict_sumstatLD <- matrix(c(1:2, 1:2), ncol = 2)
  
  # Run colocboost with dictionary mapping
  warnings <- capture_warnings({
    result <- colocboost(
        sumstat = test_sumstat_data$sumstat,
        LD = LD_list,
        dict_sumstatLD = dict_sumstatLD,
        M = 10,  # Small number of iterations for testing
        output_level = 2  # More detailed output for testing
    )
  })

  # Check if any of the expected warning patterns are present
  expect_true(
    any(grepl("did not converge", warnings))
  )
  
  # Test that we get a colocboost object
  expect_s3_class(result, "colocboost")
  
  # Check dimensions
  expect_equal(length(result$data_info$variables), ncol(test_sumstat_data$X))
  expect_equal(result$data_info$n_outcomes, 2)
})

# Test 5: Missing LD matrix (LD-free approach)
test_that("colocboost runs with missing LD matrix", {
  # Run colocboost without LD matrix (should default to diagonal)
  warnings <- capture_warnings({
    result <- colocboost(
        sumstat = test_sumstat_data$sumstat,
        M = 1,  # Only one iteration expected in LD-free case
        output_level = 2  # More detailed output for testing
    )
  })

  # Check if any of the expected warning patterns are present
  expect_true(
    any(grepl("The smallest number of variables across outcomes is 20 < 100", warnings)) 
  )
  
  # Test that we get a colocboost object
  expect_s3_class(result, "colocboost")
  
  # Check dimensions
  expect_equal(length(result$data_info$variables), ncol(test_sumstat_data$X))
  expect_equal(result$data_info$n_outcomes, 2)
})

# Test 6: Error handling for mismatched inputs
test_that("colocboost handles mismatched inputs correctly", {
  # Create mismatched effect matrices
  bad_effect_est <- test_sumstat_data$effect_est[1:(nrow(test_sumstat_data$effect_est)-1), ]
  
  # Expect error with mismatched dimensions
  expect_warning(
    colocboost_validate_input_data(
      effect_est = bad_effect_est,
      effect_se = test_sumstat_data$effect_se
    ),
    "Error: effect_est and effect_se should be the same dimension!"
  )
})

# Test 7: Summary statistics without sample size
test_that("colocboost handles missing sample size correctly", {
  # Create summary stats without sample size
  sumstat_no_n <- lapply(test_sumstat_data$sumstat, function(df) {
    df$n <- NULL
    return(df)
  })
  
  # Should run but give a warning about missing sample size
  warnings <- capture_warnings({
    result <- colocboost(
      sumstat = sumstat_no_n,
      LD = test_sumstat_data$LD,
      M = 10,
      output_level = 2
    )
  })

  # Check if any of the expected warning patterns are present
  expect_true(
    any(grepl("Providing the sample size", warnings)) || 
    any(grepl("did not converge", warnings))
  )
  
  # Still should get a valid result
  expect_s3_class(result, "colocboost")
})

test_that("an all-NA n column is treated as omitted for that outcome only", {
  a <- b <- make_validation_sumstat(100)
  a$z[10] <- b$z[80] <- 8
  a$n <- NA_real_
  b$n <- c(900, 1100, rep(NA_real_, 98))
  for (ld in list(NULL, make_validation_ld(100))) {
    fit <- function(x, y) colocboost(sumstat = list(x, y), LD = ld, M = 1, output_level = 2)
    warnings <- capture_warnings(actual <- fit(a, b))
    expected_warnings <- capture_warnings(expected <- fit(a[c("z", "variant")], transform(b, n = 1000)))
    expect_true(any(grepl("Outcome 1 in sumstat", warnings)))
    expect_identical(warnings, expected_warnings)
    expect_identical(actual, expected)
  }
})

# Test 8: Handling of NA variants
test_that("colocboost removes NA variants correctly", {
  sumstat_with_na <- test_sumstat_data$sumstat
  sumstat_with_na[[1]]$variant[1:2] <- NA
  
  warnings <- capture_warnings({
    validated_data <- colocboost_validate_input_data(
      sumstat = sumstat_with_na,
      LD = test_sumstat_data$LD
    )
  })
  
  expect_true(any(grepl("Removed variant with NA from sumstat 1", warnings)))
  # Should have 2 fewer variants
  expect_true(length(validated_data$Z[[1]]) == length(validated_data$Z[[2]])-2)
})

# Test 9: Handling of duplicate variants
test_that("colocboost removes duplicate variants correctly", {
  sumstat_with_dup <- test_sumstat_data$sumstat
  # Duplicate the first variant
  sumstat_with_dup[[1]] <- rbind(
    sumstat_with_dup[[1]][1, ],
    sumstat_with_dup[[1]]
  )
  
  warnings <- capture_warnings({
    result <- colocboost(
      sumstat = sumstat_with_dup,
      LD = test_sumstat_data$LD
    )
  })
  
  expect_true(any(grepl("Removed duplicate variants from sumstat 1", warnings)))
  expect_s3_class(result, "colocboost")
  # Should be back to original count
  expect_equal(length(result$data_info$variables), ncol(test_sumstat_data$X))
})

# Test 10: Handling of mismatched variants between sumstat and LD
test_that("colocboost handles variant mismatch between sumstat and LD", {
  # Create LD with different variant names
  LD_modified <- test_sumstat_data$LD
  rownames(LD_modified) <- colnames(LD_modified) <- paste0("SNP", 11:30)
  
  warnings <- capture_warnings({
    result <- colocboost_validate_input_data(
      sumstat = test_sumstat_data$sumstat,
      LD = LD_modified
    )
  })
  
  # Should warn about removing variants
  expect_true(any(grepl("removing.*variants since those variants are not in LD", warnings)))
})

# Test 11: Error when no common variants
test_that("colocboost errors with no common variants", {
  # Create LD with completely different variant names
  LD_no_overlap <- test_sumstat_data$LD
  rownames(LD_no_overlap) <- colnames(LD_no_overlap) <- paste0("DIFF", 1:20)
  
  warnings <- capture_warnings(
    colocboost_validate_input_data(
      sumstat = test_sumstat_data$sumstat,
      LD = LD_no_overlap
    )
  )
  expect_true(any(grepl("removing.*variants since those variants are not in LD", warnings)))
  expect_true(any(grepl("is empty after filtering", warnings)))
})

test_that("colocboost_validate_input_data covers individual input validation edge cases", {
  X <- make_validation_x()
  y <- seq_len(nrow(X))
  Y3 <- list(y, y + 1, y + 2)

  X_unequal_1 <- matrix(seq_len(24), nrow = 6, ncol = 4)
  X_unequal_2 <- matrix(seq_len(30), nrow = 6, ncol = 5)
  expect_warning(
    expect_null(colocboost_validate_input_data(
      X = list(X_unequal_1, X_unequal_2),
      Y = list(y, y + 1)
    )),
    "same number of variables"
  )

  X_dup <- X
  colnames(X_dup) <- c("SNP1", "SNP1", "SNP2", "SNP3")
  expect_message(
    validated_dup <- colocboost_validate_input_data(X = X_dup, Y = y),
    "Removed duplicate columns from X matrix"
  )
  expect_equal(validated_dup$keep_variable_individual[[1]], c("SNP1", "SNP2", "SNP3"))

  expect_warning(
    expect_null(colocboost_validate_input_data(
      X = list(X, X),
      Y = Y3
    )),
    "dict_YX"
  )

  expect_warning(
    expect_null(colocboost_validate_input_data(
      X = list(X, X),
      Y = Y3,
      dict_YX = matrix(c(1, 1, 2, 2), ncol = 2, byrow = TRUE)
    )),
    "matched X for outcome 3"
  )

  expect_warning(
    expect_null(colocboost_validate_input_data(
      X = list(X, X),
      Y = Y3,
      dict_YX = matrix(c(1, 1, 1, 2, 2, 2, 3, 1), ncol = 2, byrow = TRUE)
    )),
    "different matched X for outcome 1"
  )

  expect_warning(
    expect_null(colocboost_validate_input_data(
      X = list(X, X),
      Y = Y3,
      dict_YX = matrix(c(1, 1, 2, 2, 3, 3), ncol = 2, byrow = TRUE)
    )),
    "enough X matrices"
  )

  X_na <- X
  X_na[1, 1] <- NA
  expect_warning(
    expect_null(colocboost_validate_input_data(X = X_na, Y = y)),
    "Input X must not contain missing values"
  )
})

test_that("colocboost_validate_input_data covers summary reference mapping validation", {
  LD <- make_validation_ld()
  sumstat3 <- rep(list(make_validation_sumstat()), 3)
  LD2 <- list(LD, LD)

  expect_warning(
    expect_null(colocboost_validate_input_data(sumstat = sumstat3, LD = LD2)),
    "dict_sumstatLD"
  )

  expect_warning(
    expect_null(colocboost_validate_input_data(
      sumstat = sumstat3,
      LD = LD2,
      dict_sumstatLD = matrix(c(1, 1, 2, 2), ncol = 2, byrow = TRUE)
    )),
    "matched.*sumstat"
  )

  expect_warning(
    expect_null(colocboost_validate_input_data(
      sumstat = sumstat3,
      LD = LD2,
      dict_sumstatLD = matrix(c(1, 1, 1, 2, 2, 2, 3, 1), ncol = 2, byrow = TRUE)
    )),
    "multiple matched"
  )

  expect_warning(
    expect_null(colocboost_validate_input_data(
      sumstat = sumstat3,
      LD = LD2,
      dict_sumstatLD = matrix(c(1, 1, 2, 2, 3, 3), ncol = 2, byrow = TRUE)
    )),
    "enough.*matrices"
  )

  expect_warning(
    expect_null(colocboost_validate_input_data(
      sumstat = list(make_validation_sumstat()),
      LD = diag(3)
    )),
    "has no variant names"
  )
})

test_that("a square LD matrix can use column names for both axes", {
  ld <- make_validation_ld(100)
  ld[10, 11] <- ld[11, 10] <- .9
  ss <- data.frame(variant = colnames(ld), z = 0, n = 1000)
  ss$z[10:11] <- c(9, 8.9)
  cols_only <- ld
  rownames(cols_only) <- NULL
  named_ids <- ld
  colnames(named_ids) <- setNames(colnames(ld), paste0("id", 1:100))
  for (m in c(1, 500)) {
    fit <- colocboost(sumstat = list(ss, ss), LD = ld, M = m)
    got <- colocboost(sumstat = list(ss, ss), LD = cols_only, M = m)
    expect_true(length(got$vcp) > 0L)
    expect_equal(got$vcp, fit$vcp)
    expect_equal(got$cos_summary, fit$cos_summary)
    named <- colocboost(sumstat = list(ss, ss), LD = named_ids, M = m)
    expect_equal(named$vcp, fit$vcp)
    expect_equal(named$cos_summary, fit$cos_summary)
  }
  expect_warning(expect_null(colocboost_validate_input_data(
    sumstat = list(ss), LD = ld[-1, ])), "square")
  expect_warning(expect_null(colocboost_validate_input_data(
    sumstat = list(ss), LD = ld[100:1, ])), "row and column names")
  colnames(cols_only)[1] <- colnames(cols_only)[2]
  expect_warning(expect_null(colocboost_validate_input_data(
    sumstat = list(ss), LD = cols_only)), "unique row and column names")
})

test_that("LD and X_ref follow the observed variants in target order", {
  ld <- make_validation_ld()
  ld[1, 2] <- ld[2, 1] <- 0.95
  x <- make_validation_x(n = 3)
  target <- c("SNP1", "SNP3", "SNP4", "SNP2")
  observed <- target[-2L]  # SNP3 is missing in this trait

  for (ref in c("LD", "X_ref")) {
    data <- process_sumstat(
      Z = list(c(1, 2, 4)), N = list(NULL), Var_y = list(NULL), SeBhat = list(NULL),
      ld_matrices = list(if (ref == "LD") ld else x),
      variant_lists = list(c("SNP1", "SNP2", "SNP4")), dict = 1L,
      target_variants = target, ref_label = ref
    )$results[[1]]
    expect_identical(data$variable_miss, 2L)
    expect_equal(data$XtY, c(1, 0, 4, 2))
    expected <- if (ref == "LD") ld[observed, observed] else x[, observed]
    expect_identical(data$XtX, expected)
  }
})

test_that("original-scale standard errors follow observed variants and trait-specific LD scales", {
  ld <- make_validation_ld()
  ld[1, 4] <- ld[4, 1] <- 0.4
  target <- c("SNP1", "SNP3", "SNP4", "SNP2")
  observed <- target[-2L]
  variants <- c("SNP1", "SNP2", "SNP4")
  z <- c(1, 2, 4)
  se <- c(0.1, 0.2, 0.3)
  ord <- match(observed, variants)
  adj <- 1 / (z[ord]^2 + 98)
  d <- sqrt(2 * adj) / se[ord]
  for (ref in c("LD", "X_ref", "No_ref")) {
    x <- switch(ref, LD = ld, X_ref = make_validation_x(n = 3), No_ref = 1)
    data <- process_sumstat(
      Z = list(z, z), N = list(100, 100), Var_y = list(2, 2), SeBhat = list(se, 2 * se),
      ld_matrices = list(x), variant_lists = list(variants, variants), dict = c(1L, 1L),
      target_variants = target, ref_label = ref
    )
    xty <- numeric(4)
    xty[-2] <- z[ord] * sqrt(adj) * 2 / se[ord]
    expect_equal(data$results[[1]]$XtY, xty)
    expect_equal(data$results[[2]]$XtY, xty / 2)
    if (ref == "LD") {
      expect_equal(data$unified_dict, 1:2)
      expected <- ld[observed, observed] * outer(d, d)
      expect_equal(data$results[[1]]$XtX, expected)
      expect_equal(data$results[[2]]$XtX, expected / 4)
    } else {
      expect_equal(data$unified_dict, c(1, 1))
      expect_equal(data$results[[1]]$XtX, if (ref == "X_ref") x[, observed] else 1)
    }
  }
})

test_that("standardized beta and SE inputs recover the same Z and CoS with var_y", {
  ld <- make_validation_ld(100)
  z <- data.frame(variant = colnames(ld), z = 0, n = 1000)
  z$z[10] <- 9
  se <- 1 / sqrt(z$z^2 + z$n - 2)
  b <- data.frame(variant = z$variant, beta = z$z * se, sebeta = se, n = z$n, var_y = 1)
  scaled <- transform(b, beta = 2 * beta, sebeta = 2 * sebeta, var_y = 4)

  fit <- function(a, b) colocboost(sumstat = list(a, b), LD = ld, M = 1)
  ref <- fit(z, z)
  result <- fit(b, scaled)
  expect_equal(result$data_info$z, ref$data_info$z)
  expect_equal(result$cos_summary$top_variable, "SNP10")
  expect_equal(result$cos_details$cos_npc, ref$cos_details$cos_npc)
})

test_that("focal proxy selection uses only variants observed in the focal LD panel", {
  # Global SNP4 is missing in the other trait. SNP4 and SNP2 are local columns 3 and 1.
  ld <- diag(3)
  ld[3, 1] <- ld[1, 3] <- 0.9
  data <- list(dict = 1:2, data = list(
    list(X = NULL, XtX = ld, ref_label = "LD", variable_miss = 1L),
    list(X = NULL, XtX = diag(3), ref_label = "LD", variable_miss = 4L)
  ))
  para <- list(L = 2, P = 4, update_y = c(1, 1), coloc_thresh = 0.9,
               prioritize_jkstar = TRUE, jk_equiv_corr = 0.8, jk_equiv_loglik = 1)
  model <- function(r) list(correlation = r, change_loglike = r, res = r)
  update <- function(other) {
    models <- list(model(c(0, 0.7, 0, 0.8)), model(other))
    boost_check_update_jk_focal(models, para, data)$update_temp$real_update_jk
  }
  expect_equal(update(c(0, 0.8, 0, 0)), c(2, 2))
  expect_equal(update(c(0.8, 0, 0, 0)), c(4, NA))
})

test_that("one round respects explicit NPC cutoffs with and without LD", {
  ld <- make_validation_ld(100)
  a <- data.frame(variant = colnames(ld), z = 0, n = 1000)
  a$z[10] <- 8
  for (ref in list(ld, NULL)) {
    fit <- function(ss = list(a, a), ...) {
      run <- function() colocboost(sumstat = ss, LD = ref,
                                   M = if (is.null(ref)) 500 else 1, ...)
      if (!is.null(ref)) return(run())
      expect_warning(result <- run(), "Without LD")
      result
    }
    expect_equal(fit()$cos_summary$top_variable, "SNP10")
    expect_null(fit(cos_npc_cutoff = 0.999)$cos_summary)
    expect_null(fit(npc_outcome_cutoff = 0.999)$cos_summary)
    if (is.null(ref)) {
      a$n <- 1e5
      b <- a
      b$z[c(10, 80)] <- c(0, 8)
      expect_length(fit(list(a, b), output_level = 2, cos_npc_cutoff = 0.999)$ucos_details$ucos_outcomes_npc$npc_outcome, 2)
      # Both native uCoS score about 0.473 at the fixed reference size.
      expect_length(fit(list(a, b), output_level = 2, npc_outcome_cutoff = 0.2)$ucos_details$ucos_outcomes_npc$npc_outcome, 2)
      expect_null(fit(list(a, b), output_level = 2, npc_outcome_cutoff = 0.5)$ucos_details$ucos_outcomes_npc)
    }
  }
})

test_that("single-update purity maps each trait from the global variant indices", {
  a <- b <- make_validation_ld(101)
  a[10, 11] <- a[11, 10] <- 0.79
  b[10, 11] <- b[11, 10] <- 0.95
  ss <- data.frame(variant = colnames(a), z = 0, n = 1000)
  ss$z[10:11] <- c(9, 8.999)

  # SNP3 is absent only in A. Moving it in B must not change either LD lookup.
  for (focal in list(ss, rbind(ss[-3, ], ss[3, ]))) {
    result <- colocboost(sumstat = list(ss[-3, ], focal), LD = list(a, b),
                         focal_outcome_idx = 2, M = 1, min_abs_corr = 0.8)
    expect_equal(result$cos_summary$purity, 0.95)
    expect_setequal(unlist(result$cos_details$cos$cos_variables), c("SNP10", "SNP11"))
  }
})

test_that("missing Z scores are omitted per trait before LD and X_ref alignment", {
  a <- b <- make_validation_sumstat()
  a$z[2] <- NA_real_
  a$z[3] <- 0
  for (ref in list(list(LD = make_validation_ld()), list(X_ref = make_validation_x(n = 3)))) {
    validate <- function(x) do.call(colocboost_validate_input_data, c(list(sumstat = list(x, b)), ref))
    expect_warning(actual <- validate(a), "contains NA values")
    expect_identical(actual, validate(a[-2, ]))
    expect_identical(actual$keep_variable_sumstat, list(a$variant[-2], b$variant))
    expect_equal(actual$Z[[1]][2], 0)
  }

  a$z[] <- NA_real_
  expect_warning(expect_null(colocboost_validate_input_data(sumstat = list(a, b), LD = make_validation_ld())),
                 "no observed Z scores")
})

test_that("missing Z scores preserve original variant IDs and observed duplicates", {
  a <- make_validation_sumstat()
  dup <- rbind(a[2, ], a)
  dup$z[1] <- NA_real_
  expect_warning(x <- colocboost_validate_input_data(sumstat = dup, LD = make_validation_ld()),
                 "contains NA values")
  expect_identical(x$Z, colocboost_validate_input_data(sumstat = a, LD = make_validation_ld())$Z)

  a$variant <- NULL
  a$z[2] <- NA_real_
  ld <- make_validation_ld()
  rownames(ld) <- colnames(ld) <- paste0("variant_", 1:4)
  expect_warning(
    expect_warning(x <- colocboost_validate_input_data(sumstat = a, LD = ld), "default names"),
    "contains NA values"
  )
  expect_identical(x$keep_variable_sumstat[[1]], colnames(ld)[-2])
})

test_that("colocboost_validate_input_data covers summary statistic value validation", {
  LD <- make_validation_ld()
  variants <- paste0("SNP", 1:4)

  expect_warning(
    expect_null(colocboost_validate_input_data(
      sumstat = list(data.frame(beta = 1:4, n = 100, variant = variants)),
      LD = LD
    )),
    "either z"
  )

  expect_warning(
    expect_null(colocboost_validate_input_data(
      sumstat = list(data.frame(beta = c(1, NA, 3, 4), sebeta = 1, n = 100, variant = variants)),
      LD = LD
    )),
    "cannot have missing values"
  )

  expect_warning(
    expect_null(colocboost_validate_input_data(
      sumstat = list(data.frame(beta = 1:4, sebeta = c(1, 1, 0, 1), n = 100, variant = variants)),
      LD = LD
    )),
    "zero or negative"
  )

  sumstat_na_z <- make_validation_sumstat()
  sumstat_na_z$z[1] <- NA
  expect_warning(
    validated_na_z <- colocboost_validate_input_data(sumstat = list(sumstat_na_z), LD = LD),
    "contains NA values"
  )
  expect_false(anyNA(validated_na_z$Z[[1]]))

  sumstat_bad_n <- make_validation_sumstat()
  sumstat_bad_n$n[1] <- 1
  expect_warning(
    expect_null(colocboost_validate_input_data(sumstat = list(sumstat_bad_n), LD = LD)),
    "Sample size N"
  )

  sumstat_bad_var_y <- make_validation_sumstat()
  sumstat_bad_var_y$var_y <- -1
  expect_warning(
    expect_null(colocboost_validate_input_data(sumstat = list(sumstat_bad_var_y), LD = LD)),
    "var_y"
  )
})
