#' @title Set of functions for post inferences from ColocBoost
#'
#' @description
#' The `colocboost_post_inference` functions access basic properties inferences from a fitted ColocBoost model. This documentation serves as a summary for all related post-inference functions.
#'
#'
#' @details
#' The following functions are included in this set:
#' `get_cormat` a fast function to calculate correlation matrix from individual level data.
#' `check_null_post` a function to remove the spurious signals.
#' `get_purity` a function to calculate within-CoS purity.
#' `get_modularity` a function to calculate modularity for a given number of clusters.
#' `get_n_cluster` a function to get the number of clusters based on modularity-based hierarchical clustering method.
#' `get_between_purity` a function to calculate purity between two CoS.
#' `get_cos_evidence` a function to get the evidence of colocalization.
#' `w_purity` a function to calculate within-CoS purity for each single weight from one SEC.
#'
#' These functions are not exported individually and are accessed via `colocboost_post_inference`.
#'
#' @rdname colocboost_post_inference
#' @keywords cb_post_inference
#' @noRd
colocboost_post_inference <- function() {
  message("This function performs post-inference on ColocBoost output. See the documentation for details.")
}


#' @title A fast function to calculate correlation matrix (LD matrix) from individual level data
#' @description
#' This function calculates the correlation matrix (LD matrix) from individual level data.
#'
#' @param X A matrix of individual level data.
#' @param intercepte A logical value indicating whether to include an intercept in the model. Default is FALSE.
#'
#' @return A correlation matrix (LD matrix).
#'
#' @examplesIf requireNamespace("MASS", quietly = TRUE)
#' # colocboost example
#' set.seed(1)
#' N <- 1000
#' P <- 100
#' # Generate X with LD structure
#' sigma <- 0.9^abs(outer(1:P, 1:P, "-"))
#' X <- MASS::mvrnorm(N, rep(0, P), sigma)
#' cormat <- get_cormat(X)
#'
#' @keywords cb_post_inference
#' @family colocboost_utilities
#' @export
get_cormat <- function(X, intercepte = TRUE) {
  X <- t(X)
  # Center each variable
  if (intercepte) {
    X <- X - rowMeans(X)
  }
  # Standardize each variable
  X <- X / sqrt(rowSums(X^2))
  # Calculate correlations
  cr <- tcrossprod(X)
  return(cr)
}

#' @title Perform modularity-based hierarchical clustering for a correlation matrix
#' @description
#' This function performs a modularity-based hierarchical clustering approach to identify clusters from a correlation matrix.
#'
#' @param cormat A correlation matrix.
#' @param min_cluster_corr The small correlation for the weights distributions across different iterations to be decided having only one cluster. Default is 0.8.
#'
#' @return A list containing:
#' \item{cluster}{A binary matrix indicating the cluster membership of each variable.}
#' \item{Q_modularity}{The modularity values for the identified clusters.}
#'
#' @examplesIf requireNamespace("MASS", quietly = TRUE)
#' # Example usage
#' set.seed(1)
#' N <- 100
#' P <- 4
#' sigma <- matrix(0.2, nrow = P, ncol = P)
#' diag(sigma) <- 1
#' sigma[1:2, 1:2] <- 0.9
#' sigma[3:4, 3:4] <- 0.9
#' X <- MASS::mvrnorm(N, rep(0, P), sigma)
#' cormat <- get_cormat(X)
#' clusters <- get_hierarchical_clusters(cormat)
#' clusters$cluster
#' clusters$Q_modularity
#'
#' @keywords cb_post_inference
#' @family colocboost_utilities
#' @export
get_hierarchical_clusters <- function(cormat, min_cluster_corr = 0.8) {
  # Handle edge case: single element matrix
  if (nrow(cormat) == 1 || ncol(cormat) == 1) {
    # Return a single cluster with one element and zero modularity
    return(list(
      "cluster" = matrix(1, nrow = nrow(cormat), ncol = 1),
      "Q_modularity" = 0
    ))
  }
  
  # Perform hierarchical clustering approach
  hc <- hclust(as.dist(1 - cormat))
  # Get the optimal number of clusters
  opt_cluster <- get_n_cluster(hc, cormat, min_cluster_corr = min_cluster_corr)
  n_cluster <- opt_cluster$n_cluster
  Q_modularity <- opt_cluster$Qmodularity
  # Obtain the final clusters
  index <- cutree(hc, n_cluster)
  B <- sapply(1:n_cluster, function(t) as.numeric(index == t))
  B <- as.matrix(B)
  return(list("cluster" = B, "Q_modularity" = Q_modularity))
}

#' Function to calculate modularity for a given number of clusters
#' @param Weight A matrix of weights
#' @param B A matrix of binary values indicating the clusters
#' @return The modularity value
#' @keywords cb_post_inference
#' @noRd
get_modularity <- function(Weight, B) {
  if (dim(Weight)[1] == 1) return(0)
  if (nrow(B) != nrow(Weight)) {
    stop("B must have one row per variable in Weight")
  }
  if (any(rowSums(B) == 0)) {
    stop("Each row of B must belong to one cluster")
  }
  index <- max.col(B, ties.method = "first")
  get_modularity_partition(get_modularity_components(Weight), index, ncol(B))
}

get_modularity_components <- function(Weight) {
  W_pos <- Weight * (Weight > 0)
  W_neg <- Weight * (Weight < 0)
  K_pos <- colSums(W_pos)
  K_neg <- colSums(W_neg)
  m_pos <- sum(K_pos)
  m_neg <- sum(K_neg)
  list(
    W_pos = W_pos,
    W_neg = W_neg,
    K_pos = K_pos,
    K_neg = K_neg,
    m_pos = m_pos,
    m_neg = m_neg,
    m = m_pos + m_neg
  )
}

get_modularity_partition <- function(mod_components, index, n_cluster) {
  if (nrow(mod_components$W_pos) == 1) return(0)
  if (mod_components$m == 0) return(0)

  index_factor <- factor(index, levels = seq_len(n_cluster))
  block_sum <- function(W) {
    row_sums <- rowsum(W, index_factor, reorder = TRUE)
    vapply(seq_len(n_cluster), function(i) sum(row_sums[i, index == i]), numeric(1))
  }
  group_sum <- function(x) {
    as.numeric(rowsum(matrix(x, ncol = 1), index_factor, reorder = TRUE))
  }

  A_pos <- block_sum(mod_components$W_pos)
  A_neg <- block_sum(mod_components$W_neg)
  D_pos <- group_sum(mod_components$K_pos)
  D_neg <- group_sum(mod_components$K_neg)

  if (mod_components$m_pos == 0 & mod_components$m_neg == 0) return(0)

  if (mod_components$m_pos == 0) {
    Q_positive <- 0
    Q_negative <- sum(A_neg - D_neg^2 / mod_components$m_neg) / mod_components$m_neg
  } else if (mod_components$m_neg == 0) {
    Q_positive <- sum(A_pos - D_pos^2 / mod_components$m_pos) / mod_components$m_pos
    Q_negative <- 0
  } else {
    Q_positive <- sum(A_pos - D_pos^2 / mod_components$m_pos) / mod_components$m_pos
    Q_negative <- sum(A_neg - D_neg^2 / mod_components$m_neg) / mod_components$m_neg
  }

  Q <- mod_components$m_pos / mod_components$m * Q_positive -
    mod_components$m_neg / mod_components$m * Q_negative
  return(Q)
}

#' Function to get the number of clusters based on modularity-based hierarchical clustering method
#' @param hc A hierarchical clustering object
#' @param Sigma A matrix of weights
#' @param m The number of clusters
#' @param min_cluster_corr The minimum correlation threshold for clustering within the same cluster
#' @return A list containing the number of clusters and modularity values
#' @keywords cb_post_inference
#' @noRd
#' @importFrom stats cutree
get_n_cluster <- function(hc, Sigma, m = ncol(Sigma), min_cluster_corr = 0.8) {
  if (min(Sigma) > min_cluster_corr) {
    IND <- 1
    Q <- 1
  } else {
    Q <- numeric(m)
    if (ncol(Sigma) < 10) {
      m <- ncol(Sigma)
      Q <- numeric(m)
    }
    mod_components <- get_modularity_components(Sigma)
    for (i in 1:m)
    {
      index <- cutree(hc, i)
      Q[i] <- get_modularity_partition(mod_components, index, i)
    }

    IND <- which(Q == max(Q))
    L <- length(IND)
    if (L > 1) IND <- IND[1]
  }
  return(list(
    "n_cluster" = IND,
    "Qmodularity" = Q
  ))
}

#' Function to calculate within-CoS purity for each single weight from one SEC
#' @keywords cb_post_inference
#' @noRd
w_purity <- function(weights, X = NULL, Xcorr = NULL, N = NULL, n = 100, coverage = 0.95,
                     min_abs_corr = 0.5, median_abs_corr = NULL, miss_idx = NULL, ref_label = "LD") {
  
  tmp_purity <- apply(weights, 2, function(w) {
    pos <- w_cs(w, coverage = coverage)
    # deal with missing snp here
    if (!is.null(Xcorr)) {
      pos <- match(pos, setdiff(1:length(w), miss_idx))
    }
    get_purity(pos, X = X, Xcorr = Xcorr, N = N, n = n, ref_label = ref_label)
  })
  if (is.null(median_abs_corr)) {
    is_pure <- which(tmp_purity[1, ] >= min_abs_corr)
  } else {
    is_pure <- which(tmp_purity[1, ] >= min_abs_corr | tmp_purity[3, ] >= median_abs_corr)
  }
  return(is_pure)
}


# Screening excludes the set, whereas CoS and uCoS evidence retain only the set.
# The caller selects the coefficients; the loss and missing-variant mapping agree.
get_cs_profile <- function(cs_beta, ref, trait) {
  n <- trait$N
  if (!is.null(ref$X)) {
    return(mean((trait$Y - ref$X %*% as.matrix(cs_beta))^2) * n / (n - 1))
  }
  scale <- if (is.null(n)) 1 else n - 1
  if (is.null(n)) cs_beta <- cs_beta / 100
  xty <- trait$XtY
  miss <- trait$variable_miss
  if (length(miss)) {
    xty <- xty[-miss]
    cs_beta <- cs_beta[-miss]
  }
  quadratic <- if (identical(ref$ref_label, "No_ref")) {
    sum(cs_beta^2)
  } else {
    sum(compute_XtX_product(ref$XtX, cs_beta, ref$ref_label) * cs_beta)
  }
  trait$YtY / scale - 2 * sum(cs_beta * (xty / scale)) + quadratic
}

# Regional test over observed variants and all original input outcomes.
passes_no_ld_peak <- function(z, set, miss, L) {
  s <- setdiff(set, miss)
  length(s) > 0 && 2 * (length(z) - length(miss)) * stats::pnorm(-max(abs(z[s]))) <= 0.05 / L
}

#' Function to remove the spurious signals
#' @importFrom utils head tail
#' @keywords cb_post_inference
#' @noRd
check_null_post <- function(cb_obj,
                            coloc_sets_temp,
                            coloc_outcomes,
                            check_null = 0.1,
                            check_null_method = "profile",
                            weaker_effect = TRUE) {
  extract_last <- function(lst) {
    tail(lst, n = 1)
  }
  extract_first <- function(lst) {
    head(lst, n = 1)
  }

  get_cs_obj <- function(cs_beta, res, tau, func_simplex, lambda, LD_free,
                         X = NULL, Y = NULL, N = NULL,
                         XtX = NULL, YtY = NULL, XtY = NULL, miss_idx = NULL,
                         ref_label = "LD") {
    correlation <- get_correlation(
      X = X, res = res, XtY = XtY, N = N, YtY = YtY,
      XtX = XtX, beta_k = cs_beta, miss_idx = miss_idx,
      ref_label = ref_label
    )
    z <- get_z(correlation, n = N, res)
    abs_cor <- abs(correlation)
    jk <- which(abs_cor == max(abs_cor))
    jk <- ifelse(length(jk) == 1, jk, sample(jk, 1))
    P <- length(z)
    ld_jk <- get_LD_jk(jk,
      X = X, XtX = XtX, N = N,
      remain_idx = setdiff(1:P, miss_idx), P = P, ref_label = ref_label
    )
    ld_feature <- sqrt(abs(ld_jk))
    # - calculate delta
    delta <- boost_KL_delta(
      z = z, ld_feature = ld_feature, 
      func_simplex = func_simplex, lambda = lambda, 
      ref_label = ref_label, update_jk = jk
    )
    scaling_factor <- if (!is.null(N)) (N - 1) else 1
    cov_Xtr <- if (!is.null(X)) {
      t(X) %*% res / scaling_factor
    } else {
      res / scaling_factor
    }
    obj_ld <- if (LD_free) ld_feature else rep(1, length(ld_feature))
    obj_ld[miss_idx] <- 0
    exp_term <- obj_ld * (abs(cov_Xtr))
    return(tau * matrixStats::logSumExp(exp_term / tau + log(delta)))
  }

  update_res <- function(X = NULL, Y = NULL, XtX = NULL, XtY = NULL, N = NULL, cs_beta, miss_idx, ref_label = "LD") {
    if (!is.null(X)) {
      return(Y - X %*% cs_beta)
    } else if (!is.null(XtX)) {
      scaling.factor <- if (!is.null(N)) N - 1 else 1
      beta_scaling <- if (!is.null(N)) 1 else 100
      if (length(miss_idx) != 0) {
        xty <- XtY[-miss_idx] / scaling.factor
        res.tmp <- rep(0, length(XtY))
        if (identical(ref_label, "No_ref")) {
          res.tmp[-miss_idx] <- xty - cs_beta[-miss_idx] / beta_scaling
        } else {
          XtX_beta <- compute_XtX_product(XtX, cs_beta[-miss_idx] / beta_scaling, ref_label)
          res.tmp[-miss_idx] <- xty - XtX_beta / scaling.factor
        }
      } else {
        xty <- XtY / scaling.factor
        if (identical(ref_label, "No_ref")) {
          res.tmp <- xty - (cs_beta / beta_scaling)
        } else {
          XtX_beta <- compute_XtX_product(XtX, cs_beta / beta_scaling, ref_label)
          res.tmp <- xty - XtX_beta / scaling.factor
        }
      }
      return(res.tmp)
    }
  }
  # - add hoc - for single-trait fine-mapping results
  cut <- if (length(cb_obj$cb_data) == 1) 0.2 else 1

  # ----- null filtering
  cb_data <- cb_obj$cb_data
  cs_change <- check_cs_change <- matrix(0, nrow = length(coloc_sets_temp), ncol = cb_obj$cb_model_para$L)
  colnames(cs_change) <- colnames(check_cs_change) <- paste0("change_obj_", 1:cb_obj$cb_model_para$L)
  if (cb_obj$cb_model_para$L == 1L && !is.null(cb_obj$cb_model_para$ucos_reference)) {
    # Native no-LD uCoS have no objective or profile gate.
    pass <- vapply(coloc_sets_temp, passes_no_ld_peak, logical(1),
                   z = cb_obj$cb_model[[1]]$z_univariate, miss = cb_data$data[[1]]$variable_miss,
                   L = cb_obj$cb_model_para$L_input)
    return(list(cs_change = as.data.frame(cs_change), is_non_null = which(pass)))
  }
  max_change <- matrix(0, nrow = length(coloc_sets_temp), ncol = cb_obj$cb_model_para$L)
  for (i in 1:length(coloc_sets_temp)) {
    cs_variants <- as.numeric(unlist(coloc_sets_temp[[i]]))
    if (!length(cs_variants)) next
    for (j in coloc_outcomes) {
      cs_beta <- cb_obj$cb_model[[j]]$beta
      cs_beta[cs_variants] <- 0
      X_dict <- cb_data$dict[j]
      ref_label_j <- cb_data$data[[X_dict]]$ref_label
      if (check_null_method == "profile") {
        cs_profile <- get_cs_profile(cs_beta, cb_data$data[[X_dict]], cb_data$data[[j]])
        last_profile <- extract_last(cb_obj$cb_model[[j]]$profile_loglike_each)
        change <- abs(cs_profile - last_profile)
        # - add hoc
        if (min(cb_obj$cb_model[[j]]$multi_correction_univariate[cs_variants]) >= cut) {
          change <- 0
        }
        # - check_null
        check_cs_change[i, j] <- change / diff(range(cb_obj$cb_model[[j]]$profile_loglike_each))
        cs_change[i, j] <- change # / diff(range(cb_obj$cb_model[[j]]$profile_loglike_each))
        first_profile <- extract_first(cb_obj$cb_model[[j]]$profile_loglike_each)
        max_change[i, j] <- (first_profile - last_profile) >= cb_obj$cb_model[[j]]$check_null_max
      } else if (check_null_method == "obj") {
        res <- update_res(
          X = cb_data$data[[X_dict]]$X, Y = cb_data$data[[j]]$Y,
          XtX = cb_data$data[[X_dict]]$XtX, XtY = cb_data$data[[j]]$XtY,
          N = cb_data$data[[j]]$N, cs_beta,
          miss_idx = cb_data$data[[j]]$variable_miss,
          ref_label = ref_label_j
        )
        cs_obj <- get_cs_obj(cs_beta, res, cb_obj$cb_model_para$tau, cb_obj$cb_model_para$func_simplex,
          cb_obj$cb_model_para$lambda,
          LD_free = cb_obj$cb_model_para$LD_free,
          X = cb_data$data[[X_dict]]$X, N = cb_data$data[[j]]$N,
          XtX = cb_data$data[[X_dict]]$XtX, XtY = cb_data$data[[X_dict]]$XtY,
          YtY = cb_data$data[[X_dict]]$YtY,
          miss_idx = cb_data$data[[j]]$variable_miss,
          ref_label = ref_label_j
        )
        last_obj <- min(cb_obj$cb_model[[j]]$obj_path)
        change <- abs(cs_obj - last_obj)
        if (length(cb_obj$cb_model[[j]]$obj_path) == 1) {
          total_obj <- change
        } else {
          total_obj <- diff(range(cb_obj$cb_model[[j]]$obj_path))
        }
        check_cs_change[i, j] <- if (isTRUE(change == 0)) 0 else change / total_obj
        cs_change[i, j] <- change
        # No-reference grouping tests for an effect directly; |r| shrinks with N at fixed Z.
        max_change[i, j] <- identical(ref_label_j, "No_ref") || total_obj >= cb_obj$cb_model[[j]]$check_null_max
      }
    }
  }
  if (!weaker_effect) {
    check_cs_change <- cs_change
    if (cb_obj$cb_model_para$L == 1){
      check_null_max_tmp <- cb_obj$cb_model[[j]]$check_null_max_ucos
    } else {
      check_null_max_tmp <- cb_obj$cb_model[[j]]$check_null_max
    }
    check_null_tmp <- sapply(1:cb_obj$cb_model_para$L, function(j) check_null_max_tmp)
  } else {
    check_null_tmp <- rep(check_null, cb_obj$cb_model_para$L)
  }
  cs_change <- as.data.frame(cs_change * max_change) # changed
  for (ii in 1:nrow(check_cs_change)) {
    cs_tmp <- check_cs_change[ii, ]
    check_cs_change[ii, ] <- (cs_tmp > check_null_tmp)
  }
  is_non_null <- which(rowSums(check_cs_change * max_change) != 0)

  # Without LD: regional Bonferroni screen. A candidate set is kept only if at least one of its outcomes l satisfies
  # 2 * P_l * Phi(-max_{j in set} |z_jl|) <= 0.05 / L, with the original marginal z, P_l the observed variants of l and L all input
  # outcomes (also in a one-outcome object). Under a complete regional null this bounds the probability of any report by 0.05 for any LD
  # and any correlation across outcomes (the set maximum never exceeds the regional maximum; union bound). Not applied if any outcome of the
  # set has an LD reference.
  if (length(is_non_null) > 0 &&
      all(vapply(coloc_outcomes, function(j) identical(cb_data$data[[cb_data$dict[j]]]$ref_label, "No_ref"), logical(1)))) {
    L_all <- if (is.null(cb_obj$cb_model_para$L_input)) cb_obj$cb_model_para$L else cb_obj$cb_model_para$L_input
    regional_pass <- vapply(is_non_null, function(i) {
      cs_variants <- as.numeric(unlist(coloc_sets_temp[[i]]))
      any(vapply(coloc_outcomes, function(j) {
        z <- cb_obj$cb_model[[j]]$z_univariate
        miss <- cb_data$data[[j]]$variable_miss
        passes_no_ld_peak(z, cs_variants, miss, L_all)
      }, logical(1)))
    }, logical(1))
    is_non_null <- is_non_null[regional_pass]
  }

  ll <- list(
    "cs_change" = cs_change,
    "is_non_null" = is_non_null
  )
  return(ll)
}

#' Function to calculate within-CoS purity
#' @keywords cb_post_inference
#' @noRd
#' @importFrom stats na.omit
get_purity <- function(pos, X = NULL, Xcorr = NULL, N = NULL, n = 100, ref_label = "LD") {
  get_upper_tri <- Rfast::upper_tri
  get_median <- Rfast::med

  if (sum(is.na(pos)) != 0) {
    pos <- as.numeric(na.omit(pos))
  }

  if (length(pos) == 1) {
    return(c(1, 1, 1))
  } else {
    # Subsample the columns if necessary.
    if (length(pos) > n) {
      pos <- sample(pos, n)
    }

    if (is.null(Xcorr)) {
      X_sub <- X[, pos]
      X_sub <- as.matrix(X_sub)
      corr <- suppressWarnings({ get_cormat(X_sub) })
      corr[which(is.na(corr))] <- 0
      value <- abs(get_upper_tri(corr))
    } else {
      if (identical(ref_label, "No_ref") || length(Xcorr) == 1) {
        value <- 0
      } else if (identical(ref_label, "X_ref")) {
        corr <- suppressWarnings({ get_cormat(Xcorr[, pos]) })
        corr[which(is.na(corr))] <- 0
        value <- abs(get_upper_tri(corr))
      } else {
        value <- abs(get_upper_tri(Xcorr[pos, pos]))
      }
    }
    return(c(
      min(value),
      max(value),
      get_median(value)
    ))
  }
}

#' Calculate purity between two CoS
#' @keywords cb_post_inference
#' @noRd
#' @importFrom stats na.omit
get_between_purity <- function(pos1, pos2, X = NULL, Xcorr = NULL, miss_idx = NULL, P = NULL, ref_label = "LD") {
  get_matrix_mult <- function(X_sub1, X_sub2) {
    X_sub1 <- t(X_sub1)
    X_sub2 <- t(X_sub2)
    # Standardize each variable
    X_sub1 <- X_sub1 / sqrt(rowSums(X_sub1^2))
    X_sub1[is.nan(X_sub1)] <- 0
    X_sub2 <- X_sub2 / sqrt(rowSums(X_sub2^2))
    X_sub2[is.nan(X_sub2)] <- 0
    # Calculate correlations
    cr <- tcrossprod(X_sub1, X_sub2)
    return(cr)
  }
  get_median <- Rfast::med

  if (is.null(Xcorr)) {
    X_sub1 <- scale(X[, pos1, drop = FALSE], center = T, scale = F)
    X_sub2 <- scale(X[, pos2, drop = FALSE], center = T, scale = F)
    value <- abs(get_matrix_mult(X_sub1, X_sub2))
  } else {
    if (identical(ref_label, "No_ref") || (length(Xcorr) == 1 && Xcorr == 1)) {
      value <- 0
    } else {
      if (length(miss_idx) != 0) {
        pos1 <- na.omit(match(pos1, setdiff(1:P, miss_idx)))
        pos2 <- na.omit(match(pos2, setdiff(1:P, miss_idx)))
      }
      if (length(pos1) != 0 & length(pos2) != 0) {
        if (identical(ref_label, "X_ref")) {
          X_sub1 <- scale(Xcorr[, pos1, drop = FALSE], center = T, scale = F)
          X_sub2 <- scale(Xcorr[, pos2, drop = FALSE], center = T, scale = F)
          value <- abs(get_matrix_mult(X_sub1, X_sub2))
        } else {
          value <- abs(Xcorr[pos1, pos2])
        }
      } else {
        value <- 0
      }
    }
  }
  return(c(min(value), max(value), get_median(value)))
}

#' @importFrom stats var
#' @noRd
get_outcome_profile_change <- function(outcome_idx, set, cb_obj, label) {
  model <- cb_obj$cb_model[[outcome_idx]]
  trait <- cb_obj$cb_data$data[[outcome_idx]]
  ref <- cb_obj$cb_data$data[[cb_obj$cb_data$dict[outcome_idx]]]
  cs_beta <- numeric(cb_obj$cb_model_para$P)
  cs_beta[set] <- model$beta[set]
  profile <- get_cs_profile(cs_beta, ref, trait)
  scale <- if (is.null(trait$N)) 1 else trait$N - 1
  yty <- if (!is.null(ref$X)) var(trait$Y) else trait$YtY / scale
  if (yty - profile <= 0) {
    warning("Possible summary statistics and LD mismatch for outcome ", outcome_idx,
            " when evaluating the ", label, " profile. See https://statfungen.github.io/colocboost/articles/.")
  }
  max(0, max(model$profile_loglike_each) - profile)
}

get_npuc <- function(npc_outcome) {
  lead <- which.max(npc_outcome)
  npc_outcome[lead] * prod(1 - npc_outcome[-lead])
}

#' Function to get the evidence of colocalization
#' @keywords cb_post_inference
#' @noRd
get_cos_evidence <- function(cb_obj, coloc_out, data_info) {
  get_cos_config <- function(w, config_idx, weight_fudge_factor = 1.5, use_entropy = FALSE, 
                             residual_correlation = NULL, coverage = 0.95) {
    w_outcome <- colnames(w)
    config_outcome <- paste0("outcome", config_idx)
    pos <- which(w_outcome %in% config_outcome)
    w_config <- w[, pos, drop = FALSE]
    int_w <- get_integrated_weight(w_config, weight_fudge_factor = weight_fudge_factor, 
                                   use_entropy = use_entropy, residual_correlation = residual_correlation)
    unlist(get_in_cos(int_w, coverage = coverage))
  }

  avWeight <- coloc_out$avWeight
  check_null_max <- sapply(cb_obj$cb_model, function(cb) cb$check_null_max)
  outcome_names <- data_info$outcome_info$outcome_names
  n_cos <- length(avWeight)
  npc <- numeric(n_cos)
  normalization_evidence <- vector("list", n_cos)
  ucos_cache <- list()
  para <- cb_obj$cb_model_para
  pos <- match(data_info$variables, para$variables)
  for (i in seq_len(n_cos)) {
    w <- avWeight[[i]]
    outcomes <- coloc_out$coloc_outcomes[[i]]
    refs <- cb_obj$cb_data$dict[outcomes]
    # Score each possible single-trait set before the reference data are discarded.
    w_out <- w[pos, , drop = FALSE]
    colnames(w_out) <- sub("^Y", "outcome", colnames(w_out))
    own <- lapply(outcomes, function(l) {
      get_cos_config(w_out, l, para$weight_fudge_factor, para$use_entropy,
                     para$residual_correlation, para$coverage)
    })
    own_idx <- lapply(own, function(s) pos[s])
    alone <- get_ucos_evidence(cb_obj, list(
      ucos = own_idx, outcome = outcomes, outcome_name = outcome_names[outcomes]
    ))
    alone$ucos_set <- vapply(own, function(s) paste(sort(as.integer(s)), collapse = ","), "")
    if (any(sapply(refs, function(d) identical(cb_obj$cb_data$data[[d]]$ref_label, "No_ref")))) {
      prob <- get_share_prob(get_lbf_no_LD(cb_obj$cb_model, cb_obj$cb_data, outcomes))
      # Sharing has prior odds 1:2 against no effect or an independent effect.
      df <- data.frame(outcomes_index = outcomes, relative_logLR = stats::qlogis(prob) + log(2),
                       npc_outcome = prob, ucos_relative_logLR = alone$relative_logLR,
                       ucos_npc_outcome = alone$npc_outcome,
                       ucos_set = alone$ucos_set)
    } else {
      cos <- get_cos_config(w, outcomes, para$weight_fudge_factor, para$use_entropy,
                            para$residual_correlation, para$coverage)
      change <- vapply(outcomes, get_outcome_profile_change, numeric(1), cos, cb_obj, "CoS")
      ratio <- change / check_null_max[outcomes]
      df <- data.frame(outcomes_index = outcomes, relative_logLR = ratio, npc_outcome = 1 - exp(-2 * ratio))
      purity <- vapply(seq_along(outcomes), function(k) {
        ref <- cb_obj$cb_data$data[[refs[k]]]
        trait <- cb_obj$cb_data$data[[outcomes[k]]]
        idx <- own_idx[[k]]
        if (!is.null(ref$XtX) && length(trait$variable_miss)) {
          idx <- match(idx, setdiff(seq_len(para$P), trait$variable_miss))
        }
        get_purity(idx, X = ref$X, Xcorr = ref$XtX, N = trait$N,
                   n = para$n_purity, ref_label = ref$ref_label)
      }, numeric(3))
      alone[c("min_abs_cor", "max_abs_cor", "median_abs_cor")] <- as.data.frame(t(purity))
      ucos_cache[[i]] <- alone
    }

    # - calculate normalization probability of colocalization (NPC)
    rownames(df) <- outcome_names[outcomes]
    normalization_evidence[[i]] <- df[order(-df$relative_logLR), ]
    npc[i] <- 1 - get_npuc(normalization_evidence[[i]]$npc_outcome)
  }
  names(normalization_evidence) <- names(npc) <- names(coloc_out$cos)
  return(list(normalization_evidence = normalization_evidence, npc = npc, ucos_cache = ucos_cache))
}



# Evaluate the one-step deletion gain at N = 1000, not at the fitted sample size.
ucos_reference_ratio <- function(z, set, miss, para) {
  n0 <- 1000
  set <- setdiff(set, miss)
  if (!length(set)) return(0)
  z[miss] <- 0
  r <- get_beta(z, n0)
  w <- boost_KL_delta(z, NULL, func_simplex = "only_z2z", ref_label = "No_ref")
  step <- para$learning_rate_init
  if (para$dynamic_learning_rate &&
      para$tau * matrixStats::logSumExp(abs(r) / para$tau + log(w)) > 0.5) {
    step <- max(step, 0.5 / (1 + para$learning_rate_decay))
  }
  # Normalize across observed variants, not just those in the final set.
  w[miss] <- 0
  beta <- step * w[set] / sum(w) * sign(r[set])
  gain <- sum(beta * (2 * r[set] - beta))
  max(0, gain) / (0.015 * sqrt(n0 / (n0 - 1)))
}

#' Function to get the evidence of trait-specific ucos
#' @keywords cb_post_inference
#' @noRd
get_ucos_evidence <- function(cb_obj, ucoloc_info) {
  ref <- cb_obj$cb_model_para$ucos_reference
  normalization_evidence <- lapply(seq_along(ucoloc_info$ucos), function(i) {
    idx <- ucoloc_info$outcome[[i]]
    set <- ucoloc_info$ucos[[i]]
    if (!is.null(ref)) {
      ratio <- ucos_reference_ratio(cb_obj$cb_model[[idx]]$z_univariate, set,
                                    cb_obj$cb_data$data[[idx]]$variable_miss, ref)
    } else {
      ratio <- get_outcome_profile_change(idx, set, cb_obj, "uCoS") / cb_obj$cb_model[[idx]]$check_null_max_ucos
    }
    data.frame(outcome = ucoloc_info$outcome_name[[i]], outcomes_index = idx,
               relative_logLR = ratio, npc_outcome = 1 - exp(-2 * ratio))
  })
  normalization_evidence <- do.call(rbind, normalization_evidence)
  rownames(normalization_evidence) <- names(ucoloc_info$ucos)
  return(normalization_evidence)
}


                                
