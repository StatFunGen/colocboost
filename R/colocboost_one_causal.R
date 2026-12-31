#' @title Set of functions for ColocBoost based on per-trait-one-causal assumption, including LD-free mode and one iteration mode.
#'
#' @description
#' The `colocboost_one_causal` functions access the set of functions for ColocBoost based on per-trait-one-causal assumption.
#'
#'
#' @details
#' The following functions are included in this set:
#' `get_abc` get the colocalization summary table with or without the specific outcomes.
#'
#' These functions are not exported individually and are accessed via `colocboost_one_causal`.
#'
#' @rdname colocboost_one_causal
#' @keywords cb_one_causal
#' @noRd
colocboost_one_causal <- function(cb_model, cb_model_para, cb_data) {
  
  if (cb_model_para$jk_equiv_corr != 0) {
    cb_obj <- colocboost_one_iteration(cb_model, cb_model_para, cb_data)
    cb_obj$cb_model_para$model_used <- "one_causal"
  } else {
    cb_obj <- colocboost_diagLD(cb_model, cb_model_para, cb_data)
    cb_obj$cb_model_para$model_used <- "LD_free"
  }
  return(cb_obj)
}



#' Under one causal per trait assumption with one iteration mode
#'
#' @description
#' Executes one iteration of the ColocBoost algorithm under the one-causal-variant-per-trait
#' assumption. This function provides a simplified approach to examine colocalization patterns
#' for traits with strong marginal associations.
#'
#' @details
#' This version implements an LD-dependent mode that can handle scenarios where LD structures
#' may not perfectly match between datasets but still contain informative signals. The function
#' identifies the most strongly associated variants and evaluates their colocalization evidence.
#'
#' @keywords cb_one_causal
#' @noRd
colocboost_one_iteration <- function(cb_model, cb_model_para, cb_data) {

  if (sum(cb_model_para$update_y == 1) != 0) {
    ######## - some traits updated
    # - step 1: check update clusters
    real_update <- boost_check_update_jk_one_causal(
      cb_model, 
      cb_model_para, 
      cb_data
    )

    # - step 2: boost update
    for (i_update in 1:length(real_update)) {
      # - update cb_model_parameter and report results
      cb_model_para$update_temp <- real_update[[i_update]]
      cb_model_para$jk <- rbind(cb_model_para$jk, real_update[[i_update]]$update_jk)
      cb_model_para$update_status <- cbind(cb_model_para$update_status, as.matrix(real_update[[i_update]]$update_status))
      cb_model_para$real_update_jk <- rbind(cb_model_para$real_update_jk, real_update[[i_update]]$real_update_jk)
      # - update cb_model
      cb_model <- colocboost_update(
        cb_model, 
        cb_model_para, 
        cb_data
      )
    }
  }
  # -- remove redundant parameters
  cb_model_para$num_updates <- 1
  rm_elements <- c("update_temp", "update_y")
  if (!is.null(cb_model_para$need_more)) {
    rm_elements <- c(rm_elements, "need_more")
  }
  if (!is.null(cb_model_para$true_stop)) {
    rm_elements <- c(rm_elements, "true_stop")
  }
  cb_model_para[rm_elements] <- NULL
  for (i in 1:length(cb_model)) {
    cb_model[[i]]$obj_path <- as.numeric(unlist(cb_model[[i]]$obj_path[-1]))
    cb_model[[i]]$obj_single <- as.numeric(unlist(cb_model[[i]]$obj_single[-1]))
    cb_model[[i]]$weights_path <- do.call(rbind, cb_model[[i]]$weights_path)
  }

  cb_obj <- list("cb_data" = cb_data, "cb_model" = cb_model, "cb_model_para" = cb_model_para)
  class(cb_obj) <- "colocboost"
  return(cb_obj)
}


#' Identify and best update trait group for one causal variant - one iteration mode
#'
#' @details
#' The function operates by partitioning traits into different equivalence groups based on
#' correlation patterns and log-likelihood differences.
#'
#' @keywords cb_one_causal
#' @noRd
boost_check_update_jk_one_causal <- function(cb_model, cb_model_para, cb_data) {
  
  pos.update <- which(cb_model_para$update_y == 1)
  update_jk <- rep(NA, cb_model_para$L + 1)
  # - check pairwise equivalent of jk
  if (length(pos.update) == 1) {
    update_status <- rep(0, cb_model_para$L)
    real_update_jk <- rep(NA, cb_model_para$L)
    update_status[pos.update] <- -1
    correlation <- abs(cb_model[[pos.update]]$correlation)
    jk <- which(correlation == max(correlation))
    jk <- ifelse(length(jk) == 1, jk, sample(jk, 1))
    update_jk[c(1, pos.update + 1)] <- c(jk, jk)
    real_update_jk[pos.update] <- jk
    real_update <- list(
      "update_status" = update_status,
      "real_update_jk" = real_update_jk,
      "update_jk" = update_jk
    )
    real_update <- list(real_update)
  } else {
    # -- extract data and model based on pos.update
    model_update <- cb_model[pos.update]
    X_dict <- cb_data$dict[pos.update]

    # -- define jk and jk_each
    cor_vals_each <- do.call(cbind, lapply(model_update, function(cc) cc$correlation))
    abs_cor_vals_each <- abs(cor_vals_each)
    jk_each <- apply(abs_cor_vals_each, 2, function(temp) {
      jk_temp <- which(temp == max(temp))
      return(ifelse(length(jk_temp) == 1, jk_temp, sample(jk_temp, 1)))
    })
    change_each_pair <- check_pair_jkeach(jk_each, pos.update,
      model_update = model_update,
      cb_data = cb_data,
      X_dict = X_dict,
      jk_equiv_corr = cb_model_para$jk_equiv_corr,
      jk_equiv_loglik = cb_model_para$jk_equiv_loglik
    )
    # define category with same jk
    temp <- sapply(1:nrow(change_each_pair), function(x) {
      tt <- c(x, which(change_each_pair[x, ] != 0))
      return(paste0(sort(tt), collapse = ";"))
    })
    temp <- merge_sets(temp)
    cate <- lapply(temp, function(x) as.numeric(unlist(strsplit(x, ";"))))

    real_update <- lapply(cate, function(cate_each) {
      update_status <- rep(0, cb_model_para$L)
      real_update_jk <- rep(NA, cb_model_para$L)
      true_update <- as.numeric(cate_each)
      if (length(true_update) > 1) {
        update_status[pos.update[true_update]] <- 1
      } else {
        update_status[pos.update[true_update]] <- -1
      }
      abs_cor_vals_redefine <- rowSums(abs_cor_vals_each[, true_update, drop = FALSE])
      jk_redefine <- which(abs_cor_vals_redefine == max(abs_cor_vals_redefine))
      jk_redefine <- ifelse(length(jk_redefine) == 1, jk_redefine, sample(jk_redefine, 1))
      real_update_jk[pos.update[true_update]] <- jk_redefine
      update_jk[c(1, pos.update + 1)] <- c(jk_redefine, jk_each)
      return(list(
        "update_status" = update_status,
        "real_update_jk" = real_update_jk,
        "update_jk" = update_jk
      ))
    })
  }
  return(real_update)
}



#' ColocBoost under one causal per trait assumption - LD-free mode
#' @description
#' Executes one iteration of the ColocBoost algorithm under the one-causal-variant-per-trait
#' assumption. This function provides a simplified approach to examine colocalization patterns
#' for traits without using any LD information.
#'
#' @keywords cb_one_causal
#' @noRd
colocboost_diagLD <- function(cb_model, cb_model_para, cb_data) {
  
  if (sum(cb_model_para$update_y == 1) == 1) {
    pos.update <- which(cb_model_para$update_y == 1)
    update_jk <- rep(NA, cb_model_para$L + 1)
    update_status <- rep(0, cb_model_para$L)
    real_update_jk <- rep(NA, cb_model_para$L)
    update_status[pos.update] <- -1
    correlation <- abs(cb_model[[pos.update]]$correlation)
    jk <- which(correlation == max(correlation))
    jk <- ifelse(length(jk) == 1, jk, sample(jk, 1))
    update_jk[c(1, pos.update + 1)] <- c(jk, jk)
    real_update_jk[pos.update] <- jk
    # - update cb_model_parameter and report results
    cb_model_para$update_temp <- list(
      "update_status" = update_status,
      "real_update_jk" = real_update_jk
    )
    cb_model_para$jk <- rbind(cb_model_para$jk, update_jk)
    cb_model_para$update_status <- cbind(cb_model_para$update_status, as.matrix(update_status))
    cb_model_para$real_update_jk <- rbind(cb_model_para$real_update_jk, real_update_jk)
    cb_model <- colocboost_update(
      cb_model, 
      cb_model_para, 
      cb_data
    )
  }

  if (sum(cb_model_para$update_y == 1) > 1) {
    cb_model_tmp <- cb_model
    ######## - initial update to get weight
    pos.update <- which(cb_model_para$update_y == 1)
    model_update <- cb_model[pos.update]
    X_dict <- cb_data$dict[pos.update]
    cor_vals_each <- do.call(cbind, lapply(model_update, function(cc) cc$correlation))
    abs_cor_vals_each <- abs(cor_vals_each)
    jk_each <- apply(abs_cor_vals_each, 2, function(temp) {
      jk_temp <- which(temp == max(temp))
      return(ifelse(length(jk_temp) == 1, jk_temp, sample(jk_temp, 1)))
    })
    no_LD <- any(sapply(X_dict, function(d) identical(cb_data$data[[d]]$ref_label, "No_ref")))
    if (no_LD) {
      cate <- group_outcomes_no_LD(get_lbf_no_LD(cb_model, cb_data, pos.update))
    } else {
      weights <- c()
      for (iy in pos.update) {
        update_status <- rep(0, cb_model_para$L)
        real_update_jk <- rep(NA, cb_model_para$L)
        update_status[iy] <- -1
        jk <- jk_each[which(pos.update == iy)]
        real_update_jk[iy] <- jk
        cb_model_para$update_temp <- list(
          "update_status" = update_status,
          "real_update_jk" = real_update_jk
        )
        # - update cb_model
        cb_model_tmp <- colocboost_update(
          cb_model_tmp,
          cb_model_para,
          cb_data
        )
        weights <- rbind(weights, unlist(cb_model_tmp[[iy]]$weights_path))
      }
      ###### overlap weights
      overlap_pair <- check_pair_overlap(weights, coverage = 0.95)
      ###### change change loglikelihood
      change_each_pair <- check_pair_jkeach(jk_each, pos.update,
        model_update = model_update,
        cb_data = cb_data,
        X_dict = X_dict,
        jk_equiv_corr = cb_model_para$jk_equiv_corr,
        jk_equiv_loglik = cb_model_para$jk_equiv_loglik
      )
      change_each_pair <- change_each_pair * overlap_pair
      # define category with same jk
      temp <- sapply(1:nrow(change_each_pair), function(x) {
        tt <- c(x, which(change_each_pair[x, ] != 0))
        return(paste0(sort(tt), collapse = ";"))
      })
      temp <- merge_sets(temp)
      cate <- lapply(temp, function(x) as.numeric(unlist(strsplit(x, ";"))))
    }
    update_jk <- rep(NA, cb_model_para$L + 1)
    real_update <- lapply(cate, function(cate_each) {
      update_status <- rep(0, cb_model_para$L)
      real_update_jk <- rep(NA, cb_model_para$L)
      true_update <- as.numeric(cate_each)
      if (length(true_update) > 1) {
        update_status[pos.update[true_update]] <- 1
      } else {
        update_status[pos.update[true_update]] <- -1
      }
      abs_cor_vals_redefine <- rowSums(abs_cor_vals_each[, true_update, drop = FALSE])
      jk_redefine <- which(abs_cor_vals_redefine == max(abs_cor_vals_redefine))
      jk_redefine <- ifelse(length(jk_redefine) == 1, jk_redefine, sample(jk_redefine, 1))
      real_update_jk[pos.update[true_update]] <- jk_redefine
      update_jk[c(1, pos.update + 1)] <- c(jk_redefine, jk_each)
      return(list(
        "update_status" = update_status,
        "real_update_jk" = real_update_jk,
        "update_jk" = update_jk
      ))
    })

    # - step 2: boost update
    for (i_update in 1:length(real_update)) {
      # - update cb_model_parameter and report results
      cb_model_para$update_temp <- real_update[[i_update]]
      cb_model_para$jk <- rbind(cb_model_para$jk, real_update[[i_update]]$update_jk)
      cb_model_para$update_status <- cbind(cb_model_para$update_status, as.matrix(real_update[[i_update]]$update_status))
      cb_model_para$real_update_jk <- rbind(cb_model_para$real_update_jk, real_update[[i_update]]$real_update_jk)
      # - update cb_model
      cb_model <- colocboost_update(
        cb_model, 
        cb_model_para, 
        cb_data
      )
    }
  }
  # -- remove redundant parameters
  cb_model_para$num_updates <- 1
  rm_elements <- c("update_temp", "update_y")
  if (!is.null(cb_model_para$need_more)) {
    rm_elements <- c(rm_elements, "need_more")
  }
  if (!is.null(cb_model_para$true_stop)) {
    rm_elements <- c(rm_elements, "true_stop")
  }
  cb_model_para[rm_elements] <- NULL
  for (i in 1:length(cb_model)) {
    cb_model[[i]]$obj_path <- as.numeric(unlist(cb_model[[i]]$obj_path[-1]))
    cb_model[[i]]$obj_single <- as.numeric(unlist(cb_model[[i]]$obj_single[-1]))
    cb_model[[i]]$weights_path <- do.call(rbind, cb_model[[i]]$weights_path)
  }
  
  cb_obj <- list("cb_data" = cb_data, "cb_model" = cb_model, "cb_model_para" = cb_model_para)
  class(cb_obj) <- "colocboost"
  return(cb_obj)
}


# SER: each trait has no effect or one effect (equal prior odds), uniform over observed variants.
# A shared effect is uniform over the intersection. The sharing cutoff is independent of CoS coverage.
.ser_share_cutoff <- 0.95
group_outcomes_no_LD <- function(lbf, share_cutoff = .ser_share_cutoff) {
  do.call(c, lapply(join_outcomes_no_LD(lbf), check_group_no_LD, lbf = lbf, share_cutoff = share_cutoff))
}

# Greedily join groups under a CRP prior (concentration 1). Save each split for rechecking.
join_outcomes_no_LD <- function(lbf) {
  observed <- is.finite(lbf)                                # variants that can be the causal variant of each outcome (later, of each group)
  n_obs <- colSums(observed)
  nodes <- lapply(seq_len(ncol(lbf)), function(l) list(members = l, parts = NULL))
  log_bf <- matrixStats::colLogSumExps(lbf) - log(n_obs)    # log Bayes factor of an outcome: one causal variant against no effect
  effect <- stats::plogis(log_bf, log.p = TRUE)             # log probability that the outcome has an effect
  alpha <- exp(sweep(lbf, 2, log_bf + log(n_obs)))          # SER posterior of the causal variant
  same <- crossprod(alpha)                                  # probability that two independent draws are the same variant
  common <- crossprod(observed)                             # number of variants observed for both
  while (length(nodes) > 1) {
    size <- vapply(nodes, function(nd) length(nd$members), 1)
    # same / (common / (n_obs * n_obs)): against the prior probability of the same variant (1 / P when all P variants are observed)
    log_odds <- log(same * (outer(n_obs, n_obs) / common)) + outer(effect, effect, "+") +
      outer(size, size, function(a, b) lgamma(a + b) - lgamma(a) - lgamma(b))
    log_odds[common == 0] <- -Inf                           # no variant observed for both: they cannot share
    diag(log_odds) <- -Inf
    if (max(log_odds) <= 0) break
    pair <- sort(arrayInd(which.max(log_odds), dim(log_odds)))
    i <- pair[1]
    j <- pair[2]
    nodes[[i]] <- list(members = sort(c(nodes[[i]]$members, nodes[[j]]$members)), parts = list(nodes[[i]], nodes[[j]]))
    nodes[[j]] <- NULL
    joint <- alpha[, i] * alpha[, j]
    alpha[, i] <- joint / sum(joint)
    observed[, i] <- observed[, i] & observed[, j]
    effect[i] <- 0
    alpha <- alpha[, -j, drop = FALSE]
    observed <- observed[, -j, drop = FALSE]
    n_obs <- colSums(observed)
    effect <- effect[-j]
    same <- same[-j, -j, drop = FALSE]
    same[i, ] <- same[, i] <- crossprod(alpha, alpha[, i])
    common <- crossprod(observed)
  }
  return(nodes)
}

# The joint score is the same for every member; break ties by conditional support.
weakest_no_LD <- function(share, lbf, share_cutoff = .ser_share_cutoff) {
  if (min(share, get_coloc_prob(lbf)) >= share_cutoff) return(integer(0))
  which.min(share)
}

# Recheck removed traits within their original subgroups.
check_group_no_LD <- function(node, lbf, share_cutoff) {
  g <- node$members
  apart <- integer(0)
  while (length(g) > 1) {
    group <- lbf[, g, drop = FALSE]
    k <- weakest_no_LD(get_share_prob(group), group, share_cutoff)
    if (!length(k)) break
    apart <- c(apart, g[k])
    g <- g[-k]
  }
  earlier <- function(nd) {                                 # largest sub-groups made only of outcomes set apart
    if (all(nd$members %in% apart)) return(list(nd))
    if (is.null(nd$parts)) return(list())
    c(earlier(nd$parts[[1]]), earlier(nd$parts[[2]]))
  }
  c(list(g), do.call(c, lapply(earlier(node), check_group_no_LD, lbf = lbf, share_cutoff = share_cutoff)))
}

# Conditional on the others sharing: shared, no effect and independent effect have equal prior odds.
get_share_prob <- function(lbf) {
  separate <- -stats::plogis(-(matrixStats::colLogSumExps(lbf) - log(colSums(is.finite(lbf)))), log.p = TRUE)   # log(1 + Bayes factor): no effect or an own causal variant
  all <- rowSums(lbf)
  if (!any(is.finite(all))) return(rep(0, ncol(lbf)))      # no variant observed for all outcomes: they cannot share
  shared <- matrixStats::logSumExp(all)
  stats::plogis(sapply(seq_len(ncol(lbf)), function(l) {
    rest <- rowSums(lbf[, -l, drop = FALSE])
    shared - matrixStats::logSumExp(rest) + (log(sum(is.finite(rest))) - log(sum(is.finite(all)))) - separate[l]
  }))
}

# Grouping only: sharing versus independent traits. Independent draws may select the same variant.
get_coloc_prob <- function(lbf) {
  separate <- -stats::plogis(-(matrixStats::colLogSumExps(lbf) - log(colSums(is.finite(lbf)))), log.p = TRUE)
  all <- rowSums(lbf)
  if (!any(is.finite(all))) return(rep(0, ncol(lbf)))
  rep(stats::plogis(matrixStats::logSumExp(all) - log(sum(is.finite(all))) - sum(separate)), ncol(lbf))
}

# - log Bayes factors of all variants (rows) for some outcomes (columns); a variant missing for an outcome cannot be its causal variant
get_lbf_no_LD <- function(cb_model, cb_data, outcomes) {
  sapply(outcomes, function(i) {
    observed_ser_lbf(cb_model[[i]]$z, cb_data$data[[i]]$variable_miss)
  })
}

observed_ser_lbf <- function(z, missing_idx) {
  lbf <- get_ser_lbf(z)
  lbf[missing_idx] <- -Inf
  lbf
}

#' Check for overlapping causal effects between trait pairs
#'
#' @description
#' This function evaluates pairs of traits to determine if they share overlapping
#' causal effects. It will used to create the trait group when LD information is not available.
#'
#' @keywords cb_one_causal
#' @noRd
check_pair_overlap <- function(weights, coverage = 0.95) {
  overlap_pair <- matrix(NA, nrow = nrow(weights), ncol = nrow(weights))
  for (i in 1:nrow(weights)) {
    w1 <- weights[i, ]
    cos1 <- get_in_cos(w1, coverage = coverage)[[1]]
    for (j in 1:nrow(weights)) {
      if (j != i) {
        w2 <- weights[j, ]
        cos2 <- get_in_cos(w2, coverage = coverage)[[1]]

        overlap <- intersect(cos1, cos2)
        if (length(overlap) != 0) {
          cumsum1 <- sum(w1[overlap])
          cumsum2 <- sum(w2[overlap])
          overlap_pair[i, j] <- (cumsum1 > 0.5) & (cumsum2 > 0.5)
        } else {
          overlap_pair[i, j] <- FALSE
        }
      } else {
        overlap_pair[i, j] <- FALSE
      }
    }
  }
  overlap_pair <- overlap_pair + t(overlap_pair)
  return(overlap_pair)
}
