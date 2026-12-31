#' @rdname colocboost
#'
#' @title ColocBoost: A gradient boosting informed multi-omics xQTL colocalization method
#'
#' @description `colocboost` implements a proximity adaptive smoothing gradient boosting approach for multi-trait colocalization at gene loci,
#'              accommodating multiple causal variants. This method, introduced by Cao etc. (2025), is particularly suited for scaling
#'              to large datasets involving numerous molecular quantitative traits and disease traits.
#'              In brief, this function fits a multiple linear regression model \eqn{Y = XB + E} in matrix form.
#'              ColocBoost can be generally used in multi-task variable selection regression problem.
#'
#' @details The function \code{colocboost} implements the proximity smoothed gradient boosting method from Cao etc (2025).
#' There is an additional step to help merge the confidence sets with small \code{between_putiry}
#' (default is 0.8) but within the same locus. This step addresses potential instabilities in linkage disequilibrium (LD) estimation
#' that may arise from small sample sizes or discrepancies in minor allele frequencies (MAF) across different confidence sets.
#'
#' @param X A list of genotype matrices for different outcomes, or a single matrix if all outcomes share the same genotypes.
#'          Each matrix should have column names, if sample sizes and variables possibly differing across matrices.
#' @param Y A list of vectors of outcomes or an N by L matrix if it is considered for the same X and multiple outcomes.
#' @param sumstat A list of data.frames of summary statistics.
#'                  The columns of data.frame should include either \code{z} or \code{beta}/\code{sebeta}.
#'                  \code{n} is the sample size for the summary statistics, it is highly recommendation to provide.
#'                  \code{variant} is required if sumstat for different outcomes do not have the same number of variables.
#'                  \code{var_y} is the variance of phenotype (default is 1 meaning that the Y is in the \dQuote{standardized} scale).
#' @param LD A list of correlation matrix indicating the LD matrix for each genotype. It also could be a single matrix if all sumstats were
#'           obtained from the same genotypes. Provide either \code{LD} or \code{X_ref}, not both.
#'           If neither is provided, LD-free mode is used.
#' @param X_ref A reference panel genotype matrix (N_ref x P) or a list of matrices, as an alternative to providing a precomputed
#'              \code{LD} matrix. Column names must include variant names matching those in \code{sumstat}.
#'              When the number of reference panel samples is less than the number of variants (N_ref < P),
#'              this avoids storing the full P x P LD matrix and reduces memory usage.
#'              When N_ref >= P, LD is precomputed from \code{X_ref} internally.
#'              Provide either \code{LD} or \code{X_ref}, not both. If neither is provided, LD-free mode is used.
#' @param dict_YX A L by 2 matrix of dictionary for \code{X} and \code{Y} if there exist subsets of outcomes corresponding to the same X matrix.
#'                  The first column should be 1:L for L outcomes. The second column should be the index of \code{X} corresponding to the outcome.
#'                  The innovation: do not provide the same matrix in \code{X} to reduce the computational burden.
#' @param dict_sumstatLD A L by 2 matrix of dictionary for \code{sumstat} and \code{LD} (or \code{X_ref}) if there exist subsets of outcomes
#'                  corresponding to the same sumstat.
#'                  The first column should be 1:L for L sumstat The second column should be the index of \code{LD} (or \code{X_ref}) corresponding to the sumstat.
#'                  The innovation: do not provide the same matrix in \code{LD} to reduce the computational burden.
#' @param outcome_names The names of outcomes, which has the same order for Y.
#' @param focal_outcome_idx The index of the focal outcome if perform GWAS-xQTL ColocBoost
#' @param focal_outcome_variables If \code{focal_outcome_variables = TRUE}, only consider the variables exist in the focal outcome.
#' @param overlap_variables If \code{overlap_variables = TRUE}, only perform colocalization in the overlapped region.
#' @param intercept If \code{intercept = TRUE}, the intercept is fitted. Setting \code{intercept = FALSE} is generally not recommended.
#' @param standardize If \code{standardize = TRUE}, standardize the columns of genotype and outcomes to unit variance.
#' @param effect_est Matrix of variable regression coefficients (i.e. regression beta values) in the genomic region
#' @param effect_se Matrix of standard errors associated with the beta values
#' @param effect_n A scalar or a vector of sample sizes for estimating regression coefficients. Highly recommended!
#'
#' @param M The maximum number of gradient boosting rounds for each outcome (default is 500).
#' @param stop_thresh The stop criterion for overall profile loglikelihood function.
#' @param tau The smooth parameter for proximity adaptive smoothing weights for the best update jk-star.
#' @param learning_rate_init The minimum learning rate for updating in each iteration.
#' @param learning_rate_decay The decayrate for learning rate. If the objective function is large at the early iterations,
#'                  we need to have the higher learning rate to improve the computational efficiency.
#' @param dynamic_learning_rate If \code{dynamic_learning_rate = TRUE}, the dynamic learning rate based on \code{learning_rate_init} and \code{learning_rate_decay} will be used in SEC.
#' @param prioritize_jkstar When \code{prioritize_jkstar = TRUE}, the selected outcomes will prioritize best update j_k^star in SEC.
#' @param func_compare The criterion when we update jk-star in SEC (default is "min_max").
#' @param jk_equiv_corr The LD cutoff between overall best update jk-star and marginal best update jk-l for lth outcome
#' @param jk_equiv_loglik The change of loglikelihood cutoff between overall best update jk-star and marginal best update jk-l for lth outcome
#' @param coloc_thresh The cutoff of checking if the best update jk-star is the potential causal variable for outcome l if jk-l is not similar to jk-star (used in Delayed SEC).
#' @param lambda The ratio \[0,1\] for z^2 and z in fun_prior simplex, default is 0.5
#' @param lambda_focal_outcome The ratio for z^2 and z in fun_prior simplex for the focal outcome, default is 1
#' @param func_simplex The data-driven local association simplex \eqn{\delta} for smoothing the weights. Default is "LD_z2z" is the elastic net for z-score and also weighted by LD.
#' @param func_multi_test The alternative method to check the stop criteria. When \code{func_multi_test = "lfdr"}, boosting iterations will be stopped
#'                      if the local FDR for all variables are greater than \code{lfsr_max}.
#' @param stop_null The cutoff of nominal p-value when \code{func_multi_test = "Z"}.
#' @param multi_test_max The cutoff of the smallest FDR for stop criteria when \code{func_multi_test = "lfdr"} or \code{func_multi_test = "lfsr"}.
#' @param multi_test_thresh The cutoff of the smallest FDR for pre-filtering the outcomes when \code{func_multi_test = "lfdr"} or \code{func_multi_test = "lfsr"}.
#' @param ash_prior The prior distribution for calculating lfsr when \code{func_multi_test = "lfsr"}.
#' @param p.adjust.methods The adjusted pvalue method in stats:p.adj  when \code{func_multi_test = "fdr"}
#' @param residual_correlation The residual correlation based on the sample overlap, it is diagonal if it is NULL.
#'
#' @param coverage A number between 0 and 1 specifying the \dQuote{coverage} of the estimated colocalization confidence sets (CoS) (default is 0.95).
#' @param min_cluster_corr The small correlation for the weights distributions across different iterations to be decided having only one cluster.
#' @param dedup If \code{dedup = TRUE}, the duplicate confidence sets will be removed in the post-processing.
#' @param overlap If \code{overlap = TRUE}, the overlapped confidence sets will be removed in the post-processing.
#' @param n_purity The maximum number of confidence set (CS) variables used in calculating the correlation (\dQuote{purity}) statistics.
#'                  When the number of variables included in the CS is greater than this number, the CS variables are randomly subsampled.
#' @param min_abs_corr Minimum absolute correlation allowed in a confidence set. The default is 0.5 corresponding to a squared correlation of 0.25,
#'                      which is a commonly used threshold for genotype data in genetic studies.
#' @param median_abs_corr An alternative "purity" threshold for the CS. Median correlation between pairs of variables in a CS less than this
#'                          threshold will be filtered out and not reported. When both min_abs_corr and median_abs_corr are set,
#'                          a CS will only be removed if it fails both filters. Default set to NULL but it is recommended to set it to 0.8 in practice.
#' @param median_cos_abs_corr Median absolute correlation between variants allowed to merge multiple colocalized sets. The default is 0.8 corresponding to a stringent threshold
#'                          to merge colocalized sets, which may resulting in a huge set.
#' @param tol A small, non-negative number specifying the convergence tolerance for checking the overlap of the variables in different sets.
#' @param merge_cos When \code{merge_cos = TRUE}, the sets for only one outcome will be merged if passed the \code{median_cos_abs_corr}.
#' @param sec_coverage_thresh A number between 0 and 1 specifying the weight in each SEC (default is 0.8).
#' @param weight_fudge_factor The strength to integrate weight from different outcomes, default is 1.5
#' @param check_null The cut off value for change conditional objective function. Default is 0.1.
#' @param check_null_method The metric to check the null sets. Default is "profile"
#' @param check_null_max The smallest value of change of profile loglikelihood for each outcome in CoS.
#' @param check_null_max_ucos Absolute cutoff for native uCoS and normalization scale for uCoS NPC (default: \code{0.015}).
#'   When all outcomes use summary statistics without an LD reference, this argument is ignored.
#'   Native uCoS and uCoS converted from CoS use the surviving outcome's regional Bonferroni
#'   screen and a fixed reference sample size of 1,000 for NPC, without changing the fit.
#' @param weaker_effect If \code{weaker_effect = TRUE}, consider the weaker single effect due to coupling effects
#' @param LD_free When \code{LD_free = FALSE}, objective function doesn't include LD information.
#' @param use_entropy A logic variable to consider the heterogeneity of traits for a single-effect.
#' @param output_level When \code{output_level = 1}, return basic cos details for colocalization results
#'                     When \code{output_level = 2}, return the ucos details for the single specific effects.
#'                     When \code{output_level = 3}, return the entire Colocboost model to diagnostic results (more space).
#' @param cos_npc_cutoff Minimum threshold of normalized probability of colocalization (NPC) for CoS.
#' @param npc_outcome_cutoff Minimum threshold of normalized probability of colocalized traits in each CoS.
#' @param pvalue_cutoff Maximum threshold of marginal p-values of colocalized variants on colocalized traits in each CoS.
#'
#' @return A \code{"colocboost"} object with some or all of the following elements:
#'
#' \item{cos_summary}{A summary table for colocalization events.}
#' \item{vcp}{The variable colocalized probability for each variable.}
#' \item{cos_details}{A object with all information for colocalization results.}
#' \item{data_info}{A object with detailed information from input data}
#' \item{model_info}{A object with detailed information for colocboost model}
#' \item{ucos_details}{A object with all information for trait-specific effects when \code{output_level = 2}.}
#' \item{diagnositci_details}{A object with diagnostic details for ColocBoost model when \code{output_level = 3}.}
#' 
#' @examplesIf requireNamespace("MASS", quietly = TRUE)
#' # colocboost example
#' set.seed(1)
#' N <- 1000
#' P <- 100
#' # Generate X with LD structure
#' sigma <- 0.9^abs(outer(1:P, 1:P, "-"))
#' X <- MASS::mvrnorm(N, rep(0, P), sigma)
#' colnames(X) <- paste0("SNP", 1:P)
#' L <- 3
#' true_beta <- matrix(0, P, L)
#' true_beta[10, 1] <- 0.5 # SNP10 affects trait 1
#' true_beta[10, 2] <- 0.4 # SNP10 also affects trait 2 (colocalized)
#' true_beta[50, 2] <- 0.3 # SNP50 only affects trait 2
#' true_beta[80, 3] <- 0.6 # SNP80 only affects trait 3
#' Y <- matrix(0, N, L)
#' for (l in 1:L) {
#'   Y[, l] <- X %*% true_beta[, l] + rnorm(N, 0, 1)
#' }
#' res <- colocboost(X = X, Y = Y)
#' res$cos_details$cos$cos_index
#' 
#' @source See detailed instructions in our tutorial portal: \url{https://statfungen.github.io/colocboost/index.html}
#'
#' @family colocboost
#' @importFrom stats na.omit
#' @importFrom Rfast correls upper_tri med
#' @export
colocboost <- function(X = NULL, Y = NULL, # individual data
                       sumstat = NULL, LD = NULL, X_ref = NULL, # summary statistics: either Z, bhat, sebhat, N, var_Y,
                       ###### - index dict for X match multiple Y / LD match multiple sumstat
                       dict_YX = NULL, # Y index for 1st column, X index for 2nd column
                       dict_sumstatLD = NULL, # sumstat index for 1st column, LD index for 2nd column
                       outcome_names = NULL, # the names of outcomes
                       ###### - GWAS-xQTL version
                       focal_outcome_idx = NULL,
                       focal_outcome_variables = TRUE,
                       overlap_variables = FALSE,
                       intercept = TRUE, # centered genotype and phenotype
                       standardize = TRUE, # standardized genotype and phenotype
                       ###### - HyPrColoc input
                       effect_est = NULL, # same as HyPrColoc, beta hat matrix: with rowname of variable names
                       effect_se = NULL, # same as HyPrColoc, sebeta hat matrix with rowname of variable names
                       effect_n = NULL,
                       ###### - Model Parameters
                       M = 500, # maximum iteration for each outcome 
                       stop_thresh = 1e-06, # stop criterion for profile_log and objective functions
                       tau = 0.01, # kernal_tau parameter for proximity smoothing weight
                       learning_rate_init = 0.01, # minimum step size for updating in each boosting round
                       learning_rate_decay = 1, # decay of learning rate
                       dynamic_learning_rate = TRUE, # if dynamic learning rate
                       prioritize_jkstar = TRUE, # if prioritize j_k^star for updating
                       func_compare = "min_max", # the criterion when we update j_k^star in Logic 3
                       jk_equiv_corr = 0.8, # check if jk_star ~ jk_r
                       jk_equiv_loglik = 1, # check if jk_star ~ jk_r.
                       coloc_thresh = 0.1,
                       lambda = 0.5, # the ratio for z^2 and z in weight penalty
                       lambda_focal_outcome = 1, # the ratio for z^2 and z in weight penalty for focal outcome
                       func_simplex = "LD_z2z", # data-driven association simplex
                       func_multi_test = "lfdr",
                       stop_null = 1,
                       multi_test_max = 1,
                       multi_test_thresh = 1,
                       ash_prior = "normal", # only applicable if func_multi_test = lfsr
                       p.adjust.methods = "fdr",
                       residual_correlation = NULL, # phenotypic correlation, it is diagonal if it is NULL
                       ###### - Post Inference Parameters
                       coverage = 0.95, # coverage of CoS
                       min_cluster_corr = 0.8, # only one cluster if all weights correlations bigger than this cut off
                       dedup = TRUE, # if remove the duplicate CoS in the post-processing
                       overlap = TRUE, # if remove the overlapped CoS
                       n_purity = 100, # the number of variables in purity
                       min_abs_corr = 0.5, # the cut off value of purity in each CoS
                       median_abs_corr = NULL,
                       median_cos_abs_corr = 0.8, # minimum LD between two CoS
                       tol = 1e-9, # tol for LD
                       merge_cos = TRUE, # if merge two sets for one outcome
                       sec_coverage_thresh = 0.8,
                       weight_fudge_factor = 1.5, # integrative weight
                       check_null = 0.1, # the cut off value for change conditional objective function
                       check_null_method = "profile", # the metric to check the null sets.
                       check_null_max = 0.025, # the smallest value of change of profile loglikelihood for each outcome.
                       check_null_max_ucos = 0.015, # the smallest value of change of profile loglikelihood for each outcome in uCoS.
                       weaker_effect = TRUE,
                       LD_free = FALSE,
                       use_entropy = FALSE,
                       output_level = 1,
                       ###### - Post filtering parameters
                       cos_npc_cutoff = 0.2, # remove the CoS with cos_npc less than this cutoff
                       npc_outcome_cutoff = 0.2, # remove the colocalized outcome in CoS if npc_outcome less than this cutoff
                       pvalue_cutoff = 1e-3 # remove the colocalized outcome in CoS if pvalue greater than this cutoff
                       ) {
  ###################### ---- one module for data object
  message("Validating input data.")
  # - check if all missing
  check_individual <- (is.null(X) & is.null(Y))
  check_sumstat <- (is.null(sumstat) & (is.null(effect_est) & is.null(effect_se)))
  if (check_individual & check_sumstat) {
    warning("Error: No individual data (X, Y) or summary statistics (sumstat) or (effect_est, effect_se) are provided! Please check!")
    return(NULL)
  }
  if (!is.null(LD) && !is.null(X_ref)) {
    warning("Error: Provide either LD or X_ref, not both.")
    return(NULL)
  }

  # - check input data: individual level data and summary-level data
  validated_data <- colocboost_validate_input_data(
    X = X, Y = Y,
    sumstat = sumstat, LD = LD, X_ref = X_ref,
    dict_YX = dict_YX, dict_sumstatLD = dict_sumstatLD,
    effect_est = effect_est, effect_se = effect_se, effect_n = effect_n,
    overlap_variables = overlap_variables,
    M = M, min_abs_corr = min_abs_corr,
    jk_equiv_corr = jk_equiv_corr, 
    jk_equiv_loglik = jk_equiv_loglik,
    func_simplex = func_simplex,
    cos_npc_cutoff = cos_npc_cutoff,
    npc_outcome_cutoff = npc_outcome_cutoff
  )
  if (is.null(validated_data)) {
    return(NULL)
  }
  # Extract validated data
  X <- validated_data$X
  Y <- validated_data$Y
  yx_dict <- validated_data$yx_dict
  keep_variable_individual <- validated_data$keep_variable_individual
  sumstat <- validated_data$sumstat
  LD <- validated_data$LD
  X_ref <- validated_data$X_ref
  ref_label <- validated_data$ref_label
  sumstatLD_dict <- validated_data$sumstatLD_dict
  keep_variable_sumstat <- validated_data$keep_variable_sumstat
  Z <- validated_data$Z
  N_sumstat <- validated_data$N_sumstat
  Var_y <- validated_data$Var_y
  SeBhat <- validated_data$SeBhat
  
  # Update parameters if LD was not provided
  M <- validated_data$M
  min_abs_corr <- validated_data$min_abs_corr
  jk_equiv_corr <- validated_data$jk_equiv_corr
  jk_equiv_loglik <- validated_data$jk_equiv_loglik
  func_simplex <- validated_data$func_simplex
  # One round defaults to no NPC filtering, including when no LD forced M = 1.
  cos_npc_cutoff <- if (M == 1 && missing(cos_npc_cutoff)) 0 else validated_data$cos_npc_cutoff
  npc_outcome_cutoff <- if (M == 1 && missing(npc_outcome_cutoff)) 0 else validated_data$npc_outcome_cutoff

  # - initial colocboost object
  keep_variables <- c(keep_variable_individual, keep_variable_sumstat)
  overlapped_variables <- Reduce("intersect", keep_variables)
  mean_variables <- mean(sapply(keep_variables, length))
  min_variables <- min(sapply(keep_variables, length))
  if (min_variables < 100) {
    warning(
      "Warning message about the number of variables.\n",
      "The smallest number of variables across outcomes is ", min_variables, " < 100.",
      " If this is what you expected, this is not a problem.",
      " If this is not what you expected, please check input data."
    )
  }
  if (length(overlapped_variables) <= 1) {
    warning(
      "Error: No or only 1 overlapping variables were found across all outcomes, colocalization cannot be performed. ",
      "Please verify the variable names across different outcomes."
    )
    return(NULL)
  } else if ((length(overlapped_variables) / mean_variables) < 0.1) {
    warning(
      "Warning message about the overlapped variables.\n",
      "The average number of variables across outcomes is ", mean_variables,
      ". But only ", length(overlapped_variables), " number of variables overlapped (<10%).\n",
      " If this is what you expected, this is not a problem.",
      " If this is not what you expected, please check if the variable name matched across outcomes."
    )
  }
  cb_data <- colocboost_init_data(
    X = X, Y = Y, dict_YX = yx_dict,
    Z = Z, LD = LD, X_ref = X_ref, ref_label = ref_label,
    N_sumstat = N_sumstat, dict_sumstatLD = sumstatLD_dict,
    Var_y = Var_y, SeBhat = SeBhat,
    keep_variables = keep_variables,
    focal_outcome_idx = focal_outcome_idx,
    focal_outcome_variables = focal_outcome_variables,
    overlap_variables = overlap_variables,
    intercept = intercept,
    standardize = standardize
  )

  ##################  colocboost updates   ###################################
  message("Starting gradient boosting algorithm.")
  cb_obj <- colocboost_workhorse(cb_data,
    M = M,
    prioritize_jkstar = prioritize_jkstar,
    tau = tau,
    learning_rate_init = learning_rate_init,
    learning_rate_decay = learning_rate_decay,
    func_simplex = func_simplex,
    lambda = lambda,
    lambda_focal_outcome = lambda_focal_outcome,
    stop_thresh = stop_thresh,
    func_multi_test = func_multi_test,
    stop_null = stop_null,
    multi_test_max = multi_test_max,
    multi_test_thresh = multi_test_thresh,
    ash_prior = ash_prior,
    p.adjust.methods = p.adjust.methods,
    jk_equiv_corr = jk_equiv_corr,
    jk_equiv_loglik = jk_equiv_loglik,
    func_compare = func_compare,
    coloc_thresh = coloc_thresh,
    LD_free = LD_free,
    dynamic_learning_rate = dynamic_learning_rate,
    focal_outcome_idx = focal_outcome_idx,
    outcome_names = outcome_names
  )

  # --- post-processing of the colocboost updates
  # Decide before splitting outcomes: a no-reference trait can also be part of a mixed fit.
  if (is.null(yx_dict) && identical(ref_label, "No_ref")) {
    cb_obj$cb_model_para$ucos_reference <- list(
      tau = tau, dynamic_learning_rate = dynamic_learning_rate,
      learning_rate_init = learning_rate_init, learning_rate_decay = learning_rate_decay
    )
    if (!missing(check_null_max_ucos)) message("Without LD, uCoS use the regional peak screen instead of check_null_max_ucos.")
  }
  message("Performing inference on colocalization events.")
  cb_output <- colocboost_assemble(cb_obj,
    coverage = coverage,
    weight_fudge_factor = weight_fudge_factor,
    check_null = check_null,
    check_null_method = check_null_method,
    check_null_max = check_null_max,
    check_null_max_ucos = check_null_max_ucos,
    dedup = dedup,
    overlap = overlap,
    n_purity = n_purity,
    min_abs_corr = min_abs_corr,
    sec_coverage_thresh = sec_coverage_thresh,
    median_abs_corr = median_abs_corr,
    min_cluster_corr = min_cluster_corr,
    median_cos_abs_corr = median_cos_abs_corr,
    weaker_effect = weaker_effect,
    merge_cos = merge_cos,
    residual_correlation = residual_correlation,
    use_entropy = use_entropy,
    tol = tol,
    output_level = output_level
  )
  class(cb_output) <- "colocboost"

  # ---- post filtering of the colocboost results (get robust colocalization events)
  cb_output <- get_robust_colocalization(
    cb_output = cb_output,
    cos_npc_cutoff = cos_npc_cutoff,
    npc_outcome_cutoff = npc_outcome_cutoff,
    pvalue_cutoff = pvalue_cutoff,
    weight_fudge_factor = weight_fudge_factor,
    use_entropy = use_entropy,
    residual_correlation = residual_correlation,
    coverage = coverage
  )
  # ---- post filtering of the colocboost results (get robust trait-specific events)
  if ("ucos_details" %in% names(cb_output)) {
    if (is.null(pvalue_cutoff)){
        pvalue_cutoff_ucos <- NULL
    } else {
        # only keep the suggestive significant results
        pvalue_cutoff_ucos <- ifelse(pvalue_cutoff > 1e-5, 1e-5, pvalue_cutoff)
    }
    cb_output <- get_robust_ucos(
        cb_output, 
        npc_outcome_cutoff = npc_outcome_cutoff, 
        pvalue_cutoff = pvalue_cutoff_ucos
    )
  }

  return(cb_output)
}




#' @title Validate and Process All Input Data for ColocBoost
#'
#' @description Internal function to validate and process both individual-level and summary-level input data
#'
#' @param X A list of genotype matrices for different outcomes, or a single matrix if all outcomes share the same genotypes.
#' @param Y A list of vectors of outcomes or an N by L matrix if it is considered for the same X and multiple outcomes.
#' @param sumstat A list of data.frames of summary statistics.
#' @param LD A list of correlation matrix indicating the LD matrix for each genotype. It also could be a single matrix if all sumstats were
#'           obtained from the same genotypes. Provide either \code{LD} or \code{X_ref}, not both.
#'           If neither is provided, LD-free mode is used.
#' @param X_ref A reference panel genotype matrix (N_ref x P) or a list of matrices, as an alternative to providing a precomputed
#'              \code{LD} matrix. Column names must include variant names matching those in \code{sumstat}.
#'              When the number of reference panel samples is less than the number of variants (N_ref < P),
#'              this avoids storing the full P x P LD matrix and reduces memory usage.
#'              When N_ref >= P, LD is precomputed from \code{X_ref} internally.
#'              Provide either \code{LD} or \code{X_ref}, not both. If neither is provided, LD-free mode is used.
#' @param dict_YX A L by 2 matrix of dictionary for X and Y if there exist subsets of outcomes corresponding to the same X matrix.
#' @param dict_sumstatLD A L by 2 matrix of dictionary for sumstat and LD if there exist subsets of outcomes corresponding to the same sumstat.
#' @param effect_est Matrix of variable regression coefficients (i.e. regression beta values) in the genomic region
#' @param effect_se Matrix of standard errors associated with the beta values
#' @param effect_n A scalar or a vector of sample sizes for estimating regression coefficients.
#' @param overlap_variables If overlap_variables = TRUE, only perform colocalization in the overlapped region.
#' @param M The maximum number of gradient boosting rounds for each outcome (default is 500).
#' @param min_abs_corr Minimum absolute correlation allowed in a confidence set.
#'
#' @return A list containing:
#'   \item{X}{Processed list of genotype matrices}
#'   \item{Y}{Processed list of phenotype vectors}
#'   \item{yx_dict}{Dictionary mapping Y to X}
#'   \item{keep_variable_individual}{List of variable names for each X matrix}
#'   \item{sumstat}{Processed list of summary statistics data.frames}
#'   \item{LD}{Processed list of LD matrices}
#'   \item{X_ref}{Processed list of reference genotype matrices}
#'   \item{ref_label}{Style of reference matrices}
#'   \item{sumstatLD_dict}{Dictionary mapping sumstat to LD}
#'   \item{keep_variable_sumstat}{List of variant names for each sumstat}
#'   \item{Z}{List of z-scores for each outcome}
#'   \item{N_sumstat}{List of sample sizes for each outcome}
#'   \item{Var_y}{List of phenotype variances for each outcome}
#'   \item{SeBhat}{List of standard errors for each outcome}
#'   \item{M_updated}{Updated M value (may be changed if LD not provided)}
#'   \item{min_abs_corr_updated}{Updated min_abs_corr value (may be changed if LD not provided)}
#'   \item{jk_equiv_corr_updated}{Updated jk_equiv_corr value}
#'   \item{jk_equiv_loglik_updated}{Updated jk_equiv_loglik value}
#'   \item{func_simplex_updated}{Updated func_simplex value}
#'
#' @keywords internal
colocboost_validate_input_data <- function(X = NULL, Y = NULL,
                                           sumstat = NULL, LD = NULL, X_ref = NULL,
                                           dict_YX = NULL, dict_sumstatLD = NULL,
                                           effect_est = NULL, effect_se = NULL, effect_n = NULL,
                                           overlap_variables = FALSE,
                                           M = 500, min_abs_corr = 0.5,
                                           jk_equiv_corr = 0.8, jk_equiv_loglik = 1,
                                           func_simplex = "LD_z2z", 
                                           cos_npc_cutoff = 0.2,
                                           npc_outcome_cutoff = 0.2) {
  
  ############### Check individual level data ###########################
  if (!is.null(X) & !is.null(Y)) {
    # --- check input
    if (is.data.frame(X))  X <- as.matrix(X)
    if (is.data.frame(Y)) Y <- as.matrix(Y)
    if (is.matrix(X))  X <- list(X)
    if (is.atomic(Y) && !is.list(Y)) {
      Y <- as.matrix(Y)
      if (ncol(Y) == 1) {
        Y <- list(Y)
      } else {
        n <- nrow(X[[1]])
        if (nrow(Y) == n) {
          Y <- lapply(1:ncol(Y), function(i) Y[, i, drop = FALSE])
        } else if (ncol(Y) == n) {
          Y <- lapply(1:nrow(Y), function(i) t(Y[i, , drop = FALSE]))
        } else {
          stop("X and Y do not have the same sample size!")
        }
      }
    } else {
      Y <- lapply(1:length(Y), function(ii) {
        y <- Y[[ii]]
        y <- as.matrix(y)
        n <- length(y)
        if (nrow(y) == n) {
          return(y)
        } else if (ncol(y) == n) {
          return(t(y))
        } 
      })
    }
    
    # --- check if variables in individual data
    p.ind <- unique(sapply(X, ncol))
    if (length(p.ind) != 1) {
      variable.tmp <- sapply(X, function(xx) {
        if (!is.null(colnames(xx))) TRUE else FALSE
      })
      if (!all(variable.tmp)) {
        warning("Error: X matrices do not have the same number of variables. Provide variable names to the colnames of X matrix.")
        return(NULL)
      }
    } else {
      # --- check if there is only one X, default variable names as X_1, ..., X_p
      X <- lapply(X, function(xx) {
        if (is.null(colnames(xx))) {
          colnames(xx) <- paste0("X_", 1:ncol(xx))
        }
        return(xx)
      })
    }
    
    # Remove duplicates and report: if duplicate columns of X
    X <- lapply(seq_along(X), function(i) {
      df <- X[[i]]
      if (anyDuplicated(colnames(df))) {
        message(paste("Removed duplicate columns from X matrix ", i))
        df[, !duplicated(colnames(df)), drop = FALSE]
      } else {
        df
      }
    })
    if (!is.list(X) & !is.list(Y)) {
      warning("Error: Input X and Y must be the list containing genotype matrices and all phenotype vectors!")
      return(NULL)
    } else {
      if (length(X) == 1) {
        yx_dict <- rep(1, length(Y))
      } else if (length(X) == length(Y) && is.null(dict_YX)) {
        yx_dict <- 1:length(Y)
      } else {
        if (is.null(dict_YX)) {
          warning("Error: Please provide the dict_YX since you have multiple Y but only few X!")
          return(NULL)
        } else {
          # - dict for Y to X mapping
          yx_dict <- rep(NA, length(Y))
          for (i in 1:length(Y)) {
            tmp <- unique(dict_YX[dict_YX[, 1] == i, 2])
            if (length(tmp) == 0) {
              warning(paste("Error: You don't provide matched X for outcome", i))
              return(NULL)
            } else if (length(tmp) != 1) {
              warning(paste("Error: You provide different matched X for outcome", i))
              return(NULL)
            } else {
              yx_dict[i] <- tmp
            }
          }
          # - check if Y and X all mapped
          if (max(yx_dict) > length(X)) {
            warning("Error: You don't provide enough X matrices!")
            return(NULL)
          }
          # Only mapped X blocks contribute variant lists before the summaries.
          used <- sort(unique(yx_dict))
          if (length(used) < length(X)) {
            X <- X[used]
            yx_dict <- match(yx_dict, used)
          }
        }
      }
    }
    if (any(sapply(X, anyNA))) {
      warning("Error: Input X must not contain missing values.")
      return(NULL)
    }
    for (i in seq_along(Y)) {
      x_dict <- yx_dict[i]
      x_id <- rownames(X[[x_dict]])
      y_id <- rownames(Y[[i]])
      by_id <- !is.null(x_id) && !is.null(y_id)
      same_size <- nrow(Y[[i]]) == nrow(X[[x_dict]])
      # process_individual_data already matches complete, unequal-sized inputs by ID.
      if (!anyNA(Y[[i]]) && (!same_size || !by_id || identical(x_id, y_id))) next

      # A phenotype can be a reordered subset of the genotype samples.
      if (!by_id && !same_size) {
        stop("Please provide the sample index of X and Y, since they do not have the same samples!")
      }
      x_rows <- if (by_id) match(y_id, x_id) else seq_len(nrow(Y[[i]]))
      keep <- which(!is.na(Y[[i]]) & !is.na(x_rows))
      if (!length(keep)) stop("No samples in Y match any samples in the corresponding X matrix!")
      Y[[i]] <- Y[[i]][keep, , drop = FALSE]
      # Only this outcome should use the subset of a shared genotype matrix.
      if (sum(yx_dict == x_dict) > 1L) yx_dict[i] <- length(X) + 1L
      X[[yx_dict[i]]] <- X[[x_dict]][x_rows[keep], , drop = FALSE]
    }
    keep_variable_individual <- lapply(X, colnames)
  } else {
    yx_dict <- keep_variable_individual <- NULL
  }
  ############### Done! Check individual level data ###########################
  
  ############### Check summary level data ###########################
  if ((!is.null(sumstat)) | (!is.null(effect_est) & !is.null(effect_se))) {
    # --- check input of (effect_est, effect_se)
    if ((!is.null(effect_est) & !is.null(effect_se))) {
      if (!all(dim(effect_est) == dim(effect_se))) {
        warning("Error: effect_est and effect_se should be the same dimension! Please check!")
        return(NULL)
      }
      effect_est <- as.matrix(effect_est)
      effect_se <- as.matrix(effect_se)
      variables <- rownames(effect_est)
      if (is.null(variables)) {
        variables <- paste0("variant_", 1:nrow(effect_est))
      } else {
        # add - if duplicates occur, only keep one
        if (anyDuplicated(variables)) {
          keep_idx <- !duplicated(variables)
          variables <- variables[keep_idx]
          effect_est <- effect_est[keep_idx, , drop = FALSE]
          effect_se <- effect_se[keep_idx, , drop = FALSE]
        }
      }
      sumstat <- list()
      for (sum_iy in 1:ncol(effect_est)) {
        sumstat_y <- data.frame(
          "beta" = effect_est[, sum_iy],
          "sebeta" = effect_se[, sum_iy],
          "variant" = variables
        )
        if (!is.null(effect_n)) {
          if (length(effect_n) == 1) {
            sumstat_y$n <- effect_n
          } else if (length(effect_n) == ncol(effect_est)) {
            sumstat_y$n <- effect_n[sum_iy]
          } else {
            warning("effect_n does not match effect_est, ignoring sample size!")
          }
        }
        sumstat[[sum_iy]] <- sumstat_y
      }
    }
    
    if (!is.null(sumstat)) {
      if (is.data.frame(sumstat)) {
        sumstat <- list(sumstat)
      }
      if (!is.list(sumstat)) {
        warning("Error: Input sumstat must be the list containing summary level data for all outcomes!")
        return(NULL)
      }
      sumstat <- lapply(sumstat, as.data.frame)
      # --- check if variables names in summary data
      variable.tmp <- sapply(sumstat, function(xx) {
        if (("variant" %in% colnames(xx))) {
          TRUE
        } else {
          FALSE
        }
      })
      if (!all(variable.tmp)) {
        warning(
          "Some sumstat datasets do not contain variable names. Assigning default names as 'variant_1, ..., variant_P'. ",
          "We recommend providing variable names in a column named 'variant'."
        )
        sumstat <- lapply(sumstat, function(xx) {
          if (!("variant" %in% colnames(xx))) {
            xx$variant <- paste0("variant_", 1:nrow(xx))
          }
          return(xx)
        })
      }
    }
    
    # Omit missing Z scores per trait so alignment records them in variable_miss.
    for (i in seq_along(sumstat)) {
      xx <- sumstat[[i]]
      if (anyNA(xx$variant)) {
        warning(paste("Removed variant with NA from sumstat", i))
        xx <- xx[!is.na(xx$variant), , drop = FALSE]
      }
      if ("z" %in% names(xx) && anyNA(xx$z)) {
        xx <- xx[!is.na(xx$z), , drop = FALSE]
        if (nrow(xx) == 0L) {
          warning("Summary statistic dataset ", i, " has no observed Z scores.")
          return(NULL)
        }
        warning("Summary statistic dataset ", i, " contains NA values in z; omitting these variants for this outcome.")
      }
      if (anyDuplicated(xx$variant)) {
        warning(paste("Removed duplicate variants from sumstat", i))
        xx <- xx[!duplicated(xx$variant), , drop = FALSE]
      }
      sumstat[[i]] <- xx
    }
    ############### Done! Check summary level data ###########################
    
    ############### Check input of LD or reference X_ref ###########################
    M_updated <- M
    min_abs_corr_updated <- min_abs_corr
    jk_equiv_corr_updated <- jk_equiv_corr
    jk_equiv_loglik_updated <- jk_equiv_loglik
    func_simplex_updated <- func_simplex
    cos_npc_cutoff_updated <- cos_npc_cutoff
    npc_outcome_cutoff_updated <- npc_outcome_cutoff
    
    # --- Handle X_ref: convert to LD when N_ref >= P, or keep for on-the-fly computation
    
    
    if (is.null(LD) && is.null(X_ref)) {
      # if no LD input, set diagonal matrix to LD
      warning(
        "Providing the LD or X_ref for summary statistics data is highly recommended. ",
        "Without LD, only a single iteration will be performed under the assumption of one causal variable per outcome. ",
        "Additionally, the purity of CoS cannot be evaluated!"
      )
      
      LD <- 1
      sumstatLD_dict <- rep(1, length(sumstat))
      # change some algorithm parameters
      M_updated <- 1 # one iteration
      min_abs_corr_updated <- 0 # remove purity checking
      jk_equiv_corr_updated <- 0
      jk_equiv_loglik_updated <- 0.1
      func_simplex_updated <- "only_z2z"
      ref_label <- "No_ref"
      
    } else {
      
      # -- Determine reference list and variant extraction for LD or X_ref
      if (!is.null(LD)){
        
        if (is.data.frame(LD)) LD <- as.matrix(LD)
        if (is.matrix(LD)) LD <- list(LD)
        # - check if NA in LD matrix
        num_na <- sapply(LD, sum)
        if (any(is.na(num_na))){
          warning("Error: Input LD must not contain missing values (NA).")
          return(NULL)
        }
        for (i in seq_along(LD)) {
          if (nrow(LD[[i]]) != ncol(LD[[i]])) {
            warning("LD matrix ", i, " must be square.")
            return(NULL)
          }
          ids <- colnames(LD[[i]])
          if (is.null(rownames(LD[[i]]))) rownames(LD[[i]]) <- ids
          if (!identical(unname(rownames(LD[[i]])), unname(ids)) || anyNA(ids) || anyDuplicated(ids)) {
            warning("LD matrix ", i, " must have matching, unique row and column names.")
            return(NULL)
          }
        }
        ref_list <- LD
        ref_label <- "LD"
        
      } else {
        if (is.data.frame(X_ref)) X_ref <- as.matrix(X_ref)
        if (is.matrix(X_ref)) X_ref <- list(X_ref)

        # Trim X_ref supersets before any expensive reference processing.
        # ColocBoost later matches each sumstat by variant name, so columns
        # absent from every mapped sumstat cannot affect the fit.
        get_needed_sumstat_variants <- function(ref_idx) {
          if (length(X_ref) == 1) {
            ss_idx <- seq_along(sumstat)
          } else if (length(X_ref) == length(sumstat) && is.null(dict_sumstatLD)) {
            ss_idx <- ref_idx
          } else if (!is.null(dict_sumstatLD) && !is.null(dim(dict_sumstatLD))) {
            ss_idx <- unique(dict_sumstatLD[dict_sumstatLD[, 2] == ref_idx, 1])
          } else {
            return(NULL)
          }
          unique(unlist(lapply(sumstat[ss_idx], function(ss) ss$variant), use.names = FALSE))
        }
        for (idx in seq_along(X_ref)) {
          xref_variants <- colnames(X_ref[[idx]])
          if (is.null(xref_variants)) next
          needed_variants <- get_needed_sumstat_variants(idx)
          if (is.null(needed_variants) || length(needed_variants) == 0) next
          keep_variants <- intersect(xref_variants, needed_variants)
          if (length(keep_variants) > 0 && length(keep_variants) < ncol(X_ref[[idx]])) {
            X_ref[[idx]] <- X_ref[[idx]][, keep_variants, drop = FALSE]
          }
        }
        
        # When N_ref >= P, precompute LD (avoids repeated O(N_ref*P) in boosting loop)
        # When N_ref < P, keep X_ref for on-the-fly computation (avoids P*P memory)
        all_large <- all(sapply(X_ref, function(xr) nrow(xr) >= ncol(xr)))
        if (all_large) {
          message("N_ref >= P: precomputing LD from X_ref.")
          LD <- lapply(X_ref, function(xr) {
            ld <- get_cormat(xr)
            rownames(ld) <- colnames(ld) <- colnames(xr)
            ld
          })
          X_ref <- NULL
          ref_list <- LD
          ref_label <- "LD"
        } else {
          # N_ref < P: standardize and keep for on-the-fly crossprod/(N_ref-1)
          for (idx in seq_along(X_ref)) {
            X_ref[[idx]] <- scale(X_ref[[idx]], center = TRUE, scale = TRUE)
            X_ref[[idx]][which(is.na(X_ref[[idx]]))] <- 0
          }
          ref_list <- X_ref
          ref_label <- "X_ref"
        }
      }

      # -- Create sumstat - LD/X_ref mapping ===
      if (length(ref_list) == 1) {
        sumstatLD_dict <- rep(1, length(sumstat))
      } else if (length(ref_list) == length(sumstat) && is.null(dict_sumstatLD)) {
        sumstatLD_dict <- seq_along(sumstat)
      } else {
        if (is.null(dict_sumstatLD)) {
          warning('Error: Please provide dict_sumstatLD: you have ', length(sumstat), 
                  ' sumstats but only ', length(ref_list), ' ', ref_label, ' matrices')
          return(NULL)
        } else {
          # - dict for sumstat to LD/X_ref mapping
          sumstatLD_dict <- rep(NA, length(sumstat))
          for (i in 1:length(sumstat)) {
            tmp <- unique(dict_sumstatLD[dict_sumstatLD[, 1] == i, 2])
            if (length(tmp) == 0) {
              warning("Error: You don't provide matched", ref_label, "for sumstat", i)
              return(NULL)
            } else if (length(tmp) != 1) {
              warning("Error: You provide multiple matched", ref_label, "for sumstat", i)
              return(NULL)
            } else {
              sumstatLD_dict[i] <- tmp
            }
          }
          if (max(sumstatLD_dict) > length(ref_list)) {
            warning("Error: You don't provide enough", ref_label, "matrices!")
            return(NULL)
          }
        }
      }
      
      # -- Filter variants for each sumstat
      for (i in seq_along(sumstat)) {
        sumstat_variants <- sumstat[[i]]$variant
        n_total <- length(sumstat_variants)
        # Get LD/X_ref variants
        ld_idx <- sumstatLD_dict[i]
        ld_variants <- colnames(ref_list[[ld_idx]])
        if (is.null(ld_variants)) {
          warning('Error: ', ref_label, ' matrix ', ld_idx, ' has no variant names. Please ensure all ', ref_label, ' matrices have variant names.')
          return(NULL)
        }
        # Find common variants
        common_variants <- intersect(sumstat_variants, ld_variants)
        n_removed <- n_total - length(common_variants)
        # Filter if needed
        if (n_removed > 0) {
          warning('Sumstat ', i, ': removing ', n_removed, ' out of ', n_total,
                  ' variants since those variants are not in LD matrix ', ld_idx)
          keep_idx <- match(common_variants, sumstat_variants)
          if (length(keep_idx) == 0){
            warning('Error: Sumstat data ', i, ' is empty after filtering. Please check variant in sumstat data! Returning NULL!')
            return(NULL)
          }
          sumstat[[i]] <- sumstat[[i]][keep_idx, , drop = FALSE]
        }
      }
    }
    keep_variable_sumstat <- lapply(sumstat, function(xx) {
      xx$variant
    })
    ############### Done! Check input of LD or reference X_ref ###########################
    
    # - checking sample size existency
    n_exist <- sapply(sumstat, function(ss) {
      "n" %in% colnames(ss) && !all(is.na(ss$n))
    })
    if (!all(n_exist)) {
      # The sample size (n) is not provided, so use unadjusted z-scores.
      # The choice of n=2, yty=1 is mostly arbitrary except in that it
      # ensures var(y) = yty/(n-1) = 1
      p_no <- which(!n_exist)
      warning(
        "Providing the sample size (n), or even a rough estimate of n, ",
        "is highly recommended. Without n, the implicit assumption is ",
        "n is large (Inf) and the effect sizes are small (close to zero). ",
        "Outcome ", paste(p_no, collapse = ", "), " in sumstat don't contain 'n'!"
      )
    }
    
    Z <- N_sumstat <- Var_y <- SeBhat <- vector(mode = "list", length = length(sumstat))
    for (i.summstat in 1:length(sumstat)) {
      summstat_tmp <- sumstat[[i.summstat]]
      colVar <- colnames(summstat_tmp)
      # - check p-value
      if (!("z" %in% colVar)) {
        if (!("beta" %in% colVar) || !("sebeta" %in% colVar)) {
          warning("Error: Please provide either z or (bhat, sebhat)!")
          return(NULL)
        }
        bhat <- summstat_tmp[, "beta"]
        sebhat <- summstat_tmp[, "sebeta"]
        if (anyNA(bhat) || anyNA(sebhat)) {
          warning("Error: bhat, sebhat cannot have missing values")
          return(NULL)
        }
        if (any(sebhat <= 0)) {
          warning("Error: sebhat cannot have zero or negative elements")
          return(NULL)
        }
        z <- bhat / sebhat
        SeBhat[[i.summstat]] <- sebhat
      } else {
        z <- summstat_tmp[, "z"]
      }
      
      # - check N
      if (n_exist[i.summstat]) {
        n <- summstat_tmp[, "n"]
        n <- as.numeric(na.omit(n)) # add hoc
        if (!all(n > 1)) {
          warning("Error: Sample size N must be greater than 1!")
          return(NULL)
        }
        n <- median(n)
        N_sumstat[[i.summstat]] <- n
        
        # When n is provided, compute the adjusted z-scores.
        z <- z * sqrt((n - 1) / (z^2 + n - 2))
        if ("var_y" %in% colVar) {
          var_y <- unique(summstat_tmp[, "var_y"])
          # --- need to check
          if (length(var_y) != 1) {
            var_y <- 1
          }
          if (var_y <= 0) {
            warning("Error: var_y cannot have zero or negative elements")
            return(NULL)
          }
          Var_y[[i.summstat]] <- var_y
        }
      }
      Z[[i.summstat]] <- z
    }
  } else {
    Z <- N_sumstat <- Var_y <- SeBhat <- sumstatLD_dict <- keep_variable_sumstat <- X_ref <- ref_label <- NULL
    M_updated <- M
    min_abs_corr_updated <- min_abs_corr
    jk_equiv_corr_updated <- jk_equiv_corr
    jk_equiv_loglik_updated <- jk_equiv_loglik
    func_simplex_updated <- func_simplex
    cos_npc_cutoff_updated = cos_npc_cutoff
    npc_outcome_cutoff_updated = npc_outcome_cutoff
  }
  
  return(list(
    X = X,
    Y = Y,
    yx_dict = yx_dict,
    keep_variable_individual = keep_variable_individual,
    sumstat = sumstat,
    LD = LD,
    X_ref = X_ref,
    ref_label = ref_label,
    sumstatLD_dict = sumstatLD_dict,
    keep_variable_sumstat = keep_variable_sumstat,
    Z = Z,
    N_sumstat = N_sumstat,
    Var_y = Var_y,
    SeBhat = SeBhat,
    M = M_updated,
    min_abs_corr = min_abs_corr_updated,
    jk_equiv_corr = jk_equiv_corr_updated,
    jk_equiv_loglik = jk_equiv_loglik_updated,
    func_simplex = func_simplex_updated,
    cos_npc_cutoff = cos_npc_cutoff_updated,
    npc_outcome_cutoff = npc_outcome_cutoff_updated
  ))
}
