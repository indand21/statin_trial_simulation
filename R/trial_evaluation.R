# Replicated virtual-trial evaluation with independent cohorts.
#
# evaluate_design_fresh() replaces evaluate_design_pool(). The former drew every
# replicate from one pre-simulated pool, so each replicate was centred on that
# pool's realised mean rather than on the truth. The reported "bias" was a single
# frozen offset and the reported "type-I error" was a non-central rejection rate
# around it, which is why the null rejection rate rose with sample size (design A:
# 6.2% at N=60 to 12.0% at N=200) instead of staying flat.
#
# Each replicate now draws its own participants and simulates them independently.

# Rejection uses a one-sided test of H0: delta <= 0 at ALPHA_ONE_SIDED, which is
# the positive tail of a two-sided 5% test. Stated explicitly because the
# original code left the nominal level implicit in a hard-coded 1.96.
ALPHA_ONE_SIDED <- 0.025
EQUIVALENCE_MARGIN <- 0.25

safe_ratio <- function(num, den) {
  out <- num / den
  out[!is.finite(out)] <- NA_real_
  out
}

evaluate_design_fresh <- function(
    vpop_scenario,
    design,
    scenario,
    sample_sizes = c(60, 100, 150, 200),
    n_replicates = 1000,
    seed = 9001,
    reference = ESTIMAND_REFERENCE,
    alpha_one_sided = ALPHA_ONE_SIDED) {
  set.seed(seed)
  z_crit <- qnorm(1 - alpha_one_sided)
  out <- vector("list", length(sample_sizes))

  for (si in seq_along(sample_sizes)) {
    n <- sample_sizes[si]
    total <- n * n_replicates
    idx <- sample(seq_len(nrow(vpop_scenario)), total, replace = TRUE)
    cohort <- simulate_cohort(
      vpop_scenario[idx, , drop = FALSE], design, reference
    )

    m <- function(v) matrix(v, nrow = n, ncol = n_replicates)
    delta <- m(cohort$delta_hat)
    analyzable <- m(cohort$analyzable)
    true_est <- m(cohort$true_estimand)
    true_resp <- m(cohort$true_responder)
    cls <- m(cohort$classification)
    correct <- m(cohort$correct_class)
    dropped <- m(cohort$dropped)
    astop <- m(cohort$adaptive_stop)
    dur <- m(cohort$duration_days)
    cmean <- m(cohort$carryover_mean)
    cmax <- m(cohort$carryover_max)
    nhat <- m(cohort$nocebo_hat)
    ntrue <- m(cohort$true_nocebo)

    if (isTRUE(design$parallel)) {
      outc <- m(cohort$outcome)
      trt <- m(cohort$treatment)
      fin <- is.finite(outc)
      s_mask <- fin & (trt == "S")
      p_mask <- fin & (trt == "P")
      n_s <- colSums(s_mask)
      n_p <- colSums(p_mask)
      o <- outc
      o[is.na(o)] <- 0
      mean_s <- col_mean_masked(o, s_mask)
      mean_p <- col_mean_masked(o, p_mask)
      sd_s <- col_sd_masked(o, s_mask)
      sd_p <- col_sd_masked(o, p_mask)
      estimate <- mean_s - mean_p
      se <- sqrt(sd_s^2 / n_s + sd_p^2 / n_p)
      enough <- n_s >= 5 & n_p >= 5
      estimate[!enough] <- NA_real_
      se[!enough] <- NA_real_
      sensitivity <- specificity <- ppv <- npv <- rep(NA_real_, n_replicates)
      balanced_accuracy <- rep(NA_real_, n_replicates)
      conclusive_individual <- rep(0, n_replicates)
      correct_classification <- rep(0, n_replicates)
    } else {
      use <- analyzable & is.finite(delta)
      d <- delta
      d[is.na(d)] <- 0
      cnt <- colSums(use)
      estimate <- col_mean_masked(d, use)
      se <- col_sd_masked(d, use) / sqrt(cnt)
      enough <- cnt >= 5
      estimate[!enough] <- NA_real_
      se[!enough] <- NA_real_

      resp <- cls == "responder"
      nonresp <- cls == "nonresponder"
      sensitivity <- safe_ratio(colSums(resp & true_resp), colSums(true_resp))
      specificity <- safe_ratio(
        colSums(nonresp & !true_resp), colSums(!true_resp)
      )
      # Undefined when a class is empty. The original code substituted 1.0 for a
      # missing sensitivity or specificity, which scored an unmeasurable metric
      # as perfect and inflated every null and homogeneous-effect scenario.
      balanced_accuracy <- (sensitivity + specificity) / 2
      ppv <- safe_ratio(colSums(resp & true_resp), colSums(resp))
      npv <- safe_ratio(colSums(nonresp & !true_resp), colSums(nonresp))
      conclusive_individual <- colMeans(resp | nonresp)
      correct_classification <- colMeans(correct)
    }

    true_mean <- colMeans(true_est)
    true_mean_sustained <- colMeans(m(cohort$true_estimand_sustained))
    ci_low <- estimate - z_crit * se
    ci_high <- estimate + z_crit * se

    # The section 9 analysis: participant intercepts, period, previous
    # treatment, and QSP-predicted carryover. Evaluated alongside the naive
    # estimator so the manuscript can report both rather than recommending one
    # and characterising the other.
    adj_est <- rep(NA_real_, n_replicates)
    adj_se <- rep(NA_real_, n_replicates)
    adj_df <- rep(NA_real_, n_replicates)
    pr <- attr(cohort, "periods")
    if (!isTRUE(design$parallel) && !is.null(pr)) {
      for (r in seq_len(n_replicates)) {
        rows <- ((r - 1) * n + 1):(r * n)
        fit <- adjusted_treatment_effect(
          pr$outcome[rows, , drop = FALSE],
          pr$condition[rows, , drop = FALSE],
          pr$observed[rows, , drop = FALSE],
          pr$carryover[rows, , drop = FALSE]
        )
        adj_est[r] <- fit$estimate
        adj_se[r] <- fit$se
        adj_df[r] <- fit$df
      }
    }
    # Estimated standard errors with a t reference, rather than the oracle
    # standard error and fixed 1.96 used by the naive estimator.
    t_crit <- ifelse(is.finite(adj_df), qt(1 - alpha_one_sided, adj_df), z_crit)
    adj_low <- adj_est - t_crit * adj_se
    adj_high <- adj_est + t_crit * adj_se

    nfin <- is.finite(nhat)
    nsq <- (nhat - ntrue)^2
    nsq[!nfin] <- 0
    nocebo_rmse <- sqrt(safe_ratio(colSums(nsq), colSums(nfin)))

    out[[si]] <- data.frame(
      scenario = scenario,
      design_id = design$design_id,
      sample_size = n,
      replicate = seq_len(n_replicates),
      estimate = estimate,
      standard_error = se,
      true_mean = true_mean,
      true_mean_sustained = true_mean_sustained,
      bias = estimate - true_mean,
      bias_sustained = estimate - true_mean_sustained,
      squared_error = (estimate - true_mean)^2,
      coverage = is.finite(ci_low) & ci_low <= true_mean & ci_high >= true_mean,
      coverage_sustained = is.finite(ci_low) &
        ci_low <= true_mean_sustained & ci_high >= true_mean_sustained,
      rejects_null = is.finite(ci_low) & ci_low > 0,
      equivalence = is.finite(ci_low) &
        ci_low > -EQUIVALENCE_MARGIN & ci_high < EQUIVALENCE_MARGIN,
      sensitivity = sensitivity,
      specificity = specificity,
      balanced_accuracy = balanced_accuracy,
      ppv = ppv,
      npv = npv,
      conclusive_individual = conclusive_individual,
      correct_classification = correct_classification,
      analyzable_rate = colMeans(analyzable),
      dropout_rate = colMeans(dropped),
      adaptive_stop_rate = colMeans(astop),
      mean_duration_months = colMeans(dur) / 30.44,
      participant_months = n * colMeans(dur) / 30.44,
      carryover_mean = colMeans(cmean),
      carryover_gt_5pct = colMeans(cmax > 0.05),
      nocebo_rmse = nocebo_rmse,
      adjusted_estimate = adj_est,
      adjusted_se = adj_se,
      adjusted_bias = adj_est - true_mean,
      adjusted_bias_sustained = adj_est - true_mean_sustained,
      adjusted_squared_error = (adj_est - true_mean)^2,
      adjusted_squared_error_sustained = (adj_est - true_mean_sustained)^2,
      adjusted_coverage_sustained = ifelse(
        is.finite(adj_low),
        adj_low <= true_mean_sustained & adj_high >= true_mean_sustained, NA
      ),
      # NA rather than FALSE where the adjusted analysis does not apply. The
      # parallel benchmark has no within-participant contrast, and scoring its
      # coverage as 0 rather than undefined corrupted every aggregate that
      # averaged across designs.
      adjusted_coverage = ifelse(
        is.finite(adj_low), adj_low <= true_mean & adj_high >= true_mean, NA
      ),
      adjusted_rejects_null = ifelse(is.finite(adj_low), adj_low > 0, NA),
      adjusted_estimable = is.finite(adj_est),
      stringsAsFactors = FALSE
    )
  }
  do.call(rbind, out)
}
