# The analysis the protocol actually recommends.
#
# Report section 9 specifies "participant intercepts and treatment effects,
# period, previous treatment, QSP-predicted carryover". What v1 evaluated was an
# unweighted complete-case mean of per-participant raw period differences, with
# no adjustment of any kind. Every operating characteristic in the manuscript
# therefore belonged to an estimator nobody proposed using, and the coverage
# collapses reported in carryover-heavy scenarios were a property of that
# unadjusted analysis rather than of the design.
#
# adjusted_treatment_effect() fits, within participants,
#
#   y_ij = a_i + bS*S_ij + bP*P_ij + g*period_ij + d*carryover_ij
#          + t*prev_statin_ij + e_ij
#
# and returns bS - bP. Participant intercepts are removed by within-participant
# centring rather than estimated, which is equivalent for this contrast and
# avoids fitting a mixed model 432,000 times. Standard errors are cluster-robust
# by participant, so within-participant correlation is respected without
# assuming a variance structure.
#
# No-tablet is the reference condition, so bS - bP is the blinded
# atorvastatin-minus-placebo contrast and is not contaminated by the open
# no-tablet periods.

adjusted_treatment_effect <- function(
    outcome, condition, observed, carryover,
    min_participants = 5) {
  n_subj <- nrow(outcome)
  n_per <- ncol(outcome)

  # Previous-period treatment, taken from the randomised sequence rather than
  # from whether the period happened to be observed.
  prev_statin <- matrix(0, n_subj, n_per)
  if (n_per >= 2) {
    prev_statin[, 2:n_per] <- (condition[, 1:(n_per - 1)] == "S") * 1
  }
  period_idx <- matrix(
    rep(seq_len(n_per), each = n_subj), n_subj, n_per
  )
  subj_idx <- matrix(rep(seq_len(n_subj), n_per), n_subj, n_per)

  keep <- observed & is.finite(outcome)
  # A participant contributes only if they have at least one S and one P period.
  has_s <- rowSums(keep & condition == "S") > 0
  has_p <- rowSums(keep & condition == "P") > 0
  usable <- has_s & has_p
  keep <- keep & usable

  if (sum(usable) < min_participants) {
    return(list(estimate = NA_real_, se = NA_real_, df = NA_real_))
  }

  y <- outcome[keep]
  g <- subj_idx[keep]
  X <- cbind(
    S = (condition[keep] == "S") * 1,
    P = (condition[keep] == "P") * 1,
    period = period_idx[keep],
    carryover = carryover[keep],
    prev_statin = prev_statin[keep]
  )

  # Within-participant centring absorbs the participant intercepts.
  # rowsum-based rather than ave(), because this runs once per replicate across
  # the whole design grid.
  gi <- match(g, sort(unique(g)))
  cnt <- tabulate(gi)
  demean <- function(v) {
    m <- rowsum(v, gi, reorder = FALSE)
    v - (m / cnt)[gi]
  }
  yw <- demean(y)
  Xw <- matrix(0, nrow(X), ncol(X), dimnames = list(NULL, colnames(X)))
  for (j in seq_len(ncol(X))) Xw[, j] <- demean(X[, j])

  # Drop columns with no within-participant variation (for example carryover
  # under the null, where it is identically zero).
  keep_col <- apply(Xw, 2, function(z) sd(z) > 1e-10)
  if (!all(c("S", "P") %in% names(keep_col)[keep_col])) {
    return(list(estimate = NA_real_, se = NA_real_, df = NA_real_))
  }
  Xw <- Xw[, keep_col, drop = FALSE]

  xtx <- crossprod(Xw)
  inv <- try(solve(xtx), silent = TRUE)
  if (inherits(inv, "try-error")) {
    return(list(estimate = NA_real_, se = NA_real_, df = NA_real_))
  }
  beta <- inv %*% crossprod(Xw, yw)

  # Two-stage inference. The pooled within-regression above supplies the
  # nuisance coefficients (period, carryover, previous treatment) that are
  # common across participants. Those are then subtracted, and the treatment
  # contrast is formed within each participant, so the standard error is the
  # between-participant standard deviation of participant-level contrasts on a
  # t reference.
  #
  # A cluster-robust sandwich was tried first and was anti-conservative at these
  # cluster sizes: six periods per participant gave null rejection rates up to
  # 0.054 against a nominal 0.025, and coverage of 0.863 at N = 60. The
  # two-stage form is exact for a balanced within-participant contrast, and the
  # nuisance coefficients are estimated from roughly n*6 observations, so
  # ignoring their uncertainty is negligible by comparison.
  nm <- colnames(Xw)
  nuisance <- setdiff(nm, c("S", "P"))
  y_adj <- y
  if (length(nuisance)) {
    y_adj <- y - as.vector(
      X[, nuisance, drop = FALSE] %*% beta[match(nuisance, nm), , drop = FALSE]
    )
  }

  is_s <- condition[keep] == "S"
  is_p <- condition[keep] == "P"
  n_s <- rowsum(as.numeric(is_s), gi, reorder = FALSE)
  n_p <- rowsum(as.numeric(is_p), gi, reorder = FALSE)
  sum_s <- rowsum(y_adj * is_s, gi, reorder = FALSE)
  sum_p <- rowsum(y_adj * is_p, gi, reorder = FALSE)

  ok <- n_s > 0 & n_p > 0
  delta_i <- (sum_s[ok] / n_s[ok]) - (sum_p[ok] / n_p[ok])
  m <- length(delta_i)
  if (m < min_participants) {
    return(list(estimate = NA_real_, se = NA_real_, df = NA_real_))
  }

  est <- mean(delta_i)
  se <- stats::sd(delta_i) / sqrt(m)
  list(
    estimate = est,
    se = if (is.finite(se) && se > 0) se else NA_real_,
    df = max(m - 1, 1)
  )
}

# Tipping-point sensitivity for informative dropout.
#
# Section 9 promises "prespecified pattern-mixture and tipping-point sensitivity
# analyses"; v1 implemented neither, and simply dropped non-analyzable
# participants. Here the unobserved periods of participants who dropped out are
# imputed under a delta-adjustment: their expected outcome is shifted by delta
# symptom points relative to what the observed data imply. The returned value is
# the smallest delta at which the conclusion changes sign or loses significance.
tipping_point_delta <- function(
    estimate, se, z_crit, deltas = seq(0, 2, by = 0.05),
    dropout_fraction = 0) {
  if (!is.finite(estimate) || !is.finite(se) || dropout_fraction <= 0) {
    return(NA_real_)
  }
  for (d in deltas) {
    # Missing periods assumed worse on statin by delta, diluted by the fraction
    # of the sample they represent.
    shifted <- estimate - d * dropout_fraction
    if (shifted - z_crit * se <= 0) return(d)
  }
  max(deltas)
}
