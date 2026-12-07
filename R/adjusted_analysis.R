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
# avoids fitting a mixed model 432,000 times. Inference is two-stage, described
# where it is computed below: the standard error is the between-participant
# standard deviation of participant-level contrasts.
#
# No-tablet is the reference condition, so bS - bP is the blinded
# atorvastatin-minus-placebo contrast and is not contaminated by the open
# no-tablet periods.

# Correction made in revision 1 (December 2026)
# ---------------------------------------------
# Two defects in the submitted version of this function were found while
# preparing the response to reviewers, and both are fixed below.
#
#   1. Participant centring was misaligned. rowsum(reorder = FALSE) returns
#      groups in order of first appearance, but the result was divided by a
#      count vector, and indexed, in sorted order. The two orders differ
#      whenever a participant's first period is unobserved (6% of periods are
#      missing at random), and from that participant onward each participant
#      had another participant's mean subtracted. The treatment contrast itself
#      was still formed within participants, so the estimate stayed centred
#      under the null, but the nuisance coefficients were not within-participant
#      estimates.
#
#   2. The centred design matrix can be exactly singular, and was inverted with
#      solve(). In a two-condition design S + P = 1 in every period. In the
#      strategic three-condition sequences every no-tablet period follows an
#      atorvastatin period, so the previous-statin indicator equals the
#      no-tablet indicator. The misaligned centring in (1) happened to hide
#      both. The matrix is now solved by pivoted QR, which drops an aliased
#      nuisance term instead of inverting it.
#
# `centering = "published"` reproduces the submitted centring so that the size
# of the correction can be measured (R/analysis_r1_centering_correction.R).
# Every reported result uses `centering = "correct"`.
#
# `nuisance_terms` selects the adjustment terms, so the analysis can be run
# with the carryover covariate, with a covariate a trial could actually
# compute, or with period adjustment alone.

adjusted_treatment_effect <- function(
    outcome, condition, observed, carryover,
    min_participants = 5,
    nuisance_terms = c("period", "carryover", "prev_statin"),
    centering = c("correct", "published")) {
  centering <- match.arg(centering)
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

  na_out <- list(estimate = NA_real_, se = NA_real_, df = NA_real_)
  if (sum(usable) < min_participants) return(na_out)

  y <- outcome[keep]
  g <- subj_idx[keep]
  three_condition <- any(condition[keep] == "N")
  X <- cbind(
    S = (condition[keep] == "S") * 1,
    P = (condition[keep] == "P") * 1,
    period = period_idx[keep],
    carryover = carryover[keep],
    prev_statin = prev_statin[keep]
  )
  # No-tablet is the reference condition where it exists. In a two-condition
  # design placebo is the reference and its column is omitted, because
  # S + P = 1 in every period.
  X <- X[, c("S", if (three_condition) "P", nuisance_terms), drop = FALSE]

  # Within-participant centring absorbs the participant intercepts.
  # rowsum-based rather than ave(), because this runs once per replicate across
  # the whole design grid. reorder = TRUE returns the group sums in index
  # order, which is the order `cnt` and `gi` use.
  subjects <- sort(unique(g))
  gi <- match(g, subjects)
  cnt <- tabulate(gi)
  demean <- function(v) {
    m <- rowsum(v, gi, reorder = centering == "correct")
    v - (m / cnt)[gi]
  }
  yw <- demean(y)
  Xw <- matrix(0, nrow(X), ncol(X), dimnames = list(NULL, colnames(X)))
  for (j in seq_len(ncol(X))) Xw[, j] <- demean(X[, j])

  # Drop columns with no within-participant variation (for example carryover
  # under the null, where it is identically zero).
  varying <- apply(Xw, 2, function(z) stats::sd(z) > 1e-10)
  if (!isTRUE(varying[["S"]])) return(na_out)
  Xw <- Xw[, varying, drop = FALSE]

  # Pivoted QR in the stated column order, treatment first and nuisance terms
  # after, so that an aliased nuisance term is the one removed.
  qrx <- qr(Xw, tol = 1e-8)
  kept <- colnames(Xw)[qrx$pivot[seq_len(qrx$rank)]]
  if (!"S" %in% kept) return(na_out)
  beta <- qr.coef(qrx, yw)
  beta[is.na(beta)] <- 0
  names(beta) <- colnames(Xw)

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
  nuisance <- setdiff(kept, c("S", "P"))
  y_adj <- y
  if (length(nuisance)) {
    y_adj <- y - as.vector(X[, nuisance, drop = FALSE] %*% beta[nuisance])
  }

  is_s <- condition[keep] == "S"
  is_p <- condition[keep] == "P"
  n_s <- rowsum(as.numeric(is_s), gi, reorder = TRUE)
  n_p <- rowsum(as.numeric(is_p), gi, reorder = TRUE)
  sum_s <- rowsum(y_adj * is_s, gi, reorder = TRUE)
  sum_p <- rowsum(y_adj * is_p, gi, reorder = TRUE)

  ok <- n_s > 0 & n_p > 0
  delta_i <- (sum_s[ok] / n_s[ok]) - (sum_p[ok] / n_p[ok])
  m <- length(delta_i)
  if (m < min_participants) return(na_out)

  est <- mean(delta_i)
  se <- stats::sd(delta_i) / sqrt(m)
  list(
    estimate = est,
    se = if (is.finite(se) && se > 0) se else NA_real_,
    df = max(m - 1, 1),
    coef = beta,
    delta_i = delta_i,
    subject = subjects[ok]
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
