# Revision 1, analysis B: does the number of participants matter for an
# individual participant's result?
#
# Reviewer 1 pointed out that enrolment is irrelevant to the precision of one
# participant's effect estimate unless information is borrowed across
# participants. The published individual analysis borrows nothing: each
# participant's posterior uses a fixed normal prior (mean 0, standard deviation
# 1.5 points), so its operating characteristics are the same at any enrolment.
#
# This script quantifies what borrowing would add. For each simulated trial it
# fits a two-component normal mixture to the participants' contrasts,
#
#   d_i | effect_i ~ N(effect_i, se_i^2)
#   effect_i ~ (1 - w) N(mu0, tau0^2) + w N(mu1, tau1^2),   mu1 > mu0,
#
# by expectation-maximization with the known standard errors, and then uses the
# fitted mixture as the prior for every participant (empirical Bayes). It
# reports, by number enrolled:
#
#   * individual rule-in and rule-out probabilities under the fixed prior and
#     under the borrowed prior, with the same posterior thresholds;
#   * how well the trial estimates the population prevalence of an effect of at
#     least 1 point, which is a population-level objective and is the reason
#     enrolment was fixed at 150. The estimate is scored against two truths:
#     the proportion whose plateau effect is at least 1 point, which is the
#     clinical target, and the proportion whose effect over the design's own
#     assessment window is at least 1 point, which is all the data can show.
#     The gap between the two is not estimation error and no enrolment
#     removes it.
#
# The empirical-Bayes prior is a plug-in: it ignores uncertainty in the fitted
# mixture, so it is optimistic at small enrolment. A fully Bayesian
# hierarchical model would be used in an applied analysis.
#
# Usage: Rscript R/analysis_r1_borrowing.R        (after run_pipeline.R)

source("R/r1_common.R")

reps <- as.integer(Sys.getenv("QSP_R1_BORROW_REPS", "500"))
sizes <- c(30, 60, 150, 300)
threshold <- 1
probability <- 0.95
vpop <- r1_read_vpop()

fit_mixture <- function(d, se, max_iter = 200, tol = 1e-7) {
  ok <- is.finite(d) & is.finite(se)
  d <- d[ok]
  s2 <- se[ok]^2
  w <- 0.10
  mu <- c(0, 1.5)
  tau2 <- c(0.15^2, 0.6^2)
  loglik_old <- -Inf
  for (it in seq_len(max_iter)) {
    f0 <- (1 - w) * dnorm(d, mu[1], sqrt(tau2[1] + s2))
    f1 <- w * dnorm(d, mu[2], sqrt(tau2[2] + s2))
    tot <- pmax(f0 + f1, .Machine$double.xmin)
    r1 <- f1 / tot
    loglik <- sum(log(tot))
    # Weak Beta(1.5, 3) penalty on the mixing weight keeps it off the boundary
    # when a trial happens to contain no clear responders.
    w <- (sum(r1) + 0.5) / (length(d) + 2.5)
    for (k in 1:2) {
      rk <- if (k == 1) 1 - r1 else r1
      v <- tau2[k] + s2
      # Latent-effect moments given membership of component k.
      shrink <- tau2[k] / v
      e1 <- mu[k] + shrink * (d - mu[k])
      e2 <- e1^2 + tau2[k] * (1 - shrink)
      mu[k] <- sum(rk * e1) / max(sum(rk), 1e-8)
      tau2[k] <- max(
        sum(rk * (e2 - 2 * mu[k] * e1 + mu[k]^2)) / max(sum(rk), 1e-8),
        0.05^2
      )
    }
    if (mu[2] < mu[1]) {
      mu <- rev(mu)
      tau2 <- rev(tau2)
      w <- 1 - w
    }
    if (abs(loglik - loglik_old) < tol * (abs(loglik) + 1)) break
    loglik_old <- loglik
  }
  list(w = w, mu = mu, tau2 = tau2)
}

mixture_posterior <- function(d, se, fit) {
  s2 <- se^2
  comp <- lapply(1:2, function(k) {
    v <- 1 / (1 / fit$tau2[k] + 1 / s2)
    m <- v * (fit$mu[k] / fit$tau2[k] + d / s2)
    wk <- (if (k == 1) 1 - fit$w else fit$w) *
      dnorm(d, fit$mu[k], sqrt(fit$tau2[k] + s2))
    list(m = m, sd = sqrt(v), w = wk)
  })
  tot <- pmax(comp[[1]]$w + comp[[2]]$w, .Machine$double.xmin)
  p_in <- p_out <- 0
  for (k in 1:2) {
    wk <- comp[[k]]$w / tot
    p_in <- p_in + wk * (1 - pnorm(threshold, comp[[k]]$m, comp[[k]]$sd))
    p_out <- p_out + wk * (
      pnorm(threshold, comp[[k]]$m, comp[[k]]$sd) -
        pnorm(-threshold, comp[[k]]$m, comp[[k]]$sd)
    )
  }
  list(p_in = p_in, p_out = p_out)
}

mixture_prevalence <- function(fit) {
  (1 - fit$w) * (1 - pnorm(threshold, fit$mu[1], sqrt(fit$tau2[1]))) +
    fit$w * (1 - pnorm(threshold, fit$mu[2], sqrt(fit$tau2[2])))
}

designs <- bind_rows(
  r1_catalog_design(),
  r1_design("W12_6x14", "12 weeks: 6 x 14 d, atorvastatin and placebo",
            conditions = 2, periods = 6, treatment_days = 14)
)
scenario_names <- c("null", "susceptible_05", "susceptible_10",
                    "susceptible_20", "susceptible_30")

rows <- list()
z <- 1
for (sname in scenario_names) {
  v <- r1_scenario_population(vpop, sname)
  si <- match(sname, scenario_table()$scenario)
  for (di in seq_len(nrow(designs))) {
    d <- designs[di, , drop = FALSE]
    for (n in sizes) {
      cat(sprintf("  %-16s %-10s N = %d\n", sname, d$design_id[[1]], n))
      sim <- r1_replay_cohort(
        v, d, n, reps, R1_SEED + 900000 + 10000 * si + 100 * di + n, n
      )
      co <- sim$cohort
      resp <- as.logical(co$true_responder)
      # Responder status as the design can observe it: the fresh-start effect
      # over this design's assessment window, including adherence.
      resp_window <- r1_window_effect(
        sim$patients, d$treatment_days, d$assessment_days
      ) >= threshold
      fixed_in <- co$classification == "responder"
      fixed_out <- co$classification == "nonresponder"
      eb_in <- eb_out <- rep(FALSE, nrow(co))
      prev_hat <- prev_true <- prev_true_window <- naive_count <-
        rep(NA_real_, reps)
      for (r in seq_len(reps)) {
        ix <- ((r - 1) * n + 1):(r * n)
        dh <- co$delta_hat[ix]
        se <- co$delta_se[ix]
        ok <- is.finite(dh) & is.finite(se)
        prev_true[r] <- mean(resp[ix])
        prev_true_window[r] <- mean(resp_window[ix])
        naive_count[r] <- mean(fixed_in[ix])
        if (sum(ok) < 10) next
        fit <- fit_mixture(dh, se)
        post <- mixture_posterior(dh[ok], se[ok], fit)
        ins <- post$p_in > probability
        outs <- post$p_out > probability & !ins
        eb_in[ix[ok]] <- ins
        eb_out[ix[ok]] <- outs
        prev_hat[r] <- mixture_prevalence(fit)
      }
      ratio <- function(a, b) if (sum(b) > 0) sum(a & b) / sum(b) else NA_real_
      rows[[z]] <- data.frame(
        scenario = sname, design_id = d$design_id[[1]], sample_size = n,
        true_prevalence = mean(resp),
        fixed_sensitivity = ratio(fixed_in, resp),
        fixed_rule_out = ratio(fixed_out, !resp),
        fixed_false_positive = ratio(fixed_in, !resp),
        fixed_false_reassurance = ratio(fixed_out, resp),
        borrowed_sensitivity = ratio(eb_in, resp),
        borrowed_rule_out = ratio(eb_out, !resp),
        borrowed_false_positive = ratio(eb_in, !resp),
        borrowed_false_reassurance = ratio(eb_out, resp),
        prevalence_estimate_mean = mean(prev_hat, na.rm = TRUE),
        prevalence_bias = mean(prev_hat - prev_true, na.rm = TRUE),
        prevalence_rmse = sqrt(mean((prev_hat - prev_true)^2, na.rm = TRUE)),
        true_prevalence_window = mean(resp_window),
        prevalence_bias_window = mean(prev_hat - prev_true_window, na.rm = TRUE),
        prevalence_rmse_window = sqrt(
          mean((prev_hat - prev_true_window)^2, na.rm = TRUE)
        ),
        prevalence_sd_of_truth = stats::sd(prev_true),
        classified_fraction_mean = mean(naive_count),
        classified_fraction_bias = mean(naive_count - prev_true),
        stringsAsFactors = FALSE
      )
      z <- z + 1
    }
  }
}

out <- bind_rows(rows)
write_csv(out, "outputs/r1_borrowing.csv")
print(as.data.frame(lapply(out, function(x) {
  if (is.numeric(x)) round(x, 3) else x
})), row.names = FALSE)
