source("helpers.R")
using("marginaleffects")

if (!requiet("balancing") || utils::packageVersion("balancing") < "0.1.0") {
    exit_file("balancing >= 0.1.0")
}
if (!requiet("causalgenerics") || utils::packageVersion("causalgenerics") < "0.2.0") {
    exit_file("causalgenerics >= 0.2.0")
}

set.seed(1024)
N <- 400
x1 <- rnorm(N)
exposure <- rbinom(N, 1, plogis(0.8 * x1))
y <- rbinom(N, 1, plogis(-0.5 + 0.8 * exposure + 0.9 * x1))
dat <- data.frame(x1 = x1, exposure = exposure, y = y)

# balancing solves for the weights directly rather than modelling a propensity
# score, and builds the same `ipw` class from them. `exposure_type` is passed
# explicitly because balance() reports the type it infers otherwise.
bw <- balancing::balance(
    dat,
    exposure,
    x1,
    method = balancing::bw_entropy(),
    estimand = "ate",
    exposure_type = "binary"
)
dat$w <- stats::weights(bw)
# quasibinomial() solves the same estimating equation as binomial() and does not
# warn that non-integer weights are not counts.
mod <- balancing::ipw(
    bw,
    glm(y ~ exposure + x1, data = dat, family = quasibinomial(), weights = w)
)

# The default reading is marginal: the reported causal effects. The labels come
# from the fit itself rather than from a hardcoded list.
known <- as.data.frame(mod)
expect_equal(mod$effects, "marginal")
expect_equal(names(coef(mod)), paste(known$term, known$contrast))

# hypotheses() tests whichever reading the object presents. as.data.frame() on
# an `ipw` result reports the tidier column names: term, contrast, estimate,
# std.error, statistic, p.value.
h <- hypotheses(mod)
expect_equal(h$term, names(coef(mod)))
# `expect_equivalent` wherever the two sides need not agree on attributes and
# names: marginaleffects estimate columns may carry a label, and the named
# vectors further down have names the other side does not.
expect_equivalent(h$estimate, known$estimate, tolerance = 1e-10)
expect_equivalent(h$std.error, known$std.error, tolerance = 1e-6)

# Per-row quantities are refused in the marginal reading, with the remedy named.
expect_error(
    avg_comparisons(mod, variables = "exposure", newdata = dat),
    pattern = "conditional-mode quantities"
)
expect_error(
    predictions(mod, newdata = head(dat)),
    pattern = "conditional-mode quantities"
)

# The conditional reading presents the weighted outcome model.
cond <- causalgenerics::as_conditional(mod)
expect_equal(names(coef(cond)), names(coef(mod$outcome_mod)))
expect_equal(unname(coef(cond)), unname(coef(mod$outcome_mod)))

p <- predictions(cond, newdata = head(dat))
expect_equal(nrow(p), 6)
expect_equal(
    p$estimate,
    unname(predict(mod$outcome_mod, newdata = head(dat), type = "response")),
    tolerance = 1e-10
)

# Contrasts and slopes on the conditional reading are the same calls made
# against the wrapped outcome model directly, which needs no support for the
# `ipw` class.
cmp <- avg_comparisons(cond, variables = "exposure", newdata = dat)
cmp_out <- avg_comparisons(mod$outcome_mod, variables = "exposure", newdata = dat)
expect_equivalent(cmp$estimate, cmp_out$estimate, tolerance = 1e-10)
expect_equal(cmp$std.error, cmp_out$std.error, tolerance = 1e-6)
# The covariance the standard errors use is the conditional reading's own.
expect_equal(components(cmp, "vcov_model"), vcov(cond))

slo <- avg_slopes(cond, variables = "x1", newdata = dat)
slo_out <- avg_slopes(mod$outcome_mod, variables = "x1", newdata = dat)
expect_equivalent(slo$estimate, slo_out$estimate, tolerance = 1e-10)
expect_equal(slo$std.error, slo_out$std.error, tolerance = 1e-6)

# Averaged contrasts on the conditional reading recover the reported risk
# difference, because an equally weighted average of unit-level contrasts is the
# ATE this fit targets.
expect_equivalent(
    cmp$estimate,
    known$estimate[known$term == "rd"],
    tolerance = 1e-6
)

# hypotheses() on the conditional reading tests outcome terms against the
# corrected covariance.
hc <- hypotheses(cond)
expect_equal(hc$term, names(coef(mod$outcome_mod)))
expect_equivalent(hc$std.error, sqrt(diag(vcov(cond))), tolerance = 1e-6)

# Joint tests read one parameter vector with its own covariance, so they are
# correct without needing a guard.
j <- hypotheses(cond, joint = TRUE)
expect_true(is.finite(j$statistic))

# The conditional reading is computed on the weighted outcome model, so every
# entry point that reads the model's predictors, formula, response, or weights
# answers as a call made against that model does, with the same covariance.
# That covariance is the outcome block of the joint estimation of the weights
# and the outcome model.
expect_equal(vcov(mod$outcome_mod), vcov(cond))

# The fit is built inside a function, so that no variable of the outcome model
# exists outside its data: a lookup that missed the outcome model would
# otherwise find a global of the same name and answer from it.
balance_local <- function(outcome) {
    set.seed(512)
    n <- 400
    d <- data.frame(x1 = rnorm(n), k = sample(0:2, n, replace = TRUE))
    d$exposure <- rbinom(n, 1, plogis(0.8 * d$x1))
    d$y <- rbinom(
        n,
        1,
        plogis(-0.5 + 0.8 * d$exposure + 0.9 * d$x1 + 0.3 * d$k)
    )
    bw_local <- balancing::balance(
        d,
        exposure,
        x1,
        method = balancing::bw_entropy(),
        estimand = "ate",
        exposure_type = "binary"
    )
    d$w <- stats::weights(bw_local)
    out <- glm(
        stats::as.formula(outcome),
        data = d,
        family = quasibinomial(),
        weights = w
    )
    # `.data` supplies the columns behind a transformed term such as
    # `factor(k)`, which the outcome model frame stores transformed.
    list(fit = balancing::ipw(bw_local, out, .data = d), data = d)
}
loc <- balance_local("y ~ exposure + x1")
loc_cond <- causalgenerics::as_conditional(loc$fit)
loc_out <- loc$fit$outcome_mod

# Slopes and comparisons with no `variables` take every predictor of the
# outcome model.
s_cond <- slopes(loc_cond, newdata = loc$data)
s_out <- slopes(loc_out, newdata = loc$data)
expect_equal(nrow(s_cond), nrow(s_out))
expect_equivalent(s_cond$estimate, s_out$estimate, tolerance = 1e-10)
expect_equivalent(s_cond$std.error, s_out$std.error, tolerance = 1e-6)

as_cond <- avg_slopes(loc_cond)
as_out <- avg_slopes(loc_out)
expect_equal(sort(as_cond$term), c("exposure", "x1"))
expect_equal(as_cond$term, as_out$term)
expect_equivalent(as_cond$estimate, as_out$estimate, tolerance = 1e-10)
expect_equivalent(as_cond$std.error, as_out$std.error, tolerance = 1e-6)

ac_cond <- avg_comparisons(loc_cond)
ac_out <- avg_comparisons(loc_out)
expect_equal(ac_cond$term, as_out$term)
expect_equivalent(ac_cond$estimate, ac_out$estimate, tolerance = 1e-10)
expect_equivalent(ac_cond$std.error, ac_out$std.error, tolerance = 1e-6)

# Counterfactual predictions over the exposure need the other predictors from
# the outcome model's data.
ap_cond <- avg_predictions(loc_cond, variables = "exposure")
ap_out <- avg_predictions(loc_out, variables = "exposure")
expect_equal(nrow(ap_cond), 2)
expect_equivalent(ap_cond$estimate, ap_out$estimate, tolerance = 1e-10)
expect_equivalent(ap_cond$std.error, ap_out$std.error, tolerance = 1e-6)

# A balanced grid crosses the predictors of the outcome model and not its
# response or its weights. The type is named because the conditional reading
# resolves an unspecified type as a glm does, and the wrapped outcome model,
# whose class marginaleffects does not list, does not.
pb_cond <- predictions(loc_cond, newdata = "balanced", type = "response")
pb_out <- predictions(loc_out, newdata = "balanced", type = "response")
expect_equal(nrow(pb_cond), nrow(pb_out))
expect_equivalent(pb_cond$estimate, pb_out$estimate, tolerance = 1e-10)
expect_equivalent(pb_cond$std.error, pb_out$std.error, tolerance = 1e-6)

# A counterfactual grid built inside the call reads the outcome model's data.
cf_cond <- avg_comparisons(
    loc_cond,
    variables = "exposure",
    newdata = datagrid(x1 = 0, grid_type = "counterfactual")
)
cf_out <- avg_comparisons(
    loc_out,
    variables = "exposure",
    newdata = datagrid(x1 = 0, grid_type = "counterfactual")
)
expect_equivalent(cf_cond$estimate, cf_out$estimate, tolerance = 1e-10)
expect_equivalent(cf_cond$std.error, cf_out$std.error, tolerance = 1e-6)

# `wts = TRUE` averages with the weights of the outcome model.
wt_cond <- avg_comparisons(loc_cond, variables = "exposure", wts = TRUE)
wt_out <- avg_comparisons(loc_out, variables = "exposure", wts = TRUE)
expect_equivalent(wt_cond$estimate, wt_out$estimate, tolerance = 1e-10)
expect_equivalent(wt_cond$std.error, wt_out$std.error, tolerance = 1e-6)

# A term wrapped in `factor()` contrasts the levels the outcome model was
# fitted on.
loc_k <- balance_local("y ~ exposure + factor(k) + x1")
k_cond <- avg_comparisons(
    causalgenerics::as_conditional(loc_k$fit),
    variables = "k"
)
k_out <- avg_comparisons(loc_k$fit$outcome_mod, variables = "k")
expect_equal(nrow(k_cond), 2)
expect_equal(k_cond$contrast, k_out$contrast)
expect_equivalent(k_cond$estimate, k_out$estimate, tolerance = 1e-10)
expect_equivalent(k_cond$std.error, k_out$std.error, tolerance = 1e-6)

# Resampling would refit the outcome model alone, with the weights held fixed,
# and is refused.
expect_error(
    inferences(
        avg_comparisons(loc_cond, variables = "exposure"),
        method = "boot",
        R = 5
    ),
    pattern = "refit the outcome model alone"
)

# A fit targeting a focal estimand standardizes to a different population, so
# the standardization weights have to be supplied. balancing has no propensity
# score to tilt by: its weights are design quantities, and the counterpart for a
# focal estimand is the indicator for the focal group.
bw_att <- balancing::balance(
    dat,
    exposure,
    x1,
    method = balancing::bw_entropy(),
    estimand = "att",
    exposure_type = "binary"
)
dat$w_att <- stats::weights(bw_att)
att_fit <- balancing::ipw(
    bw_att,
    glm(y ~ exposure + x1, data = dat, family = quasibinomial(), weights = w_att)
)
known_att <- as.data.frame(att_fit)
att_cond <- causalgenerics::as_conditional(att_fit)
att_focal <- avg_comparisons(
    att_cond,
    variables = "exposure",
    newdata = dat,
    wts = as.numeric(dat$exposure == 1)
)
expect_equivalent(
    att_focal$estimate,
    known_att$estimate[known_att$term == "rd"],
    tolerance = 1e-6
)
# Omitting the weights averages over the wrong population. The size of the gap
# is a property of the fixture, so only its presence is asserted.
att_flat <- avg_comparisons(att_cond, variables = "exposure", newdata = dat)
expect_true(
    abs(att_flat$estimate - known_att$estimate[known_att$term == "rd"]) > 1e-6
)

# A robust variance request has nothing to act on and is refused.
expect_error(
    avg_comparisons(cond, variables = "exposure", newdata = dat, vcov = "HC3"),
    pattern = "not supported for models of class"
)

# One analysis: a seeded dataset, the weights balanced on it, and the weighted
# outcome model those make an `ipw` result from. Three of them stand in for
# three imputations of one incomplete dataset, which is what `pool_ipw()` pools.
# Independently simulated rather than perturbed copies of one dataset, so the
# between-imputation variance the pooling adds is not degenerate. The seeds are
# not the one the fixture above uses, so these three analyses are independent of
# it as well as of each other, and each was checked to reach the solver's
# convergence tolerance without a warning at this sample size.
balance_one <- function(seed, n = 400) {
    set.seed(seed)
    x1 <- rnorm(n)
    exposure <- rbinom(n, 1, plogis(0.8 * x1))
    y <- rbinom(n, 1, plogis(-0.5 + 0.8 * exposure + 0.9 * x1))
    d <- data.frame(x1 = x1, exposure = exposure, y = y)
    bw_one <- balancing::balance(
        d,
        exposure,
        x1,
        method = balancing::bw_entropy(),
        estimand = "ate",
        exposure_type = "binary"
    )
    d$w <- stats::weights(bw_one)
    balancing::ipw(
        bw_one,
        glm(y ~ exposure + x1, data = d, family = quasibinomial(), weights = w)
    )
}

# balancing wraps the outcome model on every fit, so both readings are always
# available to pool. `pool_ipw()` computes both on every call and presents the
# one the call named, so the two objects below are the same pooling presented
# two ways.
pooled_fits <- lapply(c(2048, 4096, 8192), balance_one)
pooled <- causalgenerics::pool_ipw(pooled_fits)
pooled_cond <- causalgenerics::pool_ipw(pooled_fits, effects = "conditional")

# hypotheses() tests the reading the pooled result presents, and reports what
# the pooled frame reports.
known_pooled <- as.data.frame(pooled)
hp <- hypotheses(pooled)
expect_equal(hp$term, paste(known_pooled$term, known_pooled$contrast))
expect_equivalent(hp$estimate, known_pooled$estimate, tolerance = 1e-10)
expect_equivalent(hp$std.error, known_pooled$std.error, tolerance = 1e-6)

# Moving a pooled result to the other reading has to report what pooling
# directly into that reading reports, since both readings come out of the one
# pooling and the flip exchanges stored frames rather than recomputing.
hpf <- hypotheses(causalgenerics::as_conditional(pooled))
hpc <- hypotheses(pooled_cond)
expect_equal(hpf$term, hpc$term)
expect_equivalent(hpf$estimate, hpc$estimate, tolerance = 1e-10)
expect_equal(hpf$std.error, hpc$std.error, tolerance = 1e-6)

# A pooled result keeps the pooled estimates, their covariance, and the pooling
# diagnostics, and no component models, so per-row quantities are impossible by
# construction rather than merely unsupported.
expect_error(
    avg_comparisons(pooled, variables = "exposure", newdata = dat),
    pattern = "retains no fitted outcome model"
)

# Naming a reading on an accessor reports that reading for the one call and
# leaves the result presenting the one it presented before.
cc <- coef(pooled, effects = "conditional")
expect_equal(names(cc), names(coef(pooled_cond)))
expect_equal(pooled$effects, "marginal")
expect_equal(
    names(coef(pooled)),
    paste(known_pooled$term, known_pooled$contrast)
)
