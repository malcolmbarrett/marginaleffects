source("helpers.R")
using("marginaleffects")

if (!requiet("propensity") || utils::packageVersion("propensity") < "0.2.0") {
    exit_file("propensity >= 0.2.0")
}
if (!requiet("causalgenerics") || utils::packageVersion("causalgenerics") < "0.2.0") {
    exit_file("causalgenerics >= 0.2.0")
}

set.seed(1024)
N <- 400
x1 <- rnorm(N)
z <- rbinom(N, 1, plogis(0.8 * x1))
y <- rbinom(N, 1, plogis(-0.5 + 0.8 * z + 0.9 * x1))
dat <- data.frame(x1 = x1, z = z, y = y)

ps_mod <- glm(z ~ x1, data = dat, family = binomial())
dat$w <- propensity::wt_ate(ps_mod, .exposure = dat$z, exposure_type = "binary")
# quasibinomial() solves the same estimating equation as binomial() and does not
# warn that non-integer weights are not counts.
out_mod <- glm(y ~ z + x1, data = dat, family = quasibinomial(), weights = w)
mod <- propensity::ipw(ps_mod, out_mod, estimand = "ate")

# The default reading is marginal: the weighted marginal means and the causal
# effects. Each coefficient is labelled by its effect and its contrast.
expect_equal(mod$effects, "marginal")
expect_equal(
    names(coef(mod)),
    c("mean 0", "mean 1", "rd 1 vs 0", "log(rr) 1 vs 0", "log(or) 1 vs 0")
)

# hypotheses() tests whichever reading the object presents. as.data.frame() on
# an `ipw` result reports the tidier column names: term, contrast, estimate,
# std.error, statistic, p.value.
known <- as.data.frame(mod)
expect_equal(names(coef(mod)), paste(known$term, known$contrast))
h <- hypotheses(mod)
expect_equal(h$term, names(coef(mod)))
# `expect_equivalent` where a marginaleffects column is one side of the
# comparison: `estimate` carries a `label` attribute, and the named vectors
# further down have names the other side does not.
expect_equivalent(h$estimate, known$estimate, tolerance = 1e-10)
expect_equivalent(h$std.error, known$std.error, tolerance = 1e-6)

# The model data is the outcome model's, so recovering it raises no warning.
op <- options(marginaleffects_safe = TRUE)
expect_silent(hypotheses(mod))
options(op)

# A non-linear transform, checked against the delta method by hand. A string
# hypothesis reports lhs - rhs, hence the "- 1".
rr <- exp(known$estimate[known$term == "log(rr)"])
se_lnrr <- known$std.error[known$term == "log(rr)"]
ht <- hypotheses(mod, "exp(`log(rr) 1 vs 0`) = 1")
expect_equivalent(ht$estimate, rr - 1, tolerance = 1e-8)
expect_equivalent(ht$std.error, rr * se_lnrr, tolerance = 1e-6)

# Per-row quantities are refused in the marginal reading, with the remedy named.
expect_error(
    avg_comparisons(mod, variables = "z", newdata = dat),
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

# The conditional reading is computed on the weighted outcome glm, so its type
# menu is a glm's, and an unspecified `type` resolves to what it resolves to for
# a glm: `invlink(link)` for unit-level predictions, and the response scale for
# averages and contrasts. `out_mod` is that glm before `propensity::ipw()`
# wrapped it.
p_out <- predictions(out_mod, newdata = head(dat))
expect_equal(components(p, "type"), "invlink(link)")
expect_equal(components(p, "type"), components(p_out, "type"))
expect_equal(
    components(avg_predictions(cond), "type"),
    components(avg_predictions(out_mod), "type")
)
expect_equal(components(avg_predictions(cond), "type"), "response")
p_resp <- predictions(cond, newdata = head(dat), type = "response")
expect_equal(p_resp$estimate, p$estimate, tolerance = 1e-10)
expect_true(all(p_resp$std.error > 0))

# The link scale is the same predictions taken before the inverse link, so each
# reads off the other exactly. The transform is pinned rather than mere
# finiteness, because a scale reported under the wrong name is finite too.
p_link <- predictions(cond, newdata = head(dat), type = "link")
expect_true(all(is.finite(p_link$estimate)))
expect_true(all(p_link$std.error > 0))
expect_equal(
    mod$outcome_mod$family$linkinv(p_link$estimate),
    p_resp$estimate,
    tolerance = 1e-10
)

# A linear outcome model's type menu is an lm's: the response scale alone, which
# is also the default.
out_lm <- lm(y ~ z + x1, data = dat, weights = w)
mod_lm <- propensity::ipw(ps_mod, out_lm, estimand = "ate")
cond_lm <- causalgenerics::as_conditional(mod_lm)
p_lm <- predictions(cond_lm, newdata = head(dat))
expect_equivalent(
    p_lm$estimate,
    unname(predict(mod_lm$outcome_mod, newdata = head(dat))),
    tolerance = 1e-10
)
expect_equal(components(p_lm, "type"), "response")
expect_equal(
    components(p_lm, "type"),
    components(predictions(out_lm, newdata = head(dat)), "type")
)
expect_error(
    predictions(cond_lm, newdata = head(dat), type = "link"),
    pattern = "but is 'link'"
)
expect_error(
    predictions(out_lm, newdata = head(dat), type = "link"),
    pattern = "but is 'link'"
)

# `invlink(link)` computes the predictions and their intervals on the link
# scale and back-transforms both, as it does for a glm, so its intervals are
# the link-scale intervals under the inverse link.
p_inv <- predictions(cond, newdata = head(dat), type = "invlink(link)")
linkinv <- mod$outcome_mod$family$linkinv
expect_equivalent(p_inv$estimate, p_resp$estimate, tolerance = 1e-10)
expect_equivalent(p_inv$conf.low, linkinv(p_link$conf.low), tolerance = 1e-10)
expect_equivalent(p_inv$conf.high, linkinv(p_link$conf.high), tolerance = 1e-10)
expect_equivalent(p$conf.low, p_inv$conf.low, tolerance = 1e-10)

# As for a glm, `comparisons()` does not offer `invlink(link)`, and the message
# names the type it refused.
expect_error(
    avg_comparisons(cond, variables = "z", newdata = dat, type = "invlink(link)"),
    pattern = "invlink\\(link\\)"
)
expect_error(
    avg_comparisons(out_mod, variables = "z", newdata = dat, type = "invlink(link)"),
    pattern = "invlink\\(link\\)"
)

# Messages name the class of the object passed in, `ipw`, and not the internal
# class the conditional reading is computed under.
w_dots <- tryCatch(
    avg_predictions(cond, unknown_argument = 1),
    warning = conditionMessage
)
expect_true(grepl("class `ipw`", w_dots))
expect_false(grepl("marginaleffects_ipw_outcome", w_dots))
e_df <- tryCatch(
    avg_predictions(cond, df = "satterthwaite"),
    error = conditionMessage
)
expect_true(grepl("class `ipw`", e_df))
expect_false(grepl("marginaleffects_ipw_outcome", e_df))

# An argument known to be valid for the outcome glm is valid here too, and is
# passed on to its prediction method.
if (getRversion() >= "4.3.0") {
    expect_silent(p_rd <- avg_predictions(cond, rankdeficient = "NA"))
    expect_equivalent(p_rd$estimate, avg_predictions(cond)$estimate, tolerance = 1e-10)
}

# `get_predict()` on the `ipw` result computes on the outcome model in the
# conditional reading, and refuses in the marginal reading.
gp <- get_predict(cond, newdata = head(dat))
expect_equivalent(
    gp$estimate,
    get_predict(mod$outcome_mod, newdata = head(dat))$estimate,
    tolerance = 1e-10
)
expect_equivalent(
    get_predict(cond, newdata = head(dat), type = "link")$estimate,
    get_predict(mod$outcome_mod, newdata = head(dat), type = "link")$estimate,
    tolerance = 1e-10
)
expect_error(
    get_predict(mod, newdata = head(dat)),
    pattern = "conditional-mode quantities"
)
# Without `newdata`, `get_predict()` predicts on the data attached to the `ipw`
# result with `set_modeldata()`, as `predictions()` does.
cond_50 <- set_modeldata(cond, head(dat, 50))
expect_equal(nrow(get_predict(cond_50)), 50L)
expect_equal(nrow(get_predict(cond_50)), nrow(predictions(cond_50)))
expect_equal(nrow(get_predict(cond)), N)

# Averaged contrasts on the conditional reading recover the reported risk
# difference, because an equally weighted average of unit-level contrasts is the
# ATE this fit targets.
cmp <- avg_comparisons(cond, variables = "z", newdata = dat)
expect_equal(
    cmp$estimate,
    known$estimate[known$term == "rd"],
    tolerance = 1e-6
)
# The covariance the standard errors use is the conditional reading's own.
expect_equal(components(cmp, "vcov_model"), vcov(cond))

# newdata is optional: the default grid is the outcome model's data, which
# marginaleffects attaches to the model it computes on.
cmp_default <- avg_comparisons(cond, variables = "z")
expect_equal(cmp_default$estimate, cmp$estimate, tolerance = 0)
expect_equal(cmp_default$std.error, cmp$std.error, tolerance = 0)
# The default grid is the outcome model's data, which keeps the columns the
# outcome model does not use, so `wts` can name one of them.
cmp_wts <- avg_comparisons(cond, variables = "z", wts = "w")
cmp_wts_nd <- avg_comparisons(cond, variables = "z", wts = "w", newdata = dat)
expect_equivalent(cmp_wts$estimate, cmp_wts_nd$estimate, tolerance = 1e-10)
expect_equivalent(cmp_wts$std.error, cmp_wts_nd$std.error, tolerance = 1e-10)

# Slopes on the conditional reading are the same call made against the wrapped
# outcome model directly, which needs no support for the `ipw` class.
slo <- avg_slopes(cond, variables = "x1", newdata = dat)
slo_out <- avg_slopes(mod$outcome_mod, variables = "x1", newdata = dat)
expect_equivalent(slo$estimate, slo_out$estimate, tolerance = 1e-10)
expect_equal(slo$std.error, slo_out$std.error, tolerance = 1e-6)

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

# The fit is built inside a function, so that no variable of either model
# exists outside its data: a lookup that missed the outcome model would
# otherwise find a global of the same name and answer from it.
fit_local <- function(outcome) {
    set.seed(512)
    n <- 400
    d <- data.frame(x1 = rnorm(n), k = sample(0:2, n, replace = TRUE))
    d$z <- rbinom(n, 1, plogis(0.8 * d$x1))
    d$y <- rbinom(n, 1, plogis(-0.5 + 0.8 * d$z + 0.9 * d$x1 + 0.3 * d$k))
    ps <- glm(z ~ x1, data = d, family = binomial())
    d$w <- propensity::wt_ate(ps, .exposure = d$z, exposure_type = "binary")
    out <- glm(
        stats::as.formula(outcome),
        data = d,
        family = quasibinomial(),
        weights = w
    )
    list(fit = propensity::ipw(ps, out, estimand = "ate"), data = d)
}
loc <- fit_local("y ~ z + x1")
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
expect_equal(sort(as_cond$term), c("x1", "z"))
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
ap_cond <- avg_predictions(loc_cond, variables = "z")
ap_out <- avg_predictions(loc_out, variables = "z")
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
    variables = "z",
    newdata = datagrid(x1 = 0, grid_type = "counterfactual")
)
cf_out <- avg_comparisons(
    loc_out,
    variables = "z",
    newdata = datagrid(x1 = 0, grid_type = "counterfactual")
)
expect_equivalent(cf_cond$estimate, cf_out$estimate, tolerance = 1e-10)
expect_equivalent(cf_cond$std.error, cf_out$std.error, tolerance = 1e-6)

# A grid built outside the call from the `ipw` result is the grid built from its
# outcome model, in either reading, and recovering the data raises no warning.
op <- options(marginaleffects_safe = TRUE)
expect_silent(
    g_cf <- datagrid(model = loc_cond, x1 = 0, grid_type = "counterfactual")
)
expect_equal(
    g_cf,
    datagrid(model = loc_out, x1 = 0, grid_type = "counterfactual")
)
expect_silent(g_bal <- datagrid(model = loc_cond, grid_type = "balanced"))
expect_equal(g_bal, datagrid(model = loc_out, grid_type = "balanced"))
expect_silent(g_mrg <- datagrid(model = loc$fit, x1 = 0))
expect_equal(g_mrg, datagrid(model = loc_out, x1 = 0))
options(op)

# `wts = TRUE` averages with the weights of the outcome model.
wt_cond <- avg_comparisons(loc_cond, variables = "z", wts = TRUE)
wt_out <- avg_comparisons(loc_out, variables = "z", wts = TRUE)
expect_equivalent(wt_cond$estimate, wt_out$estimate, tolerance = 1e-10)
expect_equivalent(wt_cond$std.error, wt_out$std.error, tolerance = 1e-6)
expect_equivalent(
    wt_cond$estimate,
    avg_comparisons(
        loc_cond,
        variables = "z",
        wts = as.numeric(loc$data$w)
    )$estimate,
    tolerance = 1e-10
)

# A term wrapped in `factor()` contrasts the levels the outcome model was
# fitted on.
loc_k <- fit_local("y ~ z + factor(k) + x1")
k_cond <- avg_comparisons(
    causalgenerics::as_conditional(loc_k$fit),
    variables = "k"
)
k_out <- avg_comparisons(loc_k$fit$outcome_mod, variables = "k")
expect_equal(nrow(k_cond), 2)
expect_equal(k_cond$contrast, k_out$contrast)
expect_equivalent(k_cond$estimate, k_out$estimate, tolerance = 1e-10)
expect_equivalent(k_cond$std.error, k_out$std.error, tolerance = 1e-6)

# The default grid built outside the call takes the typical value of each
# predictor as the outcome model reads it, `factor(k)` included.
op <- options(marginaleffects_safe = TRUE)
expect_silent(
    g_k <- datagrid(model = causalgenerics::as_conditional(loc_k$fit))
)
expect_equal(g_k, datagrid(model = loc_k$fit$outcome_mod))
options(op)

# Resampling refits the model it resamples, and on the conditional reading that
# would be the outcome model alone, with the weights held fixed: intervals that
# ignore the estimation of the weights. It is refused, as is a direct refit.
# `refit()` is namespaced because lme4, glmmTMB, and gamlss export a generic of
# the same name that masks it when one of them is attached.
cmp_loc <- avg_comparisons(loc_cond, variables = "z")
expect_error(
    inferences(cmp_loc, method = "boot", R = 5),
    pattern = "refit the outcome model alone"
)
expect_error(
    avg_comparisons(loc_cond, variables = "z", vcov = "boot", R = 5),
    pattern = "refit the outcome model alone"
)
expect_error(
    marginaleffects::refit(cmp_loc, data = loc$data),
    pattern = "refit the outcome model alone"
)
# Simulation draws from the covariance the delta method uses, so it needs no
# refit and is let through.
cmp_sim <- inferences(cmp_loc, method = "simulation", R = 50)
expect_true(cmp_sim$conf.low < cmp_sim$estimate)
expect_true(cmp_sim$conf.high > cmp_sim$estimate)

# A fit targeting the treated standardizes to the treated population, so the
# averaged contrast needs the focal weights. Averaging over every row with the
# propensity score as the weight is averaging over the treated, which is the
# ATT this fit reports.
dat_att <- dat
dat_att$w_att <- propensity::wt_att(
    ps_mod,
    .exposure = dat_att$z,
    exposure_type = "binary"
)
att_fit <- propensity::ipw(
    ps_mod,
    glm(y ~ z + x1, data = dat_att, family = quasibinomial(), weights = w_att),
    estimand = "att"
)
known_att <- as.data.frame(att_fit)
att_focal <- avg_comparisons(
    causalgenerics::as_conditional(att_fit),
    variables = "z",
    newdata = dat_att,
    wts = fitted(ps_mod)
)
expect_equivalent(
    att_focal$estimate,
    known_att$estimate[known_att$term == "rd"],
    tolerance = 1e-6
)

# Categorical exposure: one row per non-reference level.
if (!requiet("nnet")) {
    exit_file("nnet")
}
set.seed(2048)
a <- factor(sample(c("a", "b", "c"), N, replace = TRUE))
yc <- rbinom(N, 1, plogis(-0.5 + 0.4 * (a == "b") + 0.8 * (a == "c") + 0.3 * x1))
dat_cat <- data.frame(x1 = x1, a = a, y = yc)
ps_cat <- nnet::multinom(a ~ x1, data = dat_cat, trace = FALSE)
dat_cat$w <- propensity::wt_ate(
    predict(ps_cat, type = "probs"),
    dat_cat$a,
    exposure_type = "categorical"
)
out_cat <- glm(y ~ a, data = dat_cat, family = quasibinomial(), weights = w)
mod_cat <- propensity::ipw(ps_cat, out_cat, estimand = "ate")

cmp_cat <- avg_comparisons(
    causalgenerics::as_conditional(mod_cat),
    variables = "a",
    newdata = dat_cat
)
expect_equal(nrow(cmp_cat), 2)
known_cat <- as.data.frame(mod_cat)
expect_equal(
    cmp_cat$estimate,
    known_cat$estimate[known_cat$term == "rd"],
    tolerance = 1e-4
)

# A fit whose outcome model records no corrected covariance is refused for the
# prediction surfaces, and allowed for hypotheses().
mod_lin <- propensity::ipw(
    ps_mod,
    glm(y ~ z, data = dat, family = quasibinomial(), weights = w),
    estimand = "ate",
    se_method = "linearization"
)
expect_error(
    avg_comparisons(
        causalgenerics::as_conditional(mod_lin),
        variables = "z",
        newdata = dat
    ),
    pattern = "records no covariance"
)
h_lin <- hypotheses(mod_lin)
expect_equivalent(h_lin$std.error, as.data.frame(mod_lin)$std.error, tolerance = 1e-6)
# Point estimates need no covariance, so `vcov = FALSE` is let through. The
# outcome model is saturated in the exposure, so the averaged contrast is the
# reported risk difference.
cmp_lin <- avg_comparisons(
    causalgenerics::as_conditional(mod_lin),
    variables = "z",
    newdata = dat,
    vcov = FALSE
)
known_lin <- as.data.frame(mod_lin)
expect_equivalent(
    cmp_lin$estimate,
    known_lin$estimate[known_lin$term == "rd"],
    tolerance = 1e-6
)
# A covariance matrix the user supplies is used as given, since it stands in for
# the covariance this fit does not record. The standard error is the delta
# method's J V J', with J the jacobian of the averaged contrast.
cond_lin <- causalgenerics::as_conditional(mod_lin)
V_lin <- 2 * vcov(mod_lin$outcome_mod)
cmp_V <- avg_comparisons(cond_lin, variables = "z", newdata = dat, vcov = V_lin)
X1 <- model.matrix(~z, transform(dat, z = 1))
X0 <- model.matrix(~z, transform(dat, z = 0))
b_lin <- coef(mod_lin$outcome_mod)
fam <- mod_lin$outcome_mod$family
J_lin <- colMeans(
    fam$mu.eta(drop(X1 %*% b_lin)) * X1 - fam$mu.eta(drop(X0 %*% b_lin)) * X0
)
expect_equivalent(
    cmp_V$std.error,
    sqrt(drop(t(J_lin) %*% V_lin %*% J_lin)),
    tolerance = 1e-6
)

# Simulation draws from a covariance, as the delta method does, so it is refused
# on a fit that records no joint covariance, whether it is requested through
# `vcov` or through `inferences()` on a result computed without standard
# errors. A covariance matrix the user supplies is still the one it draws from:
# the width of its interval is that of the delta method's with that matrix,
# which is sqrt(2) times the width the plain glm covariance would give.
sim_refusals <- function(fit) {
    cond_fit <- causalgenerics::as_conditional(fit)
    expect_error(
        avg_comparisons(cond_fit, variables = "z", vcov = "simulation"),
        pattern = "records no covariance"
    )
    cmp_none <- avg_comparisons(cond_fit, variables = "z", vcov = FALSE)
    expect_error(
        inferences(cmp_none, method = "simulation", R = 20),
        pattern = "records no covariance"
    )
    V_fit <- 2 * vcov(fit$outcome_mod)
    cmp_fit <- avg_comparisons(cond_fit, variables = "z", vcov = V_fit)
    set.seed(48)
    sim_fit <- inferences(cmp_fit, method = "simulation", R = 2000)
    width <- (sim_fit$conf.high - sim_fit$conf.low) /
        (2 * stats::qnorm(0.975) * cmp_fit$std.error)
    expect_true(abs(width - 1) < 0.1)
}
sim_refusals(mod_lin)
sim_refusals(propensity::ipw(
    ps_mod,
    glm(y ~ z, data = dat, family = quasibinomial(), weights = w),
    estimand = "ate",
    se_method = "robust"
))

# Resampling the `ipw` result itself would refit it, and it has no refitting
# method: the weights and the outcome model are fitted in separate steps. It is
# refused in either reading, and simulation, which needs no refit, is let
# through.
h_mrg <- hypotheses(mod)
for (method in c("boot", "rsample", "fwb")) {
    expect_error(
        inferences(h_mrg, method = method, R = 5),
        pattern = "not supported for `ipw` results"
    )
    expect_error(
        inferences(hypotheses(cond), method = method, R = 5),
        pattern = "not supported for `ipw` results"
    )
}
set.seed(48)
h_sim <- inferences(h_mrg, method = "simulation", R = 200)
expect_true(all(h_sim$conf.low < h_sim$estimate))
expect_true(all(h_sim$conf.high > h_sim$estimate))

# A robust variance request has nothing to act on and is refused.
expect_error(
    avg_comparisons(cond, variables = "z", newdata = dat, vcov = "HC3"),
    pattern = "not supported for models of class"
)

# An interaction workflow on the conditional reading: the exposure interacted
# with a two-level modifier, and the subgroup effects read off the weighted
# outcome model. `x1` is the covariate the first fixture simulated. `stratum`
# splits it at zero and enters neither model, so it groups rows without
# changing what any of them estimates; the link is not linear, so the contrast
# still varies across it.
set.seed(4096)
m <- factor(sample(c("a", "b"), N, replace = TRUE), levels = c("a", "b"))
stratum <- factor(ifelse(x1 > 0, "high", "low"), levels = c("low", "high"))
zi <- rbinom(N, 1, plogis(1.2 * x1 + 0.5 * (m == "b")))
yi <- rbinom(N, 1, plogis(-0.4 + 0.3 * zi + 0.5 * (m == "b") + 0.9 * zi * (m == "b") + 0.8 * x1))
dat_int <- data.frame(x1 = x1, m = m, stratum = stratum, z = zi, y = yi)

ps_int <- glm(z ~ x1 + m, data = dat_int, family = binomial())
dat_int$w <- propensity::wt_ate(ps_int, .exposure = dat_int$z, exposure_type = "binary")
out_int <- glm(y ~ z * m + x1, data = dat_int, family = quasibinomial(), weights = w)
mod_int <- propensity::ipw(ps_int, out_int, estimand = "ate")
cond_int <- causalgenerics::as_conditional(mod_int)

# One row per modifier level, labelled by the level it belongs to.
sub <- avg_comparisons(cond_int, variables = "z", by = "m", newdata = dat_int)
expect_equal(nrow(sub), 2)
expect_equal(as.character(sub$m), c("a", "b"))
expect_true(all(is.finite(sub$estimate)))
expect_true(all(is.finite(sub$std.error)))
expect_true(all(sub$std.error > 0))

# The subgroup difference, which is the interaction contrast on the response
# scale. A string hypothesis reads the rows in the order reported above, so
# `b2 - b1` is the `b` subgroup minus the `a` subgroup.
sub_diff <- avg_comparisons(
    cond_int,
    variables = "z",
    by = "m",
    newdata = dat_int,
    hypothesis = "b2 - b1 = 0"
)
expect_equal(nrow(sub_diff), 1)
expect_equivalent(
    sub_diff$estimate,
    sub$estimate[2] - sub$estimate[1],
    tolerance = 1e-10
)

# Crossing the modifier with a second grouping gives the four cells a
# difference in differences is built from. The row order is pinned because the
# hypothesis below names rows by position: a silent reorder would leave the
# string testing a different quantity without failing anywhere else.
did <- avg_comparisons(
    cond_int,
    variables = "z",
    by = c("m", "stratum"),
    newdata = dat_int
)
expect_equal(nrow(did), 4)
expect_equal(as.character(did$m), c("a", "a", "b", "b"))
expect_equal(as.character(did$stratum), c("low", "high", "low", "high"))
did_h <- avg_comparisons(
    cond_int,
    variables = "z",
    by = c("m", "stratum"),
    newdata = dat_int,
    hypothesis = "(b4 - b3) - (b2 - b1) = 0"
)
expect_equal(nrow(did_h), 1)
expect_equivalent(
    did_h$estimate,
    (did$estimate[4] - did$estimate[3]) - (did$estimate[2] - did$estimate[1]),
    tolerance = 1e-10
)

# `cross = TRUE` reports the joint contrast of moving both variables rather
# than one contrast per variable, so it is a single row, and its contrast
# columns name the two variables it moved.
cr <- avg_comparisons(
    cond_int,
    variables = c("z", "m"),
    cross = TRUE,
    newdata = dat_int
)
expect_equal(nrow(cr), 1)
expect_equal(cr$term, "cross")
expect_true(all(c("contrast_z", "contrast_m") %in% colnames(cr)))
expect_equal(cr$contrast_z, "1 - 0")
expect_equal(cr$contrast_m, "b - a")
expect_true(is.finite(cr$std.error))

# The same call made against the outcome model on its own reads the weights as
# fixed numbers, so it reports the standard errors of a weighted fit and
# accounts for nothing about how the weights were estimated. It is the same fit
# read two ways, so the point estimates agree exactly; the standard errors do
# not, which is what puts the weight-estimation correction on the subgroup rows
# rather than only on the pooled ones. The size of the gap is a property of the
# fixture, so only its direction is asserted.
naive <- avg_comparisons(out_int, variables = "z", by = "m", newdata = dat_int)
expect_equivalent(naive$estimate, sub$estimate, tolerance = 1e-10)
expect_true(all(sub$std.error > naive$std.error))

# The plotting surfaces are the computation above with a ggplot object around
# it, and `condition` builds its own grid from the outcome model's frame. The
# class is asserted and the drawing is not: what it would draw is the business
# of the expectations above.
if (!requiet("ggplot2")) {
    exit_file("ggplot2")
}
pc <- plot_comparisons(cond_int, variables = "z", condition = "m")
expect_true(inherits(pc, "ggplot"))
