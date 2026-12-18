library(survival)
library(GauPro)

### Used for all the folders

weibull_lpb <- function(a, eta, scale) {
    # calculate estimated (1-v)-quantile for T|X (faster function than lv_qt from Gui et al. (2024))

    if (a == 0) {
        return(rep(0, length(eta)))
    }
    if (a == 1) {
        return(rep(Inf, length(eta)))
    }
    exp(eta + scale * log(-log1p(-a)))
}

weibull_cdf <- function(t, eta, scale) {
    # estimated conditional CDF of T|X evaluated at t for a fitted Weibull model to obtain the breakpoints analytically
    z <- (log(pmax(t, .Machine$double.xmin)) - eta) / scale # z = (logt-eta)/sigma, where pmax(t, .Machine$double.xmin) is used to avoid log(0)
    -expm1(-exp(pmin(z, 700))) # F_{T|X} = 1 - exp(-exp(z)) in a numerically stable way
}

gp_predict_parameters <- function(gp, X) {
    # estimate parameters muhat and sigmahat of -C|X to be used when estimating P(C >= fhat_a(c) | X=x)=Phi((-fhat_a(x) - muhat)/sigmahat)
    # where muhat and sigmahat params of the fitted GP model for -C|X (NOT C|X)
    pred <- gp$predict(as.matrix(X), se.fit = TRUE)
    mu <- as.numeric(pred$mean)
    sd <- as.numeric(pred$se)
    list(mean = mu, sd = sd)
}

gp_prob <- function(cutoff, mu, sigma, log.p = FALSE) {
    # estimate P(C >= cutoff | X) with a GP
    # recall that P(C >= cutoff | X) = P(-C <= -cutoff | X) = Phi((-cutoff - mu) / sigma))
    pnorm((-cutoff - mu) / sigma, log.p = log.p)
}

make_aug_grid <- function(knots, interior = 3, uniform_n = 1000,
                          side_fraction = 1e-6) {
    widths <- diff(knots)

    mids <- unlist(lapply(seq_len(interior), function(k) {
        knots[-length(knots)] + widths * k / (interior + 1)
    })) # make 3 interior knots between each pair of knots (if interior=3)

    sides <- c(
        knots[-length(knots)] + widths * side_fraction,
        knots[-1] - widths * side_fraction
    ) # add a two knots close to each breakpoint (one slightly below and one slightly above)

    uniform <- seq(0, 1, length.out = uniform_n)

    sort(unique(c(knots, sides, mids, uniform)))
}

largest_a_by_running_sup <- function(grid, est_mis_rates, alpha = 0.1) {
    # select largest a such that the running supremum of values is below alpha (is later used on knot_grid and aug_grid)
    feasible <- cummax(est_mis_rates) <= alpha
    if (!any(feasible, na.rm = TRUE)) {
        return(0)
    }
    max(grid[which(feasible)])
}

make_adaptive_knot_grid <- function(atilde, abar, C, observed, qC = NULL,
                                    lower = 0, upper = 1) {
    # get knots for adaptive-T and adaptive-CT methods from the fitted conditional CDF
    if (!is.null(qC)) {
        atilde[C >= qC] <- 1 # for adaptive-CT, we have F_{T|X}(C|X)=atilde if C<qC and atilde=1 else
        abar[observed >= qC] <- 1
    }
    a <- c(lower, atilde, abar, upper)
    sort(unique(a[is.finite(a) & a >= lower & a <= upper]))
}

adaptive_weighted_miscoverage <- function(cutoff, calib, retention_prob) {
    # estimated miscoverage rate using weights for retained calibration observations only
    retained <- calib$C >= cutoff
    if (anyNA(retained)) {
        return(NA_real_)
    }
    if (!any(retained)) {
        return(1)
    }
    prob <- retention_prob(cutoff[retained], retained)
    if (any(!is.finite(prob) | prob <= 0)) {
        return(NA_real_)
    }
    weight <- 1 / prob
    if (any(!is.finite(weight))) {
        return(NA_real_)
    }
    miscovered <- calib$censored_T[retained] < cutoff[retained] # the retained obs for which censored_T < cutoff
    sum(weight[miscovered]) / sum(weight)
}

fit_censoring_gp <- function(X, C, ...) {
    GauPro::gpkm(
        X = as.matrix(X),
        Z = -C,
        kernel = GauPro::Gaussian$new(D = ncol(X)),
        ...
    )
}

baseline_cum_hazard_cox <- function(mdl) {
    # extract and store the estimated baseline cumulative hazard and corresponding event times for a fitted Cox model
    if (inherits(mdl, "survreg")) {
        return(NULL)
    }
    bh <- survival::basehaz(mdl, centered = FALSE)
    keep <- is.finite(bh$hazard) & bh$hazard > 0 & !duplicated(bh$hazard)
    list(time = bh$time[keep], hazard = bh$hazard[keep])
}

fit_survival_time_model <- function(formula, data, fitting_survival_model) {
    fitting_survival_model <- match.arg(fitting_survival_model, c("cox", "weibull", "lognormal"))
    if (fitting_survival_model == "cox") {
        survival::coxph(formula, data = data)
    } else {
        survival::survreg(formula, data = data, dist = fitting_survival_model)
    }
}

survival_time_predictor <- function(mdl, x) {
    x <- as.data.frame(x)
    if (inherits(mdl, "survreg")) {
        # calculate the linear predictor etahat(x) for Weibull and lognormal
        return(as.numeric(predict(mdl, newdata = x, type = "lp")))
    }
    # calculate exp(x^T thetahat) for Cox
    exp(as.numeric(predict(mdl, newdata = x, type = "lp", reference = "zero")))
}

survival_time_quantile <- function(mdl, x, a, H0hat = NULL, predictor = NULL) {
    # calculates the estimated conditional a-quantile of T|X for either a fitted Weibull, lognormal or Cox model
    if (is.null(predictor)) predictor <- survival_time_predictor(mdl, x)
    n <- length(predictor)
    if (a == 1) {
        return(rep(Inf, n))
    }
    if (a == 0) {
        return(rep(0, n))
    }
    if (inherits(mdl, "survreg")) {
        if (mdl$dist == "lognormal") {
            return(qlnorm(a, meanlog = predictor, sdlog = mdl$scale))
        }
        if (mdl$dist == "weibull") {
            return(weibull_lpb(a, predictor, mdl$scale))
        }
        stop("Unsupported survreg distribution")
    }
    if (is.null(H0hat)) H0hat <- baseline_cum_hazard_cox(mdl)

    if (!length(H0hat$time)) {
        return(rep(Inf, n))
    }
    # calculate the estimated conditional a-quantile of T based on the fitted Cox PH model:
    # widehat q_a(x)= inf{ t >= 0: \widehat H_0(t) >= -log(1-a)/exp(x^T \widehat{theta}) }
    threshold <- -log1p(-a) / predictor # log1p(-a) = log(1 - a) but in a numerically stable way for a close to 0
    j <- findInterval(threshold, H0hat$hazard, left.open = TRUE) + 1 # find the smallest valid t
    out <- rep(Inf, n)
    ok <- is.finite(j) & j <= length(H0hat$time)
    out[ok] <- H0hat$time[j[ok]] # extract the corresponding time values
    out # quantiles for all obs
}

survival_time_survival <- function(mdl, x, t, H0hat = NULL, predictor = NULL) {
    # calculate the estimated survival function for T|X for either a fitted Weibull, lognormal or Cox model
    if (is.null(predictor)) predictor <- survival_time_predictor(mdl, x)
    n <- length(predictor)
    if (length(t) == 1) t <- rep(t, n)
    if (inherits(mdl, "survreg")) {
        if (mdl$dist == "lognormal") {
            return(plnorm(t, meanlog = predictor, sdlog = mdl$scale, lower.tail = FALSE))
        }
        if (mdl$dist == "weibull") {
            # S(t|x) = exp(- (t / exp(eta))^(1/scale)) for Weibull
            z <- (log(pmax(t, 0)) - predictor) / mdl$scale
            return(exp(-exp(z))) # more stable than 1 - weibull_cdf(t, predictor, mdl$scale), even though it is the same
        }
        stop("Unsupported survreg distribution")
    }
    # for Cox
    if (is.null(H0hat)) H0hat <- baseline_cum_hazard_cox(mdl)
    if (!length(H0hat$time)) {
        return(rep(1, n))
    }
    idx <- findInterval(t, H0hat$time)
    H0 <- numeric(n)
    valid <- idx > 0
    H0[valid] <- H0hat$hazard[idx[valid]]
    exp(-H0 * predictor)
}

survival_time_cdf <- function(mdl, x, t, H0hat = NULL, predictor = NULL) {
    # calculate the estimated conditional CDF of T|X for either a fitted Weibull, lognormal or Cox model
    if (is.null(predictor)) predictor <- survival_time_predictor(mdl, x)
    if (inherits(mdl, "survreg")) {
        if (mdl$dist == "lognormal") {
            return(plnorm(t, meanlog = predictor, sdlog = mdl$scale))
        }
        if (mdl$dist == "weibull") {
            return(weibull_cdf(t, predictor, mdl$scale))
        }
        stop("Unsupported survreg distribution")
    }
    1 - survival_time_survival(mdl, x, t, H0hat = H0hat, predictor = predictor)
}
