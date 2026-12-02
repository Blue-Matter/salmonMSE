
#' @name CMfigures
#' @title Figures for conditioning model results
#'
#' @description Functions used by the markdown report to generate summary figures from the age-structured conditoning model
#' @param stanfit Output from [sample_CM()]
#' @param vars Character vector for variable names (see `names(stanfit@sim$samples[[1]])`). Regex and partial matching supported because it is passed to the `pattern` argument of [`grepl()`]
#' @param inc_warmup Logical, whether to include warmup MCMC samples
#' @returns
#' - `CM_trace()` returns a ggplot showing the MCMC trace plot (aka wormplot)
#' @importFrom dplyr bind_rows bind_cols mutate
#' @seealso [CM_MSY()]
#' @export
CM_trace <- function(stanfit, vars, inc_warmup = FALSE) {
  if (missing(vars)) vars <- names(stanfit@sim$samples[[1]])

  val <- lapply(1:stanfit@sim$chains, function(i) {
    x <- stanfit@sim$samples[[i]]
    vars_regex <- paste0(vars, collapse = "|")

    x_pars <- x[grepl(vars_regex, names(x))]

    if (length(x_pars)) {

      if (inc_warmup) {
        warmup <- 1
      } else {
        warmup <- stanfit@stan_args[[i]]$warmup
      }
      thin <- stanfit@stan_args[[i]]$thin
      iter <- stanfit@stan_args[[i]]$iter

      it <- seq(1, iter, by = thin)

      x[grepl(vars_regex, names(x))] %>%
        bind_cols() %>%
        as.data.frame() %>%
        mutate(Chain = i, Iteration = it) %>%
        filter(.data$Iteration > warmup) %>%
        reshape2::melt(id.vars = c("Chain", "Iteration"))
    } else {
      data.frame()
    }

  }) %>%
    bind_rows()

  if (nrow(val)) {
    g <- ggplot(val, aes(.data$Iteration, .data$value, colour = factor(.data$Chain))) +
      geom_line() +
      facet_wrap(vars(variable), scales = "free_y") +
      labs(colour = "Chain")
    g
  }
}


#' @rdname CMfigures
#' @returns
#' - `CM_pairs()` returns output from [graphics::pairs()], a matrix of scatterplots of MCMC posterior samples
#' @importFrom stats cor
#' @importFrom graphics pairs rect strwidth text box
#' @export
CM_pairs <- function(stanfit, vars = c("log_so", "log_cr"), inc_warmup = FALSE) {
  panel.hist <- function(x, ...) {
    usr <- par("usr"); on.exit(par(usr = usr))
    par(usr = c(usr[1:2], 0, 1.5) )
    h <- hist(x, plot = FALSE)
    breaks <- h$breaks; nB <- length(breaks)
    y <- h$counts; y <- y/max(y)
    rect(breaks[-nB], 0, breaks[-1], y, col = "cyan", ...)
  }

  panel.cor <- function(x, y, digits = 2, prefix = "", ...) {
    usr <- par("usr"); on.exit(par(usr = usr))
    par(usr = c(0, 1, 0, 1))
    r <- abs(cor(x, y))
    txt <- format(c(r, 0.123456789), digits = digits)[1]
    txt <- paste0(prefix, txt)
    text(0.5, 0.5, txt, cex = 1.3)
  }

  val <- lapply(1:stanfit@sim$chains, function(i) {
    x <- stanfit@sim$samples[[i]]
    vars_regex <- paste0(vars, collapse = "|")

    x_pars <- x[grepl(vars_regex, names(x))] %>%
      bind_cols()

    if (nrow(x_pars)) {

      if (inc_warmup) {
        warmup <- 1
      } else {
        warmup <- stanfit@stan_args[[i]]$warmup
      }
      thin <- stanfit@stan_args[[i]]$thin
      iter <- stanfit@stan_args[[i]]$iter

      it <- data.frame(iter = seq(1, iter, by = thin))
      it$n <- 1:nrow(it)

      x_pars[it$n[it$iter > warmup], ]
    } else {
      data.frame()
    }

  }) %>%
    bind_rows()

  if (nrow(val)) {
    if (ncol(val) > 1) {
      pairs(x = val, pch = 19, cex = 0.2, diag.panel = panel.hist, upper.panel = panel.cor,
            gap = 0)
    } else {
      hist(val[[1]], col = "cyan", main = NULL, xlab = names(val)[1])
      box()
    }
  }

}


#' @rdname CMfigures
#' @param report List, output of state variables from individual MCMC samples, obtained with [get_report()]
#' @param d List of data variables, obtained with [get_CMdata()]
#' @param year Vector of years
#' @returns
#' - `CM_fit_esc()` returns base graphics with fit to total escapement time series
#' @export
#' @importFrom graphics points polygon
CM_fit_esc <- function(report, d, year) {
  obs <- d$obsescape

  if (missing(year)) year <- 1:length(obs)

  esc <- exp(sapply(report, getElement, "logpredesc")) %>%
    apply(1, quantile, probs = c(0.025, 0.5, 0.975))

  plot(NULL, NULL, type = "n", pch = 16, xlim = range(year), ylim = c(0, 1.1) * range(esc, obs, na.rm = TRUE), xlab = "Return Year", ylab = "Escapement")
  polygon(c(rev(year), year), c(rev(esc[1, ]), esc[3, ]), col = alpha("grey", 0.5), border = NA)
  lines(year, esc[2, ], lwd = 1.5)

  points(year, obs, pch = 16)
  lines(year, obs, lty = 3)

  invisible()
}

#' @rdname CMfigures
#' @returns
#' - `CM_fit_pHOS()` returns base graphics with fit to pHOS (census) observations
#' @export
CM_fit_pHOS <- function(report, d, year) {
  obs <- d$obs_pHOS

  if (!is.null(obs) && sum(obs, na.rm = TRUE)) {

    if (missing(year)) year <- 1:length(obs)
    year <- year - 1 # Brood year

    pred <- sapply(report, getElement, "pHOScensus_brood") %>%
      apply(1, quantile, probs = c(0.025, 0.5, 0.975), na.rm = TRUE)

    plot(NULL, NULL, type = "n", pch = 16, xlim = range(year), ylim = c(0, 1.1) * range(pred, obs, na.rm = TRUE), xlab = "Brood Year", ylab = "pHOS census")
    polygon(c(rev(year), year), c(rev(pred[1, ]), pred[3, ]), col = alpha("grey", 0.5), border = NA)
    lines(year, pred[2, ], lwd = 1.5)

    points(year, obs, pch = 16)
    lines(year, obs, lty = 3)
  }

  invisible()
}

CM_data <- function(obs, year, ylab, xlab = "Year", ylim) {

  if (!is.null(obs) && sum(obs)) {
    if (missing(year)) year <- 1:length(obs)
    if (missing(ylim)) ylim <- c(0, 1.1) * range(obs, na.rm = TRUE)

    plot(year, obs, type = "o", pch = 16, xlim = range(year),
         ylim = ylim, xlab = xlab, ylab = ylab)
  }

  invisible()
}

CM_CWTrel <- function(obs, year1, rs_names) {
  if (missing(rs_names)) rs_names <- seq(1, ncol(obs))

  dat <- obs %>%
    structure(dimnames = list(RelYear = 1:nrow(obs) + year1 - 1, `Release Strategy` = rs_names)) %>%
    reshape2::melt() %>%
    mutate(`Release Strategy` = factor(`Release Strategy`, rs_names), `Brood Year` = .data$RelYear - 1)

  g <- ggplot(dat, aes(.data$`Brood Year`, .data$value, colour = .data$`Release Strategy`)) +
    geom_point() +
    geom_line() +
    labs(x = "Brood Year", y = "CWT release") +
    theme(legend.position = "bottom") +
    expand_limits(y = 0)

  if (length(unique(dat$`Release Strategy`)) == 1) {
    g <- g +
      guides(colour = "none") +
      scale_colour_manual(values = "black")
  }

  g
}


#' @rdname CMfigures
#' @param year1 Numeric, first year of model
#' @param rs_names Character vector of hatchery release strategies
#' @returns
#' - `CM_fit_CWTesc()` returns ggplot of fit to CWT escapement at age
#' @export
CM_fit_CWTesc <- function(report, d, year1 = 1, rs_names) {

  if (missing(rs_names)) rs_names <- seq(1, d$n_r)

  ebrood <- sapply(report, getElement, "ebrood", simplify = "array") %>%
    apply(1:3, quantile, probs = c(0.025, 0.5, 0.975)) %>%
    reshape2::melt() %>%
    mutate(RelYear = Var2 + year1 - 1, BroodYear = .data$RelYear - 1) %>%
    mutate(Age = paste("Age", Var3)) %>%
    mutate(`Release Strategy` = factor(rs_names[Var4], rs_names)) %>%
    reshape2::dcast(Age + BroodYear + `Release Strategy` ~ Var1, value.var = "value")

  dat <- d$cwtesc

  nyears <- dim(dat)[1]
  nage <- dim(dat)[2]
  n_r <- dim(dat)[3]

  cwtesc <- dat %>%
    structure(dimnames = list(RelYear = year1 + seq(1, nyears) - 1, Age = seq(1, nage), `Release Strategy` = rs_names)) %>%
    reshape2::melt() %>%
    mutate(Age = paste("Age", Age),
           BroodYear = .data$RelYear - 1,
           `Release Strategy` = factor(`Release Strategy`, rs_names)) %>%
    dplyr::filter(value > 0)

  g <- ggplot(ebrood, aes(.data$BroodYear, colour = .data$`Release Strategy`, fill = .data$`Release Strategy`)) +
    geom_ribbon(aes(ymin = .data$`2.5%`, ymax = .data$`97.5%`), colour = NA, alpha = ifelse(n_r > 1, 0.25, 0.5)) +
    geom_line(aes(y = .data$`50%`), linewidth = 0.75) +
    facet_wrap(vars(Age), scales = "free_y") +
    geom_point(data = cwtesc, aes(y = .data$value)) +
    geom_line(data = cwtesc, aes(y = .data$value), linetype = 3) +
    labs(x = "Brood Year", y = "CWT Escapement") +
    theme(legend.position = "bottom")

  if (n_r == 1) {
    g <- g +
      guides(colour = "none", fill = "none") +
      scale_colour_manual(values = "black") +
      scale_fill_manual(values = "grey")
  }

  g
}

#' @rdname CMfigures
#' @param PT Logical, whether to plot preterminal catch, otherwise (plot terminal catch)
#' @returns
#' - `CM_fit_CWTcatch()` returns ggplot of fit to CWT catch at age
#' @export
CM_fit_CWTcatch <- function(report, d, PT = TRUE, year1 = 1, rs_names) {
  dat <- d[[ifelse(PT, "cwtcatPT", "cwtcatT")]]

  if (sum(dat)) {

    nyears <- dim(dat)[1]
    nage <- dim(dat)[2]
    n_r <- dim(dat)[3]

    if (missing(rs_names)) rs_names <- seq(1, n_r)

    cwtcat <- dat %>%
      structure(dimnames = list(RelYear = year1 + seq(1, nyears) - 1, Age = seq(1, nage), `Release Strategy` = rs_names)) %>%
      reshape2::melt() %>%
      mutate(Age = paste("Age", Age),
             BroodYear = .data$RelYear - 1,
             `Release Strategy` = factor(`Release Strategy`, rs_names)) %>%
      dplyr::filter(value > 0)

    cbrood <- sapply(report, getElement, ifelse(PT, "cbroodPT", "cbroodT"), simplify = "array") %>%
      apply(1:3, quantile, probs = c(0.025, 0.5, 0.975)) %>%
      reshape2::melt() %>%
      mutate(RelYear = Var2 + year1 - 1, BroodYear = .data$RelYear - 1) %>%
      mutate(Age = paste("Age", Var3)) %>%
      mutate(`Release Strategy` = factor(rs_names[Var4], rs_names)) %>%
      reshape2::dcast(Age + BroodYear + `Release Strategy` ~ Var1, value.var = "value")

    g <- ggplot(cbrood, aes(.data$BroodYear, colour = .data$`Release Strategy`, fill = .data$`Release Strategy`)) +
      geom_ribbon(aes(ymin = .data$`2.5%`, ymax = .data$`97.5%`), colour = NA, alpha = ifelse(n_r > 1, 0.25, 0.5)) +
      geom_line(aes(y = .data$`50%`), linewidth = 0.75) +
      facet_wrap(vars(Age), scales = "free_y") +
      geom_point(data = cwtcat, aes(y = .data$value)) +
      geom_line(data = cwtcat, aes(y = .data$value), linetype = 3) +
      labs(x = "Brood Year", y = ifelse(PT, "CWT preterminal catch", "CWT terminal catch")) +
      theme(legend.position = "bottom")

    if (n_r == 1) {
      g <- g +
        guides(colour = "none", fill = "none") +
        scale_colour_manual(values = "black") +
        scale_fill_manual(values = "grey")
    }

    g
  }
}

#' @rdname CMfigures
#' @param r Integer, the release strategy for the figure (only if `annual = FALSE`)
#' @param brood Logical, whether to show results by brood year or return year (FALSE)
#' @param annual Logical, whether to show panel figure by individual year (TRUE) or a single time series figure
#' @returns
#' - `CM_maturity()` returns ggplot of estimated maturity at age
#' @export
#' @importFrom dplyr rename
CM_maturity <- function(report, d, year1 = 1, r = 1, brood = TRUE, annual = FALSE, rs_names) {
  n_r <- d$n_r
  if (missing(rs_names)) rs_names <- seq(1, n_r)

  if (annual) {

    if (brood) {
      matt <- sapply(report, function(i) {
        sapply(1:n_r, function(rr) CY2BY(i[["matt"]][, , rr]), simplify = 'array') # This is actually release year
      }, simplify = 'array')
    } else {
      matt <- sapply(report, getElement, "matt", simplify = 'array')
    }
    matt_q <- apply(matt, 1:3, quantile, probs = c(0.025, 0.5, 0.975), na.rm = TRUE) %>%
      reshape2::melt() %>%
      mutate(Year = Var2 + year1 - 1) %>%
      rename(Age = Var3) %>%
      mutate(`Release Strategy` = factor(rs_names[Var4], rs_names)) %>%
      reshape2::dcast(Age + Var2 + Year + `Release Strategy` ~ Var1) %>%
      filter(!is.na(`50%`))

    if (brood) {
      matt_q$Year <- matt_q$Year - 1 # Release year offset by 1
    }

    g <- matt_q %>%
      ggplot(aes(Age, .data$`50%`, colour = .data$`Release Strategy`, fill = .data$`Release Strategy`)) +
      geom_line() +
      geom_point() +
      geom_ribbon(aes(ymin = `2.5%`, ymax = `97.5%`), colour = NA, alpha = ifelse(n_r > 1, 0.25, 0.5)) +
      facet_wrap(vars(Year)) +
      theme(
        panel.spacing = unit(0, "in"),
        legend.position = "bottom",
        strip.background = element_blank()
      ) +
      labs(x = "Age", y = "Proportion mature", colour = "Release strategy", fill = "Release strategy",
           title = ifelse(brood, "Brood Year", "Return Year"))

    if (n_r == 1) {
      g <- g +
        guides(colour = "none", fill = "none") +
        scale_colour_manual(values = "black") +
        scale_fill_manual(values = "grey")
    }
  } else {

    bmatt <- data.frame(Age = 1:d$Nages, value = d$bmatt) %>%
      dplyr::filter(Age > 1)

    if (brood) {
      matt <- sapply(report, function(i) CY2BY(i[["matt"]][, , r]), simplify = 'array')
    } else {
      matt <- sapply(report, function(i) i[["matt"]][, , r], simplify = 'array')
    }
    matt_q <- apply(matt, 1:2, quantile, probs = c(0.025, 0.5, 0.975), na.rm = TRUE) %>%
      reshape2::melt() %>%
      mutate(Year = Var2 + year1 - 1) %>%
      rename(Age = Var3) %>%
      reshape2::dcast(Age + Var2 + Year ~ Var1) %>%
      filter(!is.na(`50%`))

    if (brood) {
      matt_q$Year <- matt_q$Year - 1 # Release year offset by 1
    }

    g <- matt_q %>%
      dplyr::filter(Age > 1) %>%
      ggplot(aes(Year, .data$`50%`, fill = factor(.data$Age), colour = factor(.data$Age))) +
      geom_line() +
      geom_ribbon(aes(ymin = `2.5%`, ymax = `97.5%`), alpha = 0.2) +
      geom_hline(data = bmatt, linetype = 2, aes(yintercept = .data$value, colour = factor(.data$Age))) +
      labs(x = ifelse(brood, "Brood Year", "Return Year"), y = "Proportion mature", colour = "Age", fill = "Age")

    if (n_r > 1) {
      g <- g +
        ggtitle(paste("Release strategy:", rs_names[r]))

    }
  }

  g
}


#' @rdname CMfigures
#' @param type Character, indicates type of variable to plot
#' @returns
#' - `CM_vul()` returns ggplot of estimated fishery vulnerability at age
#' @export
#' @importFrom dplyr rename
CM_vul <- function(report, type = c("vulPT", "vulT")) {
  type <- match.arg(type)
  vul <- sapply(report, getElement, type) # age x sim

  if (sum(vul)) {
    vul_q <- apply(vul, 1, quantile, probs = c(0.025, 0.5, 0.975)) %>%
      reshape2::melt() %>%
      rename(Age = Var2) %>%
      reshape2::dcast(list("Age", "Var1"), value.var = "value")

    g <- vul_q %>%
      ggplot(aes(.data$Age, .data$`50%`)) +
      geom_line() +
      geom_ribbon(aes(ymin = .data$`2.5%`, ymax = .data$`97.5%`), alpha = 0.2) +
      labs(x = "Age", y = ifelse(type == "vulPT", "Preterminal vulnerability", "Terminal vulnerability"))
    g
  }
}

#' @rdname CMfigures
#' @returns
#' - `CM_SRR()` returns ggplot of estimated stock-recruit relationship (density-dependent juvenile production from egg production) with average
#' relationship and realized annual values. Years correspond to return years of egg production (predicts juvenile production of the following calendar year).
#' @export
CM_SRR <- function(report, year1 = 1) {
  egg <- sapply(report, getElement, "egg") %>% apply(1, median)
  smolt <- sapply(report, function(x) x$N[-1, 1, 1]) %>% apply(1, median)
  epred <- seq(0, 1.1 * max(egg), length.out = 50)

  alpha <- sapply(report, getElement, "alpha") %>% quantile(c(0.025, 0.5, 0.975))
  beta <- sapply(report, getElement, "beta") %>% quantile(c(0.025, 0.5, 0.975))
  spred <- sapply(1:length(alpha), function(i) alpha[i] * epred * exp(-beta[i] * epred))

  year <- year1 + seq(1, length(egg)) - 1

  df <- data.frame(
    year = year,
    egg = egg,
    smolt = smolt
  )

  df_SRR <- data.frame(
    egg = epred,
    smolt = spred[, 2],
    lwr = spred[, 1],
    upr = spred[, 3]
  )

  g <- ggplot(df, aes(.data$egg, .data$smolt)) +
    geom_point(shape = 1) +
    geom_line(data = df_SRR) +
    #geom_ribbon(data = df_SRR, aes(ymin = .data$lwr, ymax = .data$upr), fill = "grey", alpha = 0.5) +
    labs(x = "Egg production", y = "Smolt production") +
    expand_limits(x = 0, y = 0)

  if (requireNamespace("ggrepel", quietly = TRUE)) {
    g <- g + ggrepel::geom_text_repel(aes(label = .data$year))
  }
  g
}

#' Reference points for conditioning model
#'
#' Internal functions that calculate productivity (`.CM_prod()`) and reference points (`.CM_MSY()`)
#' from the conditioning model.
#' These functions can be used to calculate values for a subset of years (productivity can vary
#' in time with natural mortality and maturity), or from average biological parameters in a subset of years.
#'
#' @inheritParams CMfigures
#' @returns
#' Matrix, dimension `[length(index), length(report)]`. If `mean_bio = TRUE`, matrix has 1 row.
#' @keywords internal
.CM_prod <- function(report, d, index = NULL, mean_bio = FALSE) {
  if (is.null(index)) index <- seq(1, d$Ldyr)

  alpha <- sapply(report, getElement, "alpha") # sim
  if (mean_bio) {
    epro <- sapply(1:length(report), function(x) {
      mo <- apply(report[[x]]$mo[index, , drop = FALSE], 2, mean)
      matt <- apply(report[[x]]$matt[index, , d$r_matt, drop = FALSE], 2, mean)
      lo <- calc_survival(mo, matt) # smolt survival at replacement
      epro <- sum(lo * d$ssum * d$fec * matt)
      return(epro)
    })
    output <- matrix(alpha * epro, nrow = 1)
  } else {
    # egg per smolt in year y: simulation x year
    epro <- sapply(index, function(y) {
      sapply(1:length(report), function(x) {
        mo <- report[[x]]$mo[y, ]
        matt <- report[[x]]$matt[y, , d$r_matt]
        lo <- calc_survival(mo, matt) # smolt survival at replacement
        epro <- sum(lo * d$ssum * d$fec * matt)
        return(epro)
      })
    })
    output <- t(alpha * epro) # productivity: y, simulation
  }

  return(output)
}

#' @rdname CMfigures
#' @param index Integer vector to subset years with which to calculate reference points. Can be used
#' to reduce computation or average biological parameters from a subset of years, see `mean_bio` argument.
#' If `NULL`, uses all years of model.
#' @param mean_bio Logical, whether to average the natural mortality and maturity parameters across
#' years indicated in `index`
#' @returns
#' - `CM_prod()` returns ggplot of productivity (adults/spawner), calculated from density-dependent egg-smolt Ricker parameters,
#' juvenile natural mortality, fecundity, and maturity. Even if egg-smolt survival function is constant, the realized productivity can
#' vary with annual changes in natural mortality or maturity. [.CM_prod()] is the internal function that calculates productivity,
#' with additional options for averaging time-varying biology.
#' @export
CM_prod <- function(report, d, year1 = 1, index = NULL, mean_bio = FALSE) {

  prod <- .CM_prod(report, d, index, mean_bio)

  if (is.null(index)) index <- seq(1, d$Ldyr)

  if (mean_bio || length(index) == 1) {
    g <- data.frame(prod = prod[1, ]) %>%
      ggplot(aes(.data$prod)) +
      geom_histogram(fill = "grey80", colour = "black") +
      labs(x = "Productivity")
  } else {
    prod_q <- apply(prod, 1, quantile, probs = c(0.025, 0.5, 0.975), na.rm = TRUE) %>%
      reshape2::melt() %>%
      mutate(Year = index[Var2] + year1 - 1) %>%
      reshape2::dcast(list("Year", "Var1"))

    g <- prod_q %>%
      ggplot(aes(Year, .data$`50%`)) +
      geom_line() +
      geom_ribbon(aes(ymin = `2.5%`, ymax = `97.5%`), alpha = 0.2) +
      labs(x = "Calendar Year", y = "Productivity")
  }

  g
}

#' @name .CM_prod
#' @keywords internal
.CM_Srep <- function(report, d, index = NULL, mean_bio = FALSE, type = c("spawner", "egg")) {
  type <- match.arg(type)

  alpha <- sapply(report, getElement, "alpha") # sim
  beta <- sapply(report, getElement, "beta") # per egg

  alpha_s <- .CM_prod(report, d, index, mean_bio) # productivity: y, s
  epro <- t(alpha_s)/alpha # s, y

  if (is.null(index)) index <- seq(1, d$Ldyr)

  # spawner per smolt in year y
  if (mean_bio) {
    spro <- sapply(1:length(report), function(x) { # vector
      mo <- apply(report[[x]]$mo[index, , drop = FALSE], 2, mean)
      matt <- apply(report[[x]]$matt[index, , d$r_matt, drop = FALSE], 2:3, mean)
      lo <- calc_survival(mo, matt) # smolt survival at replacement
      spro <- sum(lo * d$ssum * matt)
      return(spro)
    })
  } else {
    spro <- sapply(index, function(y) { # matrix simulation x year
      sapply(1:length(report), function(x) {
        mo <- report[[x]]$mo[y, ]
        matt <- report[[x]]$matt[y, , d$r_matt]
        lo <- calc_survival(mo, matt) # smolt survival at replacement
        spro <- sum(lo * d$ssum * matt)
        return(spro)
      })
    })
  }

  beta_s <- beta * epro/spro # Ricker beta, per spawner
  Srep <- log(t(alpha_s))/beta_s

  if (type == "spawner") {
    output <- Srep
  } else {
    output <- Srep * epro / spro # Erep, egg production at replacement
  }
  if (!is.matrix(output)) output <- matrix(output, ncol = 1)

  return(t(output)) # year, simulation
}

#' @rdname CMfigures
#' @param na.rm Logical, whether to exclude replacement values (and other reference points) that are less than zero from median calculations and resulting figures
#' @returns
#' - `CM_Srep()` returns ggplot of spawners or egg production at replacement, calculated from density-dependent egg-smolt Ricker parameters,
#' juvenile natural mortality, fecundity, and maturity. Even if egg-smolt survival function is constant, the realized replacement can
#' vary with annual changes in natural mortality or maturity. [.CM_Srep()] is the internal function with options for averaging time-varying biology.
#' @export
CM_Srep <- function(report, d, year1 = 1,
                    index = NULL, mean_bio = FALSE, type = c("spawner", "egg"), na.rm = FALSE) {
  type <- match.arg(type)

  Srep <- .CM_Srep(report, d, index = index, mean_bio = mean_bio, type = type)
  if (na.rm) Srep[Srep <= 0] <- NA_real_

  if (is.null(index)) index <- seq(1, d$Ldyr)

  axis_lab <- ifelse(type == "spawner", expression(S[rep]), expression(E[rep]))

  if (mean_bio || length(index) == 1) {
    g <- data.frame(value = Srep[1, ]) %>%
      ggplot(aes(.data$value)) +
      geom_histogram(fill = "grey80", colour = "black") +
      labs(x = axis_lab)
  } else {
    Srep_q <- apply(Srep, 1, quantile, probs = c(0.025, 0.5, 0.975), na.rm = na.rm) %>%
      reshape2::melt() %>%
      mutate(Year = index[Var2] + year1 - 1) %>%
      reshape2::dcast(list("Year", "Var1"))
    g <- Srep_q %>%
      ggplot(aes(Year, .data$`50%`)) +
      geom_line() +
      geom_ribbon(aes(ymin = `2.5%`, ymax = `97.5%`), alpha = 0.2) +
      labs(x = "Calendar Year", y = axis_lab)
  }

  g
}

#' @name .CM_prod
#' @param simple Logical, whether to use Ricker lambert equations for MSY reference points (TRUE) or age-structured
#' optimization (FALSE)
#' @param type Character, the type of reference point to calculate
#' @param AEQ Logical, whether to use adult equivalents when calculating MSY for preterminal fisheries#' Only used if `simple = FALSE`. Should always be `TRUE`
#' @param maximize Character, whether the numerical optimization maximizes catch (MSY) or excess recruitment (MER). For testing only,
#' should not impact results. Only used if `simple = FALSE`
#' @param ncores Numeric, number of processors for parallel computation. Useful if calculating numerically for many MCMC samples
#' @importFrom parallel detectCores makeCluster stopCluster parSapplyLB
#' @seealso [CM_MSY()]
#' @keywords internal
.CM_MSY <- function(report, d, simple = TRUE, index = NULL, mean_bio = FALSE,
                    type = c("spawner", "egg", "u", "Sgen"), AEQ = TRUE,
                    maximize = c("MSY", "MER"), ncores = 1) {
  type <- match.arg(type)
  if (is.null(index)) index <- seq(1, d$Ldyr)

  alpha <- sapply(report, getElement, "alpha") # Vector by simulation, smolt per egg
  beta <- sapply(report, getElement, "beta") # Vector by simulation, per egg

  # productivity, adult/spawner
  # matrix by 1 row or length(index) rows and nsim columns
  alpha_s <- .CM_prod(report, d, index = index, mean_bio = mean_bio)
  epro <- t(alpha_s)/alpha # egg per smolt: s, y

  # spawner per smolt in year y
  if (mean_bio) {
    spro <- sapply(1:length(report), function(x) {
      mo <- apply(report[[x]]$mo[index, , drop = FALSE], 2, mean)
      matt <- apply(report[[x]]$matt[index, , d$r_matt, drop = FALSE], 2, mean)
      lo <- calc_survival(mo, matt) # smolt survival at replacement
      spro <- sum(lo * d$ssum * matt)
      return(spro)
    }) %>%
      matrix(ncol = 1)

  } else {
    spro <- sapply(index, function(y) {
      sapply(1:length(report), function(x) {
        mo <- report[[x]]$mo[y, ]
        matt <- report[[x]]$matt[y, , d$r_matt]
        lo <- calc_survival(mo, matt) # smolt survival at replacement
        spro <- sum(lo * d$ssum * matt)
        return(spro)
      })
    })
  }

  beta_s <- beta * epro/spro # Ricker beta, per spawner: sim x year

  if (simple) {
    output <- switch(
      type,
      "spawner" = calc_Smsy_Ricker(log(alpha_s), t(beta_s)),
      "u" = calc_Umsy_Ricker(log(alpha_s)),
      "Sgen" = calc_Sgen_Ricker(log(alpha_s), t(beta_s)),
      stop("Simple MSY reference point for egg production is not possible")
    )
    return(output)
  }

  if (mean_bio) {
    .mo <- sapply(report, getElement, "mo", simplify = "array")[index, , , drop = FALSE] # y, a, s
    mo <- apply(.mo, 2:3, mean) %>%
      array(dim = c(1, dim(.mo)[2:3]))

    .matt <- sapply(report, getElement, "matt", simplify = "array")[index, , , , drop = FALSE] # y, a, r, s
    matt <- apply(.matt, 2:4, mean) %>%
      array(dim = c(1, dim(.matt)[2:4]))
  } else {
    mo <- sapply(report, getElement, "mo", simplify = "array")[index, , , drop = FALSE] # y, a, s
    matt <- sapply(report, getElement, "matt", simplify = "array")[index, , , , drop = FALSE] # y, a, r, s
  }

  vulPT <- sapply(report, getElement, "vulPT")
  vulT <- sapply(report, getElement, "vulT")
  FPT <- sapply(report, getElement, "FPT")
  FT <- sapply(report, getElement, "FT")

  MSY_fn <- function(x, mo, matt, alpha_s, beta, beta_s, epro, spro, vulPT, vulT, FPT, FT, type,
                     maximize, AEQ) {

    if (sum(FT[, x])) {
      rel_F <- c(0, 1)
    } else if (sum(FPT[, x])) {
      rel_F <- c(1, 0)
    } else {
      stop("No fishing mortality in model was detected")
    }

    ny <- nrow(alpha_s)

    sapply(1:ny, function(y) {
      SRRpars <- data.frame(
        "kappa" = alpha_s[y, x], "Emax" = 1/beta[x], "Smax" = 1/beta_s[x, y],
        "phi" = epro[x, y], "tau" = spro[x, y], "SRrel" = "Ricker"
      )
      m <- mo[y, , x]
      mat <- matt[y, , 1, x]

      ref <- calc_MSY(
        Mjuv = m,
        fec = d$fec, p_female = d$ssum, rel_F = rel_F, vulPT = vulPT[, x], vulT = vulT[, x],
        p_mature = mat, s_enroute = 1, SRRpars = SRRpars, maximize = maximize, AEQ = AEQ
      )

      if (type == "Sgen") {
        SMSY <- ref["Spawners_MSY"]
        val <-  calc_Sgen(
          Mjuv = m,
          fec = d$fec, p_female = d$ssum, rel_F = rel_F, vulPT = vulPT[, x], vulT = vulT[, x],
          p_mature = mat, s_enroute = 1, SRRpars = SRRpars, SMSY = SMSY
        )
      } else {
        val <- switch(
          type,
          "spawner" = ref["Spawners_MSY"],
          "egg" = ref["Egg_MSY"],
          "u" = rel_F[1] * ref["UPT_EQ_MSY"] + rel_F[2] * ref["UT_MSY"] # Only works because it's either-or
        )
      }

      as.numeric(val)
    })
  }

  if (ncores > 1) {
    cl <- parallel::makeCluster(min(ncores, parallel::detectCores() - 2))
    on.exit(parallel::stopCluster(cl))

    output <- parallel::parSapplyLB(
      cl, X = 1:length(report), MSY_fn, mo, matt[, , 1, , drop = FALSE],
      alpha_s, beta, beta_s, epro, spro, vulPT, vulT, FPT, FT, type, maximize, AEQ
    )
  } else {
    output <- sapply(
      1:length(report), MSY_fn, mo, matt[, , 1, , drop = FALSE],
      alpha_s, beta, beta_s, epro, spro, vulPT, vulT, FPT, FT, type, maximize, AEQ
    )
  }

  if (!is.matrix(output)) output <- matrix(output, nrow = 1)

  return(output)
}

.CM_SMSY <- .CM_MSY

#' Plot reference points from conditioning model
#'
#' Plots time series of MSY reference points. Not used in automated reporting as they can be
#' computationally expensive and individual case studies may require specific assumptions.
#'
#' @inheritParams .CM_prod
#' @inheritParams CMfigures
#' @param na.rm Logical, whether to exclude negative values from the median in figures
#' @returns ggplot object
#' @seealso [CM_prod()] [CM_Srep()] [.CM_MSY()]
#' @export
CM_MSY <- function(report, d, year1 = 1, simple = FALSE,
                   index = NULL, mean_bio = FALSE, type = c("spawner", "egg", "u"),
                   maximize = c("MSY", "MER"), AEQ = TRUE, ncores = 1, na.rm = FALSE) {
  type <- match.arg(type)

  MSY <- .CM_MSY(report, d, type, simple = simple, index = index, mean_bio = mean_bio,
                 maximize = maximize, AEQ = AEQ, ncores = ncores)
  if (na.rm) MSY[MSY <= 0] <- NA_real_

  if (is.null(index)) index <- seq(1, d$Ldyr)

  axis_lab <- switch(
    type,
    "spawner" = expression(S[MSY]),
    "egg" = expression(E[MSY]),
    "u" = expression(U[MSY])
  )

  if (mean_bio || length(index) == 1) {
    g <- data.frame(MSY = MSY[1, ]) %>%
      ggplot(aes(.data$MSY)) +
      geom_histogram(fill = "grey80", colour = "black") +
      labs(x = axis_lab)
  } else {
    MSY_q <- apply(MSY, 1, quantile, probs = c(0.025, 0.5, 0.975), na.rm = na.rm) %>%
      reshape2::melt() %>%
      mutate(Year = index[Var2] + year1 - 1) %>%
      reshape2::dcast(list("Year", "Var1"))

    g <- MSY_q %>%
      ggplot(aes(Year, .data$`50%`)) +
      geom_line() +
      geom_ribbon(aes(ymin = `2.5%`, ymax = `97.5%`), alpha = 0.2) +
      labs(x = "Calendar Year", y = axis_lab)
  }

  g
}
CM_SMSY <- CM_MSY

.CM_Sgen <- function(report, d, simple = FALSE, index = NULL, mean_bio = FALSE, ncores = 1) {
  .CM_MSY(report, d, index = index, mean_bio = mean_bio, type = "Sgen", ncores = ncores)
}

#' @name CM_MSY
#' @export
CM_Sgen <- function(report, d, year1 = 1, simple = FALSE,
                    index = NULL, mean_bio = FALSE, ncores = 1, na.rm = FALSE) {
  Sgen <- .CM_Sgen(report, d, simple = simple, index = index, mean_bio = mean_bio, ncores = ncores)
  if (na.rm) Sgen[Sgen <= 0] <- NA_real_

  if (is.null(index)) index <- seq(1, d$Ldyr)

  if (mean_bio || length(index) == 1) {
    g <- data.frame(Sgen = Sgen[1, ]) %>%
      ggplot(aes(.data$Sgen)) +
      geom_histogram(fill = "grey80", colour = "black") +
      labs(x = expression(S[gen]))
  } else {
    Sgen_q <- apply(Sgen, 1, quantile, probs = c(0.025, 0.5, 0.975), na.rm = na.rm) %>%
      reshape2::melt() %>%
      mutate(Year = index[Var2] + year1 - 1) %>%
      reshape2::dcast(list("Year", "Var1"))

    g <- Sgen_q %>%
      ggplot(aes(Year, .data$`50%`)) +
      geom_line() +
      geom_ribbon(aes(ymin = `2.5%`, ymax = `97.5%`), alpha = 0.2) +
      labs(x = "Year", y = expression(S[gen]))
  }

  g
}


.CM_statevarage <- function(report, year1 = 1, ci = TRUE, var, ylab, xlab = "Year", scales = "free_y") {
  arr <- sapply(report, getElement, var, simplify = "array")

  if (sum(arr, na.rm = TRUE)) {
    if (length(dim(arr)) == 4) { # Include NO/HO dimension

      df <- arr %>%
        apply(1:3, quantile, probs = c(0.025, 0.5, 0.975), na.rm = TRUE) %>%
        reshape2::melt() %>%
        mutate(Year = Var2 + year1 - 1, Origin = ifelse(Var4 == 1, "Natural", "Hatchery")) %>%
        mutate(Age = paste("Age", Var3)) %>%
        reshape2::dcast(Year + Age + Origin ~ Var1, value.var = "value")

      g <- ggplot(df, aes(.data$Year, .data$`50%`, fill = .data$Origin, colour = .data$Origin)) +
        geom_line() +
        facet_wrap(vars(Age), scales = scales) +
        labs(x = xlab, y = ylab) +
        expand_limits(y = 0)

    } else {

      df <- arr %>%
        apply(1:2, quantile, probs = c(0.025, 0.5, 0.975), na.rm = TRUE) %>%
        reshape2::melt() %>%
        mutate(Year = Var2 + year1 - 1) %>%
        mutate(Age = paste("Age", Var3)) %>%
        reshape2::dcast(Year + Age ~ Var1, value.var = "value")

      g <- ggplot(df, aes(.data$Year, .data$`50%`)) +
        geom_line() +
        facet_wrap(vars(Age), scales = scales) +
        labs(x = xlab, y = ylab) +
        expand_limits(y = 0)
    }

    if (ci) g <- g + geom_ribbon(aes(ymin = .data$`2.5%`, ymax = .data$`97.5%`), alpha = 0.2)

    return(g)
  }
  invisible()
}

CM_ts_origin <- function(report, year1 = 1, ci = TRUE, var = "Spawners", ylab = var, xlab = "Year") {
  var <- match.arg(var)
  if (var == "Spawners") {
    arr <- sapply(report, getElement, "syear", simplify = "array") %>%
      apply(c(1, 3, 4), sum)
  }

  df <- arr %>%
    apply(1:2, quantile, probs = c(0.025, 0.5, 0.975), na.rm = TRUE) %>%
    reshape2::melt() %>%
    mutate(Year = Var2 + year1 - 1, Origin = ifelse(Var3 == 1, "Natural", "Hatchery")) %>%
    reshape2::dcast(Year + Origin ~ Var1, value.var = "value")

  g <- ggplot(df, aes(.data$Year, .data$`50%`, colour = .data$Origin, fill = .data$Origin)) +
    geom_line() +
    labs(x = xlab, y = ylab) +
    expand_limits(y = 0)

  if (ci) g <- g + geom_ribbon(aes(ymin = .data$`2.5%`, ymax = .data$`97.5%`), alpha = 0.2)
  g
}


#' @rdname CMfigures
#' @param ci Logical whether to show posterior intervals in addition to posterior median
#' @returns
#' - `CM_M()` returns ggplot of estimated natural mortality time series by age (marine stage)
#' @export
CM_M <- function(report, year1 = 1, ci = TRUE) {
  df <- sapply(report, getElement, "mo", simplify = "array") %>%
    apply(1:2, quantile, probs = c(0.025, 0.5, 0.975)) %>%
    reshape2::melt() %>%
    mutate(Year = Var2 + year1 - 1) %>%
    mutate(Age = paste("Age", Var3)) %>%
    reshape2::dcast(Year + Age ~ Var1, value.var = "value")

  g <- ggplot(df, aes(.data$Year, .data$`50%`)) +
    geom_line() +
    facet_wrap(vars(Age), scales = "free_y") +
    labs(x = "Calendar Year", y = "Natural mortality") +
    expand_limits(y = 0)

  if (ci) g <- g + geom_ribbon(aes(ymin = .data$`2.5%`, ymax = .data$`97.5%`), fill = alpha("grey", 0.5))
  g
}


#' @rdname CMfigures
#' @param surv Logical, whether to plot survival (values between 0 - 1) or instantaneous mortality rates
#' @returns
#' - `CM_Megg()` returns ggplot of egg-juvenile mortality time series
#' @export
CM_Megg <- function(report, year1 = 1, ci = TRUE, surv = FALSE) {
  megg <- sapply(report, getElement, 'megg')

  if (surv) megg <- exp(-megg)

  df <- megg %>%
    apply(1, quantile, probs = c(0.025, 0.5, 0.975)) %>%
    reshape2::melt() %>%
    mutate(Year = Var2 + year1 - 1) %>%
    reshape2::dcast(list("Year", "Var1"), value.var = "value")

  g <- ggplot(df, aes(.data$Year, .data$`50%`)) +
    geom_line() +
    labs(x = "Brood Year", y = ifelse(surv, "Egg-smolt survival", "Egg-smolt mortality")) +
    expand_limits(y = 0)

  if (ci) g <- g + geom_ribbon(aes(ymin = .data$`2.5%`, ymax = .data$`97.5%`), fill = alpha("grey", 0.5))
  g
}


#' @rdname CMfigures
#' @returns
#' - `CM_Njuv()` returns ggplot of juvenile abundance
#' @export
CM_Njuv <- function(report, year1 = 1, ci = TRUE) {
  .CM_statevarage(report, year1, ci, "N", "Juvenile abundance", xlab = "Calendar Year") +
    theme(legend.position = "bottom")
}

#' @rdname CMfigures
#' @returns
#' - `CM_recr()` returns ggplot of recruitment (mature return)
#' @export
CM_recr <- function(report, year1 = 1, ci = TRUE) {
  .CM_statevarage(report, year1, ci, "recr", "Recruitment", xlab = "Return Year") +
    theme(legend.position = "bottom")
}

#' @rdname CMfigures
#' @returns
#' - `CM_esc()` returns ggplot of escapement (after terminal harvest)
#' @export
CM_esc <- function(report, year1 = 1, ci = TRUE) {
  .CM_statevarage(report, year1, ci, "escyear", "Escapement", xlab = "Return Year") +
    theme(legend.position = "bottom")
}

#' @rdname CMfigures
#' @returns
#' - `CM_F()` returns ggplot of instantaneous fishing effort (equal to fishing mortality if there is no survival from releases)
#' @export
CM_F <- function(report, PT = TRUE, year1 = 1, ci = TRUE) {
  .CM_ts(
    report, year1, ci,
    var = ifelse(PT, "FPT", "FT"),
    ylab = ifelse(PT, "Preterminal fishing effort", "Terminal fishing effort"),
    xlab = "Calendar Year"
  )
}

#' @rdname CMfigures
#' @returns
#' - `CM_catch()` returns ggplot of fishery catch
#' @export
CM_catch <- function(report, PT = TRUE, year1 = 1, ci = TRUE) {
  total <- .CM_catch(report, PT, type = "Total") # year x simulation
  kept <- .CM_catch(report, PT, type = "Kept catch") # year x simulation
  if (any(total - kept > 0)) {

    df_kept <- apply(kept, 1, quantile, probs = c(0.025, 0.5, 0.975), na.rm = TRUE) %>%
      reshape2::melt() %>%
      mutate(Year = Var2 + year1 - 1) %>%
      reshape2::dcast(list("Year", "Var1"), value.var = "value") %>%
      mutate(Type = "Kept catch")

    rel <- .CM_catch(report, PT, type = "Kept catch") # year x simulation
    df_rel <- apply(rel, 1, quantile, probs = c(0.025, 0.5, 0.975), na.rm = TRUE) %>%
      reshape2::melt() %>%
      mutate(Year = Var2 + year1 - 1) %>%
      reshape2::dcast(list("Year", "Var1"), value.var = "value") %>%
      mutate(Type = "Dead releases")

    g <- rbind(df_kept, df_rel) %>%
      ggplot(aes(.data$Year, .data$`50%`, colour = .data$Type, fill = .data$Type)) +
      geom_line() +
      labs(x = "Calendar Year", y = "Catch", colour = NULL, fill = NULL) +
      expand_limits(y = 0)
    if (ci) g <- g + geom_ribbon(aes(ymin = .data$`2.5%`, ymax = .data$`97.5%`), alpha = 0.5)

  } else {

    df <- apply(kept, 1, quantile, probs = c(0.025, 0.5, 0.975), na.rm = TRUE) %>%
      reshape2::melt() %>%
      mutate(Year = Var2 + year1 - 1) %>%
      reshape2::dcast(list("Year", "Var1"), value.var = "value")

    g <- ggplot(df, aes(.data$Year, .data$`50%`)) +
      geom_line() +
      labs(x = "Calendar Year", y = "Catch") +
      expand_limits(y = 0)
    if (ci) g <- g + geom_ribbon(aes(ymin = .data$`2.5%`, ymax = .data$`97.5%`), fill = alpha("grey", 0.5))
  }

  g

}

.CM_catch <- function(report, PT = TRUE, year1 = 1, type = c("Total", "Kept catch", "Dead release")) {

  type <- match.arg(type)
  var <- switch(
    type,
    "Total" = "cyear",
    "Kept catch" = "kyear",
    "Dead release" = "dyear"
  )
  var <- paste0(var, ifelse(PT, "PT", "T"))
  sapply(report, function(i) apply(i[[var]], 1, sum))
}

.CM_ts <- function(report, year1 = 1, ci = TRUE, var, ylab, xlab = "Year") {
  ts <- sapply(report, getElement, var) %>%
    apply(1, quantile, probs = c(0.025, 0.5, 0.975), na.rm = TRUE) %>%
    reshape2::melt() %>%
    mutate(Year = Var2 + year1 - 1) %>%
    reshape2::dcast(list("Year", "Var1"), value.var = "value")

  if (sum(ts$`50%`, na.rm = TRUE)) {
    g <- ggplot(ts, aes(.data$Year, .data$`50%`)) +
      geom_line() +
      labs(x = xlab, y = ylab) +
      expand_limits(y = 0)

    if (ci) g <- g + geom_ribbon(aes(ymin = .data$`2.5%`, ymax = .data$`97.5%`), fill = alpha("grey", 0.5))
    return(g)
  }
  invisible()
}

#' @rdname CMfigures
#' @returns
#' - `CM_surv()` returns ggplot of natural survival (converting from instantaneous units of natural mortality)
#' @export
CM_surv <- function(report, year1 = 1, ci = TRUE) {
  df <- exp(-sapply(report, getElement, "mo", simplify = "array")) %>%
    apply(1:2, quantile, probs = c(0.025, 0.5, 0.975)) %>%
    reshape2::melt() %>%
    mutate(Year = Var2 + year1 - 1) %>%
    mutate(Age = paste("Age", Var3)) %>%
    reshape2::dcast(Year + Age ~ Var1, value.var = "value")

  g <- ggplot(df, aes(.data$Year, .data$`50%`)) +
    geom_line() +
    facet_wrap(vars(Age), scales = "free_y") +
    labs(x = "Calendar Year", y = "Natural survival") +
    expand_limits(y = 0)

  if (ci) g <- g + geom_ribbon(aes(ymin = .data$`2.5%`, ymax = .data$`97.5%`), fill = alpha("grey", 0.5))
  g
}


#' @rdname CMfigures
#' @returns
#' - `CM_wt()` returns ggplot of annual deviations in egg-juvenile mortality from the Ricker function
#' @export
CM_wt <- function(stanfit, year1 = 1, ci = TRUE) {

  wt <- try(rstan::extract(stanfit, "wt")$wt, silent = TRUE)

  if (!is.character(wt)) {
    ts <- wt %>%
      apply(2, quantile, probs = c(0.025, 0.5, 0.975)) %>%
      reshape2::melt() %>%
      mutate(Year = Var2 + year1 - 1) %>%
      reshape2::dcast(list("Year", "Var1"), value.var = "value")

    g <- ggplot(ts, aes(.data$Year, .data$`50%`)) +
      geom_line() +
      geom_point() +
      geom_hline(yintercept = 0, linetype = 2) +
      labs(x = "Brood Year", y = "Egg mortality deviation")

    if (ci) g <- g + geom_ribbon(aes(ymin = .data$`2.5%`, ymax = .data$`97.5%`), fill = alpha("grey", 0.5))
    g
  }

}

#' @rdname CMfigures
#' @returns
#' - `CM_surv2()` returns ggplot of annual survival to age 2, which includes age-1 mortality (marine life stage) for both natural and hatchery origin fish.
#' Hatchery fish experience additional mortality specified by release mortality.
#' @importFrom dplyr n
#' @export
CM_surv2 <- function(report, year1 = 1, ci = TRUE, ylab = "Survival to age 2") {

  NO <- exp(-sapply(report, function(x) x$mo[, 1])) %>%
    apply(1, quantile, probs = c(0.025, 0.5, 0.975)) %>%
    t() %>%
    as.data.frame() %>%
    mutate(type = "Natural", Year = year1 + 1:n() - 1)

  HO <- exp(-sapply(report, getElement, "moplot")) %>%
    apply(1, quantile, probs = c(0.025, 0.5, 0.975)) %>%
    t() %>%
    as.data.frame() %>%
    mutate(type = "Hatchery", Year = year1 + 1:n() - 1)

  df <- rbind(NO, HO) %>%
    mutate(BroodYear = .data$Year - 1)

  g <- ggplot(df, aes(.data$BroodYear, .data$`50%`)) +
    geom_line(aes(colour = .data$type)) +
    labs(x = "Brood Year", y = ylab, fill = "Origin", colour = "Origin") +
    expand_limits(y = 0) +
    theme(legend.position = "bottom")

  if (ci) g <- g + geom_ribbon(aes(ymin = .data$`2.5%`, ymax = .data$`97.5%`, fill = .data$type), alpha = 0.25)
  g
}

#' @rdname CMfigures
#' @returns
#' - `CM_wt()` returns ggplot of annual deviations in age 1 natural mortality (first year in marine life stage, deviations from time series average)
#' @export
CM_wto <- function(stanfit, year1 = 1, ci = TRUE) {

  wto <- try(rstan::extract(stanfit, "wto")$wto, silent = TRUE)

  if (!is.character(wto)) {
    ts <- wto %>%
      apply(2, quantile, probs = c(0.025, 0.5, 0.975)) %>%
      reshape2::melt() %>%
      mutate(Year = Var2 + year1 - 1, BroodYear = Year - 1) %>%
      reshape2::dcast(list("BroodYear", "Var1"), value.var = "value")

    g <- ggplot(ts, aes(.data$BroodYear, .data$`50%`)) +
      geom_line() +
      geom_point() +
      geom_hline(yintercept = 0, linetype = 2) +
      labs(x = "Brood Year", y = "Age 1 mortality deviation")

    if (ci) g <- g + geom_ribbon(aes(ymin = .data$`2.5%`, ymax = .data$`97.5%`), fill = alpha("grey", 0.5))
    g
  }

}

#CM_fitness <- function(report, year) {
#  .CM_ts(
#    report, year1, ci,
#    var = "fitness",
#    ylab = "Fitness"
#  )
#}

# Convert calendar year array to brood year array
CY2BY <- function(x) {
  nt <- dim(x)[1]
  na <- dim(x)[2]
  xbrood <- array(NA_real_, dim(x))
  for (t in 1:nt) {
    for (a in 1:na) {
      if (t+a-1 <= nt) {
        if (is.matrix(x)) {
          xbrood[t, a] <- x[t+a-1, a]
        } else {
          xbrood[t, a] <- x[t+a-1, a, ]
        }
      }
    }
  }
  return(xbrood)
}

# Calculate adult equivalent
calc_AEQ <- function(report, index_AEQ = NULL) {

  nt <- dim(report$matt)[1]
  na <- dim(report$matt)[2]
  n_r <- dim(report$matt)[3]

  # Always by brood year
  matt <- sapply(1:n_r, function(r) CY2BY(report$matt[, , r]), simplify = "array")
  mo <- CY2BY(report$mo)
  surv <- exp(-mo)

  if (!is.null(index_AEQ)) {
    matt_avg <- apply(matt[index_AEQ, , , drop = FALSE], 2:3, mean)
    surv_avg <- apply(surv[index_AEQ, , drop = FALSE], 2, mean)

    # Fill in incomplete brood years
    t_missing <- seq(nt - na + 2, nt)
    matt[t_missing, , ] <- array(matt_avg, c(na, n_r, length(t_missing))) %>% aperm(c(3, 1, 2))

    surv[t_missing, ] <- matrix(surv_avg, length(t_missing), na-1, byrow = TRUE)
  }

  AEQ <- array(NA_real_, dim(matt))
  AEQ[, na, ] <- 1
  for (t in seq(nt, 2) - 1) {
    for (a in seq(na, 2) - 1) {
      AEQ[t, a, ] <- matt[t, a, ] + (1 - matt[t, a, ]) * surv[t, a] * AEQ[t, a+1, ]
    }
  }

  if (!is.null(index_AEQ)) AEQ[nt, , ] <- AEQ[nt-1, , ]

  return(AEQ)
}

#' Calculate exploitation rate in conditioning model
#'
#' Internal functions for calculating aggregate exploitation rate (`.CM_ER()`) or by age class (`.CM_ER()`).
#'
#' @inheritParams CMfigures
#' @param simplify Logical, will return a matrix or array if TRUE, otherwise a list of output by MCMC simulation
#' @returns An array if `simplify = TRUE`. Otherwise, a list.
#' @keywords internal
.CM_ER <- function(report, type = c("PT", "T", "all"), r = 1, index_AEQ = NULL,
                   brood = FALSE, simplify = TRUE) {
  type <- match.arg(type)

  ER_list <- lapply(report, function(i) {
    esc <- apply(i$escyear, 1:2, sum)
    if (is.null(i$kyearPT)) { # There are no release dynamics
      morts_PT <- apply(i$cyearPT, 1:2, sum)
    } else {
      morts_PT <- apply(i$kyearPT + i$dyearPT, 1:2, sum)
    }
    if (is.null(i$kyearT)) {
      morts_T <- apply(i$cyearT, 1:2, sum)
    } else {
      morts_T <- apply(i$kyearT + id$dyearT, 1:2, sum)
    }

    AEQ_PT <- calc_AEQ(i, index_AEQ = index_AEQ)[, , r] # Always by brood year
    AEQ_T <- array(1, dim(esc))

    if (brood) {
      esc <- CY2BY(esc)
      morts_PT <- CY2BY(morts_PT)
      morts_T <- CY2BY(morts_T)
      AEQ_PT2 <- AEQ_PT
    } else {
      AEQ_PT2 <- array(NA_real_, dim(esc)) # Re-index to align with calendar year
      nt <- nrow(AEQ_PT2)
      na <- ncol(AEQ_PT2)
      for (t in 1:nt) {
        for (a in 1:na) if (t-a+1>0) AEQ_PT2[t, a] <- AEQ_PT[t-a+1, a]
      }
    }
    denom <- rowSums(morts_PT * AEQ_PT2 + morts_T * AEQ_T + esc)

    if (type == "PT") {
      num <- rowSums(morts_PT * AEQ_PT2)
    } else if (type == "T") {
      num <- rowSums(morts_T * AEQ_T)
    } else {
      num <- rowSums(morts_PT * AEQ_PT2 + morts_T * AEQ_T)
    }

    list(ER = num/denom)
  })

  if (simplify) {
    sapply(ER_list, getElement, "ER", simplify = "array") # year sim
  } else {
    return(ER_list)
  }
}

#' @name .CM_ER
#' @keywords internal
.CM_ERage <- function(report, type = c("PT", "T"), brood = FALSE, simplify = TRUE) {
  type <- match.arg(type)
  ER_list <- lapply(report, function(i) {
    name <- ifelse(type == "PT", "survPT", "survT")
    CYER <- 1 - i[[name]]
    if (brood) {
      ER <- CY2BY(CYER)
    } else {
      ER <- CYER
    }
    return(list(ER = ER))
  })

  if (simplify) {
    sapply(ER_list, getElement, "ER", simplify = "array") # year age sim
  } else {
    return(ER_list)
  }
}

#' @rdname CMfigures
#' @param at_age Logical, whether to make figure by individual age
#' @param index_AEQ Optional integer vector to identify years from which to borrow natural mortality and maturity
#' to calculate adult equivalents for incomplete brood years. Only used if `at_age = FALSE`.
#' @returns
#' - `CM_ER()` returns ggplot of exploitation rate either by individual age or aggregate values.
#' Aggregate values use adult equivalents for preterminal fisheries. [.CM_ER()] and [.CM_ERage()]
#' are the internal functions for reporting values for all simulations and years if desired.
#' @export
CM_ER <- function(report, brood = TRUE,
                  type = c("PT", "T", "all"), year1 = 1, ci = TRUE, at_age = TRUE, r = 1,
                  index_AEQ = NULL) {

  type <- match.arg(type)

  if (at_age) {

    ER_list <- .CM_ERage(report, type, brood, simplify = FALSE)

    g <- .CM_statevarage(
      ER_list,
      year1 = if (brood) year1 - 1 else year1,
      ci,
      "ER",
      ylab = switch(
        type,
        "PT" = "Preterminal exploitation rate",
        "T" = "Terminal exploitation rate"
      ),
      xlab = ifelse(brood, "Brood Year", "Calendar Year"),
      scales = "fixed"
    )

  } else {

    ER_list <- .CM_ER(report, type, index_AEQ = index_AEQ, brood = brood, r = r, simplify = FALSE)

    g <- .CM_ts(
      ER_list,
      year1 = if (brood) year1 - 1 else year1,
      ci,
      var = "ER",
      xlab = ifelse(brood, "Brood Year", "Calendar Year"),
      ylab = switch(
        type,
        "PT" = "Preterminal exploitation rate",
        "T" = "Terminal exploitation rate",
        "all" = "Total exploitation rate"
      )
    )
  }

  g
}

#' @rdname CMfigures
#' @returns
#' - `CM_CWT_ER()` returns ggplot of CWT exploitation rate (by release strategy)
#' @export
#' @importFrom dplyr left_join
CM_CWT_ER <- function(report, brood = TRUE, type = c("PT", "T", "all"), year1 = 1, ci = TRUE, rs_names) {

  type <- match.arg(type)

  ER <- sapply(report, function(i) {
    esc <- i$ecwt
    if (is.null(i$kcwtPT)) {
      morts_PT <- i$ccwtPT
    } else {
      morts_PT <- i$kcwtPT + i$dcwtPT
    }
    if (is.null(i$kcwtT)) {
      morts_T <- i$ccwtT
    } else {
      morts_T <- i$kcwtT + i$dcwtT
    }

    if (brood) {
      esc <- CY2BY(esc)
      morts_PT <- CY2BY(mort_PT)
      morts_T <- CY2BY(morts_T)
    }

    AEQ_PT <- calc_AEQ(i)
    AEQ_T <- array(1, dim(esc))

    if (brood) {
      AEQ_PT2 <- AEQ_PT
    } else {
      AEQ_PT2 <- array(NA_real_, dim(esc)) # Re-index to align with calendar year
      nt <- nrow(AEQ_PT2)
      na <- ncol(AEQ_PT2)
      for (t in 1:nt) {
        for (a in 1:na) if (t-a+1>0) AEQ_PT2[t, a, ] <- AEQ_PT[t-a+1, a, ]
      }
    }
    denom <- apply(morts_PT * AEQ_PT2 + morts_T * AEQ_T + esc, c(1, 3), sum) # year x rs

    if (type == "PT") {
      num <- apply(morts_PT * AEQ_PT2, c(1, 3), sum)
    } else if (type == "T") {
      num <- apply(morts_T * AEQ_T, c(1, 3), sum)
    } else {
      num <- apply(morts_PT * AEQ_PT2 + morts_T * AEQ_T, c(1, 3), sum)
    }

    return(num/denom)
  }, simplify = "array")

  if (missing(rs_names)) rs_names <- seq(1, dim(ER)[2])
  n_r <- length(rs_names)

  ts <- apply(ER, 1:2, quantile, probs = c(0.025, 0.5, 0.975), na.rm = TRUE) %>%
    reshape2::melt() %>%
    mutate(Year = Var2 + year1 - 1, `Release Strategy` = factor(rs_names[Var3], rs_names)) %>%
    reshape2::dcast(Year + `Release Strategy` ~ Var1, value.var = "value")

  if (sum(ts$`50%`, na.rm = TRUE)) {

    has_rel <- sapply(1:n_r, function(r) {
      rowSums(CY2BY(report[[1]]$ecwt[, , r]), na.rm = TRUE) > 0
    }, simplify = "array") %>%
      as.data.frame()
    colnames(has_rel) <- rs_names
    has_rel$Year <- year1 + seq(1, nrow(has_rel)) - 1

    has_rel <- has_rel %>%
      reshape2::melt(id.var = "Year", variable.name = "Release Strategy") %>%
      filter(value == TRUE)

    g <- left_join(has_rel, ts, by = c("Year", "Release Strategy")) %>%
      ggplot(aes(.data$Year, .data$`50%`, colour = .data$`Release Strategy`)) +
      geom_line() +
      geom_point() +
      labs(x = ifelse(brood, "Brood year", "Return year"),
           y = switch(
             type,
             "PT" = "Preterminal exploitation rate",
             "T" = "Terminal exploitation rate",
             "all" = "Total exploitation rate"
           )) +
      expand_limits(y = 0) +
      theme(legend.position = "bottom")

    if (ci) {
      g <- g +
        geom_ribbon(aes(ymin = .data$`2.5%`, ymax = .data$`97.5%`, fill = `Release Strategy`),
                    alpha = ifelse(n_r > 1, 0.25, 0.5))
    }

    if (n_r == 1) {
      g <- g +
        guides(colour = "none", fill = "none") +
        scale_colour_manual(values = "black") +
        scale_fill_manual(values = "grey")
    }
  }

  g
}


#' @rdname CMfigures
#' @param x Matrix of covariates by year x covariate
#' @param names Character of covariate names
#' @param b Matrix of fixed effect coefficients by simulation x covariate. If missing only the covariates (`x`) are plotted,
#' otherwise, the dot product `sum(x * b)` is calculated by individual simulation and quantiles are plotted
#' @param ylab Character y axis label
#' @returns
#' - `CM_covariate()` returns ggplot of mortality covariates
#' @export
#' @importFrom dplyr left_join
CM_covariate <- function(x, names, year1 = 1, b, ylab = "Covariate") {

  if (sum(x)) {

    if (!is.matrix(x)) x <- matrix(x, ncol = 1)
    if (missing(names)) names <- paste("Covariate", 1:ncol(x))

    if (missing(b)) { # Plot covariate

      g <- structure(x, dimnames = list(Year = 1:nrow(x) + year1 - 1, Covariate = names)) %>%
        reshape2::melt() %>%
        ggplot(aes(.data$Year, .data$value, colour = .data$Covariate)) +
        geom_line() +
        geom_point() +
        labs(x = "Calendar Year", y = ylab, colour = NULL) +
        expand_limits(y = 0) +
        theme(legend.position = "bottom")

    } else { # Plot M = covariate x coefficient

      if (!is.matrix(b)) b <- matrix(b, ncol = 1) # simulation x cov
      nsim <- nrow(b)
      ncov <- ncol(b)
      nt <- nrow(x)

      Mcov <- array(NA_real_, c(nsim, ncov, nt))

      i <- expand.grid(
        x = 1:nsim,
        j = 1:ncov,
        t = 1:nt
      ) %>% as.matrix()

      i_b <- i[, c("x", "j")]
      i_x <- i[, c("t", "j")]

      Mcov[i] <- b[i_b] * x[i_x]

      g <- Mcov %>%
        apply(2:3, quantile, c(0.025, 0.5, 0.975)) %>%
        reshape2::melt() %>%
        mutate(Covariate = names[Var2], Year = Var3 + year1 - 1) %>%
        reshape2::dcast(Year + Covariate ~ Var1, value.var = "value") %>%
        ggplot(aes(.data$Year, .data$`50%`, colour = .data$Covariate, fill = .data$Covariate)) +
        geom_line() +
        geom_ribbon(aes(ymin = .data$`2.5%`, ymax = .data$`97.5%`), alpha = 0.2) +
        labs(x = "Calendar Year", y = ylab, colour = NULL, fill = NULL) +
        expand_limits(y = 0) +
        theme(legend.position = "bottom")
    }

    return(g)

  }

}

#' Conditioning model markdown report
#'
#' Generate a markdown report to plot time series and MCMC posteriors of estimates from the conditioning model. See [get_report()] for the
#' various plotting functions used in the report.
#'
#' @param stanfit Output from [sample_CM()]
#' @param year Optional vector of calendar years
#' @param cov1_names Optional character vector for names of covariates that predict age-1 natural mortality
#' @param cov_names Optional character vector for names of covariates that predict age-2+ natural mortality
#' @param rs_names Optional character vector for names of hatchery release strategies
#' @param name Optional character string for the model name to include in the report, e.g., model run number
#' @param filename Character string for the name of the markdown and HTML files
#' @param dir The directory in which the markdown and HTML files will be saved.
#' @param open_file Logical, whether the HTML document is opened after it is rendered
#' @param render_args List of arguments to pass to [rmarkdown::render()]
#' @param ... Additional arguments (not used)
#' @details Report excludes MCMC values from warmup iterations
#' @returns Returns invisibly the output of [rmarkdown::render()], typically the path of the output file
#' @seealso [fit_CM()] [get_report()]
#' @export
report_CM <- function(stanfit, year, cov1_names, cov_names, rs_names,
                      name, filename = "CM", dir = tempdir(), open_file = TRUE, render_args = list(), ...) {

  if (!requireNamespace("ggrepel", quietly = TRUE)) {
    warning("Install ggrepel package to label years for stock-recruit figure.")
  }

  report <- get_report(stanfit, inc_warmup = FALSE)
  fit <- stanfit@.MISC$CMfit
  d <- get_CMdata(fit)

  if (missing(year)) year <- 1:d$Ldyr
  if (missing(name)) name <- "CM fit"
  year1 <- year[1]

  ####### Function arguments for rmarkdown::render
  rmd <- system.file("include", "CMreport.Rmd", package = "salmonMSE") %>% readLines()
  rmd_split <- split(rmd, 1:length(rmd))

  name_ind <- grep("NAME", rmd)
  rmd_split[[name_ind]] <- paste("#", name, "{.tabset}")

  filename_rmd <- paste0(filename, ".Rmd")

  render_args$input <- file.path(dir, filename_rmd)
  if (is.null(render_args$quiet)) render_args$quiet <- TRUE

  # Generate markdown report
  if (!dir.exists(dir)) {
    message("Creating directory: ", dir)
    dir.create(dir)
  }
  write(unlist(rmd_split), file = file.path(dir, filename_rmd))

  # Rendering markdown file
  message("Rendering markdown file: ", file.path(dir, filename_rmd))
  output_filename <- do.call(rmarkdown::render, render_args)
  message("Rendered file: ", output_filename)

  if (open_file) browseURL(output_filename)
  invisible(output_filename)
}
