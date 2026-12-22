
NAor0 <- function(x) !length(x) || all(is.na(x)) || all(!x)

#' Check inputs to SOM object
#'
#' Ensures that the slots in the [salmonMSE::SOM-class] object have the correct dimensions. Function will
#' update some slots to their full dimensions.
#'
#' @param SOM [salmonMSE::SOM-class] object
#' @param silent Logical, whether to report progress in console
#' @returns Updated [salmonMSE::SOM-class] object with full dimensions in various slots, with an attribute to identify whether
#' the check has been performed.
#' @examples
#' SOM_checked <- check_SOM(simple_SOM, silent = TRUE)
#' attr(SOM_checked, "checked")
#' @export
check_SOM <- function(SOM, silent = FALSE) {

  ### Base slots ----
  if (!length(SOM@nsim)) stop("Need SOM@nsim")
  if (!length(SOM@proyears)) stop("Need SOM@proyears")
  #if (!length(SOM@seed)) stop("Need SOM@seed")
  nsim <- SOM@nsim
  if (nsim < 2) stop("Need SOM@nsim > 1")
  proyears <- SOM@proyears

  # Convert sub class objects to lists
  SOM <- update_S4(SOM)
  obj <- c("Bio", "Habitat", "Hatchery", "Harvest", "Historical")
  for (i in obj) {
    if (inherits(slot(SOM, i), i)) slot(SOM, i) <- list(slot(SOM, i))
  }

  # Loop over populations
  ns <- length(SOM@Bio)

  # Check straying
  if (!length(SOM@stray)) SOM@stray <- diag(ns)
  if (nrow(SOM@stray) != ns && ncol(SOM@stray) != ns) {
    stop("SOM@stray needs to be a ", ns, "x", ns, " square matrix")
  }

  # Check for harvest on stock complex
  if (length(SOM@UPT_complex)) {
    if (length(SOM@UPT_complex) == 1) {
      SOM <- check_numeric(SOM, "UPT_complex", default = 0)
    } else if (is.matrix(SOM@UPT_complex)) {
      SOM <- check_array(SOM, "UPT_complex", c(nsim, proyears))
    }

    SOM <- check_numeric(SOM, "MSF_PT_complex", default = FALSE)

    if (is.function(SOM@UPT_complex)) {
      if (length(SOM@ForeErr_PT_complex) <= 1) {
        SOM <- check_numeric(SOM, "ForeErr_PT_complex", default = 1)
      } else {
        SOM <- check_array(SOM, "ForeErr_PT_complex", c(nsim, proyears))
      }
    }

    if (length(SOM@ImpErr_PT_complex) <= 1) {
      SOM <- check_numeric(SOM, "ImpErr_PT_complex", default = 0, min_value = -1)
    } else {
      SOM <- check_array(SOM, "ImpErr_PT_complex", c(nsim, proyears))
    }

    if (!silent) message("Preterminal fishery will operate on full complex (all populations)")
  } else if (!silent && ns > 1) {
    message("Preterminal fishery will operate on individual populations")
  }

  if (length(SOM@UT_complex)) {
    if (length(SOM@UT_complex) == 1) {
      SOM <- check_numeric(SOM, "UT_complex", default = 0)
    } else if (is.matrix(SOM@UT_complex)) {
      SOM <- check_array(SOM, "UT_complex", c(nsim, proyears))
    }

    SOM <- check_numeric(SOM, "MSF_T_complex", default = FALSE)

    if (is.function(SOM@UT_complex)) {
      if (length(SOM@ForeErr_T_complex) <= 1) {
        SOM <- check_numeric(SOM, "ForeErr_T_complex", default = 1)
      } else {
        SOM <- check_array(SOM, "ForeErr_T_complex", c(nsim, proyears))
      }
    }

    if (length(SOM@ImpErr_T_complex) <= 1) {
      SOM <- check_numeric(SOM, "ImpErr_T_complex", default = 0, min_value = - 1)
    } else {
      SOM <- check_array(SOM, "ImpErr_T_complex", c(nsim, proyears))
    }

    if (!silent) message("Terminal fishery will operate on full complex (all populations)")
  } else if (!silent && ns > 1) {
    message("Terminal fishery will operate on individual populations")
  }

  for (s in 1:ns) {
    if (!silent && ns > 1) message("Checking parameters for population ", s)

    ### Check Bio ----
    Bio <- update_S4(SOM@Bio[[s]])

    Bio <- check_numeric(Bio, "maxage", default = 2, min_value = 2)
    maxage <- Bio@maxage

    Bio <- check_numeric(Bio, "n_g", default = 1, min_value = 1)
    Bio <- check_numeric(Bio, "p_LHG", size = Bio@n_g, default = rep(1/Bio@n_g, Bio@n_g))

    if (!length(Bio@p_mature)) Bio@p_mature <- ifelse(seq_len(maxage) == maxage, 1, 0)
    Bio <- check_maxage2array(Bio, "p_mature", maxage, nsim, proyears)
    if (length(Bio@p_female) == 1) Bio@p_female <- rep(Bio@p_female, maxage)
    Bio <- check_numeric(Bio, "p_female", size = maxage, default = rep(1, maxage))
    Bio <- check_numeric(Bio, "s_enroute", default = 1)

    if (!length(Bio@fec)) Bio@fec <- ifelse(seq_len(maxage) == maxage, 1, 0)
    Bio <- check_maxage2array(Bio, "fec", maxage, nsim, proyears)

    ### Check Habitat (initial) ----
    Habitat <- update_S4(SOM@Habitat[[s]])
    Habitat <- check_numeric(Habitat, "use_habitat", default = FALSE)

    if (!length(Bio@Mjuv_NOS)) Bio@Mjuv_NOS <- rep(0, maxage-1)
    if (length(dim(Bio@Mjuv_NOS)) == 3 && Bio@n_g == 1) {
      Bio <- check_maxage2array(Bio, "Mjuv_NOS", maxage-1, nsim, proyears)
      Bio@Mjuv_NOS <- array(Bio@Mjuv_NOS, c(dim(Bio@Mjuv_NOS), Bio@n_g))
    }
    Bio <- check_maxage2garray(Bio, "Mjuv_NOS", maxage-1, nsim, proyears, Bio@n_g)

    if (!Habitat@use_habitat) {
      # SRR pars
      if (!length(Bio@SRrel)) Bio@SRrel <- "Ricker"
      slot(Bio, "SRrel") <- match.arg(slot(Bio, "SRrel"), choices = c("BH", "Ricker"))
      Bio <- check_numeric2nsim(Bio, "kappa", nsim, default = 3)

      if (Bio@SRrel == "BH") {
        Bio <- check_numeric2nsim(Bio, "capacity", nsim, default = 1000)
      } else {
        Bio <- check_numeric2nsim(Bio, "Smax", nsim, default = 1000)
      }

      if (!length(Bio@phi) && length(Bio@tau)) {
        stop("Bio@tau is specified but not Bio@phi. Should specify both or none.")
      }
      if (length(Bio@phi) && !length(Bio@tau)) {
        stop("Bio@phi is specified but not Bio@tau. Should specify both or none.")
      }

      if (!length(Bio@phi)) {
        Bio@phi <- sapply(1:SOM@nsim, function(x) {
          calc_phi(
            Mjuv = matrix(Bio@Mjuv_NOS[x, , 1, ], Bio@maxage-1, Bio@n_g),
            p_mature = matrix(Bio@p_mature[x, , 1], Bio@maxage, Bio@n_g),
            p_female = Bio@p_female,
            fec = matrix(Bio@fec[x, , 1], Bio@maxage, Bio@n_g),
            s_enroute = Bio@s_enroute,
            n_g = Bio@n_g,
            p_LHG = Bio@p_LHG
          )
        })
      }
      if (!length(Bio@tau)) {
        Bio@tau <- sapply(1:SOM@nsim, function(x) {
          calc_phi(
            Mjuv = matrix(Bio@Mjuv_NOS[x, , 1, ], Bio@maxage-1, Bio@n_g),
            p_mature = matrix(Bio@p_mature[x, , 1], Bio@maxage, Bio@n_g),
            p_female = Bio@p_female,
            s_enroute = Bio@s_enroute,
            n_g = Bio@n_g,
            p_LHG = Bio@p_LHG,
            output = "spawner"
          )
        })
      }
      Bio <- check_numeric2nsim(Bio, "phi", nsim)
      Bio <- check_numeric2nsim(Bio, "tau", nsim)

      Bio <- check_array(Bio, "SRdev", c(nsim, proyears), default = matrix(1, nsim, proyears))
    } else {
      Habitat <- check_numeric(Habitat, "prespawn_rel", default = "BH")
      Habitat@prespawn_rel <- match.arg(Habitat@prespawn_rel, choices = c("BH", "HS"))
      Habitat <- check_numeric(Habitat, "prespawn_prod", default = 1)
      Habitat <- check_numeric(Habitat, "prespawn_capacity", default = Inf)

      Habitat <- check_numeric(Habitat, "egg_rel", default = "BH")
      Habitat@egg_rel <- match.arg(Habitat@egg_rel, choices = c("BH", "HS"))
      Habitat <- check_numeric(Habitat, "egg_prod", default = 1)
      Habitat <- check_numeric(Habitat, "egg_capacity", default = Inf)

      Habitat <- check_numeric(Habitat, "fry_rel", default = "BH")
      Habitat@fry_rel <- match.arg(Habitat@fry_rel, choices = c("BH", "HS"))
      Habitat <- check_numeric(Habitat, "fry_prod", default = 0.4)
      Habitat <- check_numeric(Habitat, "fry_capacity", default = Inf)

      if (!length(Habitat@fry_sdev)) Habitat@fry_sdev <- matrix(1, nsim, proyears)
      Habitat <- check_array(Habitat, "fry_sdev", c(nsim, proyears))

      Habitat <- check_numeric(Habitat, "smolt_rel", default = "BH")
      Habitat@smolt_rel <- match.arg(Habitat@smolt_rel, choices = c("BH", "HS"))
      Habitat <- check_numeric(Habitat, "smolt_prod", default = 1)
      Habitat <- check_numeric(Habitat, "smolt_capacity", default = Inf)
      if (!length(Habitat@smolt_sdev)) Habitat@smolt_sdev <- matrix(1, nsim, proyears)
      Habitat <- check_array(Habitat, "smolt_sdev", c(nsim, proyears))
    }

    ### Check Hatchery ----
    Hatchery <- update_S4(SOM@Hatchery[[s]])

    Hatchery <- check_numeric(Hatchery, "n_r", default = 1, min_value = 1)
    Hatchery <- check_numeric(Hatchery, "n_yearling", size = Hatchery@n_r, default = rep(0, Hatchery@n_r))
    Hatchery <- check_numeric(Hatchery, "n_subyearling", size = Hatchery@n_r, default = rep(0, Hatchery@n_r))
    Hatchery <- check_numeric(Hatchery, "yearling_DD", default = FALSE)
    Hatchery <- check_numeric(Hatchery, "subyearling_DD", default = FALSE)

    do_hatchery <- sum(Hatchery@n_yearling, Hatchery@n_subyearling) > 0

    if (!length(Hatchery@stray_external)) Hatchery@stray_external <- matrix(0, maxage, Hatchery@n_r)
    Hatchery <- check_maxage2matrix(Hatchery, "stray_external", Hatchery@n_r, maxage)

    has_strays <- any(SOM@stray[-s, s] > 0) || sum(Hatchery@stray_external)

    Hatchery <- check_numeric(Hatchery, "m", default = 0)
    Hatchery <- check_numeric(Hatchery, "gamma", default = 1)

    if (length(Hatchery@premove_HOS) && !length(Hatchery@pIRC_HOS)) {
      if (!silent) message("Slot Hatchery@premove_HOS is deprecated in favor of Hatchery@pIRC_HOS")
      Hatchery@pIRC_HOS <- Hatchery@premove_HOS
    }
    if (length(Hatchery@premove_NOS) && !length(Hatchery@pIRC_NOS)) {
      if (!silent) message("Slot Hatchery@premove_NOS is deprecated in favor of Hatchery@pIRC_NOS")
      Hatchery@pIRC_NOS <- Hatchery@premove_NOS
    }

    if (!is.function(Hatchery@pIRC_HOS) && is.numeric(Hatchery@pIRC_HOS)) {
      Hatchery <- check_numeric(Hatchery, "pIRC_HOS", default = 0)
    }
    if (!is.function(Hatchery@pIRC_NOS) && is.numeric(Hatchery@pIRC_NOS)) {
      Hatchery <- check_numeric(Hatchery, "pIRC_NOS", default = 0)
    }

    if (do_hatchery || has_strays) {
      Hatchery <- check_numeric(Hatchery, "s_prespawn", default = 1)
      Hatchery <- check_numeric(Hatchery, "s_egg_smolt", default = 1)
      Hatchery <- check_numeric(Hatchery, "s_egg_subyearling", default = 1)
      Hatchery <- check_numeric(Hatchery, "s_sub_smolt", default = 1)
      Hatchery <- check_numeric(Hatchery, "s_year_smolt", default = 1)

      if (length(dim(Hatchery@Mjuv_HOS)) == 3 && Hatchery@n_r == 1) {
        Hatchery <- check_maxage2array(Hatchery, "Mjuv_HOS", maxage-1, nsim, proyears)
        Hatchery@Mjuv_HOS <- array(Hatchery@Mjuv_HOS, c(dim(Hatchery@Mjuv_HOS), 1))
      }
      Hatchery <- check_maxage2garray(Hatchery, "Mjuv_HOS", maxage-1, nsim, proyears, Hatchery@n_r)

      if (!length(Hatchery@p_mature_HOS)) {
        Hatchery@p_mature_HOS <- array(Bio@p_mature, c(nsim, maxage, proyears, Hatchery@n_r))
      }
      if (length(dim(Hatchery@p_mature_HOS)) == 3 && Hatchery@n_r == 1) {
        Hatchery <- check_maxage2array(Hatchery, "p_mature_HOS", maxage, nsim, proyears)
        Hatchery@p_mature_HOS <- array(Hatchery@p_mature_HOS, c(nsim, maxage, proyears, 1))
      }
      Hatchery <- check_maxage2garray(Hatchery, "p_mature_HOS", maxage, nsim, proyears, Hatchery@n_r)
      Hatchery <- check_numeric(Hatchery, "gamma", default = 1)

      Hatchery <- check_numeric(Hatchery, "m", default = 0)

      Hatchery <- check_numeric(Hatchery, "brood_import", size = maxage, default = rep(0, maxage))
      Hatchery <- check_numeric(Hatchery, "pmax_esc", default = 0.75)
      Hatchery <- check_numeric(Hatchery, "pmax_NOB", default = 1)
      Hatchery <- check_numeric(Hatchery, "ptarget_NOB", default = 0.9)

      if (!length(Hatchery@fec_brood)) Hatchery@fec_brood <- Bio@fec
      Hatchery <- check_maxage2array(Hatchery, "fec_brood", maxage, nsim, proyears)

      if (!length(Hatchery@p_female_brood)) Hatchery@p_female_brood <- Bio@p_female
      Hatchery <- check_numeric(Hatchery, "p_female_brood", size = maxage, default = Bio@p_female)

      Hatchery <- check_numeric(Hatchery, "phatchery", default = NA)

      Hatchery <- check_numeric(Hatchery, "fitness_type", size = 2, default = rep("none", 2))
      if (any(Hatchery@fitness_type == "Ford")) {
        Hatchery <- check_numeric(Hatchery, "theta", size = 2)
        Hatchery <- check_numeric(Hatchery, "rel_loss", size = 3)

        if (!is.array(Hatchery@zbar_start)) {
          Hatchery <- check_numeric(Hatchery, "zbar_start", size = 2)
          Hatchery@zbar_start <- array(Hatchery@zbar_start, c(2, nsim, maxage)) %>%
            aperm(c(2, 3, 1))
        } else {
          Hatchery <- check_array(Hatchery, "zbar_start", c(nsim, maxage, 2))
        }

        Hatchery <- check_numeric(Hatchery, "fitness_variance", default = 100)
        Hatchery <- check_numeric(Hatchery, "phenotype_variance", default = 10)

        if (length(Hatchery@heritability) == 1) {
          Hatchery@heritability <- rep(Hatchery@heritability, nsim)
        }
        Hatchery <- check_numeric(Hatchery, "heritability", size = nsim, default = rep(0.5, nsim))
        Hatchery <- check_numeric(Hatchery, "fitness_floor", default = 0.5)
      }
    }

    ### Check for PNI_wild calculation ----
    if (!do_hatchery && sum(Hatchery@stray_external)) {
      if (!length(Hatchery@heritability)) {
        warning("Need hatchery heritability parameter for PNI calculation (no hatchery, presence of external strays). Using default of 0.5.")
      }
      if (!length(Hatchery@phenotype_variance)) {
        warning("Need hatchery phenotype_variance parameter for PNI calculation (no hatchery, presence of external strays). Using default of 10.")

      }
      if (!length(Hatchery@fitness_variance)) {
        warning("Need hatchery fitness_variance parameter for PNI calculation (no hatchery, presence of external strays). Using default of 100.")
      }

      if (length(Hatchery@heritability) == 1) {
        Hatchery@heritability <- rep(Hatchery@heritability, nsim)
      }
      Hatchery <- check_numeric(Hatchery, "heritability", size = nsim, default = rep(0.5, nsim))
      Hatchery <- check_numeric(Hatchery, "phenotype_variance", default = 10)
      Hatchery <- check_numeric(Hatchery, "fitness_variance", default = 100)

      if (!any(Hatchery@fitness_type == "Ford")) {
        warning("PNI will be NA for population ", s, " (external strays are present, but there is no hatchery and no Ford fitness model)", call. = FALSE)
      }
    }

    ### Check Harvest ----
    Harvest <- update_S4(SOM@Harvest[[s]])

    Harvest <- check_numeric(Harvest, "type_PT", default = "u")
    Harvest <- check_numeric(Harvest, "type_T", default = "u")

    Harvest@type_PT <- match.arg(Harvest@type_PT, choices = c("u", "catch"))
    Harvest@type_T <- match.arg(Harvest@type_T, choices = c("u", "catch"))

    if (!length(SOM@UPT_complex)) {
      if (Harvest@type_PT == "u") {

        if (is.matrix(Harvest@u_preterminal)) {
          Harvest <- check_array(Harvest, "u_preterminal", c(nsim, proyears))
        } else if (is.numeric(Harvest@u_preterminal)) {
          Harvest <- check_numeric(Harvest, "u_preterminal", default = 0)
        } else if (is.function(Harvest@u_preterminal)) {
          if (length(Harvest@ForeErr_PT) <= 1) {
            Harvest <- check_numeric(Harvest, "ForeErr_PT", default = 1)
          } else {
            Harvest <- check_array(Harvest, "ForeErr_PT", c(nsim, proyears))
          }
        }

      } else {

        if (is.numeric(Harvest@K_PT)) {
          Harvest <- check_numeric(Harvest, "K_PT", default = 0)
        } else if (is.function(Harvest@K_PT)) {
          if (length(Harvest@ForeErr_PT) <= 1) {
            Harvest <- check_numeric(Harvest, "ForeErr_PT", default = 1)
          } else {
            Harvest <- check_array(Harvest, "ForeErr_PT", c(nsim, proyears))
          }
        }

      }
      Harvest <- check_numeric(Harvest, "MSF_PT", default = FALSE)

      if (length(Harvest@ImpErr_PT) <= 1) {
        Harvest <- check_numeric(Harvest, "ImpErr_PT", default = 0, min_value = -1)
      } else {
        Harvest <- check_array(Harvest, "ImpErr_PT", c(nsim, proyears), min_value = -1)
      }
    }

    if (!length(SOM@UT_complex)) {
      if (Harvest@type_T == "u") {

        if (is.matrix(Harvest@u_terminal)) {
          Harvest <- check_array(Harvest, "u_terminal", c(nsim, proyears))
        } else if (is.numeric(Harvest@u_terminal)) {
          Harvest <- check_numeric(Harvest, "u_terminal", default = 0)
        } else if (is.function(Harvest@u_terminal)) {
          if (length(Harvest@ForeErr_T) <= 1) {
            Harvest <- check_numeric(Harvest, "ForeErr_T", default = 1)
          } else {
            Harvest <- check_array(Harvest, "ForeErr_T", c(nsim, proyears))
          }
        }

      } else {

        if (is.numeric(Harvest@K_T)) {
          Harvest <- check_numeric(Harvest, "K_T", default = 0)
        } else if (is.function(Harvest@K_T)) {
          if (length(Harvest@ForeErr_T) <= 1) {
            Harvest <- check_numeric(Harvest, "ForeErr_T", default = 1)
          } else {
            Harvest <- check_array(Harvest, "ForeErr_T", c(nsim, proyears))
          }
        }

      }
      Harvest <- check_numeric(Harvest, "MSF_T", default = FALSE)

      if (length(Harvest@ImpErr_T) <= 1) {
        Harvest <- check_numeric(Harvest, "ImpErr_T", default = 0, min_value = -1)
      } else {
        Harvest <- check_array(Harvest, "ImpErr_T", c(nsim, proyears), min_value = -1)
      }
    }

    if (length(Harvest@release_mort) == 1) Harvest@release_mort <- rep(Harvest@release_mort, 2)
    Harvest <- check_numeric(Harvest, "release_mort", size = 2, default = c(0, 0))
    Harvest <- check_numeric(Harvest, "maxE", default = 3)

    if (!length(Harvest@vulPT)) Harvest@vulPT <- matrix(1, nsim, maxage)
    if (!length(Harvest@vulT)) Harvest@vulT <- matrix(1, nsim, maxage)

    Harvest <- check_maxage2matrix(Harvest, "vulPT", maxage, nsim)
    Harvest <- check_maxage2matrix(Harvest, "vulT", maxage, nsim)

    ### Check Historical (initial) ----
    Historical <- update_S4(SOM@Historical[[s]])

    init_spawners <- length(Historical@InitEsc_NOS) || length(Historical@InitEsc_HOS)

    if (init_spawners) {
      if (!length(Historical@InitEsc_HOS)) Historical@InitEsc_HOS <- 0

      Historical <- check_numeric2nsim(Historical, "InitEsc_NOS", nsim)
      Historical <- check_numeric2nsim(Historical, "InitEsc_HOS", nsim)
    } else {
      Njuv_NOS <- Njuv_HOS <- NA_real_

      if (!length(Historical@InitNjuv_NOS)) {
        Njuv_NOS <- 1000
      } else if (length(Historical@InitNjuv_NOS) == 1) {
        Njuv_NOS <- Historical@InitNjuv_NOS
      }

      if (!length(Historical@InitNjuv_HOS)) {
        Njuv_HOS <- 1000
      } else if (length(Historical@InitNjuv_HOS) == 1) {
        Njuv_HOS <- Historical@InitNjuv_HOS
      }

      if (!is.array(Historical@InitNjuv_NOS)) {
        Historical@InitNjuv_NOS <- array(0, c(nsim, maxage, Bio@n_g))
        Historical@InitNjuv_NOS[, maxage, ] <- Njuv_NOS/Bio@n_g
      }
      if (!is.array(Historical@InitNjuv_HOS)) {
        Historical@InitNjuv_HOS <- array(0, c(nsim, maxage, Hatchery@n_r))
        Historical@InitNjuv_HOS[, maxage, ] <- Njuv_HOS/Hatchery@n_r
      }
      Historical <- check_array(Historical, "InitNjuv_NOS", dims = c(nsim, maxage, Bio@n_g))
      Historical <- check_array(Historical, "InitNjuv_HOS", dims = c(nsim, maxage, Hatchery@n_r))
    }

    SOM@Bio[[s]] <- Bio
    SOM@Habitat[[s]] <- Habitat
    SOM@Hatchery[[s]] <- Hatchery
    SOM@Harvest[[s]] <- Harvest
    SOM@Historical[[s]] <- Historical
  }

  # Check all maxage is identical
  maxage_s <- unique(vapply(SOM@Bio, slot, numeric(1), "maxage"))
  if (length(maxage_s) > 1) stop("Max age should be identical for all populations")

  attr(SOM, "checked") <- TRUE

  return(SOM)
}


#' @importFrom methods .slotNames .hasSlot slot
update_S4 <- function(x) {
  snames <- .slotNames(class(x))
  slot_check <- sapply(snames, function(i) .hasSlot(x, i))

  if (any(!slot_check)) {
    xnew <- new(class(x))
    for (i in snames) {
      if (slot_check[i]) slot(xnew, i) <- slot(x, i)
    }
    return(xnew)
  } else {
    return(x)
  }
}


check_numeric <- function(object, name, size = 1, default, min_value = 0) {
  object_name <- as.character(substitute(object))

  i <- slot(object, name)

  if (!length(i)) {
    if (!missing(default)) {
      slot(object, name) <- default
    } else {
      stop(paste0("Need ", object_name, "@", name, " (numeric)"))
    }
  } else if (length(i) != size) {
    stop(paste0("Length of ", object_name, "@", name, " needs to be ", size))
  }
  if (is.numeric(i) && any(i < min_value, na.rm = TRUE)) {
    stop(paste0(object_name, "@", name, " must be greater than ", min_value))
  }
  return(invisible(object))
}

check_maxage <- function(object, name, maxage, default, min_value = 0) {
  object_name <- as.character(substitute(object))

  i <- slot(object, name)

  if (!length(i) && !missing(default)) {
    slot(object, name) <- default
    i <- slot(object, name)
  }

  if (length(i) != maxage) {
    stop(paste0("Need ", object_name, "@", name, " (maxage vector)"))
  }
  if (any(i < min_value)) {
    stop(paste0(object_name, "@", name, " must be greater than ", min_value))
  }
  return(invisible(object))
}

check_maxage2matrix <- function(object, name, maxage, nsim, min_value = 0) {
  object_name <- as.character(substitute(object))

  i <- slot(object, name)

  if (!is.array(i)) {
    if (length(i) != maxage) {
      stop(paste0(object_name, "@", name, " needs to be length maxage (", maxage, ")"))
    }
    slot(object, name) <- matrix(i, nsim, maxage, byrow = TRUE)
    i <- slot(object, name)
  }

  dim_i <- dim(i)
  dim_check <- length(dim_i) == 2 && all(dim(i) == c(nsim, maxage))
  if (!dim_check) {
    stop(
      paste0(object_name, "@", name, " must be a matrix with dimension ",
             paste(c(nsim, maxage), collapse = ", "))
    )
  }
  if (any(i < min_value, na.rm = TRUE)) {
    stop(paste0(object_name, "@", name, " must be greater than ", min_value))
  }
  return(invisible(object))
}

check_maxage2array <- function(object, name, maxage, nsim, years, min_value = 0) {
  object_name <- as.character(substitute(object))

  i <- slot(object, name)

  if (!is.array(i)) {
    if (length(i) != maxage) {
      stop(paste0(object_name, "@", name, " needs to be length maxage (", maxage, ")"))
    }
    slot(object, name) <- array(slot(object, name), c(maxage, nsim, years)) %>%
      aperm(c(2, 1, 3))
    i <- slot(object, name)
  }

  dim_i <- dim(i)
  dim_check <- length(dim_i) == 3 && all(dim(i) == c(nsim, maxage, years))
  if (!dim_check) {
    stop(
      paste0(object_name, "@", name, " must be an array with dimension ",
             paste(c(nsim, maxage, years), collapse = ", "))
    )
  }
  if (any(i < min_value, na.rm = TRUE)) {
    stop(paste0(object_name, "@", name, " must be greater than ", min_value))
  }
  return(invisible(object))
}

check_maxage2garray <- function(object, name, maxage, nsim, years, n_g, min_value = 0) {
  object_name <- as.character(substitute(object))

  i <- slot(object, name)

  if (!is.array(i)) {
    if (length(i) != maxage) {
      stop(paste0(object_name, "@", name, " needs to be length maxage (", maxage, ")"))
    }
    slot(object, name) <- array(i, c(maxage, nsim, years, n_g)) %>%
      aperm(c(2, 1, 3, 4))

    i <- slot(object, name)
  }

  dim_i <- dim(i)
  dim_check <- length(dim_i) == 4 && all(dim(i) == c(nsim, maxage, years, n_g))
  if (!dim_check) {
    stop(
      paste0(object_name, "@", name, " must be an array with dimension ",
             paste(c(nsim, maxage, years, n_g), collapse = ", "))
    )
  }

  if (any(i < min_value, na.rm = TRUE)) {
    stop(paste0(object_name, "@", name, " must be greater than ", min_value))
  }
  return(invisible(object))
}

check_array <- function(object, name, dims, default, min_value = 0) {
  object_name <- as.character(substitute(object))

  i <- slot(object, name)

  if (!length(i) && !missing(default)) {
    slot(object, name) <- default
    i <- slot(object, name)
  }

  dim_i <- dim(i)

  dim_check <- length(dim_i) == length(dims) && all(dim(i) == dims)
  if (!dim_check) {
    stop(
      paste0(object_name, "@", name, " must be an array with dimension ",
             paste(dims, collapse = ", "))
    )
  }

  if (any(i < min_value, na.rm = TRUE)) {
    stop(paste0(object_name, "@", name, " must be greater than ", min_value))
  }
  return(invisible(object))
}

check_numeric2nsim <- function(object, name, nsim, default, min_value = 0) {
  object_name <- as.character(substitute(object))

  i <- slot(object, name)

  if (!length(i)) {
    if (missing(default)) {
      stop(paste0("Need ", object_name, "@", name))
    } else {
      slot(object, name) <- default
      i <- slot(object, name)
    }
  }

  if (length(i) == 1) {
    slot(object, name) <- rep(i, nsim)
    i <- slot(object, name)
  }
  if (length(i) != nsim) {
    stop(paste0(object_name, "@", name, " needs to length nsim (", nsim, ")"))
  }
  if (any(i < min_value, na.rm = TRUE)) {
    stop(paste0(object_name, "@", name, " must be greater than ", min_value))
  }
  return(invisible(object))
}


calc_survival <- function(Mjuv, p_mature, maxage = length(p_mature)) {
  surv <- rep(NA_real_, maxage)
  surv[1] <- 1
  for (a in 2:maxage) {
    surv[a] <- surv[a-1] * exp(-Mjuv[a-1]) * (1 - p_mature[a-1])
  }
  return(surv)
}


#' Calculate equilibrium quantities with life history groups
#'
#' Calculate eggs/smolt or spawners/smolt based on life history parameters (survival, maturity, fecundity)
#'
#' @param Mjuv Matrix `[maxage, n_g]`, but can be a vector if `n_g = 1`. Juvenile natural mortality
#' @param p_mature Matrix `[maxage, n_g]`, but can be a vector if `n_g = 1`. Maturity at age
#' @param p_female Numeric. Proportion female
#' @param fec Matrix `[maxage, n_g]`, but can be a vector if `n_g = 1`. Fecundity at age. Only used if `output = "egg"`
#' @param s_enroute Numeric, en-route survival of escapement to spawning grounds
#' @param n_g Integer. Number of life history groups
#' @param p_LHG Vector length `n_g` of proportion of life history groups per recruit. Default is `rep(1/n_g, n_g)`
#' @param output Character to indicate the output units, e.g., "egg" returns eggs per smolt, and "spawner" returns spawners per smolt
#' @keywords internal
#' @return Numeric, units depend on `"output"` argument
calc_phi <- function(Mjuv, p_mature, p_female, fec, s_enroute = 1, n_g = 1, p_LHG, output = c("egg", "spawner")) {
  output <- match.arg(output)

  if (n_g == 1) {
    if (!is.matrix(Mjuv)) Mjuv <- matrix(Mjuv, ncol = 1)
    if (!is.matrix(p_mature)) p_mature <- matrix(p_mature, ncol = 1)
    if (output == "egg" && !is.matrix(fec)) fec <- matrix(fec, ncol = 1)
  }
  if (missing(p_LHG)) p_LHG <- rep(1/n_g, n_g)

  surv_juv <- sapply(1:n_g, function(g) p_LHG[g] * calc_survival(Mjuv[, g], p_mature[, g])) # age x g
  Esc <- p_mature * surv_juv # escapement per smolt

  if (output == "egg") {
    x <- p_female * Esc * s_enroute * fec
  } else {
    x <- p_female * Esc * s_enroute
  }

  return(sum(x))
}



#' Create list of parameters
#'
#' Internal functions that convert the operating model inputs into a list or data frame of parameters to pass on to other
#' internal functions.
#'
#' @param SOM \linkS4class{SOM} operating model object
#'
#' @returns
#' `define_hatchery_args()` returns a length `nstocks` of hatchery parameters, in-river removals, and behavior of hatchery-origin
#' fish in the freshwater environment (fecundity, reproductive success, etc.)
#' @keywords internal
define_hatchery_args <- function(SOM) {
  ns <- length(SOM@Bio)

  output_s <- lapply(1:ns, function(s) {

    Hatchery <- SOM@Hatchery[[s]]

    egg_yearling <- ifelse(sum(Hatchery@n_yearling) > 0, sum(Hatchery@n_yearling)/Hatchery@s_egg_smolt, 0)
    egg_subyearling <- ifelse(sum(Hatchery@n_subyearling) > 0, sum(Hatchery@n_subyearling)/Hatchery@s_egg_subyearling, 0)
    egg_target <- egg_yearling + egg_subyearling

    if (egg_target > 0) {
      p_yearling <- Hatchery@n_yearling/sum(Hatchery@n_yearling, Hatchery@n_subyearling) # Vector by release strategy
      p_subyearling <- Hatchery@n_subyearling/sum(Hatchery@n_yearling, Hatchery@n_subyearling) # Vector by release strategy
    } else {
      p_yearling <- p_subyearling <- 0
    }

    output <- list(
      egg_target = egg_target,
      pIRC_NOS = Hatchery@pIRC_NOS
    )

    has_strays <- any(SOM@stray[-s, s] > 0) || sum(Hatchery@stray_external)

    if (egg_target > 0) {
      output_with_hatchery <- list(
        f_brood = Hatchery@f_brood,
        pmax_esc = Hatchery@pmax_esc,
        ptarget_NOB = Hatchery@ptarget_NOB,
        pmax_NOB = Hatchery@pmax_NOB,
        brood_import = Hatchery@brood_import,

        phatchery = Hatchery@phatchery,

        fec_brood = Hatchery@fec_brood,
        s_prespawn = Hatchery@s_prespawn,
        p_female = SOM@Bio[[s]]@p_female,

        p_yearling = p_yearling,
        p_subyearling = p_subyearling,

        s_yearling = Hatchery@s_egg_smolt,
        s_subyearling = Hatchery@s_egg_subyearling,
        s_sub_smolt = Hatchery@s_sub_smolt,
        s_year_smolt = Hatchery@s_year_smolt,

        yearling_DD = Hatchery@yearling_DD,
        subyearling_DD = Hatchery@subyearling_DD,

        pIRC_HOS = Hatchery@pIRC_HOS,
        gamma = Hatchery@gamma
      )

      output <- c(output, output_with_hatchery)

    } else if (has_strays) {

      output_with_strays <- list(
        pIRC_HOS = Hatchery@pIRC_HOS,
        gamma = Hatchery@gamma
      )
      output <- c(output, output_with_strays)

    }
    return(output)
  })

  return(output_s)
}

#' @name define_hatchery_args
#' @returns `define_habitat_args()` returns a list of \linkS4class{Habitat} objects.
define_habitat_args <- function(SOM) slot(SOM, "Habitat")

#' @name define_hatchery_args
#' @returns `define_fitness_args()` returns a length `nstocks` of fitness parameters.
define_fitness_args <- function(SOM) {
  ns <- length(SOM@Bio)

  output_s <- lapply(1:ns, function(s) {
    Hatchery <- SOM@Hatchery[[s]]

    do_hatchery <- sum(Hatchery@n_yearling, Hatchery@n_subyearling) > 0
    has_strays <- any(SOM@stray[-s, s] > 0) || sum(Hatchery@stray_external)
    has_HOS <- do_hatchery || has_strays
    do_fitness <- any(Hatchery@fitness_type == "Ford")

    output <- list(fitness_type = Hatchery@fitness_type)

    if (has_HOS && do_fitness) {
      output <- list(
        fitness_type = Hatchery@fitness_type,
        rel_loss = Hatchery@rel_loss,
        phenotype_variance = Hatchery@phenotype_variance,
        fitness_variance = Hatchery@fitness_variance,
        fitness_floor = Hatchery@fitness_floor,
        heritability = Hatchery@heritability,
        theta = Hatchery@theta
      )
    }
    return(output)
  })

  return(output_s)
}

#' @name define_hatchery_args
#' @returns `define_SRRpars_args()` returns a length `nstocks`, each of which is a data frame of stock-recruit parameters.
define_SRRpars <- function(SOM) {
  ns <- length(SOM@Bio)

  output_s <- lapply(1:ns, function(s) {
    df <- data.frame()

    if (!SOM@Habitat[[s]]@use_habitat) {
      Bio <- SOM@Bio[[s]]
      SRrel <- Bio@SRrel
      df <- data.frame(
        kappa = Bio@kappa,
        phi = Bio@phi,
        tau = Bio@tau,
        SRrel = SRrel
      )
      if (SRrel == "Ricker") {
        df$Smax <- Bio@Smax
      } else {
        df$capacity <- Bio@capacity
      }
    }
    return(df)
  })

  return(output_s)
}
