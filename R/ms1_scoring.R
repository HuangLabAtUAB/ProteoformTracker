# MS1 resolvability and envelope-crowding scoring.
# Ties together the resolving-power model (R/resolving_power.R) and charge-
# envelope prediction (R/charge_envelope.R) into the pairwise verdict and
# multi-proteoform crowding check described in the design spec, section 3.

DEFAULT_SAFETY_MARGIN <- 1.75 # spec recommends 1.5-2x over DeltaM_FWHM

#' A proteoform's own best-case (smallest) mass-domain FWHM, from its
#' predicted charge-state envelope. Shared by ms1_resolvability() and
#' search_confounding_proteins() so both use the same definition of "how
#' close is too close" for a given target.
.best_case_fwhm <- function(proteoform, mode, average, r_ref, mz_ref, z_range_override = NULL) {
  mass <- proteoform_mass(proteoform, average = average)$mass
  envelope <- predict_charge_envelope(proteoform$sequence, mass, mode = mode, z_range_override = z_range_override)
  fwhm_tbl <- fwhm_by_charge_state(mass, envelope$z, r_ref = r_ref, mz_ref = mz_ref)
  best_idx <- attr(fwhm_tbl, "best")
  list(mass = mass, best_fwhm = fwhm_tbl$fwhm_mass[best_idx], best_z = fwhm_tbl$z[best_idx], fwhm_table = fwhm_tbl)
}

#' MS1 resolvability verdict for a candidate pair (target vs. a relevant
#' isoform, or target vs. a confounding protein).
#'
#' Predicts the target's charge-state envelope, takes the best (smallest)
#' mass-domain FWHM across that envelope, and compares
#' best-case ΔM_FWHM x safety_margin against the pair's actual Δmass.
#'
#' Separately (per the design spec) flags `envelope_interleave_risk`: above
#' ~25-30 kDa, isotope envelopes themselves widen enough that even a
#' perfectly resolving instrument may not cleanly separate close
#' proteoforms. This is computed, not a hardcoded mass cutoff -- via the
#' target's own real, exact-composition isotope pattern
#' (proteoform_isotope_pattern(), R/mass_calculation.R, summarized by
#' isotope_envelope_stats(), R/isotope_envelope.R -- NOT the Averagine
#' approximation this used to call, now that the target's real sequence is
#' right there), risk is flagged whenever the pair's actual Δmass is smaller
#' than the width of the isotope envelope itself: even though each
#' individual isotope peak may be instrumentally well-resolved, the two
#' proteoforms' isotope combs overlap peak-for-peak across most of their
#' span, so a given peak can't be unambiguously assigned to one proteoform
#' vs the other. This can trip at masses below 25-30 kDa for small-Δmass
#' pairs, and not trip above it for large-Δmass pairs -- consistent with the
#' spec's caveat but not reducible to a single mass threshold.
#'
#' @param target,candidate proteoform objects (see proteoform_schema.R)
#' @param mode "denatured" or "native"
#' @param average use average mass instead of monoisotopic
#' @param r_ref,mz_ref Orbitrap resolving-power settings
#' @param safety_margin multiplier applied to best-case ΔM_FWHM before
#'   comparing to actual Δmass (spec: 1.5-2x)
#' @param z_range_override NULL (default), or c(z_min, z_max) passed through
#'   to predict_charge_envelope() for the target's own envelope -- see that
#'   function's docs. Never applied to the candidate, which only needs its
#'   mass here, not its own envelope.
#' @return list with masses, delta_mass, best charge state/FWHM, verdict,
#'   isotope envelope stats, envelope_interleave_risk flag, and the full
#'   per-charge-state FWHM table
ms1_resolvability <- function(target, candidate, mode = c("denatured", "native"),
                               average = FALSE, r_ref = 120000, mz_ref = 200,
                               safety_margin = DEFAULT_SAFETY_MARGIN,
                               z_range_override = NULL) {
  mode <- match.arg(mode)
  if (!inherits(target, "proteoform") || !inherits(candidate, "proteoform")) {
    stop("ms1_resolvability() requires proteoform objects")
  }

  candidate_mass <- proteoform_mass(candidate, average = average)$mass
  target_fwhm <- .best_case_fwhm(target, mode, average, r_ref, mz_ref, z_range_override = z_range_override)
  target_mass <- target_fwhm$mass
  delta_mass <- abs(target_mass - candidate_mass)

  fwhm_tbl <- target_fwhm$fwhm_table
  best_fwhm <- target_fwhm$best_fwhm
  best_z <- target_fwhm$best_z

  verdict <- if (delta_mass >= safety_margin * best_fwhm) {
    "resolvable"
  } else if (delta_mass >= best_fwhm) {
    "marginal"
  } else {
    "not-resolvable"
  }

  isotope_envelope <- isotope_envelope_stats(proteoform_isotope_pattern(target, average = average))

  list(
    target_id = target$id,
    candidate_id = candidate$id,
    target_mass = target_mass,
    candidate_mass = candidate_mass,
    delta_mass = delta_mass,
    best_charge_state = best_z,
    best_fwhm_mass = best_fwhm,
    safety_margin = safety_margin,
    verdict = verdict,
    isotope_envelope_mean_shift = isotope_envelope$mean_shift,
    isotope_envelope_fwhm = isotope_envelope$fwhm,
    envelope_interleave_risk = delta_mass < isotope_envelope$fwhm,
    fwhm_table = fwhm_tbl,
    mode = mode
  )
}

#' Select mass-domain confounding-protein candidates from the offline
#' reference-proteome mass index (R/reference_proteome_index.R), using a
#' search window derived from the target's own resolving-power model rather
#' than a fixed Da value -- the same "how close is too close" definition
#' ms1_resolvability() uses to call a pair marginal/not-resolvable, so a
#' candidate surfaced by this search is, by construction, never going to
#' independently score as cleanly "resolvable" against the target.
#'
#' This is the mass-domain half of confounding-protein selection. It will
#' not surface a candidate whose own mass is far from the target's but whose
#' charge-state peaks still collide with the target's in m/z (see
#' R/mz_collision_index.R for that case).
#'
#' @param target proteoform object
#' @param mass_index reference-proteome mass index (from
#'   build_/load_reference_mass_index())
#' @param mode "denatured" or "native"
#' @param average use average mass instead of monoisotopic
#' @param r_ref,mz_ref Orbitrap resolving-power settings
#' @param safety_margin multiplier applied to best-case ΔM_FWHM to size the
#'   search window (spec: 1.5-2x)
#' @param exclude_id id to exclude from results (defaults to the target's
#'   own id, in case it is itself part of the reference proteome)
#' @param z_range_override NULL (default), or c(z_min, z_max) applied to the
#'   target's own envelope only -- see predict_charge_envelope()'s docs.
#' @return list(window_da, best_fwhm_mass, best_charge_state, candidates)
search_confounding_proteins <- function(target, mass_index, mode = c("denatured", "native"),
                                         average = FALSE, r_ref = 120000, mz_ref = 200,
                                         safety_margin = DEFAULT_SAFETY_MARGIN,
                                         exclude_id = target$id, z_range_override = NULL) {
  mode <- match.arg(mode)
  if (!inherits(target, "proteoform")) {
    stop("search_confounding_proteins() requires a proteoform object")
  }

  target_fwhm <- .best_case_fwhm(target, mode, average, r_ref, mz_ref, z_range_override = z_range_override)
  window_da <- safety_margin * target_fwhm$best_fwhm

  candidates <- query_confounding_proteins(
    mass_index, target_fwhm$mass,
    window_da = window_da, exclude_id = exclude_id
  )

  list(
    window_da = window_da,
    best_fwhm_mass = target_fwhm$best_fwhm,
    best_charge_state = target_fwhm$best_z,
    candidates = candidates
  )
}

#' Envelope-crowding check: predicted (m/z, charge) peaks from multiple
#' proteoforms, flagging any pair of peaks from *different* proteoforms
#' whose m/z falls within one resolvable window of each other. Run against
#' both the relevant-isoform set and the confounding-protein set.
#'
#' Unlike ms1_resolvability() (mass domain, one target vs. one candidate),
#' this compares directly in the m/z domain across every populated charge
#' state of every proteoform supplied -- the scenario a pairwise Δmass check
#' alone cannot see (different charge states of different-mass proteins
#' landing on the same m/z).
#'
#' @param proteoforms named list of proteoform objects (names used as ids
#'   in the output if the proteoform's own $id is not unique)
#' @param mode "denatured" or "native"
#' @param average use average mass instead of monoisotopic
#' @param r_ref,mz_ref Orbitrap resolving-power settings
#' @param safety_margin multiplier applied to the FWHM window before
#'   flagging a pair as crowded
#' @param z_range_override NULL (default), or c(z_min, z_max) applied
#'   uniformly to every proteoform's own envelope -- see
#'   predict_charge_envelope()'s docs.
#' @return list(peaks = data.frame of every predicted peak, flags =
#'   data.frame of flagged cross-proteoform peak pairs)
envelope_crowding_check <- function(proteoforms, mode = c("denatured", "native"),
                                     average = FALSE, r_ref = 120000, mz_ref = 200,
                                     safety_margin = 1.0, z_range_override = NULL) {
  mode <- match.arg(mode)
  if (!is.list(proteoforms) || !all(vapply(proteoforms, inherits, logical(1), "proteoform"))) {
    stop("envelope_crowding_check() requires a list of proteoform objects")
  }

  peaks <- do.call(rbind, lapply(proteoforms, function(p) {
    mass <- proteoform_mass(p, average = average)$mass
    envelope <- predict_charge_envelope(p$sequence, mass, mode = mode, z_range_override = z_range_override)
    envelope$id <- p$id
    envelope$mass <- mass
    envelope$fwhm_mz <- fwhm_mz(envelope$mz, r_ref = r_ref, mz_ref = mz_ref)
    envelope
  }))
  rownames(peaks) <- NULL

  n <- nrow(peaks)
  flags <- list()
  if (n >= 2) {
    for (i in seq_len(n - 1)) {
      for (j in seq((i + 1), n)) {
        if (peaks$id[i] == peaks$id[j]) next # only cross-proteoform crowding
        window <- safety_margin * max(peaks$fwhm_mz[i], peaks$fwhm_mz[j])
        distance <- abs(peaks$mz[i] - peaks$mz[j])
        if (distance <= window) {
          flags[[length(flags) + 1]] <- data.frame(
            id1 = peaks$id[i], z1 = peaks$z[i], mz1 = peaks$mz[i],
            id2 = peaks$id[j], z2 = peaks$z[j], mz2 = peaks$mz[j],
            distance = distance, window = window
          )
        }
      }
    }
  }

  flags_df <- if (length(flags) > 0) do.call(rbind, flags) else {
    data.frame(
      id1 = character(0), z1 = integer(0), mz1 = numeric(0),
      id2 = character(0), z2 = integer(0), mz2 = numeric(0),
      distance = numeric(0), window = numeric(0)
    )
  }
  rownames(flags_df) <- NULL

  list(peaks = peaks, flags = flags_df)
}
