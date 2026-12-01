# Charge-state envelope and signal-to-noise modeling.
# No trained forward-simulation model is wired in yet (UniDec is the
# upgrade path, see Phase 4 in the design spec) -- these are literature-
# grounded heuristics, clearly approximate, sufficient to drive Phase 2
# scoring and visualization.

#' Count sequence-derivable protonatable basic sites (Arg, Lys, plus the
#' free N-terminal amine). Used as the charge-state ceiling for small
#' denatured proteoforms, where the spec calls for a ceiling that "tracks
#' basic-residue count."
#'
#' @param sequence amino acid sequence
#' @param include_n_terminal_amine count the free N-terminal amine as an
#'   additional protonatable site (default TRUE)
basic_residue_count <- function(sequence, include_n_terminal_amine = TRUE) {
  chars <- strsplit(toupper(sequence), "")[[1]]
  count <- sum(chars %in% c("R", "K"))
  if (include_n_terminal_amine) count <- count + 1
  max(count, 1)
}

#' Rayleigh-limit charge-state ceiling: z ~= 0.0778 * sqrt(mass), the
#' de la Mora (2000) scaling relating maximum native ESI charge to a
#' droplet-like surface-area/mass relationship. Applies above ~40 kDa
#' (denatured) or generally under native-like conditions, per spec.
#'
#' @param mass neutral mass, Da
rayleigh_charge_ceiling <- function(mass) {
  max(1, floor(0.0778 * sqrt(mass)))
}

#' Charge-state ceiling for a proteoform, following the spec's rule:
#' denaturing (any mass) -> basic-residue-count-derived; native-like ->
#' Rayleigh-limit relationship.
#'
#' Previously switched to the Rayleigh relationship above ~40 kDa even in
#' denatured mode. That was wrong: the de la Mora (2000) Rayleigh relation
#' is calibrated against NATIVE ESI (a compact, folded, droplet-like
#' particle at the Rayleigh fission limit) and systematically
#' UNDERestimates achievable charge for a denatured (unfolded, extended)
#' protein of the same mass, which exposes far more basic residues to
#' protonation than its folded conformation would. Caught via Bioinformatics
#' peer review (Reviewer 2): their own test of two >40 kDa proteins found
#' predicted ions clustering above m/z 2,000 at low charge, while observed
#' ions fell between m/z 600-2,000 at higher charge -- exactly the
#' direction this mechanism predicts. Denatured charge states now scale
#' with basic-residue count at every mass, matching the <=40kDa case this
#' file already used; Rayleigh is reserved strictly for native mode, where
#' it's actually literature-supported.
#'
#' @param sequence amino acid sequence
#' @param mass neutral mass, Da (unused in denatured mode, kept for a
#'   uniform signature with the native branch)
#' @param mode "denatured" or "native"
charge_state_ceiling <- function(sequence, mass, mode = c("denatured", "native")) {
  mode <- match.arg(mode)
  if (mode == "denatured") {
    basic_residue_count(sequence)
  } else {
    rayleigh_charge_ceiling(mass)
  }
}

#' Predict a plausible charge-state envelope for a proteoform: which charge
#' states are populated, and their relative (not absolute) intensities.
#'
#' Heuristic Gaussian-shaped envelope over [z_min, ceiling], not a forward
#' simulation. Denatured envelopes are modeled broader and peaked lower
#' relative to their ceiling (more uniform accessibility when unfolded);
#' native envelopes narrower and peaked closer to their (lower) ceiling.
#' Flag as approximate in the UI -- Phase 4 validates against UniDec.
#'
#' Validated post-hoc (see manuscript revision) against real published
#' top-down spectra for reference standards spanning 29-68 kDa: the >40 kDa
#' ceiling bug is fixed (see charge_state_ceiling()), but a smaller,
#' systematic shape gap remains even for already-correct masses -- the
#' predicted range tends to be broader than, and shifted toward lower
#' charge/higher m/z than, the real observed envelope. z_range_override
#' exists so a user can correct for this directly from their own prior data
#' (a previous run, a published spectrum, instrument experience) rather
#' than wait on a fully recalibrated shape model.
#'
#' @param sequence amino acid sequence
#' @param mass neutral mass, Da (mono or average, caller's choice -- must be
#'   consistent with how R(m/z)/FWHM are computed downstream)
#' @param mode "denatured" or "native"
#' @param z_range_override NULL (default: use the modeled ceiling, exactly
#'   as before this parameter existed), or a length-2 integer vector
#'   c(z_min, z_max) that replaces the modeled [z_min, ceiling] range
#'   entirely. Both ends must be supplied together; z_max must exceed
#'   z_min. The override path intentionally uses its own independent
#'   peak-shape placement (see below) rather than reusing the default
#'   path's ceiling-relative fractions, so supplying the model's own
#'   computed range back as an override is not guaranteed to exactly
#'   reproduce the default path's output.
#' @return data.frame(z, mz, relative_intensity), relative_intensity peak-normalized to 1
predict_charge_envelope <- function(sequence, mass, mode = c("denatured", "native"),
                                     z_range_override = NULL) {
  mode <- match.arg(mode)

  if (!is.null(z_range_override)) {
    if (length(z_range_override) != 2 || anyNA(z_range_override) ||
        z_range_override[2] <= z_range_override[1] || z_range_override[1] < 1) {
      stop("z_range_override must be a length-2 vector c(z_min, z_max) with z_max > z_min >= 1")
    }
    z_min <- as.integer(round(z_range_override[1]))
    ceiling <- as.integer(round(z_range_override[2]))
    # Independent of the default path below: center the peak at the
    # user-specified range's own midpoint-ish position, using the same
    # denatured/native relative peak position (0.75 / 0.9 of the span)
    # and width fractions as the default path, but applied to [z_min,
    # ceiling] directly since there's no separate "ceiling" concept here.
    span <- ceiling - z_min
    if (mode == "denatured") {
      z_peak <- z_min + 0.75 * span
      spread <- max(0.25 * span, 1)
    } else {
      z_peak <- z_min + 0.9 * span
      spread <- max(0.12 * span, 1)
    }
  } else {
    ceiling <- charge_state_ceiling(sequence, mass, mode)
    if (mode == "denatured") {
      z_min <- max(1, round(0.35 * ceiling))
      z_peak <- 0.75 * ceiling
      spread <- max(0.25 * ceiling, 1)
    } else {
      z_min <- max(1, round(0.65 * ceiling))
      z_peak <- 0.9 * ceiling
      spread <- max(0.12 * ceiling, 1)
    }
    z_min <- min(z_min, ceiling)
  }

  z <- z_min:ceiling
  intensity <- exp(-0.5 * ((z - z_peak) / spread)^2)
  intensity <- intensity / max(intensity)

  data.frame(z = z, mz = mz_for_charge(mass, z), relative_intensity = intensity)
}

#' Relative, normalized S/N penalty as mass increases, against a
#' user-supplied baseline mass (their own reference protein/instrument
#' setup). NOT an absolute intensity or detectability prediction -- absolute
#' signal depends on sample loading/instrument sensitivity this tool can't
#' know. Denaturing conditions are modeled with faster S/N decay than
#' native (signal divides across more charge states and a wider isotope
#' envelope as mass increases; the effect is stronger when denatured).
#'
#' @param mass neutral mass of the proteoform being scored, Da
#' @param baseline_mass mass of the user's reference protein (S/N == 1 there)
#' @param mode "denatured" or "native"
#' @return relative penalty; 1 at baseline_mass, below 1 as mass grows past it
sn_relative_penalty <- function(mass, baseline_mass, mode = c("denatured", "native")) {
  mode <- match.arg(mode)
  decay_exponent <- if (mode == "denatured") 1.0 else 0.5
  (baseline_mass / mass)^decay_exponent
}

#' Of a proteoform's own predicted total ion population across every
#' modeled charge state, what fraction sits in the single charge state an
#' instrument would actually isolate for MS2 (the tallest/most populated
#' one) -- i.e. how much signal a real precursor-isolation window captures
#' versus how much is left behind in every other charge state.
#'
#' Directly answers the physical limitation Bioinformatics peer review
#' (Reviewer 1, comment 1) raised: "when isolating a single charge state
#' for fragmentation, you are throwing away the bulk of your signal." A
#' broad envelope (large denatured protein, many comparably-populated
#' charge states) gives a low fraction; a narrow one (small protein,
#' concentrated envelope) gives a high fraction. This is a property of the
#' envelope's own SHAPE (already modeled) -- a different, complementary
#' axis from sn_relative_penalty() above, which instead compares absolute
#' signal magnitude ACROSS proteins of different mass.
#'
#' @param envelope output of predict_charge_envelope(): data.frame(z, mz,
#'   relative_intensity)
#' @return list(best_z, fraction) -- fraction in (0, 1]
ms1_isolation_efficiency <- function(envelope) {
  best_idx <- which.max(envelope$relative_intensity)
  list(
    best_z = envelope$z[best_idx],
    fraction = envelope$relative_intensity[best_idx] / sum(envelope$relative_intensity)
  )
}
