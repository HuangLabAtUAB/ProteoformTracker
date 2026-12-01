test_that("basic_residue_count counts R/K plus N-terminal amine", {
  # 2x K, 1x R -> 3 basic residues + 1 N-term amine = 4
  expect_equal(basic_residue_count("MAGCKRK"), 4)
  expect_equal(basic_residue_count("MAGCKRK", include_n_terminal_amine = FALSE), 3)
})

test_that("basic_residue_count floors at 1 for sequences with no basic residues", {
  expect_equal(basic_residue_count("AGCST", include_n_terminal_amine = FALSE), 1)
})

test_that("rayleigh_charge_ceiling scales with sqrt(mass)", {
  z_small <- rayleigh_charge_ceiling(16000)
  z_large <- rayleigh_charge_ceiling(64000) # 4x mass -> 2x ceiling
  expect_equal(z_large, 2 * z_small, tolerance = 1)
})

test_that("charge_state_ceiling uses basic-residue count for small denatured proteoforms", {
  seq <- "MAGCKRKAGCKRK" # several basic residues
  ceiling_denatured <- charge_state_ceiling(seq, mass = 16000, mode = "denatured")
  expect_equal(ceiling_denatured, basic_residue_count(seq))
})

test_that("charge_state_ceiling uses basic-residue count above 40 kDa too, if denatured", {
  # Rayleigh (native-calibrated) would underestimate a denatured large
  # protein's charge -- see charge_state_ceiling()'s doc comment.
  seq <- "MAGCKRKAGCKRK"
  ceiling_large <- charge_state_ceiling(seq, mass = 80000, mode = "denatured")
  expect_equal(ceiling_large, basic_residue_count(seq))
})

test_that("charge_state_ceiling uses Rayleigh limit for native mode regardless of size", {
  seq <- "MAGCKRKAGCKRK"
  ceiling_native <- charge_state_ceiling(seq, mass = 16000, mode = "native")
  expect_equal(ceiling_native, rayleigh_charge_ceiling(16000))
})

test_that("predict_charge_envelope returns a peak-normalized intensity envelope", {
  seq <- paste(rep("MAGCKRK", 20), collapse = "")
  mass <- 16000
  envelope <- predict_charge_envelope(seq, mass, mode = "denatured")
  expect_true(all(c("z", "mz", "relative_intensity") %in% names(envelope)))
  expect_equal(max(envelope$relative_intensity), 1)
  expect_true(all(envelope$z >= 1))
  expect_true(all(diff(envelope$z) == 1)) # contiguous charge states
})

test_that("native envelopes are narrower than denatured envelopes for the same proteoform", {
  seq <- paste(rep("MAGCKRK", 20), collapse = "")
  mass <- 16000
  denatured <- predict_charge_envelope(seq, mass, mode = "denatured")
  native <- predict_charge_envelope(seq, mass, mode = "native")
  expect_lt(nrow(native), nrow(denatured))
})

test_that("sn_relative_penalty equals 1 at the baseline mass and decreases as mass grows", {
  expect_equal(sn_relative_penalty(10000, baseline_mass = 10000, mode = "denatured"), 1)
  expect_lt(sn_relative_penalty(20000, baseline_mass = 10000, mode = "denatured"), 1)
})

test_that("sn_relative_penalty decays faster under denatured than native conditions", {
  denatured_penalty <- sn_relative_penalty(40000, baseline_mass = 10000, mode = "denatured")
  native_penalty <- sn_relative_penalty(40000, baseline_mass = 10000, mode = "native")
  expect_lt(denatured_penalty, native_penalty)
})

test_that("z_range_override is NULL by default and leaves the modeled envelope unchanged", {
  seq <- "MAGCKRKAGCKRK"
  default_env <- predict_charge_envelope(seq, mass = 80000, mode = "denatured")
  explicit_null_env <- predict_charge_envelope(seq, mass = 80000, mode = "denatured", z_range_override = NULL)
  expect_equal(default_env, explicit_null_env)
})

test_that("z_range_override replaces the modeled [z_min, ceiling] range exactly", {
  seq <- "MAGCKRKAGCKRK"
  env <- predict_charge_envelope(seq, mass = 67959.43, mode = "denatured", z_range_override = c(26, 75))
  expect_equal(min(env$z), 26)
  expect_equal(max(env$z), 75)
})

test_that("z_range_override rejects an invalid (max <= min) range", {
  seq <- "MAGCKRKAGCKRK"
  expect_error(
    predict_charge_envelope(seq, mass = 80000, mode = "denatured", z_range_override = c(50, 10)),
    "z_range_override"
  )
})

test_that("z_range_override rejects a z_min below 1", {
  seq <- "MAGCKRKAGCKRK"
  expect_error(
    predict_charge_envelope(seq, mass = 80000, mode = "denatured", z_range_override = c(0, 10)),
    "z_range_override"
  )
})

test_that("ms1_isolation_efficiency picks the tallest charge state and normalizes by the full envelope's total", {
  envelope <- data.frame(z = c(10, 11, 12), mz = c(1000, 900, 850), relative_intensity = c(0.5, 1.0, 0.25))
  result <- ms1_isolation_efficiency(envelope)
  expect_equal(result$best_z, 11)
  expect_equal(result$fraction, 1.0 / (0.5 + 1.0 + 0.25))
})

test_that("ms1_isolation_efficiency is 1.0 for a single-charge-state envelope", {
  envelope <- data.frame(z = 15, mz = 1200, relative_intensity = 1.0)
  result <- ms1_isolation_efficiency(envelope)
  expect_equal(result$best_z, 15)
  expect_equal(result$fraction, 1.0)
})

test_that("ms1_isolation_efficiency is lower for a broader envelope than a narrower one of the same shape", {
  narrow <- predict_charge_envelope("MAGCKRKAGCKRK", mass = 20000, mode = "denatured")
  broad <- predict_charge_envelope("MAGCKRKAGCKRK", mass = 20000, mode = "denatured", z_range_override = c(5, 100))
  expect_lt(ms1_isolation_efficiency(broad)$fraction, ms1_isolation_efficiency(narrow)$fraction)
})
