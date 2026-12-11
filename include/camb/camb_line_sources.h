#ifndef CAMB_LINE_SOURCES_H
#define CAMB_LINE_SOURCES_H

#include <camb/camb_time_evolution.h>
#include <camb/camb_window_sampling.h>

/** Shared 21 cm gas state and one set of time weights per observing band. */
typedef struct camb_line_grid camb_line_grid_t;

/** Sample the gas and normalize the 21 cm selections on the common time axis.
 * @param history Flat thermal history with residual RECFAST ionization and the spin spline.
 * @param grid Sampled redshift windows, borrowed until camb_line_grid_free().
 * @return Owned line grid, or NULL if the bands could not be resolved.
 */
camb_line_grid_t* camb_line_grid_create(const cmb_history_t* history, const camb_sampling_t* grid);

/** Release the line grid and all its band weights.
 * @param lines Owned grid, or NULL.
 */
void camb_line_grid_free(camb_line_grid_t* lines);

/** Interpolated emission and velocity weights for the reionization hierarchy. */
typedef struct {
  real_t brightness, radiation, velocity, velocity_dot;
  real_t normalization; /**< Mean brightness in mK for fractional spectra, otherwise one. */
} camb_line_emission_t;

/** Sample the three source splines of a single reionization band.
 * @param lines Prepared grid with one hydrogen band.
 * @param eta Conformal time in Mpc.
 * @param emission Output weights in mK before power normalization.
 * @return Nonzero inside the emission or scattering interval, zero elsewhere.
 */
int camb_line_emission_at(const camb_line_grid_t* lines, real_t eta, camb_line_emission_t* emission);

/** Evaluate the three local line transfers at one requested matter epoch.
 * @param history Residual ionization and spin-temperature splines.
 * @param sample Scalar mode at the requested time, including gas perturbations.
 * @param k Physical wavenumber in inverse Mpc.
 * @param terms Line flags. CAMB_21CM_FRACTIONAL_POWER selects fractional brightness.
 * @param out Raw line transfers, in mK or fractional brightness before division by k².
 * @return Zero for finite transfers, nonzero on invalid data or an undefined fractional normalization.
 */
int camb_line_transfer(const cmb_history_t* history, const camb_time_sample_t* sample, real_t k, unsigned terms,
                       camb_21cm_brightness_transfer_t* out);

/** Assemble the scalar 21 cm source, including velocity distortions in flat space.
 * @param lines Line temperatures, optical depths and selection weights.
 * @param field Index of this band among all redshift windows.
 * @param offset Time index relative to the first redshift window sample.
 * @param s Synchronous-gauge scalar solution at this time.
 * @param k Physical wavenumber in inverse Mpc.
 * @return Brightness per conformal Mpc in mK or fractional units, or NaN on failure.
 */
real_t camb_line_source(const camb_line_grid_t* lines, size_t field, size_t offset, const camb_time_sample_t* s,
                        real_t k);

#endif
