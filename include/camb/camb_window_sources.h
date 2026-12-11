#ifndef CAMB_WINDOW_SOURCES_H
#define CAMB_WINDOW_SOURCES_H

#include <camb/camb_angular_transfer.h>
#include <camb/camb_line_sources.h>
#include <camb/camb_window_sampling.h>

/** Shared source kernels and a mode-major table of window sources.
 * The time axis starts at grid->windows->first_time. Each row has one
 * set of channels in a linear run and two sets for nonlinear growth. */
typedef struct {
  const camb_sampling_t* grid; /**< Borrowed until camb_window_sources_release. */
  size_t times, channels;
  struct camb_window_kernel* kernel; /**< Number count and convergence weights. */
  camb_line_grid_t* lines;           /**< Shared thermal response and band weights for 21 cm selections. */
  real_t* values;                    /**< [source k][time][channel], before the radial projection. */
} camb_window_sources_t;

/** Normalize the redshift distributions and build their time weights.
 * @param history Flat background and thermal grid used for sampling.
 * @param grid Scalar mesh with window support.
 * @param paired Nonzero for independent nonlinear rescalings of the two solutions.
 * @param out Empty table receiving owned storage on success.
 * @return Zero on success, nonzero for invalid support or allocation failure.
 */
int camb_window_sources_init(const cmb_history_t* history, const camb_sampling_t* grid, int paired,
                             camb_window_sources_t* out);

/** Release an initialized table, leaving its borrowed grid intact.
 * @param table Table to reset, or NULL.
 */
void camb_window_sources_release(camb_window_sources_t* table);

/** Project the density, velocity and metric of one mode onto all source weights.
 * @param table Initialized destination for this grid.
 * @param mode Index on the sparse source axis.
 * @param time Index on the full time axis.
 * @param sample Scalar evolution at this knot.
 * @return Zero on success or nonzero on invalid input or nonfinite sources.
 */
int camb_window_source_sample(camb_window_sources_t* table, size_t mode, size_t time, const camb_time_sample_t* sample);

/** Evolve scalar CMB, matter and window sources in the same pass.
 * @param cosmology Cosmological model.
 * @param history Prepared flat thermal history, including RECFAST spin temperatures for 21 cm windows.
 * @param sampling Scalar grid and optional window geometry.
 * @param condition Scalar initial condition or NULL for adiabatic.
 * @param workers Worker budget.
 * @param nonlinear Nonlinear growth model, or NULL. With 21 cm windows all selections must
 * share a center redshift. Their common growth correction leaves CMB sources linear.
 * @param sources Caller-owned scalar source table, indexed by source k and time.
 * @param output Optional requested matter transfer epochs.
 * @param windows Optional initialized window table for this sampling and growth model.
 * @return Zero on success, nonzero on failure. Discard incomplete rows on failure.
 */
int camb_scalar_window_sources(const cmb_cosmology_t* cosmology, const cmb_history_t* history,
                               const camb_sampling_t* sampling, const camb_scalar_initial_condition_t* condition,
                               unsigned workers, const camb_source_growth_t* nonlinear,
                               camb_sampled_transfer_t* sources, const camb_transfer_output_t* output,
                               camb_window_sources_t* windows);

#endif
