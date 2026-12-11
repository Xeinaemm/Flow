#ifndef CAMB_WINDOW_SAMPLING_H
#define CAMB_WINDOW_SAMPLING_H

#include <camb/camb_integrator.h>
#include <camb/camb_sampling.h>
#include <camb/camb_windows.h>

/** Conformal-time support for one redshift distribution. */
typedef struct {
  camb_redshift_window_t field;
  real_t start, end, peak_start, peak_end, distance, minimum_distance, sigma_time;
  real_t peak_density;          /**< Reference amplitude for a tabulated selection on the thermal grid. */
  real_t resolved_q;            /**< Highest radial wavenumber resolved at the sampled transition. */
  int switch_order;             /**< First sampled order at or beyond the Limber switch, capped at lmax. */
  int limber_ell;               /**< First order permitted to use the Limber integral. */
  size_t first_time, last_time; /**< Inclusive Limber knots on the full time axis. */
  size_t magnification;         /**< Additional source index, or zero when absent. */
} camb_window_support_t;

/** Sampling metadata for a set of windows. The number of internal sources
 * includes a magnification channel for each count sample that requests it. */
typedef struct camb_window_grid {
  size_t count, sources, first_time;
  size_t phi_start;          /**< Time knot at the recombination visibility peak. */
  real_t bessel_phase;       /**< Maximum q eta_0 for the explicit Bessel integral. */
  real_t kmax_boost;         /**< Extra radial support multiplier from KmaxBoost. */
  real_t counts_q, lens_q;   /**< Shared upper limits for density and lensing transfers, Mpc^-1. */
  real_t farthest, tail_ell; /**< Farthest non-lensing tracer distance and low-order projection extent. */
  int narrow;                /**< A line or narrow selection needs more low-order radial support. */
  camb_count_terms_t counts;
  int evolve_counts, limber, omit_cmb, omit_cmb_lensing;
  int has_21cm;        /**< Include gas temperature feedback in scalar evolution. */
  unsigned line_terms; /**< CAMB_21CM source flags, independent of the CMB fields. */
  camb_window_support_t support[];
} camb_window_grid_t;

/** Check that each magnification channel follows the primary windows exactly once.
 * @param windows Borrowed metadata for the sampled sources.
 * @return Nonzero for a consistent layout or zero on an invalid source index.
 */
int camb_window_layout_valid(const camb_window_grid_t* windows);

/** Evaluate the background at a window time.
 * @param history Prepared expansion history.
 * @param eta Conformal time in Mpc within the history.
 * @return Interpolated scale factor and conformal expansion rate.
 */
camb_expansion_t camb_window_expansion(const cmb_history_t* history, real_t eta);

/** Update the resolved radial ranges after determining the Limber switches.
 * @param grid Scalar sampling with source times and window geometry set.
 */
void camb_window_radial_limits(camb_sampling_t* grid);

/** Compute the radial limit for a window at one angular order.
 * @param grid Scalar sampling with window support.
 * @param window Selection being projected.
 * @param ell Angular order.
 * @return Maximum q in inverse Mpc that is resolved by this selection.
 */
real_t camb_window_resolved_q(const camb_sampling_t* grid, const camb_window_support_t* window, int ell);

/** Determine the required scalar phase before preparing the thermal grid.
 * @param history Background in a flat model.
 * @param options Gaussian window definitions.
 * @param lmax Highest scalar multipole needed.
 * @param accuracy CAMB accuracy boost.
 * @return Maximum k eta_0 required by any window, or NaN on invalid input.
 */
real_t camb_window_phase(const cmb_history_t* history, const camb_window_options_t* options, int lmax, real_t accuracy);

/** Merge recombination, late, reionization and optional window time intervals.
 * @param history Background with the mode range already set.
 * @param options Optional redshift windows on a flat scalar grid.
 * @param late Requested late-time spacing in Mpc.
 * @param grid Sampling with multipoles already set. Release with camb_sampling_release, including on failure.
 * @return Zero on success, nonzero on invalid data or allocation failure.
 */
int camb_source_time_axis(const cmb_history_t* history, const camb_window_options_t* options, real_t late,
                          camb_sampling_t* grid);

#endif
