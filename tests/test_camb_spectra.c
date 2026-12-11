/* Exact finite-band integrals, independent of the Boltzmann hierarchy. */
#include <flow_real_io.h>
#include "test_cases.h"
#include <camb/camb_spectra.h>
#include <equations.h>
#include <stdio.h>

static const real_t cmb_kelvin = REAL_C(2.7255);
static const real_t relative_tolerance = REAL_C(3.e-14);
enum { band_size = 101, test_ell = 20, minimum_nodes = 3 };

static int matches(real_t value, real_t target)
{
  if (real_fabs(value - target) <= relative_tolerance * real_fabs(target))
    return 1;
  fprintf(stderr, "Power %s, expected %s\n", REAL_TEXT(value),
	  REAL_TEXT(target));
  return 0;
}

static int scalar_integral(void)
{
  const real_t k_start = REAL_C(.001), log_range = 4.,
	       amplitude = REAL_C(1.e-9), ratio = 2.;
  real_t k[band_size];
  transfer_power_t power[band_size];
  camb_mode_transfer_t transfer[band_size];
  camb_matter_amplitude_t lens[band_size];
  camb_power_grid_t grid = {0};
  angular_result_t out;
  camb_lensing_power_t potential;
  int rc = 1;
  for (size_t i = 0; i < band_size; ++i) {
    real_t x = log_range * i / (band_size - 1);
    k[i] = k_start * real_exp(x);
    /* A primordial spectrum linear in log k is exactly integrated on both
     * grids. The inactive tensor entries are deliberately undefined. */
    real_t p = amplitude * (1. + x);
    power[i] = (transfer_power_t){ratio * p, NAN, p, NAN};
    transfer[i] = (camb_mode_transfer_t){.t = 1., .e = -.5};
    lens[i] = (camb_matter_amplitude_t){.lqc = 2., .gr = -1.};
  }
  if (camb_scalar_power_grid(0., k, power, band_size, &grid) ||
      camb_integrate_spectra(&grid, test_ell, cmb_kelvin, transfer, lens, &out,
			     &potential))
    goto done;
  real_t integral =
      4. * real_acos(-1.) * amplitude * log_range * (1. + .5 * log_range);
  real_t microkelvin = cmb_kelvin * 1.e6;
  real_t dl = test_ell * (test_ell + 1.) / (2. * real_acos(-1.)) * microkelvin *
	      microkelvin;
  if (!matches(out.lqc_cl.tt, ratio * integral) ||
      !matches(out.gr_cl.tt, integral) ||
      !matches(out.gr_cl.ee, .25 * integral) ||
      !matches(out.lqc_cl.te, -.5 * ratio * integral) || out.gr_cl.bb != 0. ||
      !matches(out.gr_dl.te, -.5 * integral * dl) ||
      !matches(out.lqc_dl.tt, ratio * integral * dl) ||
      !matches(out.model_change, ratio - 1.) ||
      !matches(potential.lqc_phi_phi, 4. * ratio * integral) ||
      !matches(potential.gr_phi_phi, integral) ||
      !matches(potential.cross.lqc_phi_t, 2. * ratio * integral) ||
      !matches(potential.cross.gr_phi_t, -integral) ||
      !matches(potential.cross.lqc_phi_e, -ratio * integral) ||
      !matches(potential.cross.gr_phi_e, .5 * integral) ||
      !(potential.grid_change < relative_tolerance &&
	out.grid_change < relative_tolerance &&
	out.gr_grid_change < relative_tolerance &&
	potential.gr_grid_change < relative_tolerance))
    goto done;
  /* An antisymmetric E transfer with constant T and initial power has
   * zero TE but the two quadratures differ on its E auto spectrum. */
  camb_power_grid_release(&grid);
  for (size_t i = 0; i < band_size; ++i) {
    power[i].scalar = power[i].gr_scalar = amplitude;
    transfer[i].e = REAL_C(2.) * i / (band_size - 1) - 1.;
  }
  if (camb_scalar_power_grid(0., k, power, band_size, &grid) ||
      camb_integrate_spectra(&grid, test_ell, cmb_kelvin, transfer, NULL, &out,
			     NULL) ||
      !(real_fabs(out.lqc_cl.te) < relative_tolerance * out.lqc_cl.tt) ||
      !(out.lqc_cl.ee > 0.) || !(out.grid_change > 0.) ||
      out.model_change != 0.)
    goto done;
  rc = 0;
done:
  camb_power_grid_release(&grid);
  return rc;
}

static int spin_integrals(void)
{
  const real_t k[] = {1., 2., 4.};
  const real_t amplitude = REAL_C(4.e-13);
  transfer_power_t tensor[minimum_nodes];
  camb_vector_power_t vector[minimum_nodes];
  camb_mode_transfer_t transfers[minimum_nodes];
  for (size_t i = 0; i < minimum_nodes; ++i) {
    tensor[i] = (transfer_power_t){NAN, amplitude, NAN, .5 * amplitude};
    vector[i] = (camb_vector_power_t){amplitude, .5 * amplitude};
    transfers[i] = (camb_mode_transfer_t){.t = .25, .e = .5, .b = .75};
  }
  const real_t integral =
      4. * real_acos(-1.) * real_log(k[minimum_nodes - 1] / k[0]) * amplitude;
  for (int use_vector = 0; use_vector <= 1; ++use_vector) {
    camb_power_grid_t grid = {0};
    angular_result_t row;
    int bad = use_vector
		  ? camb_vector_power_grid(k, vector, minimum_nodes, &grid)
		  : camb_tensor_power_grid(0., k, tensor, minimum_nodes, &grid);
    bad = bad || camb_integrate_spectra(&grid, test_ell, cmb_kelvin, transfers,
					NULL, &row, NULL);
    camb_power_grid_release(&grid);
    if (bad || !matches(row.lqc_cl.tt, .25 * .25 * integral) ||
	!matches(row.lqc_cl.ee, .5 * .5 * integral) ||
	!matches(row.lqc_cl.bb, .75 * .75 * integral) ||
	!matches(row.lqc_cl.te, .25 * .5 * integral) ||
	!matches(row.gr_cl.bb, .5 * row.lqc_cl.bb))
      return 1;
  }
  return 0;
}

static int curved_integrals(void)
{
  const transfer_power_t power[] = {
      {2., 2., 1., 1.}, {2., 2., 1., 1.}, {2., 2., 1., 1.}};
  const int ell = 3;
  const real_t solid_angle = 4. * real_acos(-1.);
  for (int tensor = 0; tensor <= 1; ++tensor) {
    real_t shift = tensor ? 3. : 1.;
    /* Closed q=3,4,5. The first regular harmonic vanishes at ell=3.
     * Open q=2,3,4 with half-weighted endpoints. */
    const real_t closed_k[] = {real_sqrt(9. - shift), real_sqrt(16. - shift),
			       real_sqrt(25. - shift)};
    const real_t open_k[] = {real_sqrt(4. + shift), real_sqrt(9. + shift),
			     real_sqrt(16. + shift)};
    const real_t closed = tensor ? REAL_C(13.) / 60. + REAL_C(22.) / 120.
				 : REAL_C(4.) / 15. + REAL_C(5.) / 24.;
    const real_t open =
	tensor ? REAL_C(7.) / 20. + REAL_C(12.) / 30. + REAL_C(19.) / 136.
	       : REAL_C(2.) / 10. + REAL_C(3.) / 10. + REAL_C(4.) / 34.;
    camb_mode_transfer_t transfer[minimum_nodes];
    for (size_t i = 0; i < minimum_nodes; ++i)
      transfer[i] =
	  (camb_mode_transfer_t){.t = 3., .e = -1., .b = tensor ? 2. : 0.};
    for (int is_open = 0; is_open <= 1; ++is_open) {
      camb_power_grid_t grid = {0};
      real_t curvature = is_open ? -1. : 1.;
      const real_t *k = is_open ? open_k : closed_k;
      real_t expected = solid_angle * (is_open ? open : closed);
      angular_result_t out;
      int failed = (tensor ? camb_tensor_power_grid : camb_scalar_power_grid)(
		       curvature, k, power, minimum_nodes, &grid) ||
		   camb_integrate_spectra(&grid, ell, cmb_kelvin, transfer,
					  NULL, &out, NULL);
      camb_power_grid_release(&grid);
      if (failed || !matches(out.gr_cl.tt, 9. * expected) ||
	  !matches(out.gr_cl.ee, expected) ||
	  !matches(out.lqc_cl.te, -6. * expected) ||
	  !matches(out.lqc_cl.bb, tensor ? 8. * expected : 0.) ||
	  !real_isnan(out.grid_change) || !real_isnan(out.gr_grid_change))
	return 1;
    }
  }
  return 0;
}

static int evanescent_tail(void)
{
  const real_t k[] = {1., real_sqrt(2.), 2.};
  const transfer_power_t power[] = {
      {1., 0., 1., 0.}, {1., 0., 1., 0.}, {1., 0., 1., 0.}};
  /* This transfer is so small that squaring E rounds before TE. */
  const real_t smallest_amplitude = real_sqrt(REAL_TRUE_MIN);
  const camb_mode_transfer_t tail = {
      .t = 0x1.f6fe6ce97c021p+11 * smallest_amplitude,
      .e = 0x1.78852d0ff33f4p+0 * smallest_amplitude};
  const camb_mode_transfer_t transfers[] = {tail, tail, tail};
  camb_power_grid_t grid = {0};
  angular_result_t out;
  int failed = camb_scalar_power_grid(0., k, power, minimum_nodes, &grid) ||
	       camb_integrate_spectra(&grid, test_ell, cmb_kelvin, transfers,
				      NULL, &out, NULL);
  camb_power_grid_release(&grid);
  return failed || !(out.lqc_cl.tt > 0. && out.lqc_cl.tt < REAL_MIN) ||
	 real_fabs(out.lqc_cl.te) >
	     real_sqrt(out.lqc_cl.tt) * real_sqrt(out.lqc_cl.ee);
}

static int invalid_inputs(void)
{
  const real_t k[] = {1., 2., 4.};
  const real_t repeated[] = {1., 2., 2.};
  const real_t off_lattice[] = {real_sqrt(8.), real_sqrt(15.), real_sqrt(26.)};
  const real_t skipped[] = {real_sqrt(8.), real_sqrt(15.), real_sqrt(35.)};
  transfer_power_t power[] = {
      {1., 0., 1., 0.}, {1., 0., 1., 0.}, {1., 0., 1., 0.}};
  camb_power_grid_t grid = {0};
  camb_mode_transfer_t transfer[minimum_nodes] = {{0}};
  angular_result_t out = {.ell = test_ell};
  int rc = 1;
  if (!camb_scalar_power_grid(0., k, power, minimum_nodes - 1, &grid) ||
      !camb_scalar_power_grid(0., repeated, power, minimum_nodes, &grid) ||
      !camb_scalar_power_grid(1., off_lattice, power, minimum_nodes, &grid) ||
      !camb_scalar_power_grid(1., skipped, power, minimum_nodes, &grid) ||
      !camb_tensor_power_grid(-1., k, power, minimum_nodes, &grid))
    goto done;
  power[0].scalar = 0.;
  if (!camb_scalar_power_grid(0., k, power, minimum_nodes, &grid))
    goto done;
  power[0].scalar = 1.;
  power[0].tensor = -1.;
  if (!camb_tensor_power_grid(0., k, power, minimum_nodes, &grid) ||
      camb_scalar_power_grid(0., k, power, minimum_nodes, &grid))
    goto done;
  if (!camb_integrate_spectra(&grid, 1, cmb_kelvin, transfer, NULL, &out,
			      NULL) ||
      !camb_integrate_spectra(&grid, ANGULAR_GRID_MAX_ELL + 1, cmb_kelvin,
			      transfer, NULL, &out, NULL) ||
      !camb_integrate_spectra(&grid, test_ell, NAN, transfer, NULL, &out, NULL))
    goto done;
  transfer[1].e = NAN;
  if (!camb_integrate_spectra(&grid, test_ell, cmb_kelvin, transfer, NULL, &out,
			      NULL))
    goto done;
  transfer[1].e = REAL_MAX;
  if (!camb_integrate_spectra(&grid, test_ell, cmb_kelvin, transfer, NULL, &out,
			      NULL) ||
      out.ell != test_ell)
    goto done;
  transfer[1].e = 0.;
  rc = camb_integrate_spectra(&grid, ANGULAR_GRID_MAX_ELL, cmb_kelvin, transfer,
			      NULL, &out, NULL);
done:
  camb_power_grid_release(&grid);
  return rc;
}

int main(int argc, char **argv)
{
  const test_case_t cases[] = {
      TEST_CASE(scalar_integral), TEST_CASE(spin_integrals),
      TEST_CASE(curved_integrals), TEST_CASE(evanescent_tail),
      TEST_CASE(invalid_inputs)};
  return run_test_cases(argc, argv, cases, sizeof cases / sizeof cases[0]);
}
