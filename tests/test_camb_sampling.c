/* CAMB 1.6.6: linear variant of camb166.ini, l_max_scalar=300,
 * k_eta_max_scalar=800 (effective 1200), all three accuracy boosts=1.
 * Transfer peaks and spectra are direct ClTransferData and Set*Cls
 * exports. The independent BJL vectors call the upstream radial routine. */
#include <flow_real_io.h>
#include "test_cases.h"
#include <camb/camb_angular_transfer.h>
#include <camb/camb_bessel.h>
#include <camb/camb_lensing.h>
#include <equations.h>
#include <stdio.h>
#include <stdlib.h>
#include <string.h>

static const cmb_cosmology_t reference_model = {.hubble = REAL_C(67.4),
						.omega_b = REAL_C(.0224),
						.omega_c = REAL_C(.12),
						.tau = REAL_C(.054),
						.sum_mnu = REAL_C(.06),
						.neff = REAL_C(3.046),
						.helium_y = REAL_C(.245),
						.temperature = REAL_C(2.7255),
						.accuracy = 1.};
enum {
  input_max = 300,
  output_max = 200,
  requested_phase = 800,
  effective_phase = 1200,
  expected_multipoles = 43,
  expected_sources = 103,
  expected_wavenumbers = 707,
  expected_times = 557,
  expected_bessel_samples = 414,
  expected_spectra = 17,
  header_capacity = 160,
  workers = 3
};

static int compare(real_t value, real_t target, real_t scale, real_t tolerance,
		   int ell, const char *label)
{
  real_t error = real_fabs(value - target) / scale;
  if (error <= tolerance)
    return 0;
  fprintf(stderr, "%s ell=%d actual=%s expected=%s normalized error=%s\n",
	  label, ell, REAL_TEXT(value), REAL_TEXT(target), REAL_TEXT(error));
  return 1;
}

static int bessel_reference(void)
{
  const real_t absolute_tolerance = REAL_C(5.e-13);
  FILE *file = fopen(CAMB_BJL_INPUT, "r");
  char header[header_capacity];
  int rc = 1;
  if (!file)
    return 1;
  if (!fgets(header, sizeof header, file) || !strstr(header, "ell x j_ell"))
    goto done;
  for (size_t i = 0; i < expected_bessel_samples; ++i) {
    int ell;
    real_t x, reference;
    if (fscanf(file, "%d", &ell) != 1 || real_read(file, &x) ||
	real_read(file, &reference))
      goto done;
    /* CAMB's upward binary64 recurrence loses precision at j_6(1).
     * Bound the discrepancy against that export and independently require
     * the 1/13!! alternating series value at working precision. */
    if (ell == 6 && x == 1.) {
      const real_t series_value =
	  REAL_C(7.15693631008708557111663403500801402325593e-6);
      const real_t recurrence_error = REAL_C(6.30e-13);
      if (compare(camb_bessel_j(ell, x), series_value, series_value,
		  8. * REAL_EPSILON, ell, "regular expansion") ||
	  compare(camb_bessel_j(ell, x), reference, 1., recurrence_error, ell,
		  "BJL recurrence"))
	goto done;
      reference = series_value;
    }
    if (compare(camb_bessel_j(ell, x), reference, 1., absolute_tolerance, ell,
		"BJL") ||
	compare(camb_bessel_j(ell, -x), ell % 2 ? -reference : reference, 1.,
		absolute_tolerance, ell, "parity"))
      goto done;
  }
  char trailing;
  rc = fscanf(file, " %c", &trailing) != EOF || ferror(file) ||
       !real_isnan(camb_bessel_j(-1, 1.)) ||
       !real_isnan(camb_bessel_j(0, NAN)) || camb_bessel_j(0, 0.) != 1. ||
       camb_bessel_j(1, 0.) != 0.;
done:
  fclose(file);
  return rc;
}

static int prepare(cmb_history_t *history, camb_scalar_sampling_t *grid)
{
  const size_t count = policy_constants.cmb_history.standard_node_count;
  const size_t prefix = policy_constants.cmb_history.early_prefix_count;
  const real_t initial = policy_constants.cmb_history.minimum_initial_a;
  if (cmb_history_build_early(&reference_model, count, initial, prefix,
			      history))
    return 1;
  history->radiation = CAMB_RADIATION_CMB;
  real_t today = history->background[history->count - 1].eta;
  real_t accuracy = reference_model.accuracy;
  return cmb_history_set_mode_range(history, effective_phase / today,
				    accuracy) ||
	 camb_scalar_sampling(history, input_max, requested_phase, accuracy,
			      grid) ||
	 grid->source_k.count != expected_sources ||
	 grid->integration_k.count != expected_wavenumbers ||
	 grid->ell_count != expected_multipoles ||
	 grid->time.count != expected_times ||
	 grid->maximum_phase != effective_phase;
}

static int compare_transfers(FILE *file, const camb_scalar_sampling_t *grid,
			     const camb_scalar_transfer_t *transfer)
{
  const real_t k_tolerance = REAL_C(2.e-8), peak_tolerance = REAL_C(3.e-5);
  char header[header_capacity];
  if (!fgets(header, sizeof header, file) ||
      !strstr(header, "ell k_T T k_E E k_phi phi"))
    return 1;
  const camb_axis_t *axis = &grid->integration_k;
  enum { temperature, electric, phi, fields };
  for (size_t j = 0; j < grid->ell_count; ++j) {
    int ell;
    if (fscanf(file, "%d", &ell) != 1 || grid->ell[j] != ell)
      return 1;
    for (int field = 0; field < fields; ++field) {
      real_t k, ref;
      if (real_read(file, &k) || real_read(file, &ref))
	return 1;
      size_t i = 0;
      while (i + 1 < axis->count && real_fabs(k - axis->points[i + 1]) <
					real_fabs(k - axis->points[i]))
	++i;
      const camb_scalar_transfer_t *v = transfer + i * grid->ell_count + j;
      real_t actual = field == temperature ? v->temperature
		      : field == electric  ? v->electric
					   : v->phi;
      if (compare(axis->points[i], k, k, k_tolerance, ell, "k") ||
	  compare(actual, ref, real_fabs(ref), peak_tolerance, ell,
		  "transfer") ||
	  v->gr_phi != v->phi)
	return 1;
    }
  }
  return 0;
}

static int compare_spectra(FILE *file, const angular_result_t *spectra,
			   const camb_lensing_power_t *lensing,
			   const cmb_point_t *remapped)
{
  const real_t tolerance = REAL_C(6.e-5);
  char header[header_capacity];
  if (!fgets(header, sizeof header, file) ||
      !strstr(header, "ell TT EE TE PP PT PE lensed_TT"))
    return 1;
  enum { tt, ee, te, pp, pt, pe, ltt, lee, lbb, lte, fields };
  for (int j = 0; j < expected_spectra; ++j) {
    int ell;
    real_t ref[fields];
    if (fscanf(file, "%d", &ell) != 1 || ell < 2 || ell > output_max)
      return 1;
    for (int a = 0; a < fields; ++a)
      if (real_read(file, &ref[a]))
	return 1;
    const angular_result_t *r = spectra + ell - 2;
    const camb_lensing_power_t *p = lensing + ell - 2;
    const cmb_point_t *l = remapped + ell;
    real_t d = equation_cl_to_dl(ell),
	   lens = equation_lens_potential_weight(ell);
    real_t cross = real_sqrt(lens * d);
    real_t microkelvin = equation_cmb_microkelvin(reference_model.temperature);
    real_t scale = d / (microkelvin * microkelvin);
    real_t actual[fields] = {d * r->lqc_cl.tt,
			     d * r->lqc_cl.ee,
			     d * r->lqc_cl.te,
			     lens * p->lqc_phi_phi,
			     cross * p->cross.lqc_phi_t,
			     cross * p->cross.lqc_phi_e,
			     scale * l->tt,
			     scale * l->ee,
			     scale * l->bb,
			     scale * l->te};
    real_t norm[fields] = {ref[tt],
			   ref[ee],
			   real_sqrt(ref[tt] * ref[ee]),
			   ref[pp],
			   real_sqrt(ref[pp] * ref[tt]),
			   real_sqrt(ref[pp] * ref[ee]),
			   ref[ltt],
			   ref[lee],
			   real_fabs(ref[lbb]),
			   real_sqrt(ref[ltt] * ref[lee])};
    const char *names[] = {"TT",	"EE",	    "TE",	 "PP",
			   "PT",	"PE",	    "lensed TT", "lensed EE",
			   "lensed BB", "lensed TE"};
    for (int a = 0; a < fields; ++a)
      if (compare(actual[a], ref[a], norm[a], tolerance, ell, names[a]))
	return 1;
    if (r->ell != ell || !real_isnan(r->grid_change) ||
	!real_isnan(p->grid_change))
      return 1;
  }
  char trailing;
  return fscanf(file, " %c", &trailing) != EOF || ferror(file);
}

static int scalar_reference(void)
{
  const real_t scalar_pivot = REAL_C(.05), amplitude = REAL_C(2.1e-9),
	       tilt = REAL_C(.965);
  cmb_history_t history = {0};
  camb_scalar_sampling_t grid = {0};
  angular_result_t spectra[input_max - 1];
  camb_lensing_power_t lens[input_max - 1];
  cmb_point_t lqc[output_max + 1], gr[output_max + 1];
  transfer_power_t power[expected_wavenumbers];
  camb_scalar_transfer_t *sources = NULL, *transfers = NULL;
  FILE *file = fopen(CAMB_SAMPLING_INPUT, "r");
  int rc = 1;
  if (!file || prepare(&history, &grid))
    goto done;
  sources = malloc(grid.source_k.count * grid.time.count * sizeof *sources);
  transfers =
      malloc(grid.integration_k.count * grid.ell_count * sizeof *transfers);
  for (size_t i = 0; i < grid.integration_k.count; ++i) {
    real_t p = amplitude *
	       real_pow(grid.integration_k.points[i] / scalar_pivot, tilt - 1.);
    power[i] = (transfer_power_t){.scalar = p, .gr_scalar = p};
  }
  if (!sources || !transfers ||
      camb_scalar_source_table(&reference_model, &history, &grid, NULL, workers,
			       sources) ||
      camb_sampled_transfers(&grid, sources, workers, transfers) ||
      compare_transfers(file, &grid, transfers) ||
      camb_sampled_spectra(&grid, transfers, power, reference_model.temperature,
			   spectra, lens) ||
      camb_scalar_remap(&reference_model, spectra, lens, input_max, output_max,
			0, 1., lqc, gr,
			(camb_scalar_run_t){.sampled_lensing = 1}) ||
      memcmp(lqc, gr, sizeof lqc) || compare_spectra(file, spectra, lens, lqc))
    goto done;
  /* Reusing the same transfers with an independent primordial model must
   * change every primary and potential channel before remapping. */
  const real_t ratio = 2., ratio_tolerance = REAL_C(2.e-12);
  for (size_t i = 0; i < grid.integration_k.count; ++i)
    power[i].gr_scalar *= ratio;
  if (camb_sampled_spectra(&grid, transfers, power, reference_model.temperature,
			   spectra, lens))
    goto done;
  for (size_t j = 0; j < grid.ell_count; ++j) {
    int ell = grid.ell[j];
    const angular_result_t *r = spectra + ell - 2;
    const camb_lensing_power_t *p = lens + ell - 2;
    if (compare(r->gr_dl.tt, ratio * r->lqc_dl.tt, r->lqc_dl.tt,
		ratio_tolerance, ell, "paired TT") ||
	compare(p->gr_phi_phi, ratio * p->lqc_phi_phi, p->lqc_phi_phi,
		ratio_tolerance, ell, "paired PP"))
      goto done;
  }
  power[0].scalar = NAN;
  rc = !camb_sampled_spectra(&grid, transfers, power,
			     reference_model.temperature, spectra, lens);
done:
  if (file)
    fclose(file);
  free(sources);
  free(transfers);
  camb_scalar_sampling_release(&grid);
  cmb_history_release(&history);
  return rc;
}

static int nonlinear_grid(void)
{
  /* CAMBdata_MatterTransferData with the unmodified nonlinear camb166.ini. */
  static const struct {
    size_t index;
    real_t k;
  } points[] = {
      {0, REAL_C(3.5334550369099756E-06)}, {40, REAL_C(2.595268265380742E-05)},
      {90, REAL_C(.0003138055461550538)},  {120, REAL_C(.0014000631667099978)},
      {240, REAL_C(.12919303481319191)},   {450, REAL_C(.5133039675091015)},
      {640, REAL_C(.9773334243295376)},	   {653, REAL_C(1.272043813287591)},
      {654, REAL_C(1.4324014958748805)},   {660, REAL_C(3.8781716083309132)},
      {666, REAL_C(10.49999952316284)}};
  enum { last = 3000, phase = 18000, source_count = 654, transfer_count = 667 };
  const real_t target = 10., k_tolerance = REAL_C(1.e-7);
  cmb_cosmology_t model = reference_model;
  model.accuracy = 2.;
  cmb_history_t history = {0};
  camb_scalar_sampling_t grid = {0};
  camb_axis_t modes = {0};
  int rc = 1;
  real_t limit = target * policy_constants.cmb_history.nonlinear_k_overshoot;
  if (cmb_history_build_early(
	  &model, policy_constants.cmb_history.standard_node_count,
	  policy_constants.cmb_history.minimum_initial_a,
	  policy_constants.cmb_history.early_prefix_count, &history) ||
      cmb_history_set_mode_range(&history, limit, model.accuracy) ||
      camb_scalar_sampling(&history, last, phase, model.accuracy, &grid) ||
      grid.source_k.count != source_count ||
      camb_matter_sampling(&history, &grid.source_k, target, model.accuracy, 0,
			   &modes) ||
      modes.count != transfer_count ||
      memcmp(modes.points, grid.source_k.points, source_count * sizeof(real_t)))
    goto done;
  for (size_t j = 0; j < sizeof points / sizeof points[0]; ++j)
    if (compare(modes.points[points[j].index], points[j].k, points[j].k,
		k_tolerance, last, "matter k"))
      goto done;
  rc = 0;
done:
  camb_axis_release(&modes);
  camb_scalar_sampling_release(&grid);
  cmb_history_release(&history);
  return rc;
}

static int invalid_inputs(void)
{
  const real_t boost = 1.;
  real_t values[] = {1., 2.}, widths[] = {.5, .5};
  camb_axis_t axis = {.count = 2, .points = values, .widths = widths};
  if (!camb_axis_valid(&axis, 1) || camb_axis_valid(NULL, 0))
    return 1;
  widths[1] = 0.;
  if (camb_axis_valid(&axis, 1) || !camb_axis_valid(&axis, 0))
    return 1;
  values[1] = values[0];
  if (camb_axis_valid(&axis, 0) || camb_source_grid_valid(NULL))
    return 1;
  cmb_history_t history = {0};
  camb_scalar_sampling_t grid = {0};
  camb_axis_t modes = {0};
  return !camb_scalar_sampling(&history, input_max, requested_phase, boost,
			       &grid) ||
	 !camb_matter_sampling(&history, &axis, boost, boost, 0, &modes) ||
	 !camb_bessel_table(&grid, workers, values, widths) ||
	 !camb_sampled_transfers(&grid, NULL, workers, NULL) ||
	 !camb_lens_scalar_sampled(NULL, NULL, input_max, output_max, boost, 1,
				   NULL);
}

int main(int argc, char **argv)
{
  const test_case_t cases[] = {
      TEST_CASE(bessel_reference), TEST_CASE(scalar_reference),
      TEST_CASE(nonlinear_grid), TEST_CASE(invalid_inputs)};
  return run_test_cases(argc, argv, cases, sizeof cases / sizeof cases[0]);
}
