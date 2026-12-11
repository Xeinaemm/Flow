#ifndef LATE_MODEL_H
#define LATE_MODEL_H

/* Internal expansion model shared by the background and rate solver. */
#include <constants.h>
#include <late_background.h>

typedef struct {
  late_cosmology_t c;
  late_summary_t s;
  double q[NEUTRINO_NODES], weight[NEUTRINO_NODES];
  double mass_ratio, nu_scale, omega_m, omega_curvature;
  double w0, wa;
} late_model_t;

int late_model_init(const late_cosmology_t *c, size_t size,
		    late_model_t *model);
int late_model_init_curved(const late_cosmology_t *c, size_t size, double omk,
			   double w0, double wa, late_model_t *model);
int late_axis_invalid(const double *a, size_t count);
double late_hubble_s(const late_model_t *model, double a);
int camb_late_thermodynamics_model(const late_model_t *model, double helium_y,
				   const double *a, const double *xe,
				   const double *tb, size_t count,
				   thermo_point_t *out);
int camb_recombination_model(const late_model_t *model, double helium_y,
			     const double *a, size_t count, double rtol,
			     thermo_point_t *out);

/** Find H0 in [10,100] for an angle evaluator. Publish H0 only on success. */
int camb_hubble_from_angle(int (*evaluate)(const void *, double, double *),
			   const void *context, double theta, double *hubble);

#endif
