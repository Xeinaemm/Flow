/* Scalar lensing bispectrum from CAMB SeparableBispectrum.f90.
 * Copyright 2000-2025 Antony Lewis and Anthony Challinor. See LICENSE-CAMB.
 */
#include <camb/camb_bispectrum_internal.h>
#include <camb/camb_parallel.h>
#include <equations.h>
#include <numerics/numerics_wigner.h>
#include <stdlib.h>

/** Last correlations retained by GetBispectrum, and its angular sampling rules. */
enum {
  phi_temperature_limit = 300,
  phi_electric_limit = 40,
  first_order_transition = 120,
  intermediate_order_step = 7,
  high_order_step = 50,
  full_triangle_limit = 30,
  third_order_step = 10
};

/** Scalar and spin-two Wigner sequences for fixed l1 and l2.
 * For example, spin13 has magnetic indices (2, 0, -2) in triangle order. */
struct couplings {
  real_t *scalar, *spin13, *spin23, *spin12;
  int start, spin_start;
  size_t capacity;
};

/** Field indices in CAMB's nested loops over each triangle leg. */
enum field { temperature, electric, magnetic };

/** A multipole with its potential cross-spectra truncated at the physical cutoffs. */
struct leg {
  real_t cl[2][2], phi[2];
};

/** Apply the cross-correlation limits and construct the symmetric T,E matrix.
 * @param input Raw scalar spectra at the selected order.
 * @param ell Selected order.
 * @return Lensed covariance and two potential correlations.
 */
static struct leg make_leg(const camb_bispectrum_leg_t* input, int ell) {
  return (struct leg){
      .cl = {{input->tt, input->te}, {input->te, input->ee}},
      .phi = {ell <= phi_temperature_limit ? input->phi_t : 0., ell <= phi_electric_limit ? input->phi_e : 0.}};
}

/** Check the inputs needed for the requested fields.
 * @param input Raw spectra at a single multipole.
 * @param polarization Include the E and TE columns.
 * @return Nonzero if the requested columns are finite.
 */
static int finite_leg(const camb_bispectrum_leg_t* input, int polarization) {
  return real_isfinite(input->tt) && real_isfinite(input->phi_t) &&
         (!polarization || (real_isfinite(input->te) && real_isfinite(input->ee) && real_isfinite(input->phi_e)));
}

int camb_bispectrum_validate(const camb_bispectrum_options_t* options, int lmax) {
  if (!camb_bispectrum_enabled(options) || (options->export_alpha_beta && !options->primordial) || lmax < 2 ||
      lmax > ANGULAR_GRID_MAX_ELL || options->fields < 0 || options->fields > 2 ||
      (options->parity_odd && (options->fields == 1 || !options->lensing)) || options->ndelta < 0 ||
      options->ndelta > CAMB_BISPECTRUM_MAX_DELTAS)
    return 1;
  int base = options->base;
  if (!base) return options->ndelta != 0;
  if (base < 2 || base > lmax || !options->ndelta) return 1;
  for (int i = 0; i < options->ndelta; ++i) {
    int delta = options->delta[i];
    if (delta < 0 || delta > base || delta > lmax - base || (!options->parity_odd && (base + delta) % 2)) return 1;
    for (int j = 0; j < i; ++j)
      if (options->delta[j] == delta) return 1;
  }
  return 0;
}

/** Allocate one block for the scalar and three spin sequences. For l1 <= l2
 * the complete series spans at most 2 l1 + 1 entries.
 * @param work Workspace to initialize. Free work->scalar when done.
 * @param largest_first Largest first order in the stream.
 * @return Zero on success, nonzero on allocation failure.
 */
static int allocate_couplings(struct couplings* work, int largest_first) {
  enum { sequences = 4 };
  size_t capacity = 2 * (size_t)largest_first + 1;
  real_t* storage = malloc(sequences * capacity * sizeof *storage);
  if (!storage) return 1;
  *work = (struct couplings){.capacity = capacity,
                             .scalar = storage,
                             .spin13 = storage + capacity,
                             .spin23 = storage + 2 * capacity,
                             .spin12 = storage + 3 * capacity};
  return 0;
}

/** Prepare Wigner coefficients for all third orders in one triangular strip.
 * @param work Allocated sequences with capacity for l1.
 * @param l1 First order.
 * @param l2 Second order at least l1.
 * @return Zero on success, nonzero on a failed recurrence.
 */
static int prepare_couplings(struct couplings* work, int l1, int l2) {
  work->start = l2 - l1;
  work->spin_start = work->start < 2 ? 2 : work->start;
  return numerics_wigner_3j(l1, l2, 0, 0, work->scalar, work->capacity) ||
         numerics_wigner_3j(l1, l2, 2, 0, work->spin13, work->capacity) ||
         numerics_wigner_3j(l1, l2, 0, 2, work->spin23, work->capacity) ||
         numerics_wigner_3j(l1, l2, 2, -2, work->spin12, work->capacity);
}

/** Evaluate the six contractions of the reduced even-parity bispectrum.
 * Each spin coefficient couples the two orders on the lensed CMB covariance.
 * @param row Sorted orders and destination columns.
 * @param leg Three scalar covariances in triangle order.
 * @param gradient Three angular gradient contractions.
 * @param work Wigner sequences, or NULL for temperature only.
 */
static void even_triangle(camb_bispectrum_row_t* row, const struct leg leg[3], const real_t gradient[3],
                          const struct couplings* work) {
  real_t spin13[2] = {1.}, spin23[2] = {1.}, spin12[2] = {1.};
  if (work) {
    int full = row->l3 - work->start, spin = row->l3 - work->spin_start;
    real_t scalar = work->scalar[full];
    spin13[electric] = work->spin13[spin] / scalar;
    spin23[electric] = work->spin23[spin] / scalar;
    spin12[electric] = work->spin12[full] / scalar;
  }
  const struct leg *a = leg, *b = leg + 1, *c = leg + 2;
  int fields = work ? 2 : 1;
  for (int x = 0; x < fields; ++x)
    for (int y = 0; y < fields; ++y)
      for (int z = 0; z < fields; ++z) {
        real_t first = spin13[x] * b->phi[y] * c->cl[x][z] + spin12[x] * c->phi[z] * b->cl[x][y];
        real_t second = spin12[y] * c->phi[z] * a->cl[y][x] + spin23[y] * a->phi[x] * c->cl[y][z];
        real_t third = spin23[z] * a->phi[x] * b->cl[z][y] + spin13[z] * b->phi[y] * a->cl[z][x];
        row->value[row->count++] = gradient[0] * first + gradient[1] * second + gradient[2] * third;
      }
}

/** Form the signed single-B signal. Reversing the spin indices changes
 * the sign on odd triangles. The scalar Gaunt integral vanishes here.
 * @param row Sorted orders and destination columns.
 * @param leg Three scalar covariances in triangle order.
 * @param gradient Three angular gradient contractions.
 * @param work Prepared spin-two Wigner sequences.
 */
static void odd_triangle(camb_bispectrum_row_t* row, const struct leg leg[3], const real_t gradient[3],
                         const struct couplings* work) {
  real_t norm = equation_gaunt_norm(row->l1, row->l2, row->l3);
  real_t spin13 = norm * work->spin13[row->l3 - work->spin_start];
  real_t spin23 = norm * work->spin23[row->l3 - work->spin_start];
  real_t spin12 = norm * work->spin12[row->l3 - work->start];
  const struct leg *a = leg, *b = leg + 1, *c = leg + 2;
  for (int x = temperature; x <= magnetic; ++x)
    for (int y = temperature; y <= magnetic; ++y)
      for (int z = temperature; z <= magnetic; ++z) {
        if ((x == magnetic) + (y == magnetic) + (z == magnetic) != 1) continue;
        real_t signal;
        if (x == magnetic)
          signal = gradient[0] * (spin13 * b->phi[y] * c->cl[electric][z] - spin12 * c->phi[z] * b->cl[electric][y]);
        else if (y == magnetic)
          signal = -gradient[1] * (spin12 * c->phi[z] * a->cl[electric][x] + spin23 * a->phi[x] * c->cl[electric][z]);
        else
          signal = gradient[2] * (spin13 * b->phi[y] * a->cl[electric][x] - spin23 * a->phi[x] * b->cl[electric][y]);
        row->value[row->count++] = signal;
      }
}

/** Dispatch a single sorted triangle to its parity kernel.
 * @param spectra Raw scalar inputs indexed by multipole.
 * @param work Wigner series for the first two orders, or NULL for TTT.
 * @param row Destination carrying the three selected orders.
 * @return Zero for a finite row, nonzero on an invalid result.
 */
static int evaluate(const camb_bispectrum_leg_t* spectra, const struct couplings* work, camb_bispectrum_row_t* row) {
  const int l1 = row->l1, l2 = row->l2, l3 = row->l3;
  const struct leg leg[] = {make_leg(spectra + l1, l1), make_leg(spectra + l2, l2), make_leg(spectra + l3, l3)};
  const real_t gradient[] = {equation_lens_coupling(l1, l2, l3), equation_lens_coupling(l2, l1, l3),
                             equation_lens_coupling(l3, l1, l2)};
  row->parity = (l1 + l2 + l3) % 2 ? CAMB_BISPECTRUM_ODD : CAMB_BISPECTRUM_EVEN;
  row->count = 0;
  if (row->parity == CAMB_BISPECTRUM_ODD)
    odd_triangle(row, leg, gradient, work);
  else
    even_triangle(row, leg, gradient, work);
  for (int i = 0; i < row->count; ++i)
    if (!real_isfinite(row->value[i])) return 1;
  return 0;
}

int camb_lensing_triangle(const camb_bispectrum_leg_t* spectra, int lmax, int l1, int l2, int l3,
                          camb_bispectrum_row_t* row) {
  if (!spectra || !row || lmax > ANGULAR_GRID_MAX_ELL || l1 < 2 || l2 < l1 || l3 < l2 || l3 > lmax || l3 > l1 + l2 ||
      !finite_leg(spectra + l1, 1) || !finite_leg(spectra + l2, 1) || !finite_leg(spectra + l3, 1))
    return 1;
  struct couplings work;
  if (allocate_couplings(&work, l1)) return 1;
  camb_bispectrum_row_t result = {.l1 = l1, .l2 = l2, .l3 = l3};
  int failed = prepare_couplings(&work, l1, l2) || evaluate(spectra, &work, &result);
  free(work.scalar);
  if (!failed) *row = result;
  return failed;
}

/** Mark the knots in CAMB's first-order grid, including a forced slice.
 * @param sampled Zeroed bitmap through lmax.
 * @param lmax Last order in the scalar band.
 * @param base Requested slice or zero.
 * @param accuracy Multipole sampling boost.
 */
static void sample_orders(unsigned char* sampled, int lmax, int base, real_t accuracy) {
  int intermediate = (int)real_round(intermediate_order_step / accuracy);
  int high = (int)real_round(high_order_step / accuracy);
  for (int l = 2; l < lmax;) {
    sampled[l] = 1;
    int step = l <= phi_electric_limit ? 1 : l < first_order_transition ? intermediate : high;
    l += step > 0 ? step : 1;
  }
  sampled[lmax] = 1;
  if (base) sampled[base] = 1;
}

/** Test membership in the user-selected slices.
 * @param options Bispectrum selection.
 * @param l1 First order.
 * @param delta Difference between the last two orders.
 * @return Nonzero for a selected triangle.
 */
static int in_slice(const camb_bispectrum_options_t* options, int l1, int delta) {
  if (l1 != options->base) return 0;
  for (int i = 0; i < options->ndelta; ++i)
    if (options->delta[i] == delta) return 1;
  return 0;
}

int camb_bispectrum_visit(const camb_bispectrum_options_t* options, camb_bispectrum_kind_t kind, int lmax,
                          real_t accuracy, camb_triangle_visitor_t visit, void* context) {
  if (!visit || !(accuracy >= CAMB_MIN_BOOST && accuracy <= CAMB_MAX_BOOST) ||
      camb_bispectrum_validate(options, lmax) || (kind != CAMB_BISPECTRUM_LENSING && kind != CAMB_BISPECTRUM_LOCAL) ||
      (kind == CAMB_BISPECTRUM_LOCAL ? !options->primordial : !options->lensing))
    return 1;
  unsigned char* sampled = calloc((size_t)lmax + 1, sizeof *sampled);
  if (!sampled) return 1;
  int failed = 1;
  sample_orders(sampled, lmax, options->base, accuracy);
  for (int l1 = 2; l1 <= lmax; ++l1) {
    if (!sampled[l1]) continue;
    int full = (options->full || !options->base) && (kind == CAMB_BISPECTRUM_LOCAL || l1 <= phi_temperature_limit);
    if (!full && l1 != options->base) continue;
    for (int l2 = l1; l2 <= lmax; ++l2) {
      int include = full && (!options->sparse || sampled[l2]);
      if (!include && l1 != options->base) continue;
      if (camb_cancelled()) goto done;
      int first_even = l2 + l1 % 2, last = l1 + l2 < lmax ? l1 + l2 : lmax;
      /* GetBispectrum thins the third order even when SparseFullOutput is disabled. */
      for (int l3 = l2; l3 <= last; ++l3) {
        int even = (l3 - first_even) % 2 == 0;
        if (!even && kind == CAMB_BISPECTRUM_LOCAL) continue;
        int selected =
            include && even && (l1 <= full_triangle_limit || (l3 - first_even) % third_order_step == 0 || l3 == last);
        if (!selected && !in_slice(options, l1, l3 - l2)) continue;
        if (visit(context, l1, l2, l3)) goto done;
      }
    }
  }
  failed = 0;
done:
  free(sampled);
  return failed;
}

/** Spectra and the Wigner series shared by a strip of third orders. */
struct lens_stream {
  const camb_bispectrum_leg_t* spectra;
  camb_bispectrum_sink_t sink;
  struct couplings work;
  int previous_l1, previous_l2;
};

/** Evaluate a selected triangle, refreshing Wigner series only for new first or second orders.
 * @param context Active lensing stream.
 * @param l1 First order.
 * @param l2 Second order.
 * @param l3 Third order.
 * @return Zero on success, nonzero on Wigner, evaluation or writer failure.
 */
static int emit_lensing(void* context, int l1, int l2, int l3) {
  struct lens_stream* stream = context;
  struct couplings* work = stream->work.scalar ? &stream->work : NULL;
  if (work && (l1 != stream->previous_l1 || l2 != stream->previous_l2)) {
    if (prepare_couplings(work, l1, l2)) return 1;
    stream->previous_l1 = l1;
    stream->previous_l2 = l2;
  }
  camb_bispectrum_row_t row = {.l1 = l1, .l2 = l2, .l3 = l3, .kind = CAMB_BISPECTRUM_LENSING};
  return evaluate(stream->spectra, work, &row) || stream->sink.write(stream->sink.context, &row);
}

int camb_lensing_bispectrum(const camb_bispectrum_leg_t* spectra, int lmax, real_t accuracy,
                            const camb_bispectrum_options_t* options, camb_bispectrum_sink_t sink) {
  if (!spectra || !sink.write || camb_bispectrum_validate(options, lmax) || !options->lensing) return 1;
  const int polarization = options->fields != 1;
  for (int l = 2; l <= lmax; ++l)
    if (!finite_leg(spectra + l, polarization)) return 1;
  struct lens_stream stream = {.spectra = spectra, .sink = sink};
  if (polarization && allocate_couplings(&stream.work, lmax)) return 1;
  int failed = camb_bispectrum_visit(options, CAMB_BISPECTRUM_LENSING, lmax, accuracy, emit_lensing, &stream);
  free(stream.work.scalar);
  return failed;
}
