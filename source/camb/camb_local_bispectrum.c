/* CAMB SeparableBispectrum.f90, NonGauss_l_r_localOpt and GetBispectrum.
 * Copyright 2000-2025 Antony Lewis and Anthony Challinor. See LICENSE-CAMB.
 */
#include <camb/camb_bispectrum_internal.h>
#include <camb/camb_local_bispectrum.h>
#include <camb/camb_parallel.h>
#include <equations.h>
#include <stdint.h>
#include <stdlib.h>
#include <string.h>

/** The two solutions share alpha. Their beta terms differ only in primordial power. */
struct radial_moment {
  real_t alpha, beta, gr_beta;
};

/** A completed multipole occupies one contiguous radial column per field.
 * Equal primordial spectra share the same beta array. The source and Bessel
 * meshes are borrowed only during block integration. */
struct camb_local_bispectrum_t {
  camb_bispectrum_options_t options;
  camb_axis_t radii;
  struct radial_moment* mode_weights;
  real_t *measure, *alpha, *beta, *gr_beta;
  const real_t *k, *phase;
  size_t modes, phases;
  int lmax, completed, fields;
  real_t accuracy;
};

/** Immutable description of the current block. Each worker writes distinct radii. */
struct radial_block {
  camb_local_bispectrum_t* table;
  const camb_sampled_transfer_t* transfers;
  const real_t *bessel, *second, *spin;
  int first;
  size_t count, stride;
};

/** Sampled angular triangle stream for one chosen primordial spectrum. */
struct local_stream {
  const camb_local_bispectrum_t* table;
  const real_t* beta;
  camb_bispectrum_sink_t sink;
};

void camb_local_bispectrum_free(camb_local_bispectrum_t* table) {
  if (!table) return;
  camb_axis_release(&table->radii);
  free(table->mode_weights);
  free(table->measure);
  free(table->alpha);
  if (table->gr_beta != table->beta) free(table->gr_beta);
  free(table->beta);
  free(table);
}

/** Prepare (2/pi) k^2 dk for alpha and 4 pi P_R dk/k for each beta.
 * @param table Table to receive integration weights.
 * @param axis Radial integration grid in inverse Mpc.
 * @param power Paired primordial powers indexed by the same grid.
 * @param identical Receives a nonzero value when alpha and beta can be reused for both solutions.
 * @return Zero for finite, nonnegative powers and weights, nonzero otherwise.
 */
static int mode_weights(camb_local_bispectrum_t* table, const camb_axis_t* axis, const transfer_power_t* power,
                        int* identical) {
  *identical = 1;
  for (size_t i = 0; i < axis->count; ++i) {
    real_t k = axis->points[i], dk = axis->widths[i];
    real_t scalar = power[i].scalar, gr = power[i].gr_scalar;
    if (!(scalar >= 0.) || !(gr >= 0.)) return 1;
    if (scalar != gr) *identical = 0;
    real_t scale = MATH_FOUR_PI * CAMB_BISPECTRUM_POWER_SCALE * dk / k;
    struct radial_moment weight = {2. * k * k * dk / MATH_PI, scale * scalar, scale * gr};
    if (!real_isfinite(weight.alpha) || !real_isfinite(weight.beta) || !real_isfinite(weight.gr_beta)) return 1;
    table->mode_weights[i] = weight;
  }
  return 0;
}

camb_local_bispectrum_t* camb_local_bispectrum_create(const camb_sampling_t* grid, const transfer_power_t* power,
                                                      int lmax, const camb_bispectrum_options_t* options) {
  if (!grid || !power || camb_bispectrum_validate(options, lmax) || !options->primordial || !grid->bispectrum ||
      grid->mode != CAMB_SCALAR || grid->spatial_curvature != 0. || grid->lmax < lmax ||
      grid->lmax > ANGULAR_GRID_MAX_ELL || grid->ell_count != (size_t)grid->lmax - 1 || !camb_multipoles_valid(grid) ||
      grid->ell[0] != 2 || grid->ell[grid->ell_count - 1] != grid->lmax ||
      grid->integration_k.count > CAMB_BISPECTRUM_MAX_NODES || !camb_axis_valid(&grid->integration_k, 1) ||
      !(grid->integration_k.points[0] > 0.) || !camb_axis_valid(&grid->bessel, 0) || grid->bessel.points[0] != 0.)
    return NULL;
  camb_local_bispectrum_t* table = calloc(1, sizeof *table);
  if (!table) return NULL;
  table->lmax = lmax;
  table->completed = 1;
  table->fields = options->fields == 1 ? 1 : 2;
  table->options = *options;
  table->accuracy = grid->accuracy;
  table->k = grid->integration_k.points;
  table->modes = grid->integration_k.count;
  table->phase = grid->bessel.points;
  table->phases = grid->bessel.count;
  if (camb_sampling_local_radii(grid, &table->radii)) goto fail;
  const size_t nr = table->radii.count;
  if (table->k[table->modes - 1] * table->radii.points[nr - 1] > table->phase[table->phases - 1]) goto fail;
  table->measure = malloc(nr * sizeof *table->measure);
  table->mode_weights = malloc(table->modes * sizeof *table->mode_weights);
  if (!table->measure || !table->mode_weights) goto fail;
  int identical;
  if (mode_weights(table, &grid->integration_k, power, &identical)) goto fail;
  const real_t monopole = equation_cmb_microkelvin(CMB_DEFAULT_TEMPERATURE_K);
  for (size_t j = 0; j < nr; ++j)
    table->measure[j] = equation_local_bispectrum_weight(table->radii.points[j], table->radii.widths[j], monopole);
  const size_t columns = (size_t)(lmax - 1) * table->fields;
  if (nr > SIZE_MAX / sizeof(real_t) / columns) goto fail;
  size_t bytes = nr * columns * sizeof(real_t);
  table->alpha = malloc(bytes);
  table->beta = malloc(bytes);
  table->gr_beta = identical ? table->beta : malloc(bytes);
  if (!table->alpha || !table->beta || !table->gr_beta) goto fail;
  return table;
fail:
  camb_local_bispectrum_free(table);
  return NULL;
}

/** Index the first radial coefficient of a particular multipole and field.
 * @param table Local bispectrum tables.
 * @param ell Angular order starting at two.
 * @param field Zero for temperature or one for E polarization.
 * @return Offset from the start of an alpha or beta array.
 */
static size_t column(const camb_local_bispectrum_t* table, int ell, int field) {
  return ((size_t)(ell - 2) * table->fields + field) * table->radii.count;
}

/** Add a single projected transfer to both radial transforms.
 * @param sum Running alpha and beta integrals for one field.
 * @param weight Mode quadrature coefficients.
 * @param amplitude Transfer times the radial Bessel function.
 * @param paired Nonzero when a separate GR beta is needed.
 */
static inline void add_mode(struct radial_moment* sum, const struct radial_moment* weight, real_t amplitude,
                            int paired) {
  sum->alpha += amplitude * weight->alpha;
  sum->beta += amplitude * weight->beta;
  if (paired) sum->gr_beta += amplitude * weight->gr_beta;
}

/** Integrate one radial shell over the shared scalar transfer grid.
 * @param block Borrowed transfer block and writable radial table.
 * @param index Increasing radial index.
 * @param moments Scratch storage for each angular order and field in this block.
 * @return Zero for a completed shell, nonzero on cancellation or nonfinite integrals.
 */
static int integrate_radius(const struct radial_block* block, size_t index, struct radial_moment* moments) {
  camb_local_bispectrum_t* table = block->table;
  const real_t r = table->radii.points[index];
  const int fields = table->fields, paired = table->beta != table->gr_beta;
  memset(moments, 0, block->count * fields * sizeof *moments);
  size_t b = 0;
  real_t start = block->first - CAMB_BESSEL_RADIAL_WIDTH * CAMB_BESSEL_PREPEAK_FACTOR * real_cbrt(block->first);
  for (size_t i = 0; i < table->modes; ++i) {
    if (camb_cancelled()) return 1;
    real_t x = table->k[i] * r;
    if (x < start) continue;
    /* k increases, so the spline bracket only moves forwards within a shell. */
    while (b + 2 < table->phases && table->phase[b + 1] < x) ++b;
    real_t width = table->phase[b + 1] - table->phase[b];
    spline_weights_t spline = equation_spline_weights(width, (table->phase[b + 1] - x) / width, 1.);
    const camb_sampled_transfer_t* transfers = block->transfers + i * block->stride;
    const struct radial_moment* weight = table->mode_weights + i;
    for (size_t j = 0; j < block->count; ++j) {
      size_t offset = j * table->phases + b;
      real_t radial = equation_apply_spline(&spline, block->bessel + offset, block->second + offset);
      struct radial_moment* result = moments + j * fields;
      add_mode(result, weight, transfers[j].temperature * radial, paired);
      if (fields > 1) add_mode(result + 1, weight, transfers[j].electric * radial, paired);
    }
  }
  for (size_t j = 0; j < block->count; ++j)
    for (int f = 0; f < fields; ++f) {
      const struct radial_moment* moment = moments + j * fields + f;
      real_t factor = f ? block->spin[j] : 1.;
      size_t position = column(table, block->first + (int)j, f) + index;
      table->alpha[position] = factor * moment->alpha;
      table->beta[position] = factor * moment->beta;
      if (paired) table->gr_beta[position] = factor * moment->gr_beta;
      if (!real_isfinite(table->alpha[position]) || !real_isfinite(table->beta[position]) ||
          !real_isfinite(table->gr_beta[position]))
        return 1;
    }
  return 0;
}

/** Process the radial shells assigned to one worker without shared accumulators.
 * @param context Borrowed transfer block.
 * @param first Initial radial index.
 * @param stride Number of shells between assigned indices.
 * @return Zero on success, nonzero on failure or cancellation.
 */
static int project_radii(const void* context, size_t first, size_t stride) {
  const struct radial_block* block = context;
  struct radial_moment* moments = malloc(block->count * block->table->fields * sizeof *moments);
  if (!moments) return 1;
  int failed = 0;
  for (size_t j = first; j < block->table->radii.count; j = camb_stage_next(j, stride))
    if (integrate_radius(block, j, moments)) {
      failed = 1;
      break;
    }
  free(moments);
  return failed;
}

int camb_local_bispectrum_block(camb_local_bispectrum_t* table, const camb_sampling_t* block,
                                const camb_sampled_transfer_t* transfers, const real_t* bessel, const real_t* second,
                                unsigned workers) {
  if (!table || !block || !transfers || !bessel || !second || !camb_multipoles_valid(block) ||
      block->mode != CAMB_SCALAR || block->spatial_curvature != 0. || !block->bispectrum ||
      block->integration_k.points != table->k || block->integration_k.count != table->modes ||
      block->bessel.points != table->phase || block->bessel.count != table->phases ||
      table->phases > SIZE_MAX / sizeof(real_t) / block->ell_count)
    return 1;
  if (block->ell[0] > table->lmax) return table->completed != table->lmax;
  if (block->ell[0] != table->completed + 1 ||
      block->ell[block->ell_count - 1] - block->ell[0] != (int)block->ell_count - 1)
    return 1;
  size_t count = (size_t)(table->lmax - table->completed);
  if (count > block->ell_count) count = block->ell_count;
  real_t* spin = malloc(count * sizeof *spin);
  if (!spin) return 1;
  for (size_t j = 0; j < count; ++j) spin[j] = equation_spin_two_norm(block->ell[j]);
  const struct radial_block job = {.table = table,
                                   .transfers = transfers,
                                   .bessel = bessel,
                                   .second = second,
                                   .spin = spin,
                                   .first = block->ell[0],
                                   .count = count,
                                   .stride = block->ell_count};
  int failed = camb_parallel_named("Primordial radial integrals", &job, workers, table->radii.count, project_radii);
  free(spin);
  if (!failed) table->completed += (int)count;
  return failed;
}

/** Integrate the three cyclic alpha-beta-beta products for one field triple.
 * @param stream Completed radial tables and chosen beta array.
 * @param first Column offset at the first order and field.
 * @param second Column offset at the second order and field.
 * @param third Column offset at the third order and field.
 * @return Reduced local bispectrum in microkelvin cubed for unit f_NL.
 */
static real_t local_integral(const struct local_stream* stream, size_t first, size_t second, size_t third) {
  const camb_local_bispectrum_t* table = stream->table;
  const real_t *alpha = table->alpha, *beta = stream->beta;
  real_t sum = 0.;
  for (size_t r = 0; r < table->radii.count; ++r) {
    size_t i = first + r, j = second + r, k = third + r;
    real_t product = (alpha[i] * beta[j] + alpha[j] * beta[i]) * beta[k] + beta[i] * beta[j] * alpha[k];
    sum += table->measure[r] * product;
  }
  return sum;
}

/** Assemble the even-parity local columns of one sorted triangle.
 * @param context Local template and output sink.
 * @param l1 First order.
 * @param l2 Second order.
 * @param l3 Third order.
 * @return Zero for a delivered row, nonzero on cancellation, nonfinite output or writer failure.
 */
static int emit_local(void* context, int l1, int l2, int l3) {
  const struct local_stream* stream = context;
  const camb_local_bispectrum_t* table = stream->table;
  camb_bispectrum_row_t row = {
      .l1 = l1, .l2 = l2, .l3 = l3, .parity = CAMB_BISPECTRUM_EVEN, .kind = CAMB_BISPECTRUM_LOCAL};
  if (camb_cancelled()) return 1;
  for (int x = 0; x < table->fields; ++x)
    for (int y = 0; y < table->fields; ++y)
      for (int z = 0; z < table->fields; ++z) {
        real_t value = local_integral(stream, column(table, l1, x), column(table, l2, y), column(table, l3, z));
        if (!real_isfinite(value)) return 1;
        row.value[row.count++] = value;
      }
  return stream->sink.write(stream->sink.context, &row);
}

/** Deliver the same radial functions used in the separable integral.
 * @param stream Completed table and radial output receiver.
 * @return Zero on success, nonzero on cancellation or writer failure.
 */
static int emit_radial(const struct local_stream* stream) {
  const camb_local_bispectrum_t* table = stream->table;
  for (size_t r = 0; r < table->radii.count; ++r) {
    const real_t radius = table->radii.points[r], width = table->radii.widths[r];
    for (int ell = 2; ell <= table->lmax; ++ell) {
      size_t i = column(table, ell, 0) + r;
      camb_bispectrum_radial_t value = {.alpha_t = table->alpha[i], .beta_t = stream->beta[i]};
      if (table->fields > 1) {
        size_t e = column(table, ell, 1) + r;
        value.alpha_e = table->alpha[e];
        value.beta_e = stream->beta[e];
      }
      if (camb_cancelled() || stream->sink.radial(stream->sink.context, radius, width, ell, &value)) return 1;
    }
  }
  return 0;
}

int camb_local_bispectrum_write(const camb_local_bispectrum_t* table, int gr, camb_bispectrum_sink_t sink) {
  if (!table || table->completed != table->lmax) return 1;
  struct local_stream stream = {.table = table, .beta = gr ? table->gr_beta : table->beta, .sink = sink};
  if (sink.radial && emit_radial(&stream)) return 1;
  return sink.write && camb_bispectrum_visit(&table->options, CAMB_BISPECTRUM_LOCAL, table->lmax, table->accuracy,
                                             emit_local, &stream);
}
