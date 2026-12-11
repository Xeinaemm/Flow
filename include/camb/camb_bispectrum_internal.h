#ifndef CAMB_BISPECTRUM_INTERNAL_H
#define CAMB_BISPECTRUM_INTERNAL_H

#include <camb/camb_bispectrum.h>

/** Consume a selected triangle in lexicographic order.
 * @param context State of the active template.
 * @param l1 First order.
 * @param l2 Second order at least l1.
 * @param l3 Third order at least l2.
 * @return Zero on success, nonzero on failure.
 */
typedef int (*camb_triangle_visitor_t)(void* context, int l1, int l2, int l3);

/** Traverse the sampled CAMB triangle set once, merging overlapping slices and full output.
 * @param options Selection of fields, slices and output density.
 * @param kind Active bispectrum template.
 * @param lmax Last projected order.
 * @param accuracy CAMB AccuracyBoost for sampling the first order.
 * @param visit Callback for each retained triangle.
 * @param context State forwarded to the visitor.
 * @return Zero on success, nonzero on invalid data, cancellation or visitor failure.
 */
int camb_bispectrum_visit(const camb_bispectrum_options_t* options, camb_bispectrum_kind_t kind, int lmax,
                          real_t accuracy, camb_triangle_visitor_t visit, void* context);

#endif
