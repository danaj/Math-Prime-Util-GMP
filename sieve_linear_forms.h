#ifndef MPU_GMP_SIEVE_LINEAR_FORMS_H
#define MPU_GMP_SIEVE_LINEAR_FORMS_H

#include <gmp.h>
#include "ptypes.h"

#define LF_MAX_FORMS 997

/* The linear form a*m + b.  Either coefficient may be negative. */
typedef struct {
  mpz_t a;
  mpz_t b;
} linear_form_t;

/* Called for each solution, in ascending order.  Return nonzero to stop. */
typedef int (*linear_form_found_t)(const mpz_t m, void *ctx);

/* Find every m in [beg, end] for which all a_i*m + b_i are (BPSW) prime.
 * end may be NULL for an unbounded search, which returns only if the callback
 * stops it or it can be shown that no further solutions exist.
 * Set incremental when only the first few solutions are wanted: the range is
 * then searched in windows of doubling width. */
extern void sieve_linear_forms(const mpz_t beg, const mpz_t end,
                               const linear_form_t *forms, uint32_t nforms,
                               int incremental,
                               linear_form_found_t found, void *ctx);

/* Release the state kept for the next call with the same forms. */
extern void sieve_linear_forms_free_cache(void);

#endif
