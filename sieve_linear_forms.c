#include <stdlib.h>
#include <string.h>
#include <limits.h>
#include <math.h>
#include <gmp.h>

#include "ptypes.h"
#include "sieve_linear_forms.h"
#include "gmp_main.h"      /* primality_pretest */
#include "primality.h"
#include "misc_ui.h"       /* modinverse, next_prime_ui */

/*
 * Find the integers m for which every linear form a_i*m + b_i is prime
 * (Dickson's conjecture / Hypothesis H).
 *
 * A prime p divides a_i*m + b_i only for m == -b_i/a_i (mod p), so each p
 * leaves a set S_p of admissible residues of m.
 *
 *  1. Primes are ranked by selectivity, lazily and best first.
 *  2. The best primes are combined by the CRT into a wheel: the sorted list
 *     of all residues mod M = prod(p) that survive them.
 *  3. The next best are grouped (period Q = prod(p) <= 2^23) into bit tables,
 *     so one lookup per group filters a candidate.
 *  4. Survivors are tested with BPSW: a base-2 strong test for every form,
 *     then a Lucas test for every form.
 *
 * The range, the coefficients, and the form values are mpz, so there is no
 * size limit on any of them.  Only the wheel is native: M <= 2^62 with
 * uint64_t residues, independent of the sizes of UV and unsigned long.
 *
 * The sieve removes m whose form value is a sieving prime p, yet that value is
 * itself prime.  Those m = (p - b_i)/a_i are few, so they are tested
 * separately and merged into the output.
 */

/* Largest value passed directly to mpz _ui functions.  It may be lowered to
 * exercise the path used when unsigned long is narrower than the residues. */
#ifndef LF_UI_MAX
  #define LF_UI_MAX  ULONG_MAX
#endif

/* Wheel residues: up to 1GB (64-bit address space) or 128MB (32-bit). */
#ifndef LF_MAX_RESIDUES
  #define LF_MAX_RESIDUES  ((size_t)1 << ((sizeof(size_t) > 4) ? 27 : 24))
#endif
#define LF_MAX_MOD           ((uint64_t)1 << 62)
#define LF_MAX_TABLE_PERIOD  ((uint32_t)1 << 23)       /* 1MB bit tables */
#define LF_MAX_TABLES        32
#define LF_MAX_CACHED_TABLES 128
#define LF_MAX_PRIME         ((UV)1 << 30)
#define LF_TINY_WIDTH        24                        /* Scan directly */
#define LF_FIRST_WINDOW      1024
#define LF_TRIAL_LIMIT       1000000                   /* Pretest is exact */
#define LF_PRETEST_BITS      80                        /* Trial divide first */

#define LF_PUSH(arr, count, cap, type, val) \
  do { \
    if ((count) >= (cap)) { (cap) = (cap) ? 2*(cap) : 16;  Renew(arr, cap, type); } \
    (arr)[(count)++] = (val); \
  } while (0)

/******************************************************************************/

static void lf_set_u64(mpz_t z, uint64_t v) {
  mpz_import(z, 1, -1, sizeof(v), 0, 0, &v);
}
static uint64_t lf_get_u64(const mpz_t z) {     /* 0 <= z < 2^64 */
  uint64_t v = 0;
  size_t count;
  mpz_export(&v, &count, -1, sizeof(v), 0, 0, z);
  return v;
}

/******************************************************************************/
/*                          The forms and the results                         */

typedef struct {
  const linear_form_t **forms;   /* ascending: tested last to first */
  uint32_t nforms;
  mpz_t *vals;                   /* form values of the current candidate */
  mpz_t *vbase;                  /* a*base + b for the current wheel period */
  mpz_t m, t;
  mpz_t *exc;                    /* solutions the sieve cannot see */
  size_t nexc, iexc, capexc;
  linear_form_found_t found;
  void *ctx;
  int stopped;
} lf_run_t;

/* Returns 0 if composite.  Exact for n < LF_TRIAL_LIMIT. */
static int lf_pass1(const mpz_t n) {
  if (mpz_cmp_ui(n, LF_TRIAL_LIMIT) < 0)
    return primality_pretest(n) != 0;
  return miller_rabin_ui(n, 2);
}
static int lf_pass2(const mpz_t n) {
  if (mpz_cmp_ui(n, LF_TRIAL_LIMIT) < 0)
    return 1;
  if (mpz_sizeinbase(n, 2) <= 64)
    return _GMP_is_almost_extra_strong_lucas_pseudoprime(n, 1);
  return _GMP_is_lucas_pseudoprime(n, 2 /*extra strong*/);
}

/* Test the candidate vbase + a*r, for every form.  All values are >= 2. */
static int lf_test(lf_run_t *run, uint64_t r) {
  uint32_t i;
  if (r > LF_UI_MAX)  lf_set_u64(run->t, r);
  for (i = run->nforms; i-- > 0; ) {
    mpz_set(run->vals[i], run->vbase[i]);
    if (r > LF_UI_MAX)  mpz_addmul(run->vals[i], run->forms[i]->a, run->t);
    else                mpz_addmul_ui(run->vals[i], run->forms[i]->a, (unsigned long)r);
    /* Cheap trial division helps once strong tests become expensive. */
    if (mpz_sizeinbase(run->vals[i], 2) > LF_PRETEST_BITS
        && !primality_pretest(run->vals[i]))
      return 0;
    if (!lf_pass1(run->vals[i]))
      return 0;
  }
  for (i = run->nforms; i-- > 0; )
    if (!lf_pass2(run->vals[i]))
      return 0;
  return 1;
}

static int lf_is_solution(lf_run_t *run, const mpz_t m) {
  uint32_t i;
  for (i = 0; i < run->nforms; i++) {
    mpz_mul(run->vbase[i], run->forms[i]->a, m);
    mpz_add(run->vbase[i], run->vbase[i], run->forms[i]->b);
  }
  return lf_test(run, 0);
}

static int lf_report(lf_run_t *run, const mpz_t m) {
  if (!run->stopped)
    run->stopped = run->found(m, run->ctx);
  return run->stopped;
}

/* Report m, preceded by any exceptional solutions below it. */
static int lf_emit(lf_run_t *run, const mpz_t m) {
  while (run->iexc < run->nexc && mpz_cmp(run->exc[run->iexc], m) < 0)
    if (lf_report(run, run->exc[run->iexc++]))
      return 1;
  return lf_report(run, m);
}

/******************************************************************************/
/*                                 Sieve state                                */

typedef struct {
  uint32_t prime;
  uint32_t nres;        /* |S_p| */
  uint32_t *res;        /* sorted admissible residues mod prime */
  double score;         /* selectivity */
} lf_prime_t;

typedef struct {
  size_t first, nprimes;   /* primes seq[first .. first+nprimes-1] */
  unsigned char *bits;     /* bit i is set iff i mod p is in S_p for every p */
} lf_table_t;

typedef struct {
  UV last_prime;           /* Largest prime evaluated so far */
  lf_prime_t **ready;      /* Evaluated, not yet ranked: by descending score */
  size_t nready, capready;
  lf_prime_t **seq;        /* Primes in descending score (ties by size) */
  size_t nseq, capseq;
  size_t nwheel;           /* seq[0..nwheel-1] are in the wheel */
  size_t nused;            /* seq[0..nused-1] sieve the current window */
  uint64_t mod;            /* Wheel modulus M */
  uint64_t *res;           /* Sorted admissible residues mod M */
  size_t nres;
  uint32_t obstruction;    /* A prime that excludes every residue, or 0 */
  lf_table_t *tabs;        /* Tables built for the current wheel */
  size_t ntabs, captabs;
} lf_state_t;

static void lf_state_init(lf_state_t *s) {
  memset(s, 0, sizeof(*s));
  s->last_prime = 1;
  s->mod = 1;
  New(0, s->res, 1, uint64_t);
  s->res[0] = 0;
  s->nres = 1;
}

static void lf_clear_tables(lf_state_t *s) {
  size_t i;
  for (i = 0; i < s->ntabs; i++)
    Safefree(s->tabs[i].bits);
  s->ntabs = 0;
}

static void lf_prime_free(lf_prime_t *e) {
  Safefree(e->res);
  Safefree(e);
}

static void lf_state_clear(lf_state_t *s) {
  size_t i;
  for (i = 0; i < s->nready; i++)  lf_prime_free(s->ready[i]);
  for (i = 0; i < s->nseq; i++)    lf_prime_free(s->seq[i]);
  lf_clear_tables(s);
  Safefree(s->ready);  Safefree(s->seq);  Safefree(s->tabs);  Safefree(s->res);
}

/* The admissible residues of p, or NULL if no residue of m is excluded. */
static lf_prime_t* lf_make_prime(const lf_run_t *run, uint32_t p) {
  lf_prime_t *e;
  unsigned char *forbidden;
  uint32_t i, n, nforbidden = 0;

  Newz(0, forbidden, p, unsigned char);
  for (i = 0; i < run->nforms; i++) {
    uint32_t a = (uint32_t)mpz_fdiv_ui(run->forms[i]->a, p), b, r;
    if (a == 0)  continue;
    b = (uint32_t)mpz_fdiv_ui(run->forms[i]->b, p);
    r = b ? (uint32_t)( (uint64_t)(p - b) * modinverse(a, p) % p ) : 0;
    if (!forbidden[r])  { forbidden[r] = 1;  nforbidden++; }
  }
  if (nforbidden == 0) { Safefree(forbidden);  return NULL; }

  New(0, e, 1, lf_prime_t);
  e->prime = p;
  e->nres = p - nforbidden;
  New(0, e->res, e->nres ? e->nres : 1, uint32_t);
  for (i = 0, n = 0; i < p; i++)
    if (!forbidden[i])
      e->res[n++] = i;
  Safefree(forbidden);
  e->score = (e->nres == 0) ? 2e9
           : (e->nres == 1) ? 1e9 - (double)p
           : log((double)p / e->nres) / log((double)e->nres);
  return e;
}

/* Next prime in rank order.  A prime p forbids at most k = nforms residues, so
 * it scores at most log(p/(p-k))/log(p-k), decreasing in p; evaluate primes
 * until that bound falls below the best score waiting in ready. */
static lf_prime_t* lf_pull(lf_state_t *s, const lf_run_t *run) {
  const UV k = run->nforms;
  lf_prime_t *e;
  size_t i;

  for (;;) {
    /* next_prime_ui() does not return 2. */
    UV p = (s->last_prime < 2) ? 2 : next_prime_ui(s->last_prime);
    double bound;
    if (p == 0 || p >= LF_MAX_PRIME)  break;
    bound = (p <= k+1) ? 2e9
          : log((double)p / (double)(p-k)) / log((double)(p-k));
    if (s->nready > 0 && bound <= s->ready[0]->score)  break;
    s->last_prime = p;
    e = lf_make_prime(run, (uint32_t)p);
    if (e == NULL)  continue;
    LF_PUSH(s->ready, s->nready, s->capready, lf_prime_t*, e);
    for (i = s->nready-1; i > 0 && s->ready[i-1]->score < e->score; i--)
      s->ready[i] = s->ready[i-1];
    s->ready[i] = e;
  }
  if (s->nready == 0)  return NULL;
  e = s->ready[0];
  s->nready--;
  memmove(s->ready, s->ready+1, s->nready * sizeof(lf_prime_t*));
  return e;
}

/* The idx-th best prime (NULL if there are no more). */
static lf_prime_t* lf_prime_at(lf_state_t *s, const lf_run_t *run, size_t idx) {
  while (s->nseq <= idx) {
    lf_prime_t *e = lf_pull(s, run);
    if (e == NULL)  return NULL;
    LF_PUSH(s->seq, s->nseq, s->capseq, lf_prime_t*, e);
  }
  return s->seq[idx];
}

/******************************************************************************/
/*                                    Wheel                                   */

/* Multiply the wheel by the prime of e.  x = res + M*t is admissible iff
 * t == sigma - rho (mod p) for sigma = s/M and rho = res/M (mod p), s in S_p.
 * Filling each bucket t in order of res gives the new residues already sorted. */
static void lf_wheel_extend(lf_state_t *s, const lf_prime_t *e) {
  const uint32_t p = e->prime, n = e->nres;
  const uint64_t inv = modinverse((unsigned long)(s->mod % p), p);
  const size_t len = s->nres;
  uint32_t *sigma, rho, t;
  size_t *rho_count, *off, i, k, sum;
  uint64_t *res;

  New(0, sigma, n, uint32_t);
  Newz(0, rho_count, p, size_t);
  Newz(0, off, p, size_t);
  for (k = 0; k < n; k++)
    sigma[k] = (uint32_t)(e->res[k] * inv % p);
  for (i = 0; i < len; i++)
    rho_count[(s->res[i] % p) * inv % p]++;
  for (rho = 0; rho < p; rho++) {            /* bucket sizes */
    if (rho_count[rho] == 0)  continue;
    for (k = 0; k < n; k++)
      off[(sigma[k] >= rho) ? sigma[k]-rho : sigma[k]+p-rho] += rho_count[rho];
  }
  for (t = 0, sum = 0; t < p; t++) {         /* sizes -> offsets */
    size_t count = off[t];
    off[t] = sum;
    sum += count;
  }

  New(0, res, len * n, uint64_t);
  for (i = 0; i < len; i++) {
    uint64_t x = s->res[i];
    rho = (uint32_t)((x % p) * inv % p);
    for (k = 0; k < n; k++) {
      t = (sigma[k] >= rho) ? sigma[k]-rho : sigma[k]+p-rho;
      res[off[t]++] = x + s->mod * t;
    }
  }
  Safefree(sigma);  Safefree(rho_count);  Safefree(off);
  Safefree(s->res);
  s->res = res;
  s->nres = len * n;
  s->mod *= p;
  s->nwheel++;
  lf_clear_tables(s);
}

/* Add the best primes to the wheel while the candidates saved outweigh the
 * cost of a bigger wheel. */
static void lf_grow_wheel(lf_state_t *s, const lf_run_t *run, double width) {
  const double work = (run->nforms >= 8) ? 16.0 + run->nforms : 15.0;

  while (s->nres > 0) {
    const lf_prime_t *e = lf_prime_at(s, run, s->nwheel);
    if (e == NULL)  break;
    if (e->nres == 0) {              /* Every m is excluded by this prime */
      s->obstruction = e->prime;
      s->nwheel++;
      s->nres = 0;
      lf_clear_tables(s);
      break;
    }
    if (s->mod > LF_MAX_MOD / e->prime || s->nres > LF_MAX_RESIDUES / e->nres)
      break;
    if ((double)s->mod * e->prime * e->nres >= width * work * (e->prime - e->nres))
      break;
    lf_wheel_extend(s, e);
  }
}

/******************************************************************************/
/*                                 Bit tables                                 */

static const unsigned char* lf_table_bits(lf_state_t *s, size_t first,
                                          size_t nprimes, uint32_t period) {
  lf_table_t tab;
  size_t i, nbytes = ((size_t)period + 7) >> 3;

  for (i = 0; i < s->ntabs; i++)
    if (s->tabs[i].first == first && s->tabs[i].nprimes == nprimes)
      return s->tabs[i].bits;

  tab.first = first;
  tab.nprimes = nprimes;
  New(0, tab.bits, nbytes, unsigned char);
  memset(tab.bits, 0xFF, nbytes);
  for (i = first; i < first + nprimes; i++) {
    const lf_prime_t *e = s->seq[i];
    uint32_t r, j = 0, pos;
    for (r = 0; r < e->prime; r++) {
      if (j < e->nres && e->res[j] == r) { j++;  continue; }
      for (pos = r; pos < period; pos += e->prime)
        tab.bits[pos >> 3] &= (unsigned char)~(1U << (pos & 7));
    }
  }
  LF_PUSH(s->tabs, s->ntabs, s->captabs, lf_table_t, tab);
  return tab.bits;
}

/* Group the primes after the wheel into tables with period <= 5 * the
 * expected number of candidates.  Returns the number of tables. */
static size_t lf_build_tables(lf_state_t *s, const lf_run_t *run, double width,
                              uint32_t *periods, const unsigned char **tables) {
  size_t idx = s->nwheel, ntables = 0;
  double cand;

  s->nused = s->nwheel;
  if (s->nres == 0)  return 0;
  if (s->ntabs > LF_MAX_CACHED_TABLES)  lf_clear_tables(s);
  cand = width * (double)s->nres / (double)s->mod;

  while (ntables < LF_MAX_TABLES) {
    double max_period = cand * 5.0, pass = 1.0;
    uint32_t period = 1;
    size_t count = 0;
    const lf_prime_t *e;

    if (max_period > (double)LF_MAX_TABLE_PERIOD)
      max_period = (double)LF_MAX_TABLE_PERIOD;
    while ((e = lf_prime_at(s, run, idx+count)) != NULL
           && (double)period * e->prime <= max_period) {
      period *= e->prime;
      pass *= (double)e->nres / e->prime;
      count++;
    }
    if (count == 0 || pass > 0.9)  break;
    periods[ntables] = period;
    tables[ntables++] = lf_table_bits(s, idx, count, period);
    idx += count;
    cand *= pass;
  }
  s->nused = idx;
  return ntables;
}

/******************************************************************************/
/*                                  Scanning                                  */

static int lf_cmp_mpz(const void *x, const void *y) {
  return mpz_cmp(*(const mpz_t*)x, *(const mpz_t*)y);
}

/* Solutions in [lo, hi] where some form value equals a sieving prime. */
static void lf_find_exceptions(lf_run_t *run, const lf_state_t *s,
                               const mpz_t lo, const mpz_t hi) {
  size_t i, n;
  uint32_t j;

  run->nexc = run->iexc = 0;
  for (i = 0; i < s->nused; i++) {
    for (j = 0; j < run->nforms; j++) {
      mpz_ui_sub(run->m, s->seq[i]->prime, run->forms[j]->b);
      if (!mpz_divisible_p(run->m, run->forms[j]->a))  continue;
      mpz_divexact(run->m, run->m, run->forms[j]->a);
      if (mpz_cmp(run->m, lo) < 0 || mpz_cmp(run->m, hi) > 0)  continue;
      if (!lf_is_solution(run, run->m))  continue;
      if (run->nexc >= run->capexc) {
        run->capexc = run->capexc ? 2*run->capexc : 16;
        Renew(run->exc, run->capexc, mpz_t);
        for (n = run->nexc; n < run->capexc; n++)  mpz_init(run->exc[n]);
      }
      mpz_set(run->exc[run->nexc++], run->m);
    }
  }
  if (run->nexc > 1) {
    qsort(run->exc, run->nexc, sizeof(mpz_t), lf_cmp_mpz);
    for (i = 1, n = 1; i < run->nexc; i++)
      if (mpz_cmp(run->exc[i], run->exc[n-1]) != 0)
        mpz_swap(run->exc[n++], run->exc[i]);
    run->nexc = n;
  }
}

/* First index with arr[i] >= target. */
static size_t lf_lower(const uint64_t *arr, size_t n, uint64_t target) {
  size_t lo = 0, hi = n;
  while (lo < hi) {
    size_t mid = lo + ((hi - lo) >> 1);
    if (arr[mid] < target)  lo = mid+1;  else  hi = mid;
  }
  return lo;
}

/* Scan [lo, hi] period by period: m = base + res with base a multiple of M. */
static void lf_scan_wheel(lf_run_t *run, const lf_state_t *s, size_t ntables,
                          const uint32_t *periods,
                          const unsigned char* const *tables,
                          const mpz_t lo, const mpz_t hi) {
  const uint64_t *res = s->res;
  uint32_t rem[LF_MAX_TABLES], step[LF_MAX_TABLES], i;
  size_t j, idx, idx_end;
  mpz_t base, mod, left, m, *vstep;
  int last;

  mpz_init(base);  mpz_init(mod);  mpz_init(left);  mpz_init(m);
  lf_set_u64(mod, s->mod);
  mpz_fdiv_r(left, lo, mod);
  mpz_sub(base, lo, left);
  idx = lf_lower(res, s->nres, lf_get_u64(left));

  New(0, vstep, run->nforms, mpz_t);
  for (i = 0; i < run->nforms; i++) {
    mpz_init(vstep[i]);
    mpz_mul(vstep[i], run->forms[i]->a, mod);
    mpz_mul(run->vbase[i], run->forms[i]->a, base);
    mpz_add(run->vbase[i], run->vbase[i], run->forms[i]->b);
  }
  for (j = 0; j < ntables; j++) {
    rem[j] = (uint32_t)mpz_fdiv_ui(base, periods[j]);
    step[j] = (uint32_t)(s->mod % periods[j]);
  }

  do {
    mpz_sub(left, hi, base);
    last = mpz_cmp(left, mod) < 0;
    idx_end = last ? lf_lower(res, s->nres, lf_get_u64(left)+1) : s->nres;

    for (; idx < idx_end; idx++) {
      const uint64_t r = res[idx];
      for (j = 0; j < ntables; j++) {
        uint32_t q = (uint32_t)((rem[j] + r) % periods[j]);
        if (!((tables[j][q >> 3] >> (q & 7)) & 1))  break;
      }
      if (j < ntables || !lf_test(run, r))  continue;
      lf_set_u64(m, r);
      mpz_add(m, m, base);
      if (lf_emit(run, m))  { last = 1;  break; }
    }

    idx = 0;
    if (!last) {
      mpz_add(base, base, mod);
      for (i = 0; i < run->nforms; i++)
        mpz_add(run->vbase[i], run->vbase[i], vstep[i]);
      for (j = 0; j < ntables; j++) {
        rem[j] += step[j];
        if (rem[j] >= periods[j])  rem[j] -= periods[j];
      }
    }
  } while (!last);

  for (i = 0; i < run->nforms; i++)  mpz_clear(vstep[i]);
  Safefree(vstep);
  mpz_clear(base);  mpz_clear(mod);  mpz_clear(left);  mpz_clear(m);
}

/* Sieve one window in which every form value is at least 2.
 * Returns 1 if no solution can lie above hi. */
static int lf_window(lf_run_t *run, lf_state_t *s,
                     const mpz_t lo, const mpz_t hi) {
  uint32_t periods[LF_MAX_TABLES];
  const unsigned char *tables[LF_MAX_TABLES];
  size_t ntables;
  double width;
  uint32_t i;
  int done = 0;

  mpz_sub(run->t, hi, lo);
  width = (mpz_sizeinbase(run->t, 2) > 900) ? 1e270 : mpz_get_d(run->t) + 1.0;

  lf_grow_wheel(s, run, width);
  ntables = lf_build_tables(s, run, width, periods, tables);
  lf_find_exceptions(run, s, lo, hi);

  if (s->nres > 0)
    lf_scan_wheel(run, s, ntables, periods, tables, lo, hi);
  while (!run->stopped && run->iexc < run->nexc)
    lf_report(run, run->exc[run->iexc++]);

  /* If a prime p excludes every m, a solution needs a form value equal to p. */
  if (s->obstruction) {
    done = 1;
    for (i = 0; i < run->nforms && done; i++) {
      mpz_ui_sub(run->m, s->obstruction, run->forms[i]->b);
      mpz_fdiv_q(run->m, run->m, run->forms[i]->a);
      if (mpz_cmp(run->m, hi) > 0)  done = 0;
    }
  }
  return done;
}

/******************************************************************************/
/*                                   Search                                   */

static int lf_cmp_form(const void *x, const void *y) {
  const linear_form_t *f = *(const linear_form_t* const *)x;
  const linear_form_t *g = *(const linear_form_t* const *)y;
  int c;
  if ((c = mpz_cmpabs(f->a, g->a)) != 0)  return c;
  if ((c = mpz_cmpabs(f->b, g->b)) != 0)  return c;
  if ((c = mpz_cmp(f->a, g->a)) != 0)     return c;
  return mpz_cmp(f->b, g->b);
}

static void lf_search_sieve(lf_run_t *run, const mpz_t lo, const mpz_t hi,
                            int has_hi, int incremental) {
  lf_state_t state;
  mpz_t cur, end, span;
  int done = 0;

  mpz_init_set(cur, lo);
  mpz_init(end);
  mpz_init_set_ui(span, LF_FIRST_WINDOW);
  lf_state_init(&state);

  while (!done && !run->stopped) {
    int final = 0;
    if (incremental || !has_hi) {
      mpz_add(end, cur, span);
      mpz_sub_ui(end, end, 1);
      mpz_mul_2exp(span, span, 1);
      if (has_hi && mpz_cmp(end, hi) >= 0)  { mpz_set(end, hi);  final = 1; }
    } else {
      mpz_set(end, hi);
      final = 1;
    }
    done = lf_window(run, &state, cur, end) || final;
    mpz_add_ui(cur, end, 1);
  }

  lf_state_clear(&state);
  mpz_clear(cur);  mpz_clear(end);  mpz_clear(span);
}

void sieve_linear_forms(const mpz_t beg, const mpz_t end,
                        const linear_form_t *forms, uint32_t nforms,
                        int incremental,
                        linear_form_found_t found, void *ctx) {
  lf_run_t run;
  mpz_t lo, hi, q, fixed;
  const int has_end = (end != NULL);
  int has_hi = has_end, have_fixed = 0;
  uint32_t i, n, nactive = 0;
  size_t j;

  if (nforms == 0)  return;
  mpz_init_set(lo, beg);
  mpz_init(hi);
  if (has_end)  mpz_set(hi, end);
  mpz_init(q);  mpz_init(fixed);

  memset(&run, 0, sizeof(run));
  run.found = found;
  run.ctx = ctx;
  New(0, run.forms, nforms, const linear_form_t*);
  New(0, run.vals,  nforms, mpz_t);
  New(0, run.vbase, nforms, mpz_t);
  for (i = 0; i < nforms; i++) { mpz_init(run.vals[i]);  mpz_init(run.vbase[i]); }
  mpz_init(run.m);  mpz_init(run.t);

  /* Restrict to the m where every form is at least 2. */
  for (i = 0; i < nforms; i++) {
    const int sign = mpz_sgn(forms[i].a);
    if (sign == 0) {                          /* A constant must be prime */
      if (mpz_cmp_ui(forms[i].b, 2) < 0 || !_GMP_is_prob_prime(forms[i].b))
        goto cleanup;
      continue;
    }
    mpz_ui_sub(q, 2, forms[i].b);
    if (sign > 0) {                           /* m >= ceil((2-b)/a) */
      mpz_cdiv_q(q, q, forms[i].a);
      if (mpz_cmp(q, lo) > 0)  mpz_set(lo, q);
    } else {                                  /* m <= floor((2-b)/a) */
      mpz_fdiv_q(q, q, forms[i].a);
      if (!has_hi || mpz_cmp(q, hi) < 0)  mpz_set(hi, q);
      has_hi = 1;
    }
  }
  if (has_hi && mpz_cmp(lo, hi) > 0)
    goto cleanup;

  /* If g = gcd(a,b) > 1, a*m+b is prime only when it equals g, which happens
   * for at most one m; every other form is then checked at that m. */
  for (i = 0; i < nforms; i++) {
    if (mpz_sgn(forms[i].a) == 0)  continue;
    mpz_gcd(q, forms[i].a, forms[i].b);
    if (mpz_cmp_ui(q, 1) == 0) {
      run.forms[nactive++] = &forms[i];
      continue;
    }
    if (!_GMP_is_prob_prime(q))  goto cleanup;
    mpz_sub(q, q, forms[i].b);
    if (!mpz_divisible_p(q, forms[i].a))  goto cleanup;
    mpz_divexact(q, q, forms[i].a);
    if (have_fixed && mpz_cmp(q, fixed) != 0)  goto cleanup;
    mpz_set(fixed, q);
    have_fixed = 1;
  }

  if (have_fixed) {
    if (mpz_cmp(fixed, lo) >= 0 && (!has_hi || mpz_cmp(fixed, hi) <= 0)) {
      for (i = 0, n = 0; i < nforms; i++)
        if (mpz_sgn(forms[i].a) != 0)
          run.forms[n++] = &forms[i];
      run.nforms = n;
      /* The values may equal g, so use the general test on each. */
      for (i = 0; i < n; i++) {
        mpz_mul(q, run.forms[i]->a, fixed);
        mpz_add(q, q, run.forms[i]->b);
        if (!_GMP_is_prob_prime(q))  goto cleanup;
      }
      lf_report(&run, fixed);
    }
    goto cleanup;
  }

  if (nactive == 0) {                         /* Only prime constants */
    mpz_set(q, lo);
    while (!run.stopped && (!has_hi || mpz_cmp(q, hi) <= 0)) {
      lf_report(&run, q);
      mpz_add_ui(q, q, 1);
    }
    goto cleanup;
  }

  /* Sort and remove duplicate forms. */
  qsort(run.forms, nactive, sizeof(run.forms[0]), lf_cmp_form);
  for (i = 1, n = 1; i < nactive; i++)
    if (lf_cmp_form(&run.forms[i], &run.forms[n-1]) != 0)
      run.forms[n++] = run.forms[i];
  run.nforms = n;

  if (has_hi) {
    mpz_sub(q, hi, lo);
    if (mpz_cmp_ui(q, LF_TINY_WIDTH) < 0) {
      for (mpz_set(q, lo); !run.stopped && mpz_cmp(q, hi) <= 0; mpz_add_ui(q, q, 1))
        if (lf_is_solution(&run, q))
          lf_report(&run, q);
      goto cleanup;
    }
  }
  lf_search_sieve(&run, lo, hi, has_hi, incremental);

cleanup:
  for (j = 0; j < run.capexc; j++)  mpz_clear(run.exc[j]);
  Safefree(run.exc);
  for (i = 0; i < nforms; i++) { mpz_clear(run.vals[i]);  mpz_clear(run.vbase[i]); }
  Safefree(run.vals);  Safefree(run.vbase);  Safefree(run.forms);
  mpz_clear(run.m);  mpz_clear(run.t);
  mpz_clear(lo);  mpz_clear(hi);  mpz_clear(q);  mpz_clear(fixed);
}
