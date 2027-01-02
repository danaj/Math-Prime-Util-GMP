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
 *  4. The next several hundred or thousand are applied to each survivor one
 *     at a time, by a single reduction of m and a bit lookup.  How many is
 *     set by the cost of the primality tests that they avoid.
 *  5. Survivors are tested with BPSW: a base-2 strong test for every form,
 *     then a Lucas test for every form.
 *
 * The range, the coefficients, and the form values are mpz, so there is no
 * size limit on any of them.  Only the wheel is native: M <= 2^62 with
 * uint64_t residues, independent of the sizes of UV and unsigned long.
 *
 * While every form value in a window fits a machine word (64 bits with a
 * 128-bit type, otherwise 32), candidates are tested without mpz, in
 * Montgomery arithmetic; a search that passes that size continues with mpz.
 *
 * The sieve removes m whose form value is a sieving prime p, yet that value is
 * itself prime.  Those m = (p - b_i)/a_i are few, so they are tested
 * separately (for the filter primes as well) and merged into the output.
 *
 * Perl's main interpreter can reuse the primes, wheel and tables for the
 * same forms across calls, subject to LF_CACHE_MAX_BYTES.
 */

/* Largest value passed directly to mpz _ui functions.  It may be lowered to
 * exercise the path used when unsigned long is narrower than the residues. */
#ifndef LF_UI_MAX
  #define LF_UI_MAX  ULONG_MAX
#endif

/* Width of the fixed-size word used for candidate tests.  It may be set to 32
 * to exercise the path used when there is no 128-bit type. */
#ifndef LF_NAT_BITS
  #if HAVE_UINT128
    #define LF_NAT_BITS  64
  #else
    #define LF_NAT_BITS  32
  #endif
#endif
#if LF_NAT_BITS == 64 && !HAVE_UINT128
  #error LF_NAT_BITS 64 needs a 128-bit type
#endif
#if LF_NAT_BITS == 64
  typedef uint64_t lf_w;
  typedef uint128_t lf_ww;
#else
  typedef uint32_t lf_w;
  typedef uint64_t lf_ww;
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
#define LF_NAT_SMALL         2809                      /* 53^2: trial division is exact */
#define LF_WHEEL_WORK_SCALE  0.25                      /* Cost of a wheel residue
                                                          relative to a visit */
#define LF_SMALL_BITS        22                        /* Prime table below 2^22 */
#define LF_SMALL_MIN_CAND    30000                     /* Candidates seen before building it */
#define LF_FILTER_MIN_CAND   256                       /* Fewest expected candidates */
#define LF_FILTER_MAX_PRIME  16384                     /* Largest filter prime */
#define LF_FILTER_MAX        2048                      /* Most filter primes */
#define LF_FILTER_MAX_WIDTH  4.0e18                    /* Offsets fit in uint64_t */
#define LF_CACHE_MAX_BYTES   ((size_t)64 << 20)        /* Largest state kept */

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
/* z mod 2^LF_NAT_BITS, for any sign of z.  tmp is scratch. */
static lf_w lf_mpz_w(const mpz_t z, mpz_t tmp) {
  mpz_fdiv_r_2exp(tmp, z, LF_NAT_BITS);
  return (lf_w) lf_get_u64(tmp);
}

/******************************************************************************/
/*                    Primality of a fixed-width integer                      */

/* BPSW in Montgomery arithmetic for n < 2^LF_NAT_BITS: a base-2 strong test,
 * then the almost extra strong Lucas test with the same parameters as
 * _GMP_is_almost_extra_strong_lucas_pseudoprime(n, 1).  Both are exact below
 * 2^64.  n is odd and at least LF_NAT_SMALL. */

typedef struct { lf_w n, ninv, one, two; } lf_mont_t;

static INLINE lf_w lf_madd(lf_w a, lf_w b, lf_w n) {
  lf_w gap = n - b;
  return (a >= gap) ? a - gap : a + b;
}
static INLINE lf_w lf_msub(lf_w a, lf_w b, lf_w n) {
  return (a >= b) ? a - b : n - (b - a);
}
static INLINE lf_w lf_mmul(lf_w a, lf_w b, const lf_mont_t *c) {
  const lf_ww ab = (lf_ww)a * b;
  const lf_w lo = (lf_w)ab, hi = (lf_w)(ab >> LF_NAT_BITS);
  const lf_w m = lo * c->ninv;
  const lf_w mn_hi = (lf_w)(((lf_ww)m * c->n) >> LF_NAT_BITS);
  const lf_w u = hi + mn_hi;
  const int carry = (u < hi);
  const lf_w v = u + (lo != 0);
  /* The low word of ab + m*n is zero; its carry is exactly (lo != 0). */
  return (carry || v < u || v >= c->n) ? v - c->n : v;
}
static void lf_minit(lf_mont_t *c, lf_w n) {
  lf_w x = (3 * n) ^ 2;                    /* n * x == 1 mod 2^5 */
  x *= 2 - n * x;  x *= 2 - n * x;  x *= 2 - n * x;  x *= 2 - n * x;
  c->n = n;
  c->ninv = (lf_w)0 - x;
  c->one = (lf_w)(-1) % n + 1;             /* 2^w mod n */
  c->two = lf_madd(c->one, c->one, n);
}

static INLINE unsigned lf_bitlen(lf_w x) {       /* x > 0 */
#if defined(__GNUC__)
  return 64 - (unsigned) __builtin_clzll((unsigned long long) x);
#else
  unsigned b = 0;
  while (x) { b++;  x >>= 1; }
  return b;
#endif
}

/* A bit table of the odd primes below 2^LF_SMALL_BITS, built when a window is
 * big enough to repay it.  A lookup beats any test. */
static unsigned char *lf_small_build(void) {
  const size_t lim = (size_t)1 << LF_SMALL_BITS;
  size_t i, j;
  unsigned char *tab;
  Newz(0, tab, lim >> 4, unsigned char);            /* bit n>>1 set: n composite */
  for (i = 3; i * i < lim; i += 2)
    if (!((tab[(i >> 1) >> 3] >> ((i >> 1) & 7)) & 1))
      for (j = i * i; j < lim; j += 2 * i)
        tab[(j >> 1) >> 3] |= (unsigned char)(1U << ((j >> 1) & 7));
  return tab;
}
/* n < 2^LF_SMALL_BITS; only after lf_small_build. */
static INLINE int lf_small_is_prime(const unsigned char *tab, lf_w n) {
  if ((n & 1) == 0)  return n == 2;
  return n > 1 && !((tab[(n >> 1) >> 3] >> ((n >> 1) & 7)) & 1);
}

static int lf_nat_small_prime(lf_w n) {          /* n < LF_NAT_SMALL */
  lf_w f;
  if (n < 2 || ((n & 1) == 0 && n != 2))  return 0;
  for (f = 3; f * f <= n; f += 2)
    if (n % f == 0)  return 0;
  return 1;
}

static int lf_nat_sprp2(lf_w n) {
  lf_mont_t c;
  lf_w d = n - 1, x, minus1;
  unsigned s = 0, b;

  while ((d & 1) == 0) { d >>= 1;  s++; }
  lf_minit(&c, n);
  minus1 = n - c.one;
  x = c.two;                                /* 2^1 */
  for (b = lf_bitlen(d) - 1; b-- > 0; ) {
    x = lf_mmul(x, x, &c);
    if ((d >> b) & 1)  x = lf_madd(x, x, n);
  }
  if (x == c.one || x == minus1)  return 1;
  while (--s > 0) {
    x = lf_mmul(x, x, &c);
    if (x == minus1)  return 1;
    if (x == c.one)   return 0;
  }
  return 0;
}

static int lf_nat_jacobi(lf_w a, lf_w n) {       /* n odd, > 0 */
  int j = 1;
  a %= n;
  while (a != 0) {
    while ((a & 1) == 0) {
      a >>= 1;
      if ((n & 7) == 3 || (n & 7) == 5)  j = -j;
    }
    { lf_w t = a;  a = n;  n = t; }
    if ((a & 3) == 3 && (n & 3) == 3)  j = -j;
    a %= n;
  }
  return (n == 1) ? j : 0;
}

static int lf_nat_is_square(lf_w n) {
  lf_w r = (lf_w) sqrt((double)n);
  while ((lf_ww)r * r > n)        r--;
  while ((lf_ww)(r+1) * (r+1) <= n) r++;
  return (lf_ww)r * r == n;
}

static int lf_nat_lucas(lf_w n) {
  lf_mont_t c;
  lf_w P, D, d, V, W, Pm, minus2;
  unsigned s, b, i;

  for (P = 3; ; P++) {                      /* Baillie's parameters, as the mpz code */
    int j;
    if (P > 65535)  return 0;
    D = P * P - 4;
    j = lf_nat_jacobi(D, n);
    if (j == 0) {
      if (D % n != 0)  return 0;            /* a proper factor of n */
      continue;                             /* n divides D */
    }
    if (j == -1)  break;
    if (P == 3+20 && lf_nat_is_square(n))  return 0;
  }

  d = (n >> 1) + 1;                         /* (n+1)/2, no overflow */
  s = 1;
  while ((d & 1) == 0) { d >>= 1;  s++; }   /* n+1 = d * 2^s, d odd */

  lf_minit(&c, n);
  Pm = 0;                                   /* P in Montgomery form */
  for (i = 16; i-- > 0; ) {
    Pm = lf_madd(Pm, Pm, n);
    if ((P >> i) & 1)  Pm = lf_madd(Pm, c.one, n);
  }
  V = Pm;                                   /* V_k, V_{k+1} */
  W = lf_msub(lf_mmul(Pm, Pm, &c), c.two, n);
  for (b = lf_bitlen(d) - 1; b-- > 0; ) {
    if ((d >> b) & 1) {
      V = lf_msub(lf_mmul(V, W, &c), Pm, n);
      W = lf_msub(lf_mmul(W, W, &c), c.two, n);
    } else {
      W = lf_msub(lf_mmul(V, W, &c), Pm, n);
      V = lf_msub(lf_mmul(V, V, &c), c.two, n);
    }
  }
  minus2 = n - c.two;
  if (V == c.two || V == minus2)  return 1;
  s--;                                      /* The test uses r < s-1 */
  while (s-- > 0) {
    if (V == 0)  return 1;
    if (s > 0)  V = lf_msub(lf_mmul(V, V, &c), c.two, n);
  }
  return 0;
}

/******************************************************************************/
/*                          The forms and the results                         */

typedef struct lf_filt_s {
  uint64_t magic;         /* floor((2^64-1) / q) */
  uint32_t q, lo_mod;     /* a prime, and (low end of the window) mod q */
  const uint64_t *bits;   /* bit r set iff m == r (mod q) makes some form divisible by q */
} lf_filt_t;

typedef struct {
  const linear_form_t **forms;   /* ascending: tested last to first */
  uint32_t nforms;
  mpz_t *vals;                   /* form values of the current candidate */
  mpz_t *vbase;                  /* a*base + b for the current wheel period */
  mpz_t m, t;
  int native;                    /* this window's values fit lf_w */
  lf_w *na, *nb, *nv;            /* forms mod 2^LF_NAT_BITS; values being tested */
  unsigned minbits, maxbits;     /* sizes of the smallest and largest form value */
  lf_filt_t *filt;               /* second-stage filter for this window */
  size_t nfilt;
  mpz_t *exc;                    /* solutions the sieve cannot see */
  size_t nexc, iexc, capexc;
  linear_form_found_t found;
  void *ctx;
  int stopped;
} lf_run_t;

/* Use these tests for constants and fixed candidates too.  Restricting
 * primality_pretest to small values avoids its lazy large primorials. */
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
    if (!lf_pass1(run->vals[i]))
      return 0;
  }
  for (i = run->nforms; i-- > 0; )
    if (!lf_pass2(run->vals[i]))
      return 0;
  return 1;
}

/* The same test for a window in which every value fits lf_w.  m is the
 * candidate modulo 2^LF_NAT_BITS, and the values are exact despite the wrap. */
static int lf_nat_test(lf_run_t *run, lf_w m, const unsigned char *small_tab) {
  uint32_t i;
  lf_w *v = run->nv;
  for (i = run->nforms; i-- > 0; ) {
    const lf_w n = run->na[i] * m + run->nb[i];
    if (small_tab != NULL && n < ((lf_w)1 << LF_SMALL_BITS)) {
      if (!lf_small_is_prime(small_tab, n))  return 0;
      v[i] = 0;                             /* proven */
    } else if (n < LF_NAT_SMALL) {
      if (!lf_nat_small_prime(n))  return 0;
      v[i] = 0;                             /* proven */
    } else {
      if ((n & 1) == 0 || !lf_nat_sprp2(n))  return 0;
      v[i] = n;
    }
  }
  for (i = run->nforms; i-- > 0; )
    if (v[i] != 0 && !lf_nat_lucas(v[i]))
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

/* The estimated cost in ns of testing one candidate form value. */
static double lf_test_ns(int native, unsigned bits) {
  double r;
  if (native)  return 300.0;
  r = (double)bits / 128.0;
  if (r < 0.5)  r = 0.5;
  return 1800.0 * pow(r, 2.3);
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
  size_t nbytes;
  unsigned char *bits;     /* bit i is set iff i mod p is in S_p for every p */
} lf_table_t;

typedef struct {
  uint32_t nforms;         /* The forms, canonical: sorted, no duplicates */
  linear_form_t *cf;
  const linear_form_t **fp;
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
  lf_filt_t *filt;         /* Filter for seq[filt_first .. filt_first+nfilt-1] */
  uint64_t *filt_bits;
  size_t nfilt, filt_first, filt_nbits;
  double filt_frac;        /* Built for this selectivity threshold */
  size_t filt_maxf;        /*   and this limit on the number of primes */
  int filt_valid;
  unsigned char *small_tab;   /* Small primes shared by this sieve's windows */
  double small_seen;          /* Candidates seen before building the table */
} lf_state_t;

static int lf_cmp_form(const void *x, const void *y) {
  const linear_form_t *f = *(const linear_form_t* const *)x;
  const linear_form_t *g = *(const linear_form_t* const *)y;
  int c;
  if ((c = mpz_cmpabs(f->a, g->a)) != 0)  return c;
  if ((c = mpz_cmpabs(f->b, g->b)) != 0)  return c;
  if ((c = mpz_cmp(f->a, g->a)) != 0)     return c;
  return mpz_cmp(f->b, g->b);
}

/* A new state for these forms, which are already sorted and distinct. */
static lf_state_t* lf_state_new(const linear_form_t* const *forms, uint32_t n) {
  lf_state_t *s;
  uint32_t i;
  Newz(0, s, 1, lf_state_t);
  s->nforms = n;
  New(0, s->cf, n, linear_form_t);
  New(0, s->fp, n, const linear_form_t*);
  for (i = 0; i < n; i++) {
    mpz_init_set(s->cf[i].a, forms[i]->a);
    mpz_init_set(s->cf[i].b, forms[i]->b);
    s->fp[i] = &s->cf[i];
  }
  s->last_prime = 1;
  s->mod = 1;
  New(0, s->res, 1, uint64_t);
  s->res[0] = 0;
  s->nres = 1;
  return s;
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

static void lf_state_free(lf_state_t *s) {
  size_t i;
  if (s == NULL)  return;
  for (i = 0; i < s->nready; i++)  lf_prime_free(s->ready[i]);
  for (i = 0; i < s->nseq; i++)    lf_prime_free(s->seq[i]);
  lf_clear_tables(s);
  for (i = 0; i < s->nforms; i++) { mpz_clear(s->cf[i].a);  mpz_clear(s->cf[i].b); }
  Safefree(s->cf);  Safefree(s->fp);
  Safefree(s->ready);  Safefree(s->seq);  Safefree(s->tabs);  Safefree(s->res);
  Safefree(s->filt);  Safefree(s->filt_bits);
  Safefree(s->small_tab);
  Safefree(s);
}

/* Only the original interpreter may read, replace or free cached state.
 * With ithreads, PL_curinterp identifies it even if a worker calls first. */
static int lf_can_cache(void) {
#if defined(STANDALONE)
  return 0;
#elif defined(USE_ITHREADS)
  dTHX;
  return aTHX == PL_curinterp;
#else
  return 1;
#endif
}

static size_t lf_state_bytes(const lf_state_t *s) {
  size_t i, n = s->nres * sizeof(uint64_t) + s->filt_nbits;
  if (s->small_tab != NULL)  n += (size_t)1 << (LF_SMALL_BITS - 4);
  for (i = 0; i < s->ntabs; i++)  n += s->tabs[i].nbytes;
  for (i = 0; i < s->nseq; i++)   n += s->seq[i]->nres * sizeof(uint32_t) + sizeof(lf_prime_t);
  return n;
}

/* One state is kept between calls, for repeated searches with the same forms. */
static lf_state_t *lf_cache = NULL;

static lf_state_t* lf_cache_take(const linear_form_t* const *forms, uint32_t n) {
  lf_state_t *s;
  uint32_t i;
  if (!lf_can_cache())  return NULL;
  s = lf_cache;
  if (s == NULL || s->nforms != n)  return NULL;
  for (i = 0; i < n; i++)
    if (mpz_cmp(s->cf[i].a, forms[i]->a) != 0 || mpz_cmp(s->cf[i].b, forms[i]->b) != 0)
      return NULL;
  lf_cache = NULL;
  return s;
}
static void lf_cache_put(lf_state_t *s) {
  if (!lf_can_cache() || lf_state_bytes(s) > LF_CACHE_MAX_BYTES) {
    lf_state_free(s);
    return;
  }
  lf_state_free(lf_cache);
  lf_cache = s;
}
void sieve_linear_forms_free_cache(void) {
  if (!lf_can_cache())  return;
  lf_state_free(lf_cache);
  lf_cache = NULL;
}

/* The admissible residues of p, or NULL if no residue of m is excluded. */
static lf_prime_t* lf_make_prime(const lf_state_t *s, uint32_t p) {
  lf_prime_t *e;
  unsigned char *forbidden;
  uint32_t i, n, nforbidden = 0;

  Newz(0, forbidden, p, unsigned char);
  for (i = 0; i < s->nforms; i++) {
    uint32_t a = (uint32_t)mpz_fdiv_ui(s->fp[i]->a, p), b, r;
    if (a == 0)  continue;
    b = (uint32_t)mpz_fdiv_ui(s->fp[i]->b, p);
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
static lf_prime_t* lf_pull(lf_state_t *s) {
  const UV k = s->nforms;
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
    e = lf_make_prime(s, (uint32_t)p);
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
static lf_prime_t* lf_prime_at(lf_state_t *s, size_t idx) {
  while (s->nseq <= idx) {
    lf_prime_t *e = lf_pull(s);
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
  uint32_t *sigma, *rhos, rho, t;
  size_t *rho_count, *off, i, k, sum;
  uint64_t *res;

  New(0, sigma, n, uint32_t);
  New(0, rhos, len, uint32_t);
  Newz(0, rho_count, p, size_t);
  Newz(0, off, p, size_t);
  for (k = 0; k < n; k++)
    sigma[k] = (uint32_t)(e->res[k] * inv % p);
  for (i = 0; i < len; i++) {
    rhos[i] = (uint32_t)((s->res[i] % p) * inv % p);
    rho_count[rhos[i]]++;
  }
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
    const uint64_t x = s->res[i];
    rho = rhos[i];
    for (k = 0; k < n; k++) {
      t = (sigma[k] >= rho) ? sigma[k]-rho : sigma[k]+p-rho;
      res[off[t]++] = x + s->mod * t;
    }
  }
  Safefree(sigma);  Safefree(rhos);  Safefree(rho_count);  Safefree(off);
  Safefree(s->res);
  s->res = res;
  s->nres = len * n;
  s->mod *= p;
  s->nwheel++;
  lf_clear_tables(s);
  s->filt_valid = 0;
}

/* Add the best primes to the wheel while the candidates saved outweigh the
 * cost of a bigger wheel. */
static void lf_grow_wheel(lf_state_t *s, double width) {
  const double work = LF_WHEEL_WORK_SCALE * ((s->nforms >= 8) ? 16.0 + s->nforms : 15.0);

  while (s->nres > 0) {
    const lf_prime_t *e = lf_prime_at(s, s->nwheel);
    if (e == NULL)  break;
    if (e->nres == 0) {              /* Every m is excluded by this prime */
      s->obstruction = e->prime;
      s->nwheel++;
      s->nres = 0;
      lf_clear_tables(s);
      s->filt_valid = 0;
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
  tab.nbytes = nbytes;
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
static size_t lf_build_tables(lf_state_t *s, double width,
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
    while ((e = lf_prime_at(s, idx+count)) != NULL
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
/*                                Second stage                                */

/* The primes after the tables, applied to each survivor m one at a time:
 * a reduction of m - lo and a bit lookup, however many forms there are.
 * The number of primes follows the cost of the tests that they save. */

#if HAVE_UINT128
static INLINE uint32_t lf_rmod(uint64_t d, uint32_t q, uint64_t magic) {
  uint64_t t = d - (uint64_t)(((uint128_t)d * magic) >> 64) * q;
  if (t >= q)  t -= q;
  return (uint32_t)t;
}
#else
static INLINE uint32_t lf_rmod(uint64_t d, uint32_t q, uint64_t magic) {
  (void) magic;
  return (uint32_t)(d % q);
}
#endif

static int lf_filter_rejects(const lf_run_t *run, uint64_t d) {
  size_t j;
  for (j = 0; j < run->nfilt; j++) {
    const lf_filt_t *f = &run->filt[j];
    uint32_t r = lf_rmod(d, f->q, f->magic) + f->lo_mod;
    if (r >= f->q)  r -= f->q;
    if ((f->bits[r >> 6] >> (r & 63)) & 1)  return 1;
  }
  return 0;
}

static void lf_build_filter(lf_run_t *run, lf_state_t *s, const mpz_t lo,
                            double cand, double width) {
  double test_ns, frac, maxf_d;
  size_t t, maxf, usable;

  Safefree(run->filt);
  run->filt = NULL;
  run->nfilt = 0;
  if (s->nres == 0 || cand < LF_FILTER_MIN_CAND || width >= LF_FILTER_MAX_WIDTH)
    return;

  test_ns = lf_test_ns(run->native, run->maxbits);
  frac = test_ns / 2.5;                   /* A prime must remove 1/frac of them */
  if (frac < 100.0)   frac = 100.0;
  if (frac > 8000.0)  frac = 8000.0;
  maxf_d = cand * test_ns / 60000.0;      /* Building costs about 2us per prime */
  maxf = (maxf_d < 64.0) ? 64 : (maxf_d > LF_FILTER_MAX) ? LF_FILTER_MAX : (size_t)maxf_d;

  if (!s->filt_valid || s->filt_first != s->nused
      || frac > s->filt_frac || maxf > s->filt_maxf) {
    size_t nf = 0, nwords = 0;
    const lf_prime_t *e;
    uint64_t *bits;

    Safefree(s->filt);  Safefree(s->filt_bits);
    s->filt = NULL;  s->filt_bits = NULL;  s->nfilt = 0;  s->filt_nbits = 0;
    s->filt_first = s->nused;  s->filt_valid = 1;
    s->filt_frac = frac;  s->filt_maxf = maxf;
    while (nf < maxf && (e = lf_prime_at(s, s->nused + nf)) != NULL) {
      if (e->prime > LF_FILTER_MAX_PRIME || e->nres == 0
          || (double)(e->prime - e->nres) * frac < (double)e->prime)
        break;
      nwords += (e->prime + 63) >> 6;
      nf++;
    }
    if (nf > 0) {
      New(0, s->filt, nf, lf_filt_t);
      Newz(0, s->filt_bits, nwords, uint64_t);
      s->filt_nbits = nwords * sizeof(uint64_t);
      bits = s->filt_bits;
      for (t = 0; t < nf; t++) {
        uint32_t r, j = 0, q;
        e = s->seq[s->nused + t];
        q = e->prime;
        for (r = 0; r < q; r++) {                   /* forbidden = not admissible */
          if (j < e->nres && e->res[j] == r) { j++;  continue; }
          bits[r >> 6] |= (uint64_t)1 << (r & 63);
        }
        s->filt[t].magic = (~(uint64_t)0) / q;
        s->filt[t].q = q;
        s->filt[t].lo_mod = 0;
        s->filt[t].bits = bits;
        bits += (q + 63) >> 6;
      }
      s->nfilt = nf;
    }
  }

  /* Use the cached primes that this window would have chosen. */
  for (usable = 0; usable < s->nfilt && usable < maxf; usable++) {
    const lf_prime_t *e = s->seq[s->filt_first + usable];
    if ((double)(e->prime - e->nres) * frac < (double)e->prime)  break;
  }
  if (usable == 0)  return;
  New(0, run->filt, usable, lf_filt_t);
  for (t = 0; t < usable; t++) {
    run->filt[t] = s->filt[t];
    run->filt[t].lo_mod = (uint32_t)mpz_fdiv_ui(lo, run->filt[t].q);
  }
  run->nfilt = usable;
}

/******************************************************************************/
/*                                  Scanning                                  */

static int lf_cmp_mpz(const void *x, const void *y) {
  return mpz_cmp(*(const mpz_t*)x, *(const mpz_t*)y);
}

/* Solutions in [lo, hi] where some form value equals one of the first nprimes
 * sieving primes. */
static void lf_find_exceptions(lf_run_t *run, const lf_state_t *s, size_t nprimes,
                               const mpz_t lo, const mpz_t hi) {
  size_t i, n;
  uint32_t j;

  run->nexc = run->iexc = 0;
  for (j = 0; j < run->nforms; j++) {
    const linear_form_t *f = run->forms[j];
    unsigned long plo, phi;

    /* The form values in the window span [vmin, vmax]; only primes in that
     * span can be a value.  Usually there are none. */
    mpz_mul(run->m, f->a, lo);  mpz_add(run->m, run->m, f->b);
    mpz_mul(run->t, f->a, hi);  mpz_add(run->t, run->t, f->b);
    if (mpz_cmp(run->m, run->t) > 0)  mpz_swap(run->m, run->t);
    if (mpz_cmp_ui(run->t, 2) < 0 || mpz_cmp_ui(run->m, LF_MAX_PRIME) > 0)
      continue;
    plo = (mpz_cmp_ui(run->m, 2) < 0) ? 2UL : mpz_get_ui(run->m);
    phi = (mpz_cmp_ui(run->t, LF_MAX_PRIME) > 0) ? (unsigned long)LF_MAX_PRIME
                                                  : mpz_get_ui(run->t);
    for (i = 0; i < nprimes; i++) {
      const unsigned long p = s->seq[i]->prime;
      if (p < plo || p > phi)  continue;
      mpz_ui_sub(run->m, p, f->b);
      if (!mpz_divisible_p(run->m, f->a))  continue;
      mpz_divexact(run->m, run->m, f->a);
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
  const int native = run->native;
  uint32_t rem[LF_MAX_TABLES], step[LF_MAX_TABLES], cur[LF_MAX_TABLES], i;
  uint64_t last[LF_MAX_TABLES], base_off;
  size_t j, idx, idx_end;
  mpz_t base, mod, left, m, *vstep = NULL;
  lf_w base_w = 0;
  int final;

  mpz_init(base);  mpz_init(mod);  mpz_init(left);  mpz_init(m);
  lf_set_u64(mod, s->mod);
  mpz_fdiv_r(left, lo, mod);
  mpz_sub(base, lo, left);
  base_off = (uint64_t)0 - lf_get_u64(left);          /* base - lo, mod 2^64 */
  idx = lf_lower(res, s->nres, lf_get_u64(left));

  if (native) {
    base_w = lf_mpz_w(base, run->t);
  } else {
    New(0, vstep, run->nforms, mpz_t);
    for (i = 0; i < run->nforms; i++) {
      mpz_init(vstep[i]);
      mpz_mul(vstep[i], run->forms[i]->a, mod);
      mpz_mul(run->vbase[i], run->forms[i]->a, base);
      mpz_add(run->vbase[i], run->vbase[i], run->forms[i]->b);
    }
  }
  for (j = 0; j < ntables; j++) {
    rem[j] = (uint32_t)mpz_fdiv_ui(base, periods[j]);
    step[j] = (uint32_t)(s->mod % periods[j]);
  }

  do {
    mpz_sub(left, hi, base);
    final = mpz_cmp(left, mod) < 0;
    idx_end = final ? lf_lower(res, s->nres, lf_get_u64(left)+1) : s->nres;

    /* Residues ascend, so each table's index advances by the gap since it was
     * last consulted: an add and a conditional subtract, not a division. */
    for (j = 0; j < ntables; j++) { cur[j] = rem[j];  last[j] = 0; }
    for (; idx < idx_end; idx++) {
      const uint64_t r = res[idx];
      for (j = 0; j < ntables; j++) {
        uint64_t gap = r - last[j];
        uint32_t period = periods[j], pos;
        if (gap >= period)  gap %= period;
        pos = cur[j] + (uint32_t)gap;
        if (pos >= period)  pos -= period;
        cur[j] = pos;  last[j] = r;
        if (!((tables[j][pos >> 3] >> (pos & 7)) & 1))  break;
      }
      if (j < ntables)  continue;
      if (run->nfilt > 0 && lf_filter_rejects(run, base_off + r))  continue;
      if (native ? !lf_nat_test(run, base_w + (lf_w)r, s->small_tab) : !lf_test(run, r))
        continue;
      lf_set_u64(m, r);
      mpz_add(m, m, base);
      if (lf_emit(run, m))  { final = 1;  break; }
    }

    idx = 0;
    if (!final) {
      mpz_add(base, base, mod);
      base_off += s->mod;
      base_w += (lf_w)s->mod;
      if (!native)
        for (i = 0; i < run->nforms; i++)
          mpz_add(run->vbase[i], run->vbase[i], vstep[i]);
      for (j = 0; j < ntables; j++) {
        rem[j] += step[j];
        if (rem[j] >= periods[j])  rem[j] -= periods[j];
      }
    }
  } while (!final);

  if (!native) {
    for (i = 0; i < run->nforms; i++)  mpz_clear(vstep[i]);
    Safefree(vstep);
  }
  mpz_clear(base);  mpz_clear(mod);  mpz_clear(left);  mpz_clear(m);
}

/* Sieve one window in which every form value is at least 2.
 * Returns 1 if no solution can lie above hi. */
static int lf_window(lf_run_t *run, lf_state_t *s,
                     const mpz_t lo, const mpz_t hi) {
  uint32_t periods[LF_MAX_TABLES];
  const unsigned char *tables[LF_MAX_TABLES];
  size_t ntables;
  double width, cand;
  uint32_t i;
  int done = 0;

  mpz_sub(run->t, hi, lo);
  width = (mpz_sizeinbase(run->t, 2) > 900) ? 1e270 : mpz_get_d(run->t) + 1.0;

  run->minbits = ~0U;  run->maxbits = 0;
  for (i = 0; i < run->nforms; i++) {
    unsigned bits;
    mpz_mul(run->m, run->forms[i]->a, hi);
    mpz_add(run->m, run->m, run->forms[i]->b);
    bits = (unsigned) mpz_sizeinbase(run->m, 2);
    if (bits > run->maxbits)  run->maxbits = bits;
    if (bits < run->minbits)  run->minbits = bits;
    mpz_mul(run->m, run->forms[i]->a, lo);
    mpz_add(run->m, run->m, run->forms[i]->b);
    bits = (unsigned) mpz_sizeinbase(run->m, 2);
    if (bits > run->maxbits)  run->maxbits = bits;
    if (bits < run->minbits)  run->minbits = bits;
  }

  lf_grow_wheel(s, width);
  ntables = lf_build_tables(s, width, periods, tables);
  cand = (s->nres > 0) ? width * (double)s->nres / (double)s->mod : 0.0;
  if (run->native && s->small_tab == NULL && run->minbits < LF_SMALL_BITS) {
    s->small_seen += cand;
    if (s->small_seen >= LF_SMALL_MIN_CAND)  s->small_tab = lf_small_build();
  }
  lf_build_filter(run, s, lo, cand, width);
  lf_find_exceptions(run, s, s->nused + run->nfilt, lo, hi);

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

/* Can the window starting at cur be tested without mpz?  If so, nat_end is
 * the last m, at most end, for which every form value is below 2^LF_NAT_BITS. */
static int lf_native_window(lf_run_t *run, const mpz_t cur, const mpz_t end,
                            mpz_t nat_end) {
  mpz_t maxv;
  uint32_t i;
  int ok = 1;

  mpz_init_set_ui(maxv, 1);
  mpz_mul_2exp(maxv, maxv, LF_NAT_BITS);
  mpz_sub_ui(maxv, maxv, 1);
  mpz_set(nat_end, end);
  for (i = 0; i < run->nforms && ok; i++) {
    mpz_mul(run->m, run->forms[i]->a, cur);
    mpz_add(run->m, run->m, run->forms[i]->b);
    if (mpz_cmp_ui(run->m, 2) < 0 || mpz_cmp(run->m, maxv) > 0) {
      ok = 0;
    } else if (mpz_sgn(run->forms[i]->a) > 0) {
      mpz_sub(run->m, maxv, run->forms[i]->b);
      mpz_fdiv_q(run->m, run->m, run->forms[i]->a);
      if (mpz_cmp(run->m, nat_end) < 0)  mpz_set(nat_end, run->m);
    }
  }
  mpz_clear(maxv);
  return ok;
}

static void lf_search_sieve(lf_run_t *run, lf_state_t *state, const mpz_t lo,
                            const mpz_t hi, int has_hi, int incremental) {
  mpz_t cur, end, span, nat_end;
  int done = 0;

  mpz_init_set(cur, lo);
  mpz_init(end);
  mpz_init(nat_end);
  mpz_init_set_ui(span, LF_FIRST_WINDOW);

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
    run->native = lf_native_window(run, cur, end, nat_end);
    if (run->native && mpz_cmp(nat_end, end) < 0) {
      mpz_set(end, nat_end);                  /* The rest is a later window */
      final = 0;
    }
    done = lf_window(run, state, cur, end) || final;
    mpz_add_ui(cur, end, 1);
  }

  mpz_clear(cur);  mpz_clear(end);  mpz_clear(span);  mpz_clear(nat_end);
}

void sieve_linear_forms(const mpz_t beg, const mpz_t end,
                        const linear_form_t *forms, uint32_t nforms,
                        int incremental,
                        linear_form_found_t found, void *ctx) {
  lf_run_t run;
  lf_state_t *state = NULL;
  const linear_form_t **tmpforms;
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
  New(0, tmpforms, nforms, const linear_form_t*);
  run.forms = tmpforms;
  New(0, run.vals,  nforms, mpz_t);
  New(0, run.vbase, nforms, mpz_t);
  for (i = 0; i < nforms; i++) { mpz_init(run.vals[i]);  mpz_init(run.vbase[i]); }
  mpz_init(run.m);  mpz_init(run.t);

  /* Restrict to the m where every form is at least 2. */
  for (i = 0; i < nforms; i++) {
    const int sign = mpz_sgn(forms[i].a);
    if (sign == 0) {                          /* A constant must be prime */
      if (mpz_cmp_ui(forms[i].b, 2) < 0 || !lf_pass1(forms[i].b) || !lf_pass2(forms[i].b))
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
      /* This also tests each gcd, since the corresponding form equals it. */
      if (lf_is_solution(&run, fixed))  lf_report(&run, fixed);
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
  qsort(tmpforms, nactive, sizeof(tmpforms[0]), lf_cmp_form);
  for (i = 1, n = 1; i < nactive; i++)
    if (lf_cmp_form(&tmpforms[i], &tmpforms[n-1]) != 0)
      tmpforms[n++] = tmpforms[i];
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

  state = lf_cache_take(tmpforms, n);
  if (state == NULL)
    state = lf_state_new(tmpforms, n);
  run.forms = state->fp;

  New(0, run.na, n, lf_w);
  New(0, run.nb, n, lf_w);
  New(0, run.nv, n, lf_w);
  for (i = 0; i < n; i++) {
    run.na[i] = lf_mpz_w(run.forms[i]->a, run.t);
    run.nb[i] = lf_mpz_w(run.forms[i]->b, run.t);
  }

  lf_search_sieve(&run, state, lo, hi, has_hi, incremental);
  lf_cache_put(state);
  state = NULL;

cleanup:
  lf_state_free(state);
  for (j = 0; j < run.capexc; j++)  mpz_clear(run.exc[j]);
  Safefree(run.exc);
  for (i = 0; i < nforms; i++) { mpz_clear(run.vals[i]);  mpz_clear(run.vbase[i]); }
  Safefree(run.vals);  Safefree(run.vbase);  Safefree(tmpforms);
  Safefree(run.na);  Safefree(run.nb);  Safefree(run.nv);  Safefree(run.filt);
  mpz_clear(run.m);  mpz_clear(run.t);
  mpz_clear(lo);  mpz_clear(hi);  mpz_clear(q);  mpz_clear(fixed);
}
