/* Internal SIQS sieve template; not a separately compiled unit.
 * Included twice by siqs.c: ordinary byte addition, then saturation.
 * Keep the progression/root/padding logic identical in both variants.
 * Primes are ascending; roots satisfy 0 <= root1 <= root2 < p, with equal
 * roots representing one progression. The caller supplies checked padding;
 * only [0,length) contributes scores. Debug builds skip padding stores. */

#ifdef SIQS_SATURATING_KERNEL
#define siqs_sieve_add siqs_sieve_add_sat
#define siqs_sieve_one_root siqs_sieve_one_root_sat
#define siqs_sieve_two_roots siqs_sieve_two_roots_sat
#define siqs_sieve_large siqs_sieve_large_sat
#define siqs_sieve_one_hit_local siqs_sieve_one_hit_local_sat
#define siqs_sieve_two_hit_local siqs_sieve_two_hit_local_sat
#define siqs_sieve_two_hit_range siqs_sieve_two_hit_range_sat
#define siqs_sieve_three_hit_local siqs_sieve_three_hit_local_sat
#define siqs_sieve_three_hit_range siqs_sieve_three_hit_range_sat
#define siqs_sieve_fixed_local_root siqs_sieve_fixed_local_root_sat
#define siqs_sieve_fixed_local_ranges siqs_sieve_fixed_local_ranges_sat
#define siqs_run_sieve_kernel siqs_run_sieve_kernel_sat
#endif

static INLINE void siqs_sieve_add(uint8_t *cell, uint8_t logp) {
#ifdef SIQS_SATURATING_KERNEL
  uint32_t value = (uint32_t)*cell + logp;
  /* Cells are <=SIQS_SIEVE_SCORE_MAX and weights <SIQS_SIEVE_SCORE_TOP,
   * so the carry is zero or one.
   * Expand it to an all-one mask, then clamp without a data-dependent branch. */
  *cell = (uint8_t)((value | (0U - (value >> SIQS_SIEVE_SCORE_BITS))) & SIQS_SIEVE_SCORE_MAX);
#elif defined(SIQS_DEBUG)
  uint32_t value = (uint32_t)*cell + logp;
  if (value > SIQS_SIEVE_SCORE_MAX)
    croak("SIQS: byte sieve score overflow");
  *cell = (uint8_t)value;
#else
  *cell += logp;
#endif
}

static INLINE void siqs_sieve_one_root(uint8_t *sieve, uint32_t length,
                                       uint32_t root, uint32_t p,
                                       uint8_t logp) {
  size_t pos = root, gap = p, p3 = (size_t)3 * p;
  while (pos + p3 < length) {
    siqs_sieve_add(sieve + pos, logp);  pos += gap;
    siqs_sieve_add(sieve + pos, logp);  pos += gap;
    siqs_sieve_add(sieve + pos, logp);  pos += gap;
    siqs_sieve_add(sieve + pos, logp);  pos += gap;
  }
  if (pos < length) { siqs_sieve_add(sieve + pos, logp);  pos += gap; }
  if (pos < length) { siqs_sieve_add(sieve + pos, logp);  pos += gap; }
  if (pos < length)   siqs_sieve_add(sieve + pos, logp);
}

/* Alternating-root-gap sieve structure inspired by PARI/GP's MPQS sieve. */
static INLINE void siqs_sieve_two_roots(uint8_t *sieve, uint32_t length,
                                        uint32_t root1, uint32_t root2,
                                        uint32_t p, uint8_t logp) {
#ifdef SIQS_DEBUG
  /* clang vectorizer likes size_t here */
  size_t final_offset;
  size_t pos = root1;
  size_t gap1 = root2 - root1;
  size_t gap2 = p - gap1;
  /* The eighth store is at pos + 3*p + gap1, not the next-cycle pos + 4*p. */
  final_offset = (size_t)3 * p + gap1;
  while (pos + final_offset < length) {
    siqs_sieve_add(sieve + pos, logp); pos += gap1;
    siqs_sieve_add(sieve + pos, logp); pos += gap2;
    siqs_sieve_add(sieve + pos, logp); pos += gap1;
    siqs_sieve_add(sieve + pos, logp); pos += gap2;
    siqs_sieve_add(sieve + pos, logp); pos += gap1;
    siqs_sieve_add(sieve + pos, logp); pos += gap2;
    siqs_sieve_add(sieve + pos, logp); pos += gap1;
    siqs_sieve_add(sieve + pos, logp); pos += gap2;
  }
  while (pos < length) {
    siqs_sieve_add(sieve + pos, logp);
    pos += gap1;
    if (pos >= length)
      break;
    siqs_sieve_add(sieve + pos, logp);
    pos += gap2;
  }
#else
  /* Dense callers have p <= length / 6. Process two pairs per iteration
   * with a root-independent bound. The last store is below length + 2*p,
   * so it fits the existing sieve padding. */
  size_t pos = 0;
  size_t p2 = (size_t)2 * p;
  for (; pos < length; pos += p2) {
    siqs_sieve_add(sieve + pos + root1, logp);
    siqs_sieve_add(sieve + pos + root2, logp);
    siqs_sieve_add(sieve + pos + root1 + p, logp);
    siqs_sieve_add(sieve + pos + root2 + p, logp);
  }
#endif
}

/* Fixed-hit large-prime tiers and their padded stores are inspired by JML's
 * sieving.  If p > length/count, a root has at most count locations in the
 * logical sieve. The caller's padded allocation makes final stores safe when
 * they fall beyond that sieve, eliminating a position-range test per store.
 * Six locations over our combined +/- interval correspond to JML's three
 * locations in each separately processed half. */
static INLINE void siqs_sieve_large(uint8_t *sieve, uint32_t length,
                                     uint32_t root1, uint32_t root2,
                                     uint32_t p, uint8_t logp,
                                     uint32_t count) {
  uint32_t i;
  size_t pos = root1;
  for (i = 0; i < count; i++, pos += p) {
#ifdef SIQS_DEBUG
    if (pos < length)
      siqs_sieve_add(sieve + pos, logp);
#else
    siqs_sieve_add(sieve + pos, logp);
#endif
  }
  if (root2 != root1) {
    pos = root2;
    for (i = 0; i < count; i++, pos += p) {
#ifdef SIQS_DEBUG
      if (pos < length)
        siqs_sieve_add(sieve + pos, logp);
#else
      siqs_sieve_add(sieve + pos, logp);
#endif
    }
  }
#ifndef SIQS_DEBUG
  (void)length;
#endif
}

#define SIQS_ONE_HIT_LOCAL_MIN_PRIMES  5200U
#define SIQS_TWO_HIT_LOCAL_LENGTH_THRESHOLD (64U * 1024U)
#define SIQS_ONE_HIT_SINK_STRIPE_SIZE  4096U

/* Use the lookahead tuned on Axion N4A for Linux AArch64 SVE2 builds. */
#if defined(__aarch64__) && defined(__linux__) && defined(__ARM_FEATURE_SVE2) && \
    (defined(__GNUC__) || defined(__clang__)) && !defined(SIQS_DEBUG)
#define SIQS_ONE_HIT_PREFETCH_DISTANCE 32U
#endif

/* Apply one root from the one-hit tier.  In release, redirect an
 * out-of-range store to the caller-supplied padding byte. */
static INLINE void siqs_sieve_one_hit_local(uint8_t *sieve,
                                            uint8_t logp, uint32_t root,
                                            uint32_t length, uint32_t sink) {
#ifdef SIQS_DEBUG
  if (root < length)
    siqs_sieve_add(sieve + root, logp);
  (void)sink;
#else
  uint32_t pos = root < length ? root : sink;
  siqs_sieve_add(sieve + pos, logp);
#endif
}

/* For length/2 < p <= length, the first hit is always logical.  Localize
 * only the optional second hit, using the same padding stripe as one-hit
 * primes.  Native-width addition keeps the address calculation unwrapped. */
static INLINE void siqs_sieve_two_hit_local(uint8_t *sieve,
                                            uint8_t logp, uint32_t root,
                                            uint32_t p, uint32_t length,
                                            uint32_t sink) {
  size_t pos = (size_t)root + p;
  siqs_sieve_add(sieve + root, logp);
#ifdef SIQS_DEBUG
  if (pos < length)
    siqs_sieve_add(sieve + pos, logp);
  (void)sink;
#else
  pos = pos < length ? pos : sink;
  siqs_sieve_add(sieve + pos, logp);
#endif
}

/* Keep this loop out of the generic kernel so small-interval loops retain
 * their own compiler unrolling and register allocation.  Called once per
 * eligible sieve, not once per prime. */
static NOINLINE size_t siqs_sieve_two_hit_range(
    uint8_t *RESTRICT sieve, uint32_t length,
    const uint32_t *RESTRICT prime, const uint32_t *RESTRICT root1,
    const uint32_t *RESTRICT root2, const uint8_t *RESTRICT logp,
    size_t first, size_t end) {
  size_t i;
  uint32_t sink = length;
  for (i = first; i < end && prime[i] <= length; i++) {
    siqs_sieve_two_hit_local(sieve, logp[i], root1[i], prime[i], length, sink);
    if (root1[i] != root2[i])
      siqs_sieve_two_hit_local(sieve, logp[i], root2[i], prime[i], length,
                               sink + 1U);
    sink += 2U;
    if (sink == length + SIQS_ONE_HIT_SINK_STRIPE_SIZE)
      sink = length;
  }
  return i;
}

/* For length/3 < p <= length/2, the first two hits always land in
 * the logical sieve. Keep the optional third hit in the padding stripe. */
static INLINE void siqs_sieve_three_hit_local(uint8_t *sieve, uint8_t logp,
                                              uint32_t root, uint32_t p,
                                              uint32_t length, uint32_t sink) {
  size_t pos = (size_t)root + p;
  siqs_sieve_add(sieve + root, logp);
  siqs_sieve_add(sieve + pos, logp);
  pos += p;
#ifdef SIQS_DEBUG
  if (pos < length)
    siqs_sieve_add(sieve + pos, logp);
  (void)sink;
#else
  pos = pos < length ? pos : sink;
  siqs_sieve_add(sieve + pos, logp);
#endif
}

static NOINLINE size_t siqs_sieve_three_hit_range(
    uint8_t *RESTRICT sieve, uint32_t length,
    const uint32_t *RESTRICT prime, const uint32_t *RESTRICT root1,
    const uint32_t *RESTRICT root2, const uint8_t *RESTRICT logp,
    size_t first, size_t end) {
  size_t i;
  uint32_t sink = length;
  for (i = first; i < end && prime[i] <= length / 2U; i++) {
    siqs_sieve_three_hit_local(sieve, logp[i], root1[i], prime[i], length, sink);
    if (root1[i] != root2[i])
      siqs_sieve_three_hit_local(sieve, logp[i], root2[i], prime[i], length,
                                 sink + 1U);
    sink += 2U;
    if (sink == length + SIQS_ONE_HIT_SINK_STRIPE_SIZE)
      sink = length;
  }
  return i;
}

/* These tiers satisfy (count-1)*p <= length. Only the last hit from
 * each canonical root can fall outside the interval. Its index fits u32
 * because length <= 2^31 and p <= length/3. */
static INLINE void siqs_sieve_fixed_local_root(uint8_t *sieve, uint32_t length,
                                               uint32_t root, uint32_t p,
                                               uint8_t logp, uint32_t count,
                                               uint32_t sink) {
  uint32_t k, pos = root;
  for (k = 1; k < count; k++, pos += p)
    siqs_sieve_add(sieve + pos, logp);
  siqs_sieve_one_hit_local(sieve, logp, pos, length, sink);
}

static NOINLINE size_t siqs_sieve_fixed_local_ranges(
    uint8_t *RESTRICT sieve, uint32_t length,
    const uint32_t *RESTRICT prime, const uint32_t *RESTRICT root1,
    const uint32_t *RESTRICT root2, const uint8_t *RESTRICT logp,
    size_t first, size_t end) {
  size_t i = first;
  uint32_t sink = length;
#define SIQS_FIXED_LOCAL_RANGE(bound, count) do {                         \
    for (; i < end && prime[i] <= (bound); i++) {                         \
      uint32_t a = root1[i], b = root2[i], p = prime[i];                  \
      uint8_t w = logp[i];                                                \
      siqs_sieve_fixed_local_root(sieve, length, a, p, w, count, sink);   \
      if (a != b)                                                         \
        siqs_sieve_fixed_local_root(sieve, length, b, p, w, count, sink + 1U); \
      sink += 2U;                                                         \
      if (sink == length + SIQS_ONE_HIT_SINK_STRIPE_SIZE) sink = length;  \
    }                                                                     \
  } while (0)
  SIQS_FIXED_LOCAL_RANGE(length / 5U, 6U);
  SIQS_FIXED_LOCAL_RANGE(length / 4U, 5U);
  SIQS_FIXED_LOCAL_RANGE(length / 3U, 4U);
#undef SIQS_FIXED_LOCAL_RANGE
  return i;
}

/* Add prime contributions to already initialized logical sieve bytes.
 * Initialization stays with the caller: the sparse suffix must augment,
 * not erase, the completed dense blocks.  Expose invariant arrays directly
 * to the hot per-prime loops. */
static void siqs_run_sieve_kernel(
    uint8_t *RESTRICT sieve, uint32_t length,
    const uint32_t *RESTRICT prime, const uint32_t *RESTRICT root1,
    const uint32_t *RESTRICT root2, const uint8_t *RESTRICT logp,
    size_t first, size_t end) {
  size_t i;
  for (i = first; i < end && prime[i] <= length / 6U;
       i++) {
    if (root2[i] == root1[i]) {
      siqs_sieve_one_root(sieve, length, root1[i], prime[i], logp[i]);
    } else {
      siqs_sieve_two_roots(sieve, length, root1[i], root2[i], prime[i],
                           logp[i]);
    }
  }
# define SIQS_SIEVE_LARGE_RANGE(bound, count) do {                         \
    for (; i < end && prime[i] <= (bound); i++) {                           \
      siqs_sieve_large(sieve, length, root1[i], root2[i], prime[i],         \
                       logp[i], (count));                                   \
    }                                                                       \
  } while (0)
  if (length > SIQS_SIEVE_BLOCK_SIZE && length > SIQS_TWO_HIT_LOCAL_LENGTH_THRESHOLD) {
    i = siqs_sieve_fixed_local_ranges(sieve, length, prime, root1, root2, logp, i, end);
  } else {
    SIQS_SIEVE_LARGE_RANGE(length / 5U, 6U);
    SIQS_SIEVE_LARGE_RANGE(length / 4U, 5U);
    SIQS_SIEVE_LARGE_RANGE(length / 3U, 4U);
  }
  if (length <= SIQS_TWO_HIT_LOCAL_LENGTH_THRESHOLD) {
    SIQS_SIEVE_LARGE_RANGE(length / 2U, 3U);
  } else {
    i = siqs_sieve_three_hit_range(sieve, length, prime, root1, root2, logp,
                                  i, end);
  }
  /* Local padding is worthwhile only when ordinary dummy stores scatter
   * widely. M1 Pro screens favored the simpler fixed-hit loop through
   * 64 KiB. */
  if (length <= SIQS_TWO_HIT_LOCAL_LENGTH_THRESHOLD) {
    SIQS_SIEVE_LARGE_RANGE(length, 2U);
  } else {
    i = siqs_sieve_two_hit_range(sieve, length, prime, root1, root2, logp,
                                i, end);
  }
  if (end - i < SIQS_ONE_HIT_LOCAL_MIN_PRIMES) {
    SIQS_SIEVE_LARGE_RANGE(UINT32_MAX, 1U);
  } else {
    /* Once the one-hit tier is large, keep its out-of-range stores in a
     * cache-local padding stripe.  Cycling through 4k avoids a
     * single-address read-modify-write dependency chain.
     * This branch has at least 5200 distinct primes above length, so pmax
     * exceeds length by more than the 4096-byte stripe. The allocation
     * through pmax therefore covers every sink, even for short intervals. */
    uint32_t sink = length;
    /* Four pairs fit in each eight-byte slice of the rotating stripe.
     * Leave the scalar tail where a full group or its lookahead cannot fit. */
    size_t j;
    uint32_t pair_sink, a, b;
#ifdef SIQS_ONE_HIT_PREFETCH_DISTANCE
    if (length >= 1152U * 1024U) {  /* Use prefetch if large enough */
      const size_t group_end = end - SIQS_ONE_HIT_PREFETCH_DISTANCE - 3U;
      for (; i < group_end; i += 4U) {
        for (j = 0; j < 4U; j++) {
          size_t next;
          uint32_t future1, future2;
          pair_sink = sink + 2U * (uint32_t)j;
          next = i + j + SIQS_ONE_HIT_PREFETCH_DISTANCE;
          future1 = root1[next];
          future2 = root2[next];
          __builtin_prefetch(sieve + (future1 < length ? future1 : pair_sink), 1, 3);
          __builtin_prefetch(sieve + (future2 < length ? future2 : pair_sink + 1U), 1, 3);
          a = root1[i + j];
          b = root2[i + j];
          siqs_sieve_one_hit_local(sieve, logp[i + j], a, length, pair_sink);
          if (a != b)
            siqs_sieve_one_hit_local(sieve, logp[i + j], b, length, pair_sink + 1U);
        }
        sink += 8U;
        if (sink == length + SIQS_ONE_HIT_SINK_STRIPE_SIZE)
          sink = length;
      }
    } else
#endif
    {
      const size_t group_end = end - 3U;
      for (; i < group_end; i += 4U) {
        for (j = 0; j < 4U; j++) {
          pair_sink = sink + 2U * (uint32_t)j;
          a = root1[i + j];
          b = root2[i + j];
          siqs_sieve_one_hit_local(sieve, logp[i + j], a, length, pair_sink);
          if (a != b)
            siqs_sieve_one_hit_local(sieve, logp[i + j], b, length, pair_sink + 1U);
        }
        sink += 8U;
        if (sink == length + SIQS_ONE_HIT_SINK_STRIPE_SIZE)
          sink = length;
      }
    }
    for (; i < end; i++) {
      siqs_sieve_one_hit_local(sieve, logp[i], root1[i], length, sink);
      if (root1[i] != root2[i])
        siqs_sieve_one_hit_local(sieve, logp[i], root2[i], length, sink + 1U);
      sink += 2U;
      if (sink == length + SIQS_ONE_HIT_SINK_STRIPE_SIZE)
        sink = length;
    }
  }
# undef SIQS_SIEVE_LARGE_RANGE
}

#undef SIQS_ONE_HIT_PREFETCH_DISTANCE

#ifdef SIQS_SATURATING_KERNEL
#undef siqs_sieve_add
#undef siqs_sieve_one_root
#undef siqs_sieve_two_roots
#undef siqs_sieve_large
#undef siqs_sieve_one_hit_local
#undef siqs_sieve_two_hit_local
#undef siqs_sieve_two_hit_range
#undef siqs_sieve_three_hit_local
#undef siqs_sieve_three_hit_range
#undef siqs_sieve_fixed_local_root
#undef siqs_sieve_fixed_local_ranges
#undef siqs_run_sieve_kernel
#endif
