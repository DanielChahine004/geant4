// Philox4x32-10 counter-based random numbers (Salmon et al., "Parallel random numbers: as easy as
// 1, 2, 3", SC11; the algorithm of Random123), integer arithmetic only. One source for host and
// CUDA device (QMD_FN, the same convention as qmd_kernel.hh).
//
// Stream layout used by the QMD kernel, the CLHEP engine (ref/PhiloxEngine.hh) and the tests:
//   key     = (seed_lo, seed_hi)                      the 64-bit run seed
//   counter = (block_lo, block_hi, event_lo, event_hi) block = draw >> 1; event = 64-bit event key
//   One Philox block gives four 32-bit words w0 w1 w2 w3, i.e. two draws:
//     draw 2m   (even): v = (w1 << 32) | w0     (hi = w1, lo = w0)
//     draw 2m+1 (odd) : v = (w3 << 32) | w2     (hi = w3, lo = w2)
//   u = ((v >> 11) + 0.5) * 2^-53, a double in (0,1): never exactly 0 or 1. (In double arithmetic the
//   single input v>>11 = 2^53-1 would round up to exactly 1.0, so that one case is clamped to 1 - 2^-53.)
// The draw counter is 64-bit and counts draws since the stream was keyed (0 for the first).
#ifndef QMD_PHILOX_HH
#define QMD_PHILOX_HH

#include <stdint.h>

#ifdef __CUDACC__
#define QMD_FN __host__ __device__ inline
#else
#define QMD_FN inline
#endif

namespace qmd {

QMD_FN void philox_mulhilo32(uint32_t a, uint32_t b, uint32_t& hi, uint32_t& lo) {
  const uint64_t p = uint64_t(a) * uint64_t(b);
  hi = uint32_t(p >> 32);
  lo = uint32_t(p);
}

// Philox4x32 with `rounds` rounds (10 is the standard). ctr and key are not modified.
QMD_FN void philox4x32(const uint32_t ctr[4], const uint32_t key[2], uint32_t out[4], int rounds = 10) {
  const uint32_t M0 = 0xD2511F53u, M1 = 0xCD9E8D57u;   // multipliers
  const uint32_t W0 = 0x9E3779B9u, W1 = 0xBB67AE85u;   // Weyl key increments
  uint32_t c0 = ctr[0], c1 = ctr[1], c2 = ctr[2], c3 = ctr[3];
  uint32_t k0 = key[0], k1 = key[1];
  for (int r = 0; r < rounds; ++r) {
    uint32_t hi0, lo0, hi1, lo1;
    philox_mulhilo32(M0, c0, hi0, lo0);
    philox_mulhilo32(M1, c2, hi1, lo1);
    const uint32_t n0 = hi1 ^ c1 ^ k0, n1 = lo1, n2 = hi0 ^ c3 ^ k1, n3 = lo0;
    c0 = n0; c1 = n1; c2 = n2; c3 = n3;
    k0 += W0; k1 += W1;
  }
  out[0] = c0; out[1] = c1; out[2] = c2; out[3] = c3;
}

// 64 random bits -> double in (0,1) from the top 53 bits: ((v >> 11) + 0.5) * 2^-53
QMD_FN double philox_u01(uint64_t v) {
  const double u = (double(v >> 11) + 0.5) * (1.0 / 9007199254740992.0);   // exact except at the very top
  return u < 1.0 ? u : 1.0 - 1.0 / 9007199254740992.0;
}

// Stateless access: draw number `draw` of the stream (seed, event). Computes a whole block per call.
QMD_FN double philox_uniform(uint64_t seed, uint64_t event, uint64_t draw) {
  const uint64_t block = draw >> 1;
  const uint32_t ctr[4] = {uint32_t(block), uint32_t(block >> 32), uint32_t(event), uint32_t(event >> 32)};
  const uint32_t key[2] = {uint32_t(seed), uint32_t(seed >> 32)};
  uint32_t w[4];
  philox4x32(ctr, key, w);
  const uint64_t v = (draw & 1) ? ((uint64_t(w[3]) << 32) | w[2]) : ((uint64_t(w[1]) << 32) | w[0]);
  return philox_u01(v);
}

// Sequential stream: next() gives draw 0, 1, 2, ... and evaluates one block per two draws.
struct PhiloxStream {
  uint64_t seed, event, draw;   // draw = number of draws consumed so far
  double spare;                 // the odd draw of the current block, valid when draw is odd

  QMD_FN void reset(uint64_t seed_, uint64_t event_) { seed = seed_; event = event_; draw = 0; spare = 0.0; }
  // jump to an absolute draw counter (as stored by a stage that ended there)
  QMD_FN void seek(uint64_t d) {
    draw = d;
    spare = (d & 1) ? philox_uniform(seed, event, d) : 0.0;   // the odd draw about to be returned
  }
  QMD_FN double next() {
    double u;
    if (draw & 1) {
      u = spare;               // second half of the block computed by the previous (even) draw
    } else {
      const uint64_t block = draw >> 1;
      const uint32_t ctr[4] = {uint32_t(block), uint32_t(block >> 32), uint32_t(event), uint32_t(event >> 32)};
      const uint32_t key[2] = {uint32_t(seed), uint32_t(seed >> 32)};
      uint32_t w[4];
      philox4x32(ctr, key, w);
      u = philox_u01((uint64_t(w[1]) << 32) | w[0]);
      spare = philox_u01((uint64_t(w[3]) << 32) | w[2]);
    }
    ++draw;
    return u;
  }
};

}  // namespace qmd

#endif
