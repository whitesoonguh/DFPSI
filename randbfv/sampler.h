#ifndef _RANDBFV_SAMPLER_H
#define _RANDBFV_SAMPLER_H

#include "core/common.h"

// Samplers of HIENAA.jl (6ce7ecb, src/math/sampler.jl) used by simct (fa901f5)
// Gaussian width s means rho_s(x) = exp(-pi x^2 / s^2)
// Random words (CDTSampler, TwinCDTSampler): ChaCha20 keystream (libsodium), keyed per thread
// from OpenFHE's PRNG (HIENAA: ChaCha12); sampleRG draws from OpenFHE's PRNG

#define CDT_TAILCUT 6                           // sampler.jl L119
#define CDT_BASE 256                            // sampler.jl L211
#define CDT_NORM 18446744073709551616.0         // typemax(UInt64) as Float64 = 2^64

// CDTSampler, sampler.jl L121-154 (Rand's e1, e2)
struct CDTSampler {
    std::vector<uint64_t> table;
    int64_t tailLow;
    int64_t cInt;

    CDTSampler(double center, double sigma);
    int64_t sample() const;
};

// TwinCDTSampler, sampler.jl L213-279 (lifting mu_hat)
// guide[c][k] .. guide[c][k + 1] bounds the search in tables[c] for a word u with u >> 56 = k,
// so the result equals the full search
struct TwinCDTSampler {
    std::vector<std::vector<uint64_t>> tables;
    std::vector<std::vector<uint32_t>> guide;
    int64_t tailLo;
    int64_t tailHi;
    double sigma;

    TwinCDTSampler(double sigma);
    int64_t sample(double centre) const;
    int64_t sampleWithWord(double centre, uint64_t u) const;   // sample for the random word u
};

// RGSampler, sampler.jl L296: round(randn * tau / sqrt(2 pi)), as Int128 (sample128, L310)
// A double product randn * s keeps only 53 bits, so above s = tau / sqrt(2 pi) = 2^20 the
// Gaussian is drawn as a sum of independent Gaussians with std s_0 > s_1 > ... > s_L,
// s_i = s * 2^(-19 i) for i >= 1, s_L <= 2^20, s_0^2 = s^2 - (s_1^2 + ... + s_L^2):
// each draw's double spacing is at most 2^-29 of the next std (of 1 for the last draw)
// Throws above s = 2^120 (HIENAA throws when the Int128 overflows)
__int128 sampleRG(double tau);

// The same rounded Gaussian for any width, as residues: res[i] = sample mod moduli[i].
// Same split as sampleRG, with the integer part of every draw reduced mod each q exactly instead
// of summed as Int128 (widths above 2^120 occur only in the deep MultE levels of the naive circuit)
void sampleRGMod(
    double tau,
    const std::vector<uint64_t> &moduli,
    std::vector<uint64_t> &res
);

// simct Bred_to!: signed coefficients mod every limb, EVALUATION format
DCRTPoly toDCRT(
    const std::shared_ptr<DCRTPoly::Params> &params,
    const std::vector<int64_t> &coeffs
);

// Same for Int128 coefficients
DCRTPoly toDCRT(
    const std::shared_ptr<DCRTPoly::Params> &params,
    const std::vector<__int128> &coeffs
);

#endif
