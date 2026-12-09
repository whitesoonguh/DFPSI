#ifndef _CORE_CTX_E_H
#define _CORE_CTX_E_H

#include "core/common.h"
#include "core/ctx.h"

#include <functional>

// Randomized-BFV context: smallest ring dimension n (t = 1 mod 2n) and number of
// 50-bit limbs after q_0 = t * p with outBound(bp) + B_rand <= Delta / 2 ([HMS25] Thm 4)
// and log2 Q within the 128-bit bound
FHECTX initParamsE(
    uint64_t t,                 // ptxt modulus
    uint32_t multDepth,         // only for OpenFHE's internal tables
    uint32_t dim,               // dim; need for rotation key
    bool rotKey,                // do we need rotation keys?
    const std::function<double(const BoundParams &)> &outBound,
    const char *label
);

// Randomized-BFV counterpart of initParams for a given depth: the ring dimension and the number of
// 50-bit limbs OpenFHE selects for that depth (as initParams), with the first limb q_0 = t * p
FHECTX initParamsE(
    uint64_t t,                 // ptxt modulus
    uint32_t depth,             // supported depth
    uint32_t dim,               // dim; need for rotation key
    bool rotKey                 // do we need rotation keys?
);

#endif
