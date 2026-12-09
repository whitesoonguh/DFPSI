#ifndef _HAM_UTILS_H
#define _HAM_UTILS_H

#include "core/common.h"
#include "core/poly.h"
#include "core/ctx.h"
#include "core/matmul.h"

namespace hamming {

std::vector<int64_t> polarEncode(
    const std::vector<int64_t> &data
);

// polarEncode of every item of the sender's DB
std::vector<std::vector<int64_t>> polarEncodeDB(
    const std::vector<std::vector<int64_t>> &data
);

std::vector<std::vector<int64_t>> genRandomBinaryData(
    uint32_t numItem,
    uint32_t dim
);


std::vector<std::vector<int64_t>> makeLkupCompTable(
    NTTCTX &ctx,
    uint32_t dim,
    uint32_t thres
);

// Sender privacy: comparison polynomials of degree dim (dim + 1 coefficients) interpolating
// 1(HD < thres) on every inner product of polar-encoded vectors (Section 6.1)
std::vector<std::vector<int64_t>> makeLkupCompTableSP(
    NTTCTX &ctx,
    uint32_t dim,
    uint32_t thres
);

// Sender Precomutation 
struct PreComputed {
    std::vector<std::vector<Plaintext>> compPolys;
    std::vector<Plaintext> shares;
};

// numQuery = 0: FPMT slot layout; numQuery > 0: FPSI (denseEncode) layout of numItems sender items.
// randScale: a nonzero random factor per slot on the index-only polynomials (Section 6.1)
PreComputed fetchCompCircuits(
    FHECTX &dcCtx,
    FHECTX &tcCtx,
    std::vector<std::vector<int64_t>> &lkupTable,
    uint32_t numItems,
    uint32_t numQuery,
    bool randScale
);

} // namespace hamming

#endif

