#ifndef _HAM_UTILS_H
#define _HAM_UTILS_H

#include "core/common.h"
#include "core/poly.h"
#include "core/ctx.h"

namespace hamming {

std::vector<int64_t> polarEncode(
    const std::vector<int64_t> &data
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

// Sender Precomutation 
struct PreComputed {
    std::vector<std::vector<Plaintext>> compPolys;
    std::vector<Plaintext> shares;
};

PreComputed fetchCompCircuits(
    FHECTX &dcCtx,
    FHECTX &tcCtx,
    std::vector<std::vector<int64_t>> &lkupTable,
    uint32_t numItems
);

} // namespace hamming

#endif

