#ifndef _COSINE_UTILS_H
#define _COSINE_UTILS_H

#include "core/common.h"
#include "core/ctx.h"
#include "core/poly.h"
#include "core/matmul.h"

namespace cosine {

// Helper; inplace normalization 
static inline void normalize(std::vector<double> &data) {
    uint32_t dim = data.size();
    double norm = 0.0;
    for (uint32_t i = 0; i < dim; i++) {
        norm += std::pow(data[i], 2.0);
    }
    // to avoid numerical issues
    norm = std::sqrt(norm + 1e-8);
    for (uint32_t i = 0; i < dim; i++) {
        data[i] /= norm;
    }
}

std::vector<std::vector<double>> genRandomUnitVectorData(
    uint32_t numItem,
    uint32_t dim
);

// q-bit quantization
// output values lie btw -2^q-1, 2^q-1
static inline int64_t quant(double x, uint32_t qbit) {
    uint32_t twoOfQ =  1<<(qbit-1);
    int64_t bit = x >= 0 ? 1 : -1;
    return (int64_t)( (double)bit * x * (double)twoOfQ ) * bit;
}

// it maps the given integer to a real value in [-1, 1]
// Assume that x lies btw [-prime/2, prime/2]
static inline double pullBack(int64_t x, uint32_t prime) {
    double halfP = (double)(prime >> 1);
    return (double)x / halfP;
}

std::vector<int64_t> quantVec(
    const std::vector<double> &data,
    uint32_t qbit
);

std::vector<double> pullBackVec(
    const std::vector<int64_t> &data,
    uint32_t prime
);

std::vector<std::vector<double>> genRandomUnitVectorData(
    uint32_t numItem,
    uint32_t dim
);

// Sender Precomputation
struct PreComputed {
    std::vector<std::vector<Plaintext>> compPolys;
    std::vector<Plaintext> shares;
};

std::vector<std::vector<int64_t>> makeLkupCompTable(
    NTTCTX &ctx,
    uint32_t dim,
    uint32_t q2,
    double thres
);

// numQuery = 0: FPMT slot layout; numQuery > 0: FPSI (denseEncode) layout of numItems sender items
PreComputed fetchCompCircuits(
    FHECTX &dcCtx,
    FHECTX &tcCtx,
    std::vector<std::vector<int64_t>> &lkupTable,
    uint32_t numItems,
    uint32_t q2,
    uint32_t numQuery = 0
);

uint64_t pickModulus(uint32_t q1);

} // namespace cosine


#endif