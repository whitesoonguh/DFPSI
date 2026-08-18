#ifndef _POLY_H
#define _POLY_H

#include "core/common.h"

// hexl
#include "hexl/hexl.hpp"
using namespace intel::hexl;

#define SCHOOLBOOK_MAX 16

// useful tool 
static inline uint64_t liftToUint(int64_t x, uint64_t prime) {
    int64_t p = (int64_t)prime;
    int64_t r = x % p;
    return (uint64_t)(r < 0 ? r + p : r);
}

static inline int64_t downToSint(uint64_t x, uint64_t prime) {
    int64_t half = (int64_t)(prime >> 1);
    int64_t r = (int64_t)(x % prime);
    return r > half ? r - (int64_t)prime : r;
}

// modAdd in a lifted form 
static inline uint64_t modAdd(uint64_t a, uint64_t b, uint64_t prime) {
    int64_t p = (int64_t)prime;
    int64_t ret = a + b;
    return ret >= p ? ret - p : ret;
}

// modSub in a lifted form
static inline uint64_t modSub(uint64_t a, uint64_t b, uint64_t prime) {
    return a >= b ? a - b : prime - b + a;
}

// modNeg in a lifted form
static inline uint64_t modNeg(uint64_t a, uint64_t prime) {
    return prime - a;
}

// modMul in a lifted form
// assume p^2 < 2^64; which is reasonable in our case 
static inline uint64_t modMul(uint64_t a, uint64_t b, uint64_t prime) {
    return (a * b) % prime;
}




// it returns x^e
std::vector<int64_t> modExpVec(
    const std::vector<int64_t> &base,
    uint32_t expon,
    int64_t prime
);

// it returns x^1, x^2, ..., x^d
std::vector<std::vector<int64_t>> modSeqExpVec(
    const std::vector<int64_t> &base,
    uint32_t expon,
    int64_t prime
);


// Polynomial Operation Context
struct NTTCTX {
    uint64_t prime;     
    uint64_t n;      // maximum N
    std::vector<std::unique_ptr<NTT>> ntts;

    // Initialize 
    NTTCTX(uint64_t prime, uint64_t n) : prime(prime), n(n) {
        uint32_t lgN = __builtin_ctz(n);
        ntts.resize(lgN);
        for (uint32_t i = 0; i < lgN; i++) {
            ntts[i] = std::make_unique<NTT>(2 << i, prime);
        }
    }

    // Get
    NTT& Get(uint64_t len) const {
        uint32_t idx = __builtin_ctzll(len) - 1;
        return *ntts[idx];
    }
};

// We assume that I/Os are int64_t, but internally we use uint64_t.
std::vector<int64_t> polyMul(
    NTTCTX &ctx,
    const std::vector<int64_t> &a,
    const std::vector<int64_t> &b
);

struct SubProductTree {
    uint32_t n;
    std::vector<std::vector<AlignedVector64<uint64_t>>> levels;
};

SubProductTree buildSubProductTree(
    NTTCTX &ctx,
    const std::vector<int64_t> &xs
);


struct LagBasis {
    std::vector<int64_t> Z;
    std::vector<std::vector<int64_t>> L;
};

LagBasis makeLagBasis (
    NTTCTX &ctx,
    const std::vector<int64_t> &xs
);

std::vector<int64_t> lagrangeInterp(
    NTTCTX &ctx,
    const LagBasis &basis,
    const std::vector<int64_t> &ys
);


// high-level API for (x-a1)(x-a2)...(x-an)
std::vector<int64_t> constructZeroPoly(
    NTTCTX &ctx, 
    const std::vector<int64_t> &xs
);

std::vector<int64_t> constructZeroPolySmall(
    NTTCTX &ctx, 
    const std::vector<int64_t> &xs
);

struct LagBasisLarge {
    SubProductTree tree;
    std::vector<int64_t> Z;
    std::vector<int64_t> dinv;
};

// Lagrange Interpolation
std::vector<int64_t> lagrangeInterpLarge(
    NTTCTX &ctx,
    const LagBasisLarge &basis,
    const std::vector<int64_t> &ys
);

#endif

