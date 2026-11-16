#ifndef _CORE_BOUNDS_E_H
#define _CORE_BOUNDS_E_H

// [HMS25] SetParams for the DFPSI circuits: error bounds of the randomized gates and of the
// returned ciphertexts, from the bounds in randbfv/bounds.cpp

#include "core/common.h"
#include "randbfv/randbfv.h"

// dcCtx
// FPMT: deterministic hoisted rotations of the query, then dim PMultE, summed
// FPSI: dim PMultE with fresh query ciphertexts
struct DcCtxBounds {
    double Bin;     // input bound of each PMultE
    double Bout;    // bound of [[a_x]] before Rand
};

DcCtxBounds dcCtxBoundPMT(
    const BoundParams &bp,
    uint32_t dim
);

DcCtxBounds dcCtxBoundPSI(
    const BoundParams &bp,
    uint32_t dim
);

// tcCtx: OPE of degree totalDegree on the receiver's seed powers
struct TcCtxBounds {
    double Bbaby;   // baby-step powers (deterministic products of fresh seeds)
    double Bgiant;  // giant-step powers
    double Bin;     // inner (baby-step) block
    double Bout;    // bound of [[d_x]] before Rand
};

TcCtxBounds tcCtxBound(
    const BoundParams &bp,
    uint32_t totalDegree
);

// Cosine sender privacy: sum of numChunks OPE outputs (r is in the coefficients),
// then log2(n) AutE rotate-and-add
struct TcCtxBoundsSP {
    double Bsum;    // after summing the chunks
    double Bout;    // after the rotate-and-add, before the final Rand
};

TcCtxBoundsSP tcCtxBoundSP(
    const BoundParams &bp,
    uint32_t totalDegree,
    uint32_t numChunks
);

#endif
