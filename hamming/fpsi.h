#ifndef _HAM_FPMT_H
#define _HAM_FPMT_H

#include "core/common.h"
#include "core/ctx.h"
#include "core/polyeval.h"
#include "core/matmul.h"
#include "core/exp_powers.h"
#include "core/bounds_e.h"
#include "core/ctx_e.h"
#include "core/eval_e.h"
#include "core/precomp_e.h"
#include "hamming/utils.h"

namespace hamming {

struct DFPSICTX {
    FHECTX dcCtx;
    FHECTX tcCtx;
    NTTCTX nttCtx;
    uint32_t totalDegree;
    uint32_t dim;
    uint32_t thres;
};

// Setup CTX
inline DFPSICTX makeContext(
    uint32_t modulus,
    uint32_t dim, 
    uint32_t thres
) {
    // Note: totalDgree = thres
    uint32_t reqDepth = lkupReqDepth(thres);

    FHECTX dcCtx = initParams(modulus, 0, dim, true);
    FHECTX tcCtx = initParams(modulus, reqDepth, dim, false);

    uint32_t n = tcCtx.ringDim << 1;
    NTTCTX nttCtx = NTTCTX(modulus, n);

    return DFPSICTX {
        dcCtx, tcCtx, std::move(nttCtx), thres, dim, thres
    };
} 


// Setup CTX for randomized BFV ([HMS25]), sized by the error bounds of the circuits
// (dcCtxBound = dcCtxBoundPMT for FPMT, dcCtxBoundPSI for FPSI)
inline DFPSICTX makeContextE(
    uint32_t modulus,
    uint32_t dim, 
    uint32_t thres,
    DcCtxBounds (*dcCtxBound)(const BoundParams &, uint32_t)
) {
    // Note: totalDgree = thres
    uint32_t reqDepth = lkupReqDepth(thres);

    auto dcOut = [dim, dcCtxBound](const BoundParams &bp) {
        return dcCtxBound(bp, dim).Bout;
    };
    auto tcOut = [thres](const BoundParams &bp) {
        return tcCtxBound(bp, thres).Bout;
    };
    FHECTX dcCtx = initParamsE(modulus, 0, dim, true, dcOut, "dcCtx");
    FHECTX tcCtx = initParamsE(modulus, reqDepth, dim, false, tcOut, "tcCtx");

    uint32_t n = tcCtx.ringDim << 1;
    NTTCTX nttCtx = NTTCTX(modulus, n);

    return DFPSICTX {
        dcCtx, tcCtx, std::move(nttCtx), thres, dim, thres
    };
} 


// Receiver's Behavior
Ciphertext<DCRTPoly> recvPMTQuery(
    DFPSICTX &psictx,
    const std::vector<int64_t> &query
);

std::vector<Ciphertext<DCRTPoly>> recvPSIQuery(
    DFPSICTX &psictx,
    const std::vector<std::vector<int64_t>> &query    
);

Ciphertext<DCRTPoly> _recvPMTQuery(
    FHECTX &dcctx,
    const std::vector<int64_t> &query
);

std::vector<Ciphertext<DCRTPoly>> _recvPSIQuery(
    FHECTX &dcctx,
    const std::vector<std::vector<int64_t>> &query    
);


std::vector<OPESeed> recvOPEPrepare(
    DFPSICTX &psictx,
    const std::vector<Ciphertext<DCRTPoly>> &dists
);

std::vector<int64_t> _recvOPERetrieve(
    FHECTX &tcctx,
    const std::vector<Ciphertext<DCRTPoly>> &thress
);

std::vector<int64_t> recvOPERetrieve(
    DFPSICTX &psictx,
    const std::vector<Ciphertext<DCRTPoly>> &thress
);

// Sender's Behavior
PreComputed sendPrecompCircuit (
    DFPSICTX &psictx,
    uint32_t numItems
);

std::vector<DiagChunk> sendPreparePMTDB(
    DFPSICTX &psictx,
    const std::vector<std::vector<int64_t>> &data
);

std::vector<DenseChunk> sendPreparePSIDB(
    DFPSICTX &psictx,
    const std::vector<std::vector<int64_t>> &data,
    uint32_t numQuery
);

// dbCoeffs: payloadCoeffs of the encoded DB (extracted once with the DB encoding)
PreComputedE sendPrecompPMTE(
    DFPSICTX &psictx,
    const PreComputed &preComp,
    const std::vector<PayloadCoeffs> &dbCoeffs
);

PreComputedE sendPrecompPSIE(
    DFPSICTX &psictx,
    const PreComputed &preComp,
    const std::vector<PayloadCoeffs> &dbCoeffs
);

std::vector<Ciphertext<DCRTPoly>> sendPMTDistComp(
    DFPSICTX &psictx,
    const std::vector<DiagChunk> &chunks,
    const Ciphertext<DCRTPoly> &query,
    const std::vector<Plaintext> &shares
);

std::vector<Ciphertext<DCRTPoly>> sendPSIDistComp(
    DFPSICTX &psictx,
    const std::vector<DenseChunk> &chunks,
    const std::vector<Ciphertext<DCRTPoly>> &query,
    const std::vector<Plaintext> &shares
);

std::vector<Ciphertext<DCRTPoly>> sendOPEComp(
    DFPSICTX &ctx,
    std::vector<OPESeed> &seeds,
    std::vector<std::vector<Plaintext>> &coeffs
);

// Randomized ([HMS25]) versions of the three functions above: PMultE / MultE gates with the
// sender's offline randomness preCompE, and Rand(pk) added to every returned ciphertext
std::vector<Ciphertext<DCRTPoly>> sendPMTDistCompE(
    DFPSICTX &psictx,
    const PreComputedE &preCompE,
    const Ciphertext<DCRTPoly> &query,
    std::vector<Plaintext> &shares
);

std::vector<Ciphertext<DCRTPoly>> sendPSIDistCompE(
    DFPSICTX &psictx,
    const PreComputedE &preCompE,
    const std::vector<Ciphertext<DCRTPoly>> &query,
    std::vector<Plaintext> &shares
);

std::vector<Ciphertext<DCRTPoly>> sendOPECompE(
    DFPSICTX &ctx,
    std::vector<OPESeed> &seeds,
    const PreComputedE &preCompE,
    std::vector<std::vector<Plaintext>> &coeffs
);

// For Naive Protocol
std::vector<Ciphertext<DCRTPoly>> sendThresholdEvalNaive(
    FHECTX &ctx,
    const std::vector<Ciphertext<DCRTPoly>> &dists,
    uint32_t thres
);

// Randomized ([HMS25]) naive protocol (Table 2): the distances by dim PMultE (no share), the product
// of (dist - c_i), i < thres, over a balanced tree of MultE gates, and Rand(pk) on every output
uint32_t naiveTreeDepth(uint32_t thres);    // ceil(log2 thres)

// One context for the whole circuit, sized by the bound of the tree's output
// (rotKeys = false only for measuring the key generation without rotation keys, main_misc)
FHECTX makeNaiveContextE(
    uint32_t modulus,
    uint32_t dim,
    uint32_t thres,
    bool rotKeys = true
);

struct PreComputedNaiveE {
    std::vector<LiftedChunk> liftings;              // PMultE liftings of the DB, per chunk
    std::vector<std::vector<MultEPrep>> multEPrep;  // per chunk, in the tree's evaluation order
    std::vector<Ciphertext<DCRTPoly>> rands;        // Rand for every output
};

// dbCoeffs: payloadCoeffs of the encoded DB
PreComputedNaiveE sendPrecompNaiveE(
    FHECTX &ctx,
    const std::vector<PayloadCoeffs> &dbCoeffs,
    uint32_t thres
);

std::vector<Ciphertext<DCRTPoly>> sendThresholdEvalNaiveE(
    FHECTX &ctx,
    const PreComputedNaiveE &pre,
    const Ciphertext<DCRTPoly> &query,
    uint32_t thres
);

} // namespace hamming

#endif 