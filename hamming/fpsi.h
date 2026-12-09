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

// Setup CTX with OpenFHE's parameters for the multiplicative depth only (main_misc, Tables 8, 13).
// These contexts are too small for the deterministic circuits (decryption fails after the rotations of
// matVecMult and after the OPE); the protocols use the overload below.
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

// Setup CTX for the deterministic (original) protocols, sized by the worst-case error bounds of the
// circuits with the parameter search of initParamsE (dcCtxBound = dcCtxBoundPMTDet for FPMT,
// dcCtxBoundPSIDet for FPSI). spNumItems > 0: sender-privacy variant with N = spNumItems, whose
// comparison polynomials interpolate dim + 1 points (Section 6.1), so totalDegree = dim
inline DFPSICTX makeContext(
    uint32_t modulus,
    uint32_t dim,
    uint32_t thres,
    DcCtxBounds (*dcCtxBound)(const BoundParams &, uint32_t),
    uint32_t spNumItems = 0
) {
    uint32_t totalDegree = spNumItems ? dim : thres;
    uint32_t reqDepth = lkupReqDepth(totalDegree);

    auto dcOut = [dim, dcCtxBound](const BoundParams &bp) {
        return dcCtxBound(bp, dim).Bout;
    };
    // rotation keys only for FPMT (matVecMult); FPSI (matMatMult) uses none
    bool rotKeys = dcCtxBound != dcCtxBoundPSIDet;
    FHECTX dcCtx = initParamsE(modulus, 0, dim, rotKeys, dcOut, "dcCtx (det)");

    uint32_t dcN = dcCtx.ringDim;
    uint64_t numChunksDc = spNumItems ? ((uint64_t)spNumItems + dcN - 1) / dcN : 0;
    auto tcOut = [totalDegree, numChunksDc, dcN](const BoundParams &bp) {
        if (numChunksDc == 0) { return tcCtxBoundDet(bp, totalDegree).Bout; }
        uint32_t numChunksTc = (uint32_t)((numChunksDc * dcN + bp.ringDim - 1) / bp.ringDim);
        return tcCtxBoundSPDet(bp, totalDegree, numChunksTc).Bout;
    };
    FHECTX tcCtx = initParamsE(modulus, reqDepth, dim, false, tcOut, spNumItems ? "tcCtx (det, SP)" : "tcCtx (det)");

    uint32_t n = tcCtx.ringDim << 1;
    NTTCTX nttCtx = NTTCTX(modulus, n);

    return DFPSICTX {
        dcCtx, tcCtx, std::move(nttCtx), totalDegree, dim, thres
    };
}


// Setup CTX for randomized BFV ([HMS25]), sized by the error bounds of the circuits
// (dcCtxBound = dcCtxBoundPMT for FPMT, dcCtxBoundPSI for FPSI)
// spNumItems > 0 sizes tcCtx for the sender-privacy variant with N = spNumItems (as cosine::makeContextE)
inline DFPSICTX makeContextE(
    uint32_t modulus,
    uint32_t dim,
    uint32_t thres,
    DcCtxBounds (*dcCtxBound)(const BoundParams &, uint32_t),
    uint32_t spNumItems = 0
) {
    // Note: totalDgree = thres (dim for sender privacy)
    uint32_t totalDegree = spNumItems ? dim : thres;
    uint32_t reqDepth = lkupReqDepth(totalDegree);

    auto dcOut = [dim, dcCtxBound](const BoundParams &bp) {
        return dcCtxBound(bp, dim).Bout;
    };
    // rotation keys only for FPMT (matVecMult / distCompPMT_E); FPSI (distCompPSI_E) uses none
    bool rotKeys = dcCtxBound != dcCtxBoundPSI;
    FHECTX dcCtx = initParamsE(modulus, 0, dim, rotKeys, dcOut, "dcCtx");

    uint32_t dcN = dcCtx.ringDim;
    uint64_t numChunksDc = spNumItems ? ((uint64_t)spNumItems + dcN - 1) / dcN : 0;
    auto tcOut = [totalDegree, numChunksDc, dcN](const BoundParams &bp) {
        if (numChunksDc == 0) { return tcCtxBound(bp, totalDegree).Bout; }
        uint32_t numChunksTc = (uint32_t)((numChunksDc * dcN + bp.ringDim - 1) / bp.ringDim);
        return tcCtxBoundSP(bp, totalDegree, numChunksTc).Bout;
    };
    FHECTX tcCtx = initParamsE(modulus, reqDepth, dim, false, tcOut, spNumItems ? "tcCtx (SP)" : "tcCtx");

    uint32_t n = tcCtx.ringDim << 1;
    NTTCTX nttCtx = NTTCTX(modulus, n);

    return DFPSICTX {
        dcCtx, tcCtx, std::move(nttCtx), totalDegree, dim, thres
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

// Sender's Behavior (numQuery = 0: FPMT; numQuery > 0: FPSI with numItems sender items)
PreComputed sendPrecompCircuit (
    DFPSICTX &psictx,
    uint32_t numItems,
    uint32_t numQuery = 0
);

// Sender privacy: the table of makeLkupCompTableSP
PreComputed sendPrecompCircuitSP (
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
    const std::vector<PayloadCoeffs> &dbCoeffs,
    bool withTcRand = true      // false on the sender-privacy path, which does not use tcRand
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

// Sender privacy (FPMT, Section 5.3): sum of the OPE outputs, rotate-and-add, times a random r
Ciphertext<DCRTPoly> sendOPECompSPFPMT(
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

Ciphertext<DCRTPoly> sendOPECompSPFPMTE(
    DFPSICTX &ctx,
    std::vector<OPESeed> &seeds,
    const PreComputedE &preCompE,
    const PreComputedSPE &preCompSPE,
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