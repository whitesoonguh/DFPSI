#ifndef _COSINE_FPSI_H
#define _COSINE_FPSI_H

#include "cosine/utils.h"
#include "core/polyeval.h"
#include "core/bounds_e.h"
#include "core/ctx_e.h"
#include "core/eval_e.h"
#include "core/precomp_e.h"

namespace cosine {

struct DFPSICTX {
    FHECTX dcCtx;
    FHECTX tcCtx;
    NTTCTX nttCtx;
    uint32_t totalDegree;
    uint32_t dim;
    uint32_t q1;
    uint32_t q2;
    double thres;
};

// Setup CTX
inline DFPSICTX makeContext(
    uint32_t dim, 
    uint32_t q1,
    uint32_t q2,
    double thres
) {
    uint64_t modulus = pickModulus(q1);
    uint32_t totalDegree = (1<<q2) + 1;
    uint32_t reqDepth = lkupReqDepth(totalDegree);
    
    FHECTX dcCtx = initParams(modulus, 0, dim, true);
    FHECTX tcCtx = initParams(65537, reqDepth, dim, false);

    uint32_t n = tcCtx.ringDim << 1;
    NTTCTX nttCtx = NTTCTX(65537, n);

    return DFPSICTX {
        dcCtx, tcCtx, std::move(nttCtx), totalDegree, dim, q1, q2, thres
    };
} 


// Setup CTX for randomized BFV ([HMS25]), sized by the error bounds of the circuits
// dcCtx: t = pickModulus(q1) if the bound fits for an n allowed by t, otherwise the
//        smallest prime >= pickModulus(q1) that is 1 mod 2n for a larger n
// tcCtx: t = 65537; spNumItems > 0 sizes it for the sender-privacy variant with N = spNumItems
uint64_t nextModulusForRing(uint64_t from, uint32_t twoN);

inline DFPSICTX makeContextE(
    uint32_t dim,
    uint32_t q1,
    uint32_t q2,
    double thres,
    DcCtxBounds (*dcCtxBound)(const BoundParams &, uint32_t),
    uint32_t spNumItems = 0
) {
    uint64_t modulus = pickModulus(q1);
    uint32_t totalDegree = (1<<q2) + 1;
    uint32_t reqDepth = lkupReqDepth(totalDegree);

    // dcCtx
    auto dcOut = [dim, dcCtxBound](const BoundParams &bp) {
        return dcCtxBound(bp, dim).Bout;
    };
    // rotation keys only for FPMT; FPSI uses none
    FHECTX dcCtx;
    bool found = false;
    for (uint64_t t : {modulus, nextModulusForRing(modulus, 16384), nextModulusForRing(modulus, 32768)}) {
        try {
            dcCtx = initParamsE(t, 0, dim, dcCtxBound != dcCtxBoundPSI, dcOut, "dcCtx");
            found = true;
            break;
        }
        catch (const std::runtime_error &e) {
            printf("[randbfv dcCtx] t=%llu: %s\n", (unsigned long long)t, e.what());
        }
    }
    if (!found) {
        throw std::runtime_error("makeContextE: no dcCtx modulus satisfies the [HMS25] bound");
    }

    // tcCtx
    uint32_t dcN = dcCtx.ringDim;
    uint64_t numChunksDc = spNumItems ? ((uint64_t)spNumItems + dcN - 1) / dcN : 0;
    auto tcOut = [totalDegree, numChunksDc, dcN](const BoundParams &bp) {
        if (numChunksDc == 0) { return tcCtxBound(bp, totalDegree).Bout; }
        uint32_t numChunksTc = (uint32_t)((numChunksDc * dcN + bp.ringDim - 1) / bp.ringDim);
        return tcCtxBoundSP(bp, totalDegree, numChunksTc).Bout;
    };
    FHECTX tcCtx = initParamsE(65537, reqDepth, dim, false, tcOut, spNumItems ? "tcCtx (SP)" : "tcCtx");

    uint32_t n = tcCtx.ringDim << 1;
    NTTCTX nttCtx = NTTCTX(65537, n);

    return DFPSICTX {
        dcCtx, tcCtx, std::move(nttCtx), totalDegree, dim, q1, q2, thres
    };
}


// Setup CTX for the deterministic (original) protocols, sized by the worst-case error bounds of the
// circuits with the parameter search of initParamsE (as makeContextE; dcCtxBound = dcCtxBoundPMTDet for
// FPMT, dcCtxBoundPSIDet for FPSI). The four-argument makeContext above keeps OpenFHE's parameters for the
// multiplicative depth only (main_misc, Tables 8, 13); those are too small for the deterministic circuits.
inline DFPSICTX makeContext(
    uint32_t dim,
    uint32_t q1,
    uint32_t q2,
    double thres,
    DcCtxBounds (*dcCtxBound)(const BoundParams &, uint32_t),
    uint32_t spNumItems = 0
) {
    uint64_t modulus = pickModulus(q1);
    uint32_t totalDegree = (1<<q2) + 1;
    uint32_t reqDepth = lkupReqDepth(totalDegree);

    auto dcOut = [dim, dcCtxBound](const BoundParams &bp) {
        return dcCtxBound(bp, dim).Bout;
    };
    // rotation keys only for FPMT; FPSI uses none
    FHECTX dcCtx;
    bool found = false;
    for (uint64_t t : {modulus, nextModulusForRing(modulus, 16384), nextModulusForRing(modulus, 32768)}) {
        try {
            dcCtx = initParamsE(t, 0, dim, dcCtxBound != dcCtxBoundPSIDet, dcOut, "dcCtx (det)");
            found = true;
            break;
        }
        catch (const std::runtime_error &e) {
            printf("[det dcCtx] t=%llu: %s\n", (unsigned long long)t, e.what());
        }
    }
    if (!found) {
        throw std::runtime_error("makeContext: no dcCtx modulus satisfies the deterministic bound");
    }

    uint32_t dcN = dcCtx.ringDim;
    uint64_t numChunksDc = spNumItems ? ((uint64_t)spNumItems + dcN - 1) / dcN : 0;
    auto tcOut = [totalDegree, numChunksDc, dcN](const BoundParams &bp) {
        if (numChunksDc == 0) { return tcCtxBoundDet(bp, totalDegree).Bout; }
        uint32_t numChunksTc = (uint32_t)((numChunksDc * dcN + bp.ringDim - 1) / bp.ringDim);
        return tcCtxBoundSPDet(bp, totalDegree, numChunksTc).Bout;
    };
    FHECTX tcCtx = initParamsE(65537, reqDepth, dim, false, tcOut, spNumItems ? "tcCtx (det, SP)" : "tcCtx (det)");

    uint32_t n = tcCtx.ringDim << 1;
    NTTCTX nttCtx = NTTCTX(65537, n);

    return DFPSICTX {
        dcCtx, tcCtx, std::move(nttCtx), totalDegree, dim, q1, q2, thres
    };
}


// Receiver
Ciphertext<DCRTPoly> recvPMTQuery(
    DFPSICTX &psictx,
    const std::vector<double> &query
);

std::vector<Ciphertext<DCRTPoly>> recvPSIQuery(
    DFPSICTX &psictx,
    const std::vector<std::vector<double>> &query    
);

std::vector<OPESeed> recvOPEPrepare(
    DFPSICTX &psictx,
    const std::vector<Ciphertext<DCRTPoly>> &dists
);

std::vector<int64_t> recvOPERetrieve(
    DFPSICTX &psictx,
    const std::vector<Ciphertext<DCRTPoly>> &thress
);

// Sender (numQuery = 0: FPMT; numQuery > 0: FPSI with numItems sender items)
PreComputed sendPrecompCircuit (
    DFPSICTX &psictx,
    uint32_t numItems,
    uint32_t numQuery = 0
);

std::vector<DiagChunk> sendPreparePMTDB(
    DFPSICTX &psictx,
    const std::vector<std::vector<double>> &data
);

std::vector<DenseChunk> sendPreparePSIDB(
    DFPSICTX &psictx,
    const std::vector<std::vector<double>> &data,
    uint32_t numQuery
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

Ciphertext<DCRTPoly> sendOPECompSPFPMT(
    DFPSICTX &ctx,
    std::vector<OPESeed> &seeds,
    std::vector<std::vector<Plaintext>> &coeffs    
);

// Randomized ([HMS25]) versions: offline randomness, then the E evaluations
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

} // namespace cosine


#endif 