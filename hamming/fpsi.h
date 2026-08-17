#ifndef _HAM_FPMT_H
#define _HAM_FPMT_H

#include "core/common.h"
#include "core/ctx.h"
#include "core/polyeval.h"
#include "core/matmul.h"
#include "core/exp_powers.h"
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

// For Naive Protocol
std::vector<Ciphertext<DCRTPoly>> sendThresholdEvalNaive(
    FHECTX &ctx,
    const std::vector<Ciphertext<DCRTPoly>> &dists,
    uint32_t thres
);

} // namespace hamming

#endif 