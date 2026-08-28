#ifndef _COSINE_FPSI_H
#define _COSINE_FPSI_H

#include "cosine/utils.h"
#include "core/polyeval.h"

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

// Sender
PreComputed sendPrecompCircuit (
    DFPSICTX &psictx,
    uint32_t numItems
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

} // namespace cosine


#endif 