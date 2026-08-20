#include "fpsi.h"

namespace hamming {

// Sender's Behavior
PreComputed sendPrecompCircuit (
    DFPSICTX &psictx,
    uint32_t numItems
) {
    uint32_t dim = psictx.dim;
    uint32_t thres = psictx.thres;

    std::vector<std::vector<int64_t>> lkupTable = makeLkupCompTable(
        psictx.nttCtx, dim, thres
    );

    return fetchCompCircuits(psictx.dcCtx, psictx.tcCtx, lkupTable, numItems);
}   

std::vector<DiagChunk> sendPreparePMTDB(
    DFPSICTX &psictx,
    const std::vector<std::vector<int64_t>> &data
) {
    return diagEncode(psictx.dcCtx, data);
}

std::vector<DenseChunk> sendPreparePSIDB(
    DFPSICTX &psictx,
    const std::vector<std::vector<int64_t>> &data,
    uint32_t numQuery
) {
    return denseEncode(psictx.dcCtx, data, numQuery);
}


std::vector<Ciphertext<DCRTPoly>> sendPMTDistComp(
    DFPSICTX &psictx,
    const std::vector<DiagChunk> &chunks,
    const Ciphertext<DCRTPoly> &query,
    const std::vector<Plaintext> &shares
) {
    std::vector<Ciphertext<DCRTPoly>> dists = matVecMult(
        psictx.dcCtx, chunks, query
    );
    uint32_t numDists = dists.size();

    #pragma omp parallel for
    for (uint32_t i = 0; i < numDists; i++) {
        psictx.dcCtx.cc->EvalSubInPlace(dists[i], shares[i]);
    }
    return dists;
}


std::vector<Ciphertext<DCRTPoly>> sendPSIDistComp(
    DFPSICTX &psictx,
    const std::vector<DenseChunk> &chunks,
    const std::vector<Ciphertext<DCRTPoly>> &query,
    const std::vector<Plaintext> &shares
) {
    std::vector<Ciphertext<DCRTPoly>> dists = matMatMult(
        psictx.dcCtx, chunks, query
    );
    
    uint32_t numDists = dists.size();

    #pragma omp parallel for
    for (uint32_t i = 0; i < numDists; i++) {
        psictx.dcCtx.cc->EvalSubInPlace(dists[i], shares[i]);
    }
    
    
    return dists;    
}

std::vector<Ciphertext<DCRTPoly>> sendOPEComp(
    DFPSICTX &ctx,
    std::vector<OPESeed> &seeds,
    std::vector<std::vector<Plaintext>> &coeffs
) {
    FHECTX &tcctx = ctx.tcCtx;   
    uint32_t numChunks = seeds.size();
    std::vector<Ciphertext<DCRTPoly>> ret(numChunks);

    #pragma omp parallel for
    for (uint32_t i = 0; i < numChunks; i++) {
        OPEPowers powers = buildPowersfromSeed(tcctx, seeds[i]);
        ret[i] = PolyEvalOPE(tcctx, powers, coeffs[i]);
    }
    return ret;
}


// Naive Computation without OPE in an E2E manner

// Helper
Ciphertext<DCRTPoly> _evalThresPolyNaive(
    FHECTX &ctx,
    const Ciphertext<DCRTPoly> &dists,
    std::vector<Plaintext> &packedThres
) {
    uint32_t nThres = packedThres.size();
    std::vector<Ciphertext<DCRTPoly>> _tmp(nThres);
    for (uint32_t i = 0; i < nThres; i++) {
        _tmp[i] = ctx.cc->EvalSub(dists, packedThres[i]);
    }  
    return ctx.cc->EvalMultMany(_tmp);
}

std::vector<Ciphertext<DCRTPoly>> sendThresholdEvalNaive(
    FHECTX &ctx,
    const std::vector<Ciphertext<DCRTPoly>> &dists,
    uint32_t thres
) {
    // Threshold Computation
    // Prepare threshold polynomials
    std::vector<Plaintext> packedThres(thres);
    for (uint32_t i = 0; i < thres; i++) {
        std::vector<int64_t> _tmp(
            ctx.ringDim,
            (ctx.dim - thres  - 2 * (int32_t)(i)) % ctx.modulus
        ); 
        packedThres[i] = ctx.cc->MakePackedPlaintext(_tmp);
    }
    uint32_t nCtxts = dists.size();
    std::vector<Ciphertext<DCRTPoly>> ret(nCtxts);
    #pragma omp parallel for 
    for (uint32_t i = 0; i < nCtxts; i++) {
        ret[i] = _evalThresPolyNaive(ctx, dists[i], packedThres);
    }
    return ret;
}

} // namespace hamming