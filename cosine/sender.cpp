#include "cosine/fpsi.h"

namespace cosine {

// Sender's Behavior
PreComputed sendPrecompCircuit (
    DFPSICTX &psictx,
    uint32_t numItems
) {
    uint32_t dim = psictx.dim;
    uint32_t thres = psictx.thres;
    uint32_t q2 = psictx.q2;

    std::vector<std::vector<int64_t>> lkupTable = makeLkupCompTable(
        psictx.nttCtx, dim, q2, thres
    );

    return fetchCompCircuits(psictx.dcCtx, psictx.tcCtx, lkupTable, numItems, q2);
}   

std::vector<DiagChunk> sendPreparePMTDB(
    DFPSICTX &psictx,
    const std::vector<std::vector<double>> &data
) {
    // TODO: Fused Encode with preprocessing for reducing memory footprint
    uint32_t q1 = psictx.q1;
    std::vector<std::vector<int64_t>> procData(data.size());

    #pragma omp parallel for 
    for (uint32_t i = 0; i < data.size(); i++) {
        procData[i] = quantVec(data[i], q1);
    }
    return diagEncode(psictx.dcCtx, procData);
}

std::vector<DenseChunk> sendPreparePSIDB(
    DFPSICTX &psictx,
    const std::vector<std::vector<double>> &data,
    uint32_t numQuery
) {
    // TODO: Fused Encode with preprocessing for reducing memory footprint
    uint32_t q1 = psictx.q1;
    std::vector<std::vector<int64_t>> procData(data.size());

    #pragma omp parallel for 
    for (uint32_t i = 0; i < data.size(); i++) {
        procData[i] = quantVec(data[i], q1);
    }    
    return denseEncode(psictx.dcCtx, procData, numQuery);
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

    
} // namespace cosine 