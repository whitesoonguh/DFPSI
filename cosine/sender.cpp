#include "cosine/fpsi.h"

namespace cosine {

// Sender's Behavior
PreComputed sendPrecompCircuit (
    DFPSICTX &psictx,
    uint32_t numItems,
    uint32_t numQuery
) {
    uint32_t dim = psictx.dim;
    double thres = psictx.thres;
    uint32_t q2 = psictx.q2;

    std::vector<std::vector<int64_t>> lkupTable = makeLkupCompTable(
        psictx.nttCtx, dim, q2, thres
    );

    return fetchCompCircuits(psictx.dcCtx, psictx.tcCtx, lkupTable, numItems, q2, numQuery);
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


// Sender Privacy Variant 
Ciphertext<DCRTPoly> sendOPECompSPFPMT(
    DFPSICTX &ctx,
    std::vector<OPESeed> &seeds,
    std::vector<std::vector<Plaintext>> &coeffs    
) {
    FHECTX &tcCtx = ctx.tcCtx;
    std::vector<Ciphertext<DCRTPoly>> thress = sendOPEComp(ctx, seeds, coeffs);

    // It depends on how we manage the ciphertexts
    Ciphertext<DCRTPoly> ret = thress[0];
    for (uint32_t i = 1; i < thress.size(); i++) {
        tcCtx.cc->EvalAddInPlace(ret, thress[i]);
    }

    // Rotation and Add Technique 
    Ciphertext<DCRTPoly> _tmp;
    for (uint32_t i = 1; i < tcCtx.ringDim; i<<=1) {
        _tmp = tcCtx.cc->EvalRotate(ret, i);
        tcCtx.cc->EvalAddInPlace(ret, _tmp);
    }

    // Random masking
    uint32_t prime = tcCtx.modulus;
    std::uniform_int_distribution<int64_t> dist(
        -(int64_t)(prime/2), (int64_t)(prime/2)
    );            
    int64_t r;
    do { r = dist(PseudoRandomNumberGenerator::GetPRNG()); } while (r == 0);   // r != 0
    Plaintext _ptxt = tcCtx.cc->MakePackedPlaintext(std::vector<int64_t>(tcCtx.ringDim, r));
    ret = tcCtx.cc->EvalMult(ret, _ptxt);
    return ret;
}


// Randomized ([HMS25]) versions

uint64_t nextModulusForRing(uint64_t from, uint32_t twoN) {
    uint64_t c = (from - 1 + twoN - 1) / twoN * twoN + 1;   // smallest value = 1 mod 2n that is >= from
    while (!MillerRabinPrimalityTest(NativeInteger(c))) c += twoN;
    return c;
}

PreComputedE sendPrecompPMTE(
    DFPSICTX &psictx,
    const PreComputed &preComp,
    const std::vector<PayloadCoeffs> &dbCoeffs,
    bool withTcRand
) {
    const BoundParams &bp = psictx.dcCtx.randbfvCtx->bp;
    std::vector<LiftedChunk> dcLiftings = sampleChunkErrors(
        psictx.dcCtx, dbCoeffs, dcCtxBoundPMT(bp, psictx.dim).Bin
    );
    return precompE(
        psictx.dcCtx, psictx.tcCtx, psictx.totalDegree,
        preComp.compPolys, preComp.shares.size(), std::move(dcLiftings), withTcRand
    );
}

PreComputedE sendPrecompPSIE(
    DFPSICTX &psictx,
    const PreComputed &preComp,
    const std::vector<PayloadCoeffs> &dbCoeffs
) {
    const BoundParams &bp = psictx.dcCtx.randbfvCtx->bp;
    std::vector<LiftedChunk> dcLiftings = sampleChunkErrors(
        psictx.dcCtx, dbCoeffs, dcCtxBoundPSI(bp, psictx.dim).Bin
    );
    return precompE(
        psictx.dcCtx, psictx.tcCtx, psictx.totalDegree,
        preComp.compPolys, preComp.shares.size(), std::move(dcLiftings)
    );
}

std::vector<Ciphertext<DCRTPoly>> sendPMTDistCompE(
    DFPSICTX &psictx,
    const PreComputedE &preCompE,
    const Ciphertext<DCRTPoly> &query,
    std::vector<Plaintext> &shares
) {
    return distCompPMT_E(psictx.dcCtx, preCompE.dcLiftings, query, shares, preCompE.dcRand);
}

std::vector<Ciphertext<DCRTPoly>> sendPSIDistCompE(
    DFPSICTX &psictx,
    const PreComputedE &preCompE,
    const std::vector<Ciphertext<DCRTPoly>> &query,
    std::vector<Plaintext> &shares
) {
    return distCompPSI_E(psictx.dcCtx, preCompE.dcLiftings, query, shares, preCompE.dcRand);
}

std::vector<Ciphertext<DCRTPoly>> sendOPECompE(
    DFPSICTX &ctx,
    std::vector<OPESeed> &seeds,
    const PreComputedE &preCompE,
    std::vector<std::vector<Plaintext>> &coeffs
) {
    return opeComp_E(ctx.tcCtx, seeds, preCompE.tcLiftings, coeffs, preCompE.tcRand);
}

Ciphertext<DCRTPoly> sendOPECompSPFPMTE(
    DFPSICTX &ctx,
    std::vector<OPESeed> &seeds,
    const PreComputedE &preCompE,
    const PreComputedSPE &preCompSPE,
    std::vector<std::vector<Plaintext>> &coeffs
) {
    return opeCompSP_E(ctx.tcCtx, seeds, preCompE.tcLiftings, coeffs, preCompSPE);
}

} // namespace cosine 