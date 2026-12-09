#include "fpsi.h"

namespace hamming {

// Sender's Behavior
PreComputed sendPrecompCircuit (
    DFPSICTX &psictx,
    uint32_t numItems,
    uint32_t numQuery
) {
    uint32_t dim = psictx.dim;
    uint32_t thres = psictx.thres;

    std::vector<std::vector<int64_t>> lkupTable = makeLkupCompTable(
        psictx.nttCtx, dim, thres
    );

    return fetchCompCircuits(psictx.dcCtx, psictx.tcCtx, lkupTable, numItems, numQuery, true);
}   

PreComputed sendPrecompCircuitSP (
    DFPSICTX &psictx,
    uint32_t numItems
) {
    std::vector<std::vector<int64_t>> lkupTable = makeLkupCompTableSP(
        psictx.nttCtx, psictx.dim, psictx.thres
    );
    return fetchCompCircuits(psictx.dcCtx, psictx.tcCtx, lkupTable, numItems, 0, false);
}

std::vector<DiagChunk> sendPreparePMTDB(
    DFPSICTX &psictx,
    const std::vector<std::vector<int64_t>> &data
) {
    return diagEncode(psictx.dcCtx, polarEncodeDB(data));
}

std::vector<DenseChunk> sendPreparePSIDB(
    DFPSICTX &psictx,
    const std::vector<std::vector<int64_t>> &data,
    uint32_t numQuery
) {
    return denseEncode(psictx.dcCtx, polarEncodeDB(data), numQuery);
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


// Sender Privacy Variant (as cosine::sendOPECompSPFPMT)
Ciphertext<DCRTPoly> sendOPECompSPFPMT(
    DFPSICTX &ctx,
    std::vector<OPESeed> &seeds,
    std::vector<std::vector<Plaintext>> &coeffs
) {
    FHECTX &tcCtx = ctx.tcCtx;
    std::vector<Ciphertext<DCRTPoly>> thress = sendOPEComp(ctx, seeds, coeffs);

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

// Constants c_i = d - 2i of the factors (dist - c_i), i < thres: P of Section 6.1
std::vector<Plaintext> _naiveThresPlaintexts(
    FHECTX &ctx,
    uint32_t thres
) {
    std::vector<Plaintext> packedThres(thres);
    for (uint32_t i = 0; i < thres; i++) {
        std::vector<int64_t> _tmp(
            ctx.ringDim,
            ((int64_t)ctx.dim - 2 * (int64_t)i) % (int64_t)ctx.modulus
        ); 
        packedThres[i] = ctx.cc->MakePackedPlaintext(_tmp);
    }
    return packedThres;
}

std::vector<Ciphertext<DCRTPoly>> sendThresholdEvalNaive(
    FHECTX &ctx,
    const std::vector<Ciphertext<DCRTPoly>> &dists,
    uint32_t thres
) {
    // Threshold Computation
    // Prepare threshold polynomials
    std::vector<Plaintext> packedThres = _naiveThresPlaintexts(ctx, thres);
    uint32_t nCtxts = dists.size();
    std::vector<Ciphertext<DCRTPoly>> ret(nCtxts);
    #pragma omp parallel for 
    for (uint32_t i = 0; i < nCtxts; i++) {
        ret[i] = _evalThresPolyNaive(ctx, dists[i], packedThres);
    }
    return ret;
}

// Randomized naive protocol

uint32_t naiveTreeDepth(uint32_t thres) {
    return thres <= 1 ? 0u : 64u - (uint32_t)__builtin_clzll((uint64_t)thres - 1);
}

// Number of MultE gates on each level of the balanced tree over thres leaves
// (pairs (0,1), (2,3), ...; an odd last node moves up unchanged)
std::vector<uint32_t> _naiveTreeGates(uint32_t thres) {
    std::vector<uint32_t> ret;
    for (uint32_t n = thres; n > 1; n = (n + 1) / 2) {
        ret.push_back(n / 2);
    }
    return ret;
}

// Error bound of the nodes on each level: level 0 = dist - c_i (the sum of dim PMultE; a PSub
// adds no error), level l + 1 = MultE of two level-l nodes. A node that moves up unchanged keeps
// its smaller bound, so B[l] bounds every node on level l.
std::vector<double> _naiveLevelBounds(
    const BoundParams &bp,
    uint32_t dim,
    uint32_t thres
) {
    std::vector<double> B(1, dcCtxBoundPMT(bp, dim).Bout);
    for (uint32_t l = 0; l < naiveTreeDepth(thres); l++) {
        B.push_back(boundMultE(bp, B[l], B[l]));
    }
    return B;
}

FHECTX makeNaiveContextE(
    uint32_t modulus,
    uint32_t dim,
    uint32_t thres,
    bool rotKeys
) {
    auto out = [dim, thres](const BoundParams &bp) {
        return _naiveLevelBounds(bp, dim, thres).back();
    };
    // multDepth as the original naive context (1 + ceil(log2 thres)); only sizes OpenFHE's tables
    return initParamsE(modulus, 1 + naiveTreeDepth(thres), dim, rotKeys, out, "naiveCtx");
}

PreComputedNaiveE sendPrecompNaiveE(
    FHECTX &ctx,
    const std::vector<PayloadCoeffs> &dbCoeffs,
    uint32_t thres
) {
    const BoundParams &bp = ctx.randbfvCtx->bp;
    std::vector<double> B = _naiveLevelBounds(bp, ctx.dim, thres);
    std::vector<uint32_t> gates = _naiveTreeGates(thres);

    PreComputedNaiveE ret;
    ret.liftings = sampleChunkErrors(ctx, dbCoeffs, dcCtxBoundPMT(bp, ctx.dim).Bin);

    // gate k of a chunk is on level levelOf[k]
    std::vector<uint32_t> levelOf;
    for (uint32_t l = 0; l < gates.size(); l++) {
        levelOf.insert(levelOf.end(), gates[l], l);
    }
    size_t numChunks = dbCoeffs.size();
    size_t numGates = levelOf.size();
    ret.multEPrep.assign(numChunks, std::vector<MultEPrep>(numGates));
    #pragma omp parallel for
    for (size_t j = 0; j < numChunks * numGates; j++) {
        double b = B[levelOf[j % numGates]];
        ret.multEPrep[j / numGates][j % numGates] = prepareMultE(*ctx.randbfvCtx, b, b);
    }
    ret.rands = sampleRands(ctx, numChunks);
    return ret;
}

std::vector<Ciphertext<DCRTPoly>> sendThresholdEvalNaiveE(
    FHECTX &ctx,
    const PreComputedNaiveE &pre,
    const Ciphertext<DCRTPoly> &query,
    uint32_t thres
) {
    std::vector<Plaintext> noShares;
    std::vector<Ciphertext<DCRTPoly>> dists = distCompPMT_E(ctx, pre.liftings, query, noShares, {});
    std::vector<Plaintext> packedThres = _naiveThresPlaintexts(ctx, thres);

    std::vector<Ciphertext<DCRTPoly>> ret(dists.size());
    #pragma omp parallel for
    for (size_t c = 0; c < dists.size(); c++) {
        std::vector<Ciphertext<DCRTPoly>> cur(thres);
        for (uint32_t i = 0; i < thres; i++) {
            cur[i] = ctx.cc->EvalSub(dists[c], packedThres[i]);
        }
        size_t k = 0;
        while (cur.size() > 1) {
            std::vector<Ciphertext<DCRTPoly>> next;
            for (size_t i = 0; i + 1 < cur.size(); i += 2) {
                next.push_back(multE(*ctx.randbfvCtx, cur[i], cur[i + 1], pre.multEPrep[c][k++]));
            }
            if (cur.size() % 2 == 1) { next.push_back(cur.back()); }
            cur = std::move(next);
        }
        ret[c] = ctx.cc->EvalAdd(cur[0], pre.rands[c]);
    }
    return ret;
}

} // namespace hamming
