#include "precomp_e.h"
#include "core/bounds_e.h"
#include "core/exp_powers.h"


// Packed coefficients of one chunk's payload, parallelized over its plaintexts
PayloadCoeffs _payloadCoeffs(
    FHECTX &ctx,
    const std::vector<Plaintext> &payload
) {
    PayloadCoeffs ret(payload.size());
    #pragma omp parallel for
    for (size_t i = 0; i < payload.size(); i++) {
        ret[i] = packedCoeffs(*ctx.randbfvCtx, payload[i]);
    }
    return ret;
}

std::vector<PayloadCoeffs> payloadCoeffs(
    FHECTX &ctx,
    const std::vector<DiagChunk> &chunks
) {
    std::vector<PayloadCoeffs> ret(chunks.size());
    for (size_t c = 0; c < chunks.size(); c++) {
        ret[c] = _payloadCoeffs(ctx, chunks[c].payload);
    }
    return ret;
}

std::vector<PayloadCoeffs> payloadCoeffs(
    FHECTX &ctx,
    const std::vector<DenseChunk> &chunks
) {
    std::vector<PayloadCoeffs> ret(chunks.size());
    for (size_t c = 0; c < chunks.size(); c++) {
        ret[c] = _payloadCoeffs(ctx, chunks[c].payload);
    }
    return ret;
}

// The chunk's PMultE outputs are only summed, so one e~ covers the sum (pmultSumParam); e~ does not
// depend on any input, so it is sampled offline
std::vector<LiftedChunk> sampleChunkErrors(
    FHECTX &ctx,
    const std::vector<PayloadCoeffs> &coeffs,
    double B
) {
    RANDBFVCTX &randbfvCtx = *ctx.randbfvCtx;
    std::vector<LiftedChunk> ret(coeffs.size());
    for (size_t c = 0; c < coeffs.size(); c++) {
        ret[c].eTildeSum = sampleETilde(randbfvCtx, pmultSumParam(randbfvCtx.bp, B, coeffs[c].size()).tau);
    }
    return ret;
}

// mu_hat <- D_{mu + tZ^n, sigma} depends on the sender's items only, so it is sampled before the query
// (offline, fresh per query), parallelized over each chunk's plaintexts (chunks run one after another)
void liftChunkPayloads(
    FHECTX &ctx,
    const std::vector<PayloadCoeffs> &coeffs,
    std::vector<LiftedChunk> &chunks
) {
    RANDBFVCTX &randbfvCtx = *ctx.randbfvCtx;
    for (size_t c = 0; c < coeffs.size(); c++) {
        chunks[c].muHat.resize(coeffs[c].size());
        #pragma omp parallel for
        for (size_t i = 0; i < coeffs[c].size(); i++) {
            chunks[c].muHat[i] = liftCoeffs(randbfvCtx, coeffs[c][i]);
        }
    }
}

LiftedOPE _liftOPEChunk(
    FHECTX &tc,
    const std::vector<Plaintext> &coeffs,
    uint32_t totalDegree,
    const TcCtxBounds &b
) {
    RANDBFVCTX &randbfvCtx = *tc.randbfvCtx;
    uint32_t degree = coeffs.size();

    // which coefficients are lifted, and into which block (one e~ per block)
    struct LiftJob {
        uint32_t j;
        uint32_t sumIdx;
    };
    std::vector<LiftJob> jobs;
    std::vector<double> blockB;         // input bound of the block's PMultE gates
    std::vector<uint32_t> blockCount;   // number of PMultE gates in the block
    uint32_t numMultE = 0;
    {
        // PolyEvalBSGS
        uint32_t chunk = lkupBabyDegree(totalDegree) + 1;
        uint32_t numSums = (degree + chunk - 1) / chunk;
        for (uint32_t i = 0; i < numSums; i++) {
            uint32_t offset = i * chunk;
            uint32_t numTerms = std::min(offset + chunk, degree) - offset;
            // giant power * constant: one PMultE
            if (numTerms == 1 && i > 0) {
                jobs.push_back({offset, i});
                blockB.push_back(b.Bgiant);
                blockCount.push_back(1);
                continue;
            }
            for (uint32_t j = 1; j < numTerms; j++) {
                jobs.push_back({offset + j, i});
            }
            blockB.push_back(b.Bbaby);
            blockCount.push_back(numTerms - 1);
            // MultE(inner, giant)
            if (i > 0) { numMultE++; }
        }
    }

    LiftedOPE ret;
    ret.muHat.resize(degree);
    #pragma omp parallel for
    for (size_t k = 0; k < jobs.size(); k++) {
        ret.muHat[jobs[k].j] = liftMuHat(randbfvCtx, coeffs[jobs[k].j]);
    }

    ret.eTildeSum.resize(blockB.size());
    #pragma omp parallel for
    for (size_t i = 0; i < blockB.size(); i++) {
        ret.eTildeSum[i] = sampleETilde(randbfvCtx, pmultSumParam(randbfvCtx.bp, blockB[i], blockCount[i]).tau);
    }

    ret.multEPrep.resize(numMultE);
    #pragma omp parallel for
    for (uint32_t m = 0; m < numMultE; m++) {
        ret.multEPrep[m] = prepareMultE(randbfvCtx, b.Bin, b.Bgiant);
    }
    return ret;
}

std::vector<LiftedOPE> liftOPE(
    FHECTX &tc,
    const std::vector<std::vector<Plaintext>> &compPolys,
    uint32_t totalDegree
) {
    TcCtxBounds b = tcCtxBound(tc.randbfvCtx->bp, totalDegree);
    std::vector<LiftedOPE> ret(compPolys.size());
    for (size_t c = 0; c < compPolys.size(); c++) {
        ret[c] = _liftOPEChunk(tc, compPolys[c], totalDegree, b);
    }
    return ret;
}

PreComputedE precompE(
    FHECTX &dc,
    FHECTX &tc,
    uint32_t totalDegree,
    const std::vector<std::vector<Plaintext>> &compPolys,
    size_t numShares,
    std::vector<LiftedChunk> dcLiftings,
    bool withTcRand
) {
    PreComputedE ret;
    ret.dcLiftings = std::move(dcLiftings);
    ret.tcLiftings = liftOPE(tc, compPolys, totalDegree);
    ret.dcRand = sampleRands(dc, numShares);
    if (withTcRand) { ret.tcRand = sampleRands(tc, compPolys.size()); }
    return ret;
}

std::vector<Ciphertext<DCRTPoly>> sampleRands(
    FHECTX &ctx,
    size_t count
) {
    std::vector<Ciphertext<DCRTPoly>> ret(count);
    #pragma omp parallel for
    for (size_t i = 0; i < count; i++) {
        ret[i] = sampleRand(*ctx.randbfvCtx);
    }
    return ret;
}

PreComputedSPE precompSPE(
    FHECTX &tc,
    const std::vector<std::vector<Plaintext>> &compPolys
) {
    PreComputedSPE ret;

    // random scalar r in Z_t (as in the original sendOPECompSPFPMT)
    int64_t half = (int64_t)(tc.modulus / 2);
    std::uniform_int_distribution<int64_t> U(-half, half);
    do { ret.r = U(PseudoRandomNumberGenerator::GetPRNG()); } while (ret.r == 0);   // r != 0

    // r * every coefficient plaintext, slot-wise mod t (centred, as the original encodes r)
    int64_t t = (int64_t)tc.modulus;
    ret.compPolys.resize(compPolys.size());
    for (size_t c = 0; c < compPolys.size(); c++) {
        ret.compPolys[c].resize(compPolys[c].size());
        #pragma omp parallel for
        for (size_t j = 0; j < compPolys[c].size(); j++) {
            std::vector<int64_t> _tmp = compPolys[c][j]->GetPackedValue();
            for (int64_t &x : _tmp) {
                int64_t y = (int64_t)(((__int128)x * ret.r) % t);
                if (y > half) { y -= t; }
                else if (y < -half) { y += t; }
                x = y;
            }
            ret.compPolys[c][j] = tc.cc->MakePackedPlaintext(_tmp);
        }
    }

    for (uint32_t i = 1; i < tc.ringDim; i <<= 1) {
        ret.autRand.push_back(sampleRand(*tc.randbfvCtx));
    }
    ret.outRand = sampleRand(*tc.randbfvCtx);
    return ret;
}

void printGateCountsE(
    const char *label,
    size_t pmultSums,
    size_t multE,
    size_t autE,
    size_t rands
) {
    printf("  [gates] %-18s PMultE sums %zu  MultE %zu  AutE %zu  Rand %zu"
           "   (each MultE: 2 Rand + 2 PMultE e~; each AutE: 1 Rand)\n",
           label, pmultSums, multE, autE, rands);
}
