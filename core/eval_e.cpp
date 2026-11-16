#include "eval_e.h"


// acc += c * muHat (PMultE products; the smoothing errors are added once per block)
void _mulAcc(
    std::vector<DCRTPoly> &acc,
    bool &empty,
    const Ciphertext<DCRTPoly> &c,
    const DCRTPoly &muHat
) {
    const std::vector<DCRTPoly> &cv = c->GetElements();
    if (empty) {
        acc = {cv[0] * muHat, cv[1] * muHat};
        empty = false;
    }
    else {
        acc[0] += cv[0] * muHat;
        acc[1] += cv[1] * muHat;
    }
}

Ciphertext<DCRTPoly> _finish(
    const Ciphertext<DCRTPoly> &like,
    std::vector<DCRTPoly> &&acc,
    const DCRTPoly &eTildeSum
) {
    acc[0] += eTildeSum;
    Ciphertext<DCRTPoly> ret = like->CloneEmpty();
    ret->SetElements(std::move(acc));
    return ret;
}


// dcCtx
std::vector<Ciphertext<DCRTPoly>> distCompPMT_E(
    FHECTX &dc,
    const std::vector<LiftedChunk> &lifted,
    const Ciphertext<DCRTPoly> &query,
    std::vector<Plaintext> &shares,
    const std::vector<Ciphertext<DCRTPoly>> &rands
) {
    uint32_t dim = dc.dim;

    // We will use hoisting
    std::vector<Ciphertext<DCRTPoly>> expQuery(dim);
    std::shared_ptr<std::vector<DCRTPoly>> queryPrecomp = dc.cc->EvalFastRotationPrecompute(query);
    expQuery[0] = query;
    #pragma omp parallel for
    for (uint32_t i = 1; i < dim; i++) {
        expQuery[i] = dc.cc->EvalFastRotation(query, i, 2 * dc.ringDim, queryPrecomp);
    }

    std::vector<Ciphertext<DCRTPoly>> ret(lifted.size());
    #pragma omp parallel for
    for (size_t c = 0; c < lifted.size(); c++) {
        std::vector<DCRTPoly> acc;
        bool empty = true;
        for (uint32_t i = 0; i < dim; i++) {
            _mulAcc(acc, empty, expQuery[i], lifted[c].muHat[i]);
        }
        ret[c] = _finish(query, std::move(acc), lifted[c].eTildeSum);
        if (!shares.empty()) { dc.cc->EvalSubInPlace(ret[c], shares[c]); }
        if (!rands.empty()) { dc.cc->EvalAddInPlace(ret[c], rands[c]); }
    }
    return ret;
}

std::vector<Ciphertext<DCRTPoly>> distCompPSI_E(
    FHECTX &dc,
    const std::vector<LiftedChunk> &lifted,
    const std::vector<Ciphertext<DCRTPoly>> &query,
    std::vector<Plaintext> &shares,
    const std::vector<Ciphertext<DCRTPoly>> &rands
) {
    std::vector<Ciphertext<DCRTPoly>> ret(lifted.size());
    #pragma omp parallel for
    for (size_t c = 0; c < lifted.size(); c++) {
        std::vector<DCRTPoly> acc;
        bool empty = true;
        for (size_t i = 0; i < query.size(); i++) {
            _mulAcc(acc, empty, query[i], lifted[c].muHat[i]);
        }
        ret[c] = _finish(query[0], std::move(acc), lifted[c].eTildeSum);
        dc.cc->EvalSubInPlace(ret[c], shares[c]);
        dc.cc->EvalAddInPlace(ret[c], rands[c]);
    }
    return ret;
}


// tcCtx
// BSGS
Ciphertext<DCRTPoly> _polyEvalBSGS_E(
    FHECTX &tc,
    const OPEPowers &powers,
    const LiftedOPE &lo,
    std::vector<Plaintext> &coeffs
) {
    uint32_t degree = coeffs.size();
    uint32_t chunkSize = powers.babyDegree + 1;
    uint32_t numChunks = (degree + chunkSize - 1) / chunkSize;
    size_t nextMultE = 0;
    Ciphertext<DCRTPoly> ret;

    for (uint32_t i = 0; i < numChunks; i++) {
        uint32_t offset = i * chunkSize;
        uint32_t numTerms = std::min(offset + chunkSize, degree) - offset;
        std::vector<DCRTPoly> acc;
        bool empty = true;
        // Case 1: inner poly contains only the constant; PMultE(giant power, constant)
        if (numTerms == 1 && i > 0) {
            _mulAcc(acc, empty, powers.giantPowers[i - 1], lo.muHat[offset]);
            tc.cc->EvalAddInPlace(ret, _finish(ret, std::move(acc), lo.eTildeSum[i]));
            continue;
        }
        // Case 2: inner loop, then MultE with the giant power
        for (uint32_t j = 1; j < numTerms; j++) {
            _mulAcc(acc, empty, powers.babyPowers[j - 1], lo.muHat[offset + j]);
        }
        Ciphertext<DCRTPoly> _tmp = _finish(powers.babyPowers[0], std::move(acc), lo.eTildeSum[i]);
        tc.cc->EvalAddInPlace(_tmp, coeffs[offset]);
        if (i == 0) {
            ret = _tmp;
        }
        else {
            tc.cc->EvalAddInPlace(
                ret, multE(*tc.randbfvCtx, _tmp, powers.giantPowers[i - 1], lo.multEPrep[nextMultE++])
            );
        }
    }
    return ret;
}

std::vector<Ciphertext<DCRTPoly>> opeComp_E(
    FHECTX &tc,
    std::vector<OPESeed> &seeds,
    const std::vector<LiftedOPE> &lifted,
    std::vector<std::vector<Plaintext>> &compPolys,
    const std::vector<Ciphertext<DCRTPoly>> &rands
) {
    std::vector<Ciphertext<DCRTPoly>> ret(seeds.size());
    #pragma omp parallel for
    for (size_t c = 0; c < seeds.size(); c++) {
        // receiver-only data: deterministic
        OPEPowers powers = buildPowersfromSeed(tc, seeds[c]);
        ret[c] = _polyEvalBSGS_E(tc, powers, lifted[c], compPolys[c]);
        if (!rands.empty()) { tc.cc->EvalAddInPlace(ret[c], rands[c]); }
    }
    return ret;
}

Ciphertext<DCRTPoly> opeCompSP_E(
    FHECTX &tc,
    std::vector<OPESeed> &seeds,
    const std::vector<LiftedOPE> &lifted,
    std::vector<std::vector<Plaintext>> &compPolys,
    const PreComputedSPE &sp
) {
    std::vector<Ciphertext<DCRTPoly>> thress = opeComp_E(tc, seeds, lifted, compPolys, {});
    Ciphertext<DCRTPoly> ret = thress[0];
    for (size_t i = 1; i < thress.size(); i++) {
        tc.cc->EvalAddInPlace(ret, thress[i]);
    }

    // Rotation and Add Technique with AutE
    size_t k = 0;
    for (uint32_t i = 1; i < tc.ringDim; i <<= 1) {
        tc.cc->EvalAddInPlace(ret, autE(*tc.randbfvCtx, ret, (int32_t)i, sp.autRand[k++]));
    }

    tc.cc->EvalAddInPlace(ret, sp.outRand);
    return ret;
}
