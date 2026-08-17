#include "polyeval.h"


// Linear 
Ciphertext<DCRTPoly> PolyEvalLinear(
    FHECTX &ctx,
    const OPEPowers &powers,
    std::vector<Plaintext> &coeffs 
) {
    const std::vector<Ciphertext<DCRTPoly>> &powvals = powers.babyPowers;
    uint32_t degree = coeffs.size();

    Ciphertext<DCRTPoly> ret = ctx.cc->EvalMult(powvals[0], coeffs[1]);

    for (uint32_t i = 1; i < degree - 1; i++) {
        ctx.cc->EvalAddInPlace(
            ret, ctx.cc->EvalMult(powvals[i], coeffs[i+1])
        );
    }
    ctx.cc->EvalAddInPlace(ret, coeffs[0]);
    return ret;
}


// BSGS
Ciphertext<DCRTPoly> PolyEvalBSGS (
    FHECTX &ctx,
    const OPEPowers &powers,
    std::vector<Plaintext> &coeffs
) {
    uint32_t degree = coeffs.size();
    uint32_t chunkSize = powers.babyDegree + 1;
    uint32_t numChunks = (degree + chunkSize - 1) / chunkSize;

    Ciphertext<DCRTPoly> ret;
    Ciphertext<DCRTPoly> _tmp;

    // Outer loop
    for (uint32_t i = 0; i < numChunks; i++) {
        uint32_t offset = i * chunkSize;
        uint32_t chunkEnd = std::min(offset + chunkSize, degree);
        uint32_t numTerms = chunkEnd - offset;

        // Inner loop for Baby Step
        // Case 1: inner poly contains only the constant
        // We don't need to transverse the inner loop
        if (numTerms == 1 && i > 0) {
            ctx.cc->EvalAddInPlace(
                ret, ctx.cc->EvalMult(powers.giantPowers[i-1], coeffs[offset])
            );
            continue;
        }
        // Case 2: Otherwise, do a inner loop
        _tmp = ctx.cc->EvalMult(powers.babyPowers[0], coeffs[offset + 1]);
        for (uint32_t j = 2; j < numTerms; j++) {
            ctx.cc->EvalAddInPlace(
                _tmp, ctx.cc->EvalMult(powers.babyPowers[j-1], coeffs[offset + j])
            );
        }
        // Add the constant term
        ctx.cc->EvalAddInPlace(_tmp, coeffs[offset]);

        // Giant step
        if (i == 0) {
            ret = _tmp;
        } else {
            ctx.cc->EvalAddInPlace(
                ret, ctx.cc->EvalMult(_tmp, powers.giantPowers[i-1])
            );
        }        
    }
    return ret;
}


// Integrated Interface
Ciphertext<DCRTPoly> PolyEvalOPE (
    FHECTX &ctx,
    const OPEPowers &powers,
    std::vector<Plaintext> &coeffs
) {
    if (powers.type == 1) {
        return PolyEvalLinear(ctx, powers, coeffs);
    }
    else if (powers.type == 2) {
        return PolyEvalBSGS(ctx, powers, coeffs);
    }
    else { throw std::runtime_error("invalid OPE type"); }
}
