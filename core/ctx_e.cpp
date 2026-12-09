#include "ctx_e.h"

FHECTX initParamsE(
    uint64_t t,
    uint32_t multDepth,
    uint32_t dim,
    bool rotKey,
    const std::function<double(const BoundParams &)> &outBound,
    const char *label
) {
    ContextSpec spec;
    spec.modulus = t;
    spec.multDepth = multDepth;
    spec.primeBits = 50;
    spec.dim = dim;
    spec.rotKeys = rotKey;

    // Search (n, limbs) with primeBits-bit limbs
    bool found = false;
    for (uint32_t n = 4096; n <= 32768 && !found; n <<= 1) {
        // packing needs t = 1 mod 2n
        if ((t - 1) % (2 * n) != 0) { continue; }
        uint32_t maxLogQ = StdLatticeParm::FindMaxQ(HEStd_ternary, HEStd_128_classic, n);
        for (uint32_t k = 1; k <= 16; k++) {
            spec.ringDim = n;
            spec.numPrimes = k;
            BoundParams bp = boundParams(spec);
            if (bp.logQ > maxLogQ) { break; }
            if (outBound(bp) + bp.Brand <= std::exp2(bp.logDelta - 1)) {
                found = true;
                break;
            }
        }
    }
    if (!found) {
        throw std::runtime_error(
            std::string("initParamsE(") + label
            + "): no (n, limbs) with t = 1 mod 2n satisfies the [HMS25] bound within 128-bit security"
        );
    }

    std::shared_ptr<RANDBFVCTX> randbfvCtx = std::make_shared<RANDBFVCTX>(makeRandBFVContext(spec));

    // Re-check with the actual moduli
    const BoundParams &bp = randbfvCtx->bp;
    double lhs = std::log2(outBound(bp) + bp.Brand);
    double rhs = bp.logDelta - 1;
    if (!(lhs <= rhs)) {
        throw std::runtime_error(
            std::string("initParamsE(") + label + "): with the actual moduli, log2(bound(out)+Brand) = "
            + std::to_string(lhs) + " > log2(Delta/2) = " + std::to_string(rhs)
        );
    }
    printf("[randbfv %s] t=%llu n=%u q0=t*%llu limbs=%zu log2Q=%.2f  log2 bound(out)+Brand=%.2f <= log2(Delta/2)=%.2f  keygen_ms=%.1f\n",
           label, (unsigned long long)t, randbfvCtx->ringDim, (unsigned long long)randbfvCtx->q0Cofactor,
           randbfvCtx->moduli.size(), bp.logQ, lhs, rhs, randbfvCtx->keygenMs);

    FHECTX ret;
    ret.cc = randbfvCtx->cc;
    ret.pk = randbfvCtx->pk;
    ret.sk = randbfvCtx->sk;
    ret.ringDim = randbfvCtx->ringDim;
    ret.modulus = t;
    ret.dim = dim;
    ret.randbfvCtx = randbfvCtx;
    return ret;
}

FHECTX initParamsE(
    uint64_t t,
    uint32_t depth,
    uint32_t dim,
    bool rotKey
) {
    // OpenFHE's choice of (n, limbs) for this depth, with the parameters of initParams
    CCParams<CryptoContextBFVRNS> params;
    params.SetPlaintextModulus(t);
    params.SetMultiplicativeDepth(depth);
    params.SetKeySwitchTechnique(BV);
    params.SetDigitSize(30);
    params.SetScalingModSize(50);
    CryptoContext<DCRTPoly> probe = GenCryptoContext(params);

    ContextSpec spec;
    spec.modulus = t;
    spec.ringDim = probe->GetRingDimension();
    spec.multDepth = depth;
    spec.numPrimes = (uint32_t)probe->GetElementParams()->GetParams().size() - 1;   // limbs after q_0
    spec.primeBits = 50;
    spec.dim = dim;
    spec.rotKeys = rotKey;

    std::shared_ptr<RANDBFVCTX> randbfvCtx = std::make_shared<RANDBFVCTX>(makeRandBFVContext(spec));
    printf("[randbfv depth %u] t=%llu n=%u q0=t*%llu limbs=%zu log2Q=%.2f keygen_ms=%.1f\n",
           depth, (unsigned long long)t, randbfvCtx->ringDim, (unsigned long long)randbfvCtx->q0Cofactor,
           randbfvCtx->moduli.size(), randbfvCtx->bp.logQ, randbfvCtx->keygenMs);

    FHECTX ret;
    ret.cc = randbfvCtx->cc;
    ret.pk = randbfvCtx->pk;
    ret.sk = randbfvCtx->sk;
    ret.ringDim = randbfvCtx->ringDim;
    ret.modulus = t;
    ret.dim = dim;
    ret.randbfvCtx = randbfvCtx;
    return ret;
}
