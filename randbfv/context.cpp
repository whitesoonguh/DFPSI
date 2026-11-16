#include "randbfv.h"

// Moduli: q_0 = t * p (q_0 < 2^50), then numPrimes NTT-friendly primes of primeBits bits
// Root for q_0: CRT of primitive 2n-th roots mod t and mod p
void _buildModuli(
    const ContextSpec &spec,
    std::vector<NativeInteger> &moduli,
    std::vector<NativeInteger> &roots,
    uint64_t &q0Cofactor
) {
    uint64_t t = spec.modulus;
    uint32_t m = 2 * spec.ringDim;
    if ((t - 1) % m != 0) {
        throw std::runtime_error("randbfv: t must be 1 mod 2n");
    }
    if (t > UINT32_MAX) {
        throw std::runtime_error("randbfv: t must be below 2^32 (packed coefficients are uint32)");
    }

    q0Cofactor = q0CofactorFor(t, spec.ringDim);
    uint64_t p = q0Cofactor;
    uint64_t q0 = t * p;
    uint64_t wt = RootOfUnity<NativeInteger>(m, NativeInteger(t)).ConvertToInt<uint64_t>();
    uint64_t wp = RootOfUnity<NativeInteger>(m, NativeInteger(p)).ConvertToInt<uint64_t>();
    // w = wt + t * ((wp - wt) * t^{-1} mod p)
    uint64_t tInvP = NativeInteger(t % p).ModInverse(NativeInteger(p)).ConvertToInt<uint64_t>();
    unsigned __int128 diff = ((unsigned __int128)wp + p - (wt % p)) % p;
    uint64_t k = (uint64_t)(diff * tInvP % p);
    NativeInteger w0((uint64_t)((unsigned __int128)wt + (unsigned __int128)t * k));
    if (w0.ModExp(NativeInteger(spec.ringDim), NativeInteger(q0)) != NativeInteger(q0 - 1)) {
        throw std::runtime_error("randbfv: root of unity for q_0 = t * p is not a primitive 2n-th root");
    }

    moduli = {NativeInteger(q0)};
    roots = {w0};
    NativeInteger q = LastPrime<NativeInteger>(spec.primeBits, m);
    for (uint32_t i = 0; i < spec.numPrimes; i++) {
        while (q == NativeInteger(t) || q == NativeInteger(p)) {
            q = PreviousPrime<NativeInteger>(q, m);
        }
        moduli.push_back(q);
        roots.push_back(RootOfUnity<NativeInteger>(m, q));
        q = PreviousPrime<NativeInteger>(q, m);
    }
}

RANDBFVCTX makeRandBFVContext(const ContextSpec &spec) {
    CCParams<CryptoContextBFVRNS> params;
    params.SetPlaintextModulus(spec.modulus);
    params.SetMultiplicativeDepth(spec.multDepth);
    params.SetKeySwitchTechnique(BV);
    params.SetDigitSize(BV_DIGIT_BITS);
    params.SetScalingModSize(50);
    params.SetRingDim(spec.ringDim);
    params.SetSecurityLevel(HEStd_NotSet);           // checked below for the replaced Q
    params.SetMultiplicationTechnique(HPSPOVERQ);    // no level dropping (custom moduli)

    std::vector<NativeInteger> moduli, roots;
    uint64_t q0Cofactor = 0;
    _buildModuli(spec, moduli, roots, q0Cofactor);

    // OpenFHE's PrecomputeCRTTables corrupts the heap when re-run with more towers than the
    // context was generated with, so generate it with at least as many towers as the new Q
    CryptoContext<DCRTPoly> cc;
    for (uint32_t depth = spec.multDepth;; depth++) {
        params.SetMultiplicativeDepth(depth);
        cc = GenCryptoContext(params);
        if (cc->GetElementParams()->GetParams().size() >= moduli.size()) { break; }
    }
    cc->Enable(PKE);
    cc->Enable(KEYSWITCH);
    cc->Enable(LEVELEDSHE);
    cc->Enable(ADVANCEDSHE);

    // Replace Q by the moduli above and redo the RNS precomputation
    auto cp = std::dynamic_pointer_cast<CryptoParametersBFVRNS>(cc->GetCryptoParameters());
    uint32_t m = 2 * spec.ringDim;
    auto elementParams = std::make_shared<ILDCRTParams<BigInteger>>(m, moduli, roots);
    cp->SetElementParams(elementParams);
    ChineseRemainderTransformFTT<NativeVector>().PreCompute(roots, m, moduli);
    cp->PrecomputeCRTTables(
        cp->GetKeySwitchTechnique(), cp->GetScalingTechnique(), cp->GetEncryptionTechnique(),
        cp->GetMultiplicationTechnique(), cp->GetNumPartQ(), cp->GetAuxBits(), cp->GetExtraBits()
    );
    if (cp->GetQDivtModq().empty()) {
        throw std::runtime_error("randbfv: t does not divide Q (OpenFHE patch missing?)");
    }

    double logQ = std::log2(elementParams->GetModulus().ConvertToDouble());
    uint32_t maxLogQ = StdLatticeParm::FindMaxQ(HEStd_ternary, HEStd_128_classic, spec.ringDim);
    if (logQ > (double)maxLogQ) {
        throw std::runtime_error(
            "randbfv: log2 Q = " + std::to_string(logQ) + " exceeds the 128-bit bound "
            + std::to_string(maxLogQ) + " for n = " + std::to_string(spec.ringDim)
        );
    }

    auto k0 = std::chrono::steady_clock::now();
    KeyPair<DCRTPoly> keys = cc->KeyGen();
    cc->EvalMultKeyGen(keys.secretKey);
    if (spec.rotKeys) {
        std::vector<int> rot;
        for (uint32_t i = 1; i < spec.dim; i++) {
            rot.push_back((int)i);
        }
        if (!rot.empty()) { cc->EvalRotateKeyGen(keys.secretKey, rot); }
    }
    double keygenMs = std::chrono::duration<double, std::milli>(std::chrono::steady_clock::now() - k0).count();

    RANDBFVCTX ret;
    ret.cc = cc;
    ret.pk = keys.publicKey;
    ret.sk = keys.secretKey;
    ret.ringDim = spec.ringDim;
    ret.modulus = spec.modulus;
    ret.q0Cofactor = q0Cofactor;
    ret.moduli = moduli;
    ret.bp = boundParamsExact(spec, moduli, cp->GetDistributionParameter());
    // sigma of the lifting does not depend on B
    ret.liftSampler = std::make_shared<TwinCDTSampler>(pmultParam(ret.bp, 1.0).sigma / (double)ret.modulus);
    ret.randSampler = std::make_shared<CDTSampler>(0.0, ret.bp.sigmaR);
    ret.keygenMs = keygenMs;
    return ret;
}
