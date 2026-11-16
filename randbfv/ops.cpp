#include "randbfv.h"


std::shared_ptr<DCRTPoly::Params> _qParams(RANDBFVCTX &ctx) {
    return ctx.cc->GetCryptoParameters()->GetElementParams();
}

// [Q/t]_{q_i} (randbfv OpenFHE patch; non-empty since t | Q)
const std::vector<NativeInteger> &_deltaModq(RANDBFVCTX &ctx) {
    return std::dynamic_pointer_cast<CryptoParametersRNS>(ctx.cc->GetCryptoParameters())->GetQDivtModq();
}


// Random objects

// simct rlwe_sample_to!: b = e2 * pk.b + e0, a = e2 * pk.a + e1
Ciphertext<DCRTPoly> sampleRand(RANDBFVCTX &ctx) {
    std::shared_ptr<DCRTPoly::Params> params = _qParams(ctx);
    uint32_t n = ctx.ringDim;
    std::vector<int64_t> e1(n), e2(n);
    std::vector<__int128> e0(n);
    for (uint32_t j = 0; j < n; j++) { e2[j] = ctx.randSampler->sample(); }
    for (uint32_t j = 0; j < n; j++) { e1[j] = ctx.randSampler->sample(); }
    for (uint32_t j = 0; j < n; j++) { e0[j] = sampleRG(ctx.bp.tauR); }
    DCRTPoly E2 = toDCRT(params, e2);
    const std::vector<DCRTPoly> &pk = ctx.pk->GetPublicElements();

    DCRTPoly c0 = E2 * pk[0] + toDCRT(params, e0);
    DCRTPoly c1 = E2 * pk[1] + toDCRT(params, e1);

    // Metadata of a fresh BFV packed encryption, as CryptoContextImpl::Encrypt sets it
    // (level 0, noise scale degree 1, scaling factor 1)
    Ciphertext<DCRTPoly> ret = std::make_shared<CiphertextImpl<DCRTPoly>>(ctx.pk);
    ret->SetElements({std::move(c0), std::move(c1)});
    ret->SetNoiseScaleDeg(1);
    ret->SetLevel(0);
    ret->SetScalingFactor(1.0);
    ret->SetScalingFactorInt(NativeInteger(1));
    ret->SetEncodingType(PACKED_ENCODING);
    return ret;
}

// [HMS25] PMultE: mu_hat <- D_{mu + tZ^n, sigma} (centre 0): mu_hat_i = mu_i + t * I, I <- D_{Z, -mu_i / t, sigma / t}
DCRTPoly liftCoeffs(
    RANDBFVCTX &ctx,
    const std::vector<uint32_t> &mu
) {
    std::vector<int64_t> muHat(mu.size());
    for (size_t i = 0; i < mu.size(); i++) {
        int64_t I = ctx.liftSampler->sample(-(double)mu[i] / (double)ctx.modulus);
        muHat[i] = (int64_t)mu[i] + I * (int64_t)ctx.modulus;
    }
    return toDCRT(_qParams(ctx), muHat);
}

// simct mul_to! with tau
DCRTPoly sampleETilde(
    RANDBFVCTX &ctx,
    double tau
) {
    if (tau / std::sqrt(2.0 * M_PI) <= std::ldexp(1.0, 120)) {
        std::vector<__int128> e(ctx.ringDim);
        for (auto &v : e) { v = sampleRG(tau); }
        return toDCRT(_qParams(ctx), e);
    }
    // above the Int128 range of sampleRG: residues mod each limb
    DCRTPoly ret(_qParams(ctx), Format::COEFFICIENT, true);
    std::vector<NativePoly> &towers = ret.GetAllElements();
    std::vector<uint64_t> q(towers.size()), r;
    for (size_t i = 0; i < towers.size(); i++) {
        q[i] = towers[i].GetModulus().ConvertToInt<uint64_t>();
    }
    for (uint32_t j = 0; j < ctx.ringDim; j++) {
        sampleRGMod(tau, q, r);
        for (size_t i = 0; i < towers.size(); i++) {
            towers[i][j] = NativeInteger(r[i]);
        }
    }
    ret.SetFormat(Format::EVALUATION);
    return ret;
}

std::vector<uint32_t> packedCoeffs(
    RANDBFVCTX &ctx,
    const Plaintext &mu
) {
    DCRTPoly m = mu->GetElement<DCRTPoly>();
    m.SetFormat(Format::COEFFICIENT);
    const NativePoly &m0 = m.GetElementAtIndex(0);
    std::vector<uint32_t> ret(ctx.ringDim);
    for (uint32_t j = 0; j < ctx.ringDim; j++) {
        uint64_t c = m0[j].ConvertToInt<uint64_t>();
        if (c >= ctx.modulus) {
            throw std::runtime_error("randbfv: plaintext coefficient not in [0, t)");
        }
        ret[j] = (uint32_t)c;
    }
    return ret;
}

DCRTPoly liftMuHat(
    RANDBFVCTX &ctx,
    const Plaintext &mu
) {
    return liftCoeffs(ctx, packedCoeffs(ctx, mu));
}

LiftedPlain liftPlain(
    RANDBFVCTX &ctx,
    const Plaintext &mu,
    const PMultParam &prm
) {
    if (std::fabs(prm.sigma / (double)ctx.modulus - ctx.liftSampler->sigma) > 1e-9 * ctx.liftSampler->sigma) {
        throw std::runtime_error("randbfv: PMultE sigma / t differs from the context's lifting sampler");
    }
    return LiftedPlain {liftMuHat(ctx, mu), sampleETilde(ctx, prm.tau)};
}

// [HMS25] MultE (p. 16), random part: u, u' <- R_t, r, r' <- Rand(pk), and the liftings and e~ of
// PMultE(c, u') (input bound B) and PMultE(c', u) (input bound B')
MultEPrep prepareMultE(
    RANDBFVCTX &ctx,
    double B,
    double Bprime
) {
    std::uniform_int_distribution<uint64_t> U(0, ctx.modulus - 1);
    PRNG &g = PseudoRandomNumberGenerator::GetPRNG();
    std::vector<uint32_t> u(ctx.ringDim), uPrime(ctx.ringDim);
    for (auto &v : u) { v = (uint32_t)U(g); }
    for (auto &v : uPrime) { v = (uint32_t)U(g); }
    std::vector<int64_t> u64(u.begin(), u.end()), uPrime64(uPrime.begin(), uPrime.end());

    MultEPrep ret;
    ret.u = toDCRT(_qParams(ctx), u64);
    ret.uPrime = toDCRT(_qParams(ctx), uPrime64);
    ret.uuPrime = ret.u * ret.uPrime;
    ret.r = sampleRand(ctx);
    ret.rPrime = sampleRand(ctx);
    ret.pmultUPrime = LiftedPlain {liftCoeffs(ctx, uPrime), sampleETilde(ctx, pmultParam(ctx.bp, B).tau)};
    ret.pmultU = LiftedPlain {liftCoeffs(ctx, u), sampleETilde(ctx, pmultParam(ctx.bp, Bprime).tau)};
    return ret;
}


// Online ops

Ciphertext<DCRTPoly> pmultE(
    RANDBFVCTX &ctx,
    const Ciphertext<DCRTPoly> &c,
    const LiftedPlain &lp
) {
    (void)ctx;
    const std::vector<DCRTPoly> &cv = c->GetElements();
    if (cv.size() != 2) {
        throw std::runtime_error("randbfv: pmultE expects a 2-element ciphertext");
    }
    Ciphertext<DCRTPoly> ret = c->CloneEmpty();
    ret->SetElements({cv[0] * lp.muHat + lp.eTilde, cv[1] * lp.muHat});
    return ret;
}

Ciphertext<DCRTPoly> autE(
    RANDBFVCTX &ctx,
    const Ciphertext<DCRTPoly> &c,
    int32_t rotIndex,
    const Ciphertext<DCRTPoly> &rand
) {
    Ciphertext<DCRTPoly> _tmp = ctx.cc->EvalAdd(c, rand);
    return ctx.cc->EvalRotate(_tmp, rotIndex);
}

// [HMS25] MultE (p. 16), online part:
// c^ = c + r + (Delta u, 0), c^' = c' + r' + (Delta u', 0),
// output Mult(rlk, c^, c^') - PMultE(c, u') - PMultE(c', u) - (Delta u u', 0)
Ciphertext<DCRTPoly> multE(
    RANDBFVCTX &ctx,
    const Ciphertext<DCRTPoly> &c,
    const Ciphertext<DCRTPoly> &cPrime,
    const MultEPrep &prep
) {
    const std::vector<NativeInteger> &delta = _deltaModq(ctx);

    Ciphertext<DCRTPoly> cHat = ctx.cc->EvalAdd(c, prep.r);
    cHat->GetElements()[0] += prep.u.Times(delta);
    Ciphertext<DCRTPoly> cHatPrime = ctx.cc->EvalAdd(cPrime, prep.rPrime);
    cHatPrime->GetElements()[0] += prep.uPrime.Times(delta);

    Ciphertext<DCRTPoly> ret = ctx.cc->EvalMult(cHat, cHatPrime);
    ctx.cc->EvalSubInPlace(ret, pmultE(ctx, c, prep.pmultUPrime));
    ctx.cc->EvalSubInPlace(ret, pmultE(ctx, cPrime, prep.pmultU));
    ret->GetElements()[0] -= prep.uuPrime.Times(delta);
    return ret;
}


// Diagnostics

double log2Error(
    RANDBFVCTX &ctx,
    const Ciphertext<DCRTPoly> &c
) {
    const std::vector<DCRTPoly> &cv = c->GetElements();
    DCRTPoly s = ctx.sk->GetPrivateElement();
    DCRTPoly x = cv[0];
    DCRTPoly sp = s;
    for (size_t j = 1; j < cv.size(); j++) {
        x += cv[j] * sp;
        if (j + 1 < cv.size()) { sp *= s; }
    }
    x.SetFormat(Format::COEFFICIENT);
    auto X = x.CRTInterpolate();
    BigInteger Q = X.GetModulus();
    BigInteger Delta = Q.DividedBy(BigInteger(ctx.modulus));
    BigInteger half = Delta.RShift(1);
    double ret = -INFINITY;
    for (uint32_t i = 0; i < ctx.ringDim; i++) {
        BigInteger e = X[i].Mod(Delta);     // Err_sk(c) = [c0 + c1 s]_Delta
        if (e > half) { e = Delta - e; }
        if (e != BigInteger(0)) { ret = std::max(ret, std::log2(e.ConvertToDouble())); }
    }
    return ret;
}
