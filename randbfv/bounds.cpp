#include "randbfv.h"

// Error bounds and Gaussian parameters of [HMS25] Table 1, Lemmas 4, 8, 9, 10
// (Gaussian parameters in the paper's convention s, not the standard deviation)

uint64_t q0CofactorFor(uint64_t t, uint32_t ringDim) {
    uint64_t m = 2 * (uint64_t)ringDim;
    uint64_t limit = ((uint64_t)1 << 50) / t;     // t * p < 2^50
    uint64_t c = (limit - 1) / m * m + 1;         // largest value = 1 mod m below limit
    while (c > m) {
        if (c * t < ((uint64_t)1 << 50) && MillerRabinPrimalityTest(NativeInteger(c))) {
            return c;
        }
        c -= m;
    }
    throw std::runtime_error("randbfv: no prime p = 1 mod 2n with t * p < 2^50");
}

// Lemma 1 with lambda_n(Z^m) = 1: eta_eps(Z^m) <= sqrt(ln(2m(1 + 1/eps)) / pi)
double eta(const NoiseConst &nc, uint32_t dimension) {
    double lnInvEps = nc.logInvEps * std::log(2.0);
    return std::sqrt((std::log(2.0 * dimension) + lnInvEps) / M_PI);
}

// Lemma 4 with the optimum of [HMS25] Sec 5.3: S = n(1 + K^2 s_err^2), T = n, and kappa = sqrt(2) s_err as
// [HMS25] Table 1 (sigma_r = s_err sqrt(2 sqrt(n) + 2)), so the RLWE instance of Lemma 4, of parameter
// kappa / sqrt(2) = s_err, is that of the scheme's own error; Lemma 4 also needs kappa >= 2 eta(Z^{2n}).
// (tau_r and B_rand follow the optimum; B_rand equals [HMS25] Table 1.)
void _fillRand(BoundParams &bp) {
    double n = bp.ringDim;
    double K = bp.nc.K;
    double S = n * (1.0 + K * K * bp.sigmaErr * bp.sigmaErr);
    double T = n;
    double et = std::sqrt(2.0) * bp.sigmaErr;
    if (et < 2.0 * eta(bp.nc, 2 * bp.ringDim)) {
        throw std::runtime_error("randbfv: kappa = sqrt(2) sigma_err below 2 eta(Z^{2n}) (Lemma 4)");
    }
    bp.sigmaR = et * std::sqrt(1.0 + std::sqrt(T));
    bp.tauR = et * std::sqrt(S * (T + std::sqrt(T)));
    bp.Brand = K * std::sqrt(S) * (1.0 + std::sqrt(T)) * et;
}

BoundParams boundParams(const ContextSpec &spec) {
    BoundParams bp;
    bp.ringDim = spec.ringDim;
    bp.modulus = spec.modulus;
    bp.digitBits = BV_DIGIT_BITS;
    bp.sigmaErr = OPENFHE_STD_DEV * std::sqrt(2.0 * M_PI);
    bp.nc = spec.nc;
    // smallest K with 2n e^{-pi (K - 1/2)^2} <= 2^-logInvEps at this ring dimension (n = 16384 needs 5.515)
    double kTail = 0.5 + std::sqrt((spec.nc.logInvEps + std::log2(2.0 * spec.ringDim)) * std::log(2.0) / M_PI);
    bp.nc.K = std::max(spec.nc.K, kTail);
    double q0Bits = std::log2((double)spec.modulus) + std::log2((double)q0CofactorFor(spec.modulus, spec.ringDim));
    bp.logQ = q0Bits + (double)spec.numPrimes * spec.primeBits;
    bp.logDelta = bp.logQ - std::log2((double)spec.modulus);
    bp.digits = std::ceil(q0Bits / BV_DIGIT_BITS)
              + spec.numPrimes * std::ceil((double)spec.primeBits / BV_DIGIT_BITS);
    _fillRand(bp);
    return bp;
}

BoundParams boundParamsExact(
    const ContextSpec &spec,
    const std::vector<NativeInteger> &moduli,
    double sigmaStd
) {
    BoundParams bp = boundParams(spec);
    bp.sigmaErr = sigmaStd * std::sqrt(2.0 * M_PI);
    bp.logQ = 0;
    bp.digits = 0;
    for (const auto &q : moduli) {
        double bits = std::log2(q.ConvertToDouble());
        bp.logQ += bits;
        bp.digits += std::ceil(bits / BV_DIGIT_BITS);
    }
    bp.logDelta = bp.logQ - std::log2((double)spec.modulus);
    _fillRand(bp);
    return bp;
}

double boundFresh(const BoundParams &bp) {
    return bp.nc.K * bp.sigmaErr;
}

// Every limb is decomposed into base-2^digitBits digits
double boundProd(const BoundParams &bp) {
    double Bg = std::ldexp(1.0, (int)bp.digitBits);
    return bp.nc.K * Bg * bp.digits * bp.ringDim * bp.sigmaErr;
}

double boundAut(
    const BoundParams &bp,
    double B
) {
    return boundKeySwitch(bp) + B;
}

// Conditioned on the digits, each coefficient is a sum of digits * n terms d * e:
// sub-Gaussian with parameter sigma_err * 2^digitBits * sqrt(digits * n)
double boundKeySwitch(const BoundParams &bp) {
    double Bg = std::ldexp(1.0, (int)bp.digitBits);
    return bp.nc.K * bp.sigmaErr * Bg * std::sqrt(bp.digits * (double)bp.ringDim);
}

double boundPMultSum(
    const BoundParams &bp,
    double B,
    uint32_t count
) {
    return pmultSumParam(bp, B, count).Bout;
}

// Lemma 8 optimum: S = n B^2, T = n, smoothing constant t * eta(Z^n)
PMultParam pmultParam(
    const BoundParams &bp,
    double B
) {
    double n = bp.ringDim;
    double te = (double)bp.modulus * eta(bp.nc, bp.ringDim);
    PMultParam ret;
    ret.sigma = te * std::sqrt(std::sqrt(n) + 1.0);
    ret.tau = B * te * std::sqrt(n * n + n * std::sqrt(n));
    ret.Bout = bp.nc.K * B * te * (n + std::sqrt(n));
    return ret;
}

// Lemma 5 on [E_1 | ... | E_count] with ||[E_1 | ... | E_count]||_2^2 <= count n^2 B^2:
// sigma^-2 + count n^2 B^2 tau^-2 <= (t eta(Z^{count n}))^-2, sigma kept from pmultParam;
// every diagonal entry of count sigma^2 EE^T + tau^2 I is at most count n sigma^2 B^2 + tau^2 (Lemma 6)
PMultParam pmultSumParam(
    const BoundParams &bp,
    double B,
    uint32_t count
) {
    double n = bp.ringDim;
    double d = count;
    PMultParam ret = pmultParam(bp, B);
    double te = (double)bp.modulus * eta(bp.nc, count * bp.ringDim);
    double slack = 1.0 / (te * te) - 1.0 / (ret.sigma * ret.sigma);
    if (!(slack > 0)) {
        throw std::runtime_error("randbfv: no tau for the PMultE sum (sigma too small)");
    }
    ret.tau = std::sqrt(d * n * n * B * B / slack);
    ret.Bout = bp.nc.K * std::sqrt(d * n * ret.sigma * ret.sigma * B * B + ret.tau * ret.tau);
    return ret;
}

// KPZ21 Eq. (4) with B_key = 1, r_t(Q) = 0 (t | Q), plus relinearization:
// (d t / 2)(2 B1 B2 / Q + (4 + d)(B1 + B2)) + (1 + d + d^2) / 2 + B_KS
double boundMult(
    const BoundParams &bp,
    double B1,
    double B2,
    double expansion,
    double Bks
) {
    double d = expansion;
    double t = (double)bp.modulus;
    double Delta = std::exp2(bp.logDelta);
    return 0.5 * (1.0 + d + d * d) + d * B1 * B2 / Delta + 0.5 * t * d * (d + 4.0) * (B1 + B2)
         + Bks;
}

// [HMS25] Lemma 9: B_multd(B + B_rand, B' + B_rand) + B_pmult(B) + B_pmult(B'); the two PMultE act on the
// original inputs; the inputs carry server data, so Mult keeps the worst-case expansion factor n.
// Both Mult inputs are re-randomized by Rand, so the relinearization digits are independent of the
// relinearization key error and the sub-Gaussian key-switching bound applies
double boundMultE(
    const BoundParams &bp,
    double B1,
    double B2
) {
    return boundMult(bp, B1 + bp.Brand, B2 + bp.Brand, (double)bp.ringDim, boundKeySwitch(bp))
         + boundPMultSum(bp, B1, 1)
         + boundPMultSum(bp, B2, 1);
}
