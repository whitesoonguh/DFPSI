#ifndef _RANDBFV_H
#define _RANDBFV_H

// Randomized BFV of [HMS25] (Hwang-Min-Song, ePrint 2025/203, Sec 5.1) on OpenFHE BFVRNS
// (samplers ported from HIENAA.jl, see sampler.h)
//   Rand(pk)      : e2 * pk + (e0, e1), e1, e2 <- D_{Z^n, sigma_r}, e0 <- round(D_{R^n, tau_r})  (p. 14, 16)
//   PMultE(c, mu) : mu_hat * c + (e~, 0), mu_hat <- D_{mu + tZ^n, sigma}, e~ <- round(D_{R^n, tau}) (p. 16)
//   AutE(c, j)    : Aut(c + Rand(pk), j)                                                         (p. 18)
//   MultE(c, c')  : Mult(c^, c^') - PMultE(c, u') - PMultE(c', u) - (Delta u u', 0),
//                   c^ = c + Rand + (Delta u, 0), c^' = c' + Rand + (Delta u', 0), u, u' <- R_t  (p. 16)
// Needs t | Q: q_0 = t * p < 2^50 (randbfv/openfhe_patch/patch_t_divides_q.py)
// All random objects are sampled offline (simct samples them inside the operations)

#include "core/common.h"
#include "randbfv/sampler.h"

#define BV_DIGIT_BITS 17           // BV key-switching digit size
#define OPENFHE_STD_DEV 3.19       // OpenFHE default error standard deviation


// Parameters

// Statistical target 2^-80 over at most 2^18 Gaussian vectors:
// tail 2n e^{-pi (K - 1/2)^2} <= 2^-logInvEps ([HMS25] Lemma 6), smoothing eps = 2^-logInvEps.
// K = 5.5 meets it up to n = 8192 (2^-99.3); boundParams raises K for larger n
struct NoiseConst {
    double K = 5.5;             // tail constant (smallest value; see boundParams)
    double logInvEps = 99.0;    // eps = 2^-logInvEps
};

struct ContextSpec {
    uint64_t modulus = 65537;   // ptxt modulus t, t = 1 mod 2n
    uint32_t ringDim = 4096;
    uint32_t multDepth = 0;     // only for OpenFHE's internal tables
    uint32_t numPrimes = 1;     // limbs after q_0 = t * p
    uint32_t primeBits = 50;
    uint32_t dim = 0;           // rotation keys 1 .. dim-1 if rotKeys
    bool rotKeys = false;
    NoiseConst nc;
};

// Everything the [HMS25] bounds depend on
struct BoundParams {
    uint32_t ringDim;
    uint64_t modulus;           // ptxt modulus t
    double logQ;
    double logDelta;
    double digits;              // total number of BV digits
    uint32_t digitBits;
    double sigmaErr;            // error parameter s = std * sqrt(2 pi)
    NoiseConst nc;
    double sigmaR;              // Rand(pk), Lemma 4
    double tauR;
    double Brand;
};

// Prime limbs taken as primeBits bits
BoundParams boundParams(const ContextSpec &spec);

// With the actual moduli
BoundParams boundParamsExact(
    const ContextSpec &spec,
    const std::vector<NativeInteger> &moduli,
    double sigmaStd
);

struct RANDBFVCTX {
    CryptoContext<DCRTPoly> cc;
    PublicKey<DCRTPoly> pk;
    PrivateKey<DCRTPoly> sk;
    uint32_t ringDim;
    uint64_t modulus;                           // ptxt modulus t
    uint64_t q0Cofactor;                        // p in q_0 = t * p
    std::vector<NativeInteger> moduli;
    BoundParams bp;
    std::shared_ptr<TwinCDTSampler> liftSampler;    // lifting I, width sigma / t (simct dgs)
    std::shared_ptr<CDTSampler> randSampler;        // Rand's e1, e2, width sigma_r (simct gsampler)
    double keygenMs;                                // KeyGen + EvalMultKeyGen + rotation keys (ms)
};

// Largest prime p = 1 mod 2n with t * p < 2^50
uint64_t q0CofactorFor(uint64_t t, uint32_t ringDim);

RANDBFVCTX makeRandBFVContext(const ContextSpec &spec);


// Error bounds ([HMS25] Table 1)

double eta(const NoiseConst &nc, uint32_t dimension);   // eta_eps(Z^dimension), Lemma 1
double boundFresh(const BoundParams &bp);               // K * sigma_err
double boundProd(const BoundParams &bp);                // worst-case BV key switching

// BV key switching, high-probability: digits in [0, 2^digitBits), independent key errors
double boundKeySwitch(const BoundParams &bp);

// Deterministic Aut: boundKeySwitch + B
double boundAut(
    const BoundParams &bp,
    double B
);

// Sum of count PMultE outputs with input bound B and one e~ for the sum: Bout of pmultSumParam
// (count = 1: [HMS25] Lemma 8, B_pmult(B))
double boundPMultSum(
    const BoundParams &bp,
    double B,
    uint32_t count
);

struct PMultParam {
    double sigma;
    double tau;
    double Bout;
};

// Lemma 8 optimum for input bound B
PMultParam pmultParam(
    const BoundParams &bp,
    double B
);

// Sum of count PMultE gates with independent liftings (sigma of pmultParam) and one e~:
// Lemma 5 on [E_1 | ... | E_count] needs sigma^-2 + count n^2 B^2 tau^-2 <= (t eta(Z^{count n}))^-2
// (count = 1 gives pmultParam)
PMultParam pmultSumParam(
    const BoundParams &bp,
    double B,
    uint32_t count
);

// Mult, KPZ21 Eq. (4) with expansion factor delta_R = expansion
// (n: worst case of [HMS25]; 2 sqrt(n): OpenFHE's BFV parameter generation) and key-switching
// bound Bks (boundProd: worst case of [HMS25]; boundKeySwitch: digits independent of the key error)
double boundMult(
    const BoundParams &bp,
    double B1,
    double B2,
    double expansion,
    double Bks
);

// MultE ([HMS25] Lemma 9): B_multd(B1 + B_rand, B2 + B_rand) + B_pmult(B1) + B_pmult(B2)
double boundMultE(
    const BoundParams &bp,
    double B1,
    double B2
);


// Random objects

Ciphertext<DCRTPoly> sampleRand(RANDBFVCTX &ctx);

// Lifting mu_hat and PMultE error e~ (EVALUATION format over Q)
struct LiftedPlain {
    DCRTPoly muHat;
    DCRTPoly eTilde;
};

LiftedPlain liftPlain(
    RANDBFVCTX &ctx,
    const Plaintext &mu,
    const PMultParam &prm
);

// Packed message coefficients of mu in [0, t) (an INTT over Q; query-independent)
std::vector<uint32_t> packedCoeffs(
    RANDBFVCTX &ctx,
    const Plaintext &mu
);

// Lifting mu_hat of packed coefficients mu in [0, t)
DCRTPoly liftCoeffs(
    RANDBFVCTX &ctx,
    const std::vector<uint32_t> &mu
);

// The two parts of liftPlain: the lifting mu_hat alone, and an e~ of width tau
DCRTPoly liftMuHat(
    RANDBFVCTX &ctx,
    const Plaintext &mu
);

DCRTPoly sampleETilde(
    RANDBFVCTX &ctx,
    double tau
);

// Offline material for one MultE(c, c') with input bounds (B, B')
struct MultEPrep {
    DCRTPoly u;                     // u, u' uniform over R_t (coefficients in [0, t))
    DCRTPoly uPrime;
    DCRTPoly uuPrime;               // u u' (over the integers; only u u' mod t matters after Delta)
    Ciphertext<DCRTPoly> r;         // c^ = c + r + (Delta u, 0)
    Ciphertext<DCRTPoly> rPrime;    // c^' = c' + r' + (Delta u', 0)
    LiftedPlain pmultUPrime;        // lifting of u' and e~ of PMultE(c, u')  (input bound B)
    LiftedPlain pmultU;             // lifting of u and e~ of PMultE(c', u)  (input bound B')
};

MultEPrep prepareMultE(
    RANDBFVCTX &ctx,
    double B,
    double Bprime
);


// Online ops

Ciphertext<DCRTPoly> pmultE(
    RANDBFVCTX &ctx,
    const Ciphertext<DCRTPoly> &c,
    const LiftedPlain &lp
);

// EvalRotate(c + rand)
Ciphertext<DCRTPoly> autE(
    RANDBFVCTX &ctx,
    const Ciphertext<DCRTPoly> &c,
    int32_t rotIndex,
    const Ciphertext<DCRTPoly> &rand
);

Ciphertext<DCRTPoly> multE(
    RANDBFVCTX &ctx,
    const Ciphertext<DCRTPoly> &x,
    const Ciphertext<DCRTPoly> &y,
    const MultEPrep &prep
);


// Diagnostics

// log2 max |e| for c0 + c1 s = Delta m + e (uses sk; test only)
double log2Error(
    RANDBFVCTX &ctx,
    const Ciphertext<DCRTPoly> &c
);

#endif
