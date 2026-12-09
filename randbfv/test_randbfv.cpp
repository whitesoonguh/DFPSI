// Unit test for randbfv: correctness of every operation on t | Q parameters, measured
// errors against the [HMS25] bounds, and that the PMultE error does not depend on the plaintext
#include "randbfv.h"

#include <functional>


std::vector<int64_t> _randomSlots(
    uint32_t n,
    uint64_t t,
    std::mt19937_64 &rng
) {
    int64_t half = (int64_t)(t - 1) / 2;
    std::uniform_int_distribution<int64_t> U(-half, half);
    std::vector<int64_t> ret(n);
    for (auto &x : ret) { x = U(rng); }
    return ret;
}

int64_t _center(__int128 v, int64_t t) {
    int64_t r = (int64_t)(v % t);
    if (r < 0) { r += t; }
    return r > (t - 1) / 2 ? r - t : r;
}

size_t _mismatches(
    RANDBFVCTX &ctx,
    const Ciphertext<DCRTPoly> &c,
    const std::vector<int64_t> &want
) {
    Plaintext p;
    ctx.cc->Decrypt(ctx.sk, c, &p);
    p->SetLength(ctx.ringDim);
    const std::vector<int64_t> &got = p->GetPackedValue();
    size_t bad = 0;
    for (uint32_t i = 0; i < ctx.ringDim; i++) {
        if (_center(got[i], (int64_t)ctx.modulus) != _center(want[i], (int64_t)ctx.modulus)) { bad++; }
    }
    return bad;
}

// log2 std of the coefficients of Err_sk(c)
double _errStd(
    RANDBFVCTX &ctx,
    const Ciphertext<DCRTPoly> &c
) {
    const std::vector<DCRTPoly> &cv = c->GetElements();
    DCRTPoly x = cv[0] + cv[1] * ctx.sk->GetPrivateElement();
    x.SetFormat(Format::COEFFICIENT);
    auto X = x.CRTInterpolate();
    BigInteger Delta = X.GetModulus().DividedBy(BigInteger(ctx.modulus));
    BigInteger half = Delta.RShift(1);
    long double s2 = 0;
    for (uint32_t i = 0; i < ctx.ringDim; i++) {
        BigInteger e = X[i].Mod(Delta);
        long double v = e > half ? -(long double)(Delta - e).ConvertToDouble() : (long double)e.ConvertToDouble();
        s2 += v * v;
    }
    return 0.5 * std::log2((double)(s2 / ctx.ringDim));
}

int main() {
    std::mt19937_64 rng(7);
    ContextSpec spec;
    spec.modulus = 65537;
    spec.ringDim = 4096;
    spec.numPrimes = 1;
    spec.primeBits = 50;
    spec.multDepth = 1;
    spec.dim = 8;
    spec.rotKeys = true;
    RANDBFVCTX ctx = makeRandBFVContext(spec);

    printf("== context: t=%llu n=%u q0=t*%llu, limbs:", (unsigned long long)ctx.modulus, ctx.ringDim, (unsigned long long)ctx.q0Cofactor);
    for (auto &q : ctx.moduli) {
        printf(" %llu(%.1fb)", (unsigned long long)q.ConvertToInt<uint64_t>(), std::log2(q.ConvertToDouble()));
    }
    printf("\n   log2 Q = %.2f, log2 Delta = %.2f, log2(Delta/2) = %.2f\n", ctx.bp.logQ, ctx.bp.logDelta, ctx.bp.logDelta - 1);
    printf("   Rand: sigma_r = %.2f, tau_r = %.2f, log2 B_rand = %.2f\n", ctx.bp.sigmaR, ctx.bp.tauR, std::log2(ctx.bp.Brand));
    printf("   eta(Z^n) = %.3f, log2 B_fresh = %.2f, log2 B_prod(BV) = %.2f\n", eta(ctx.bp.nc, ctx.ringDim),
           std::log2(boundFresh(ctx.bp)), std::log2(boundProd(ctx.bp)));

    int64_t t = (int64_t)ctx.modulus;
    std::vector<int64_t> x = _randomSlots(ctx.ringDim, ctx.modulus, rng);
    std::vector<int64_t> y = _randomSlots(ctx.ringDim, ctx.modulus, rng);
    std::vector<int64_t> z = _randomSlots(ctx.ringDim, ctx.modulus, rng);
    Plaintext px = ctx.cc->MakePackedPlaintext(x);
    Plaintext py = ctx.cc->MakePackedPlaintext(y);
    Plaintext pz = ctx.cc->MakePackedPlaintext(z);
    Ciphertext<DCRTPoly> cx = ctx.cc->Encrypt(ctx.sk, px);
    Ciphertext<DCRTPoly> cz = ctx.cc->Encrypt(ctx.pk, pz);

    std::vector<int64_t> want(ctx.ringDim);
    int fails = 0;
    auto report = [&](const char *name, const Ciphertext<DCRTPoly> &c, const std::vector<int64_t> &w, double bound) {
        size_t bad = _mismatches(ctx, c, w);
        double e = log2Error(ctx, c);
        printf("  %-26s mismatches %4zu/%u   log2 max|Err| = %6.2f   log2 bound = %6.2f\n", name, bad, ctx.ringDim, e,
               bound > 0 ? std::log2(bound) : NAN);
        if (bad || (bound > 0 && e > std::log2(bound))) { fails++; }   // wrong slots or error above its bound
    };

    printf("== deterministic BFV on t | Q (patched OpenFHE)\n");
    report("Enc_sk(x)", cx, x, boundFresh(ctx.bp));
    report("Enc_pk(z)", cz, z, 0);
    for (uint32_t i = 0; i < ctx.ringDim; i++) { want[i] = x[i] + y[i]; }
    report("EvalAdd(ct, pt)", ctx.cc->EvalAdd(cx, py), want, boundFresh(ctx.bp));
    for (uint32_t i = 0; i < ctx.ringDim; i++) { want[i] = _center((__int128)x[i] * y[i], t); }
    report("EvalMult(ct, pt)", ctx.cc->EvalMult(cx, py), want, 0);
    for (uint32_t i = 0; i < ctx.ringDim; i++) { want[i] = _center((__int128)x[i] * z[i], t); }
    report("EvalMult(ct, ct)", ctx.cc->EvalMult(cx, cz), want,
           boundMult(ctx.bp, boundFresh(ctx.bp), boundFresh(ctx.bp), (double)ctx.ringDim, boundKeySwitch(ctx.bp)));
    {
        // rotation by 1 within each half (BFV packing: two rows of n/2 slots)
        Ciphertext<DCRTPoly> r = ctx.cc->EvalRotate(cx, 1);
        uint32_t h = ctx.ringDim / 2;
        for (uint32_t i = 0; i < ctx.ringDim; i++) { want[i] = x[(i / h) * h + (i % h + 1) % h]; }
        report("EvalRotate(ct, 1)", r, want, boundAut(ctx.bp, boundFresh(ctx.bp)));
    }

    printf("== randomized operations\n");
    Ciphertext<DCRTPoly> rnd = sampleRand(ctx);
    report("Rand(pk) alone (msg 0)", rnd, std::vector<int64_t>(ctx.ringDim, 0), ctx.bp.Brand);
    report("Enc(x) + Rand", ctx.cc->EvalAdd(cx, rnd), x, boundFresh(ctx.bp) + ctx.bp.Brand);
    double B = boundFresh(ctx.bp);
    PMultParam pp = pmultParam(ctx.bp, B);
    printf("  PMultE params for B = 2^%.2f: sigma = 2^%.2f, tau = 2^%.2f, log2 B_pmult = %.2f\n", std::log2(B),
           std::log2(pp.sigma), std::log2(pp.tau), std::log2(pp.Bout));
    {
        LiftedPlain ly = liftPlain(ctx, py, pp);
        for (uint32_t i = 0; i < ctx.ringDim; i++) { want[i] = _center((__int128)x[i] * y[i], t); }
        report("PMultE(Enc(x), y)", pmultE(ctx, cx, ly), want, pp.Bout);
    }
    {
        Ciphertext<DCRTPoly> r = autE(ctx, cx, 1, sampleRand(ctx));
        uint32_t h = ctx.ringDim / 2;
        for (uint32_t i = 0; i < ctx.ringDim; i++) { want[i] = x[(i / h) * h + (i % h + 1) % h]; }
        report("AutE(Enc(x), 1)", r, want, boundAut(ctx.bp, B + ctx.bp.Brand));
    }
    {
        MultEPrep prep = prepareMultE(ctx, B, B);
        for (uint32_t i = 0; i < ctx.ringDim; i++) { want[i] = _center((__int128)x[i] * z[i], t); }
        // both inputs Enc_sk (error bound B, as prepareMultE assumes)
        report("MultE(Enc(x), Enc(z))", multE(ctx, cx, ctx.cc->Encrypt(ctx.sk, pz), prep), want, boundMultE(ctx.bp, B, B));
    }

    printf("== PMultE error spread does not depend on the plaintext (same input ciphertext)\n");
    {
        std::vector<int64_t> zeroSlots(ctx.ringDim, 0), oneSlots(ctx.ringDim, 1);
        Plaintext p0 = ctx.cc->MakePackedPlaintext(zeroSlots);
        Plaintext p1 = ctx.cc->MakePackedPlaintext(oneSlots);
        for (auto [name, pt] : {std::pair<const char *, Plaintext>{"mu = 0", p0}, {"mu = 1", p1}, {"mu = y", py}}) {
            double sd = 0;
            int reps = 4;
            for (int r = 0; r < reps; r++) { sd += _errStd(ctx, pmultE(ctx, cx, liftPlain(ctx, pt, pp))); }
            printf("  %-8s log2 std(Err) over %d samples = %.3f   (deterministic EvalMult: %.3f)\n", name, reps,
                   sd / reps, _errStd(ctx, ctx.cc->EvalMult(cx, pt)));
        }
    }
    printf("== rounded Gaussian e~ (sampleRG): std and low bits, 2^16 samples each\n");
    for (double logTau : {std::log2(pp.tau), 70.0, 103.0}) {
        double tau = std::exp2(logTau);
        double s = tau / std::sqrt(2.0 * M_PI);
        uint32_t reps = 1 << 16;
        long double s2 = 0;
        size_t odd = 0, low16zero = 0;
        for (uint32_t r = 0; r < reps; r++) {
            __int128 v = sampleRG(tau);
            s2 += (long double)v * (long double)v;
            odd += (size_t)(v & 1);
            low16zero += (v % 65536 == 0);
        }
        double ratio = (double)(std::sqrt(s2 / reps) / (long double)s);
        double fOdd = (double)odd / reps, fZero = (double)low16zero / reps;
        bool ok = std::fabs(ratio - 1.0) < 0.02 && fOdd > 0.49 && fOdd < 0.51 && fZero < 0.001;
        printf("  tau = 2^%6.2f   std / (tau / sqrt(2 pi)) = %.4f   odd = %.4f   = 0 mod 2^16: %.5f   %s\n",
               logTau, ratio, fOdd, fZero, ok ? "ok" : "FAIL");
        if (!ok) { fails++; }
    }
    printf("== rounded Gaussian e~ above 2^120 (sampleRGMod, residues mod 6 limbs, CRT): std and low bits, 2^12 samples each\n");
    {
        std::vector<uint64_t> qs;
        NativeInteger q = LastPrime<NativeInteger>(50, 8192);
        for (int i = 0; i < 6; i++) {
            qs.push_back(q.ConvertToInt<uint64_t>());
            q = PreviousPrime<NativeInteger>(q, 8192);
        }
        BigInteger M(1);
        for (uint64_t qi : qs) { M = M * BigInteger(qi); }
        std::vector<BigInteger> crt;
        for (uint64_t qi : qs) {
            BigInteger Mi = M / BigInteger(qi);
            crt.push_back(Mi * Mi.Mod(BigInteger(qi)).ModInverse(BigInteger(qi)));
        }
        BigInteger half = M >> 1;
        for (double logTau : {125.0, 160.0, 220.0}) {
            double tau = std::exp2(logTau);
            double s = tau / std::sqrt(2.0 * M_PI);
            uint32_t reps = 1 << 12;
            long double s2 = 0;
            size_t odd = 0, low16zero = 0;
            std::vector<uint64_t> res;
            for (uint32_t r = 0; r < reps; r++) {
                sampleRGMod(tau, qs, res);
                BigInteger x(0);
                for (size_t i = 0; i < qs.size(); i++) { x = x + crt[i] * BigInteger(res[i]); }
                x = x.Mod(M);
                BigInteger a = (x > half) ? M - x : x;      // |centred value|
                long double v = (long double)a.ConvertToDouble();
                s2 += v * v;
                odd += (a.Mod(BigInteger(2)) == BigInteger(1));
                low16zero += (a.Mod(BigInteger(65536)) == BigInteger(0));
            }
            double ratio = (double)(std::sqrt(s2 / reps) / (long double)s);
            double fOdd = (double)odd / reps, fZero = (double)low16zero / reps;
            bool ok = std::fabs(ratio - 1.0) < 0.05 && fOdd > 0.47 && fOdd < 0.53 && fZero < 0.002;
            printf("  tau = 2^%6.2f   std / (tau / sqrt(2 pi)) = %.4f   odd = %.4f   = 0 mod 2^16: %.5f   %s\n",
                   logTau, ratio, fOdd, fZero, ok ? "ok" : "FAIL");
            if (!ok) { fails++; }
        }
    }
    printf("== lifting mu_hat <- D_{mu + tZ^n, sigma} ([HMS25] PMultE): mu_hat = mu mod t, mean 0, std sigma / sqrt(2 pi), 2^8 polynomials\n");
    {
        uint64_t t = ctx.modulus;
        std::uniform_int_distribution<uint64_t> U(0, t - 1);
        std::vector<uint32_t> mu(ctx.ringDim);
        for (auto &v : mu) { v = (uint32_t)U(PseudoRandomNumberGenerator::GetPRNG()); }
        const int reps = 1 << 8;
        long double s1 = 0, s2 = 0;
        size_t wrongCoset = 0;
        for (int r = 0; r < reps; r++) {
            DCRTPoly m = liftCoeffs(ctx, mu);
            m.SetFormat(Format::COEFFICIENT);
            const NativePoly &m0 = m.GetElementAtIndex(0);
            int64_t q0 = (int64_t)m0.GetModulus().ConvertToInt<uint64_t>();
            for (uint32_t j = 0; j < ctx.ringDim; j++) {
                int64_t v = (int64_t)m0[j].ConvertToInt<uint64_t>();
                if (v > q0 / 2) { v -= q0; }                 // centred representative (|mu_hat| << q_0)
                wrongCoset += (((v % (int64_t)t) + (int64_t)t) % (int64_t)t != (int64_t)mu[j]);
                s1 += v; s2 += (long double)v * v;
            }
        }
        double N = (double)reps * ctx.ringDim;
        double sigma = ctx.liftSampler->sigma * (double)t;
        double mean = (double)(s1 / N), sd = (double)std::sqrt(s2 / N - (s1 / N) * (s1 / N));
        double want = sigma / std::sqrt(2.0 * M_PI);
        bool ok = wrongCoset == 0 && std::fabs(mean) < 5.0 * want / std::sqrt(N) && std::fabs(sd / want - 1.0) < 0.01;
        printf("  mu_hat != mu mod t: %zu   mean %+.1f (|mean| / t = %.4f)   std / (sigma / sqrt(2 pi)) = %.4f   %s\n",
               wrongCoset, mean, std::fabs(mean) / (double)t, sd / want, ok ? "ok" : "FAIL");
        if (!ok) { fails++; }
    }
    printf("== lifting and Rand samplers (ChaCha20 words): mean and std, 2^20 samples each\n");
    {
        auto check = [&](const char *name, std::function<int64_t()> draw, double mean, double s) {
            const int reps = 1 << 20;
            long double s1 = 0, s2 = 0;
            for (int r = 0; r < reps; r++) { long double v = (long double)draw(); s1 += v; s2 += v * v; }
            double m = (double)(s1 / reps), sd = (double)std::sqrt(s2 / reps - (s1 / reps) * (s1 / reps));
            double want = s / std::sqrt(2.0 * M_PI);
            bool ok = std::fabs(m - mean) < 5.0 * want / std::sqrt((double)reps) && std::fabs(sd / want - 1.0) < 0.005;
            printf("  %-28s mean %+.4f (want %+.4f)   std / (s / sqrt(2 pi)) = %.4f   %s\n", name, m, mean, sd / want, ok ? "ok" : "FAIL");
            if (!ok) { fails++; }
        };
        check("lifting I at centre 0.5", [&] { return ctx.liftSampler->sample(0.5); }, 0.5, ctx.liftSampler->sigma);
        check("lifting I at centre 0.3", [&] { return ctx.liftSampler->sample(0.3); }, 0.3, ctx.liftSampler->sigma);
        check("Rand e1/e2 (CDTSampler)", [&] { return ctx.randSampler->sample(); }, 0.0, ctx.bp.sigmaR);
    }
    printf("== lifting sampler: guide-table search vs full search (same random words)\n");
    {
        const TwinCDTSampler &tw = *ctx.liftSampler;
        // full search of the original sampler (searchsortedlast over the whole table)
        auto fullSearch = [&](double centre, uint64_t u) {
            double cfloor = std::floor(centre);
            int64_t c0 = (int64_t)std::floor(CDT_BASE * (centre - cfloor));
            int64_t c1 = (int64_t)std::ceil(CDT_BASE * (centre - cfloor));
            const std::vector<uint64_t> &t0 = tw.tables[c0 % CDT_BASE];
            const std::vector<uint64_t> &t1 = tw.tables[c1 % CDT_BASE];
            int64_t i0 = (int64_t)(std::upper_bound(t0.begin(), t0.end(), u) - t0.begin());
            int64_t i1 = (int64_t)(std::upper_bound(t1.begin(), t1.end(), u) - t1.begin());
            int64_t x0 = i0 + tw.tailLo + c0 / CDT_BASE, x1 = i1 + tw.tailLo + c1 / CDT_BASE;
            if (x0 == x1) { return x0 + (int64_t)cfloor; }
            double cfrac = centre - cfloor, cdf = 0.0;
            for (int64_t x = tw.tailLo; x <= x0; x++) {
                cdf += std::exp(-M_PI * ((double)x - cfrac) * ((double)x - cfrac) / (tw.sigma * tw.sigma)) / tw.sigma;
            }
            return ((double)u / CDT_NORM < cdf ? x0 : x1) + (int64_t)cfloor;
        };
        std::vector<uint64_t> words;
        for (uint64_t k = 0; k < 256; k++) {            // guide boundaries
            for (int64_t d = -1; d <= 1; d++) { words.push_back((k << 56) + (uint64_t)d); }
        }
        for (const auto &tab : tw.tables) {             // table entries and their neighbours
            for (size_t i = 0; i < tab.size(); i += 7) { words.push_back(tab[i] - 1); words.push_back(tab[i]); words.push_back(tab[i] + 1); }
        }
        words.push_back(0); words.push_back(UINT64_MAX);
        for (int i = 0; i < (1 << 20); i++) { words.push_back(rng()); }
        size_t bad = 0, total = 0;
        for (size_t i = 0; i < words.size(); i++) {
            double centre = (double)(t - (int64_t)(rng() % (uint64_t)t)) / (double)t;
            if (i % 5 == 0) { centre = (double)(i % 257) / 256.0; }   // grid centres incl. 1
            bad += tw.sampleWithWord(centre, words[i]) != fullSearch(centre, words[i]);
            total++;
        }
        printf("  mismatches %zu / %zu words   %s\n", bad, total, bad ? "FAIL" : "ok");
        if (bad) { fails++; }
    }
    printf("== toDCRT(int64) vs Int128 reduction mod each limb\n");
    {
        std::vector<int64_t> v(ctx.ringDim);
        size_t bad = 0;
        for (int rep = 0; rep < 4; rep++) {
            for (uint32_t j = 0; j < ctx.ringDim; j++) {
                int64_t q = (int64_t)ctx.moduli[j % ctx.moduli.size()].ConvertToInt<uint64_t>();
                int64_t edges[] = {0, 1, -1, q - 1, q, q + 1, -q + 1, -q, -q - 1, INT64_MAX, INT64_MIN};
                v[j] = j < 11 ? edges[j] : rep == 0 ? (int64_t)(rng() % (1ULL << 40)) - (1LL << 39) : (int64_t)rng();
            }
            DCRTPoly x = toDCRT(ctx.cc->GetCryptoParameters()->GetElementParams(), v);
            x.SetFormat(Format::COEFFICIENT);
            for (size_t i = 0; i < x.GetAllElements().size(); i++) {
                const NativePoly &tw = x.GetElementAtIndex(i);
                __int128 q = (__int128)tw.GetModulus().ConvertToInt<uint64_t>();
                for (uint32_t j = 0; j < ctx.ringDim; j++) {
                    __int128 r = ((__int128)v[j] % q + q) % q;
                    bad += (uint64_t)r != tw[j].ConvertToInt<uint64_t>();
                }
            }
        }
        printf("  mismatches %zu   %s\n", bad, bad ? "FAIL" : "ok");
        if (bad) { fails++; }
    }
    printf(fails == 0 ? "ALL CORRECT\n" : "FAILURES: %d\n", fails);
    return fails;
}
