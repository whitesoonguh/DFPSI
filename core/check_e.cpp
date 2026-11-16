#include "check_e.h"
#include "core/bounds_e.h"

#include <cstdlib>
#include <cstring>

bool checkEnabled() {
    const char *v = std::getenv("DFPSI_CHECK");
    return v != nullptr && std::strcmp(v, "1") == 0;
}

std::vector<int64_t> _decryptPacked(
    FHECTX &ctx,
    const Ciphertext<DCRTPoly> &c
) {
    Plaintext _ptxt;
    ctx.cc->Decrypt(ctx.sk, c, &_ptxt);
    _ptxt->SetLength(ctx.ringDim);
    return _ptxt->GetPackedValue();
}

size_t countDecryptMismatch(
    FHECTX &ctx,
    const std::vector<Ciphertext<DCRTPoly>> &a,
    const std::vector<Ciphertext<DCRTPoly>> &b
) {
    if (a.size() != b.size()) {
        throw std::runtime_error("countDecryptMismatch: size differs");
    }
    size_t ret = 0;
    #pragma omp parallel for reduction(+ : ret)
    for (size_t i = 0; i < a.size(); i++) {
        std::vector<int64_t> x = _decryptPacked(ctx, a[i]);
        std::vector<int64_t> y = _decryptPacked(ctx, b[i]);
        for (uint32_t j = 0; j < ctx.ringDim; j++) { ret += (x[j] != y[j]); }
    }
    return ret;
}

double maxLog2Error(
    FHECTX &ctx,
    const std::vector<Ciphertext<DCRTPoly>> &cts
) {
    double ret = -INFINITY;
    for (const auto &c : cts) {
        ret = std::max(ret, log2Error(*ctx.randbfvCtx, c));
    }
    return ret;
}

void printCheck(
    const char *label,
    FHECTX &ctx,
    const std::vector<Ciphertext<DCRTPoly>> &randomized,
    const std::vector<Ciphertext<DCRTPoly>> &deterministic
) {
    size_t mismatch = countDecryptMismatch(ctx, randomized, deterministic);
    printf("  [check] %-34s cts=%zu slots=%zu mismatching_slots=%zu  max log2|Err|=%.2f  log2(Delta/2)=%.2f\n",
           label, randomized.size(), randomized.size() * (size_t)ctx.ringDim, mismatch,
           maxLog2Error(ctx, randomized), ctx.randbfvCtx->bp.logDelta - 1);
}

void printScaledCheck(
    const char *label,
    FHECTX &ctx,
    const Ciphertext<DCRTPoly> &randomized,
    const Ciphertext<DCRTPoly> &reference,
    int64_t r
) {
    std::vector<int64_t> x = _decryptPacked(ctx, randomized);
    std::vector<int64_t> y = _decryptPacked(ctx, reference);
    __int128 t = (__int128)ctx.modulus;
    size_t mismatch = 0, nonzero = 0;
    for (uint32_t j = 0; j < ctx.ringDim; j++) {
        __int128 want = ((__int128)r * y[j]) % t;
        __int128 got = (__int128)x[j] % t;
        if (want < 0) { want += t; }
        if (got < 0) { got += t; }
        mismatch += (want != got);
        nonzero += (y[j] != 0);
    }
    printf("  [check] %-34s slots=%u mismatching_slots=%zu (reference nonzero slots=%zu)  max log2|Err|=%.2f  log2(Delta/2)=%.2f\n",
           label, ctx.ringDim, mismatch, nonzero, log2Error(*ctx.randbfvCtx, randomized),
           ctx.randbfvCtx->bp.logDelta - 1);
}

void printPowerCheck(
    FHECTX &tc,
    std::vector<OPESeed> &seeds,
    uint32_t totalDegree
) {
    RANDBFVCTX &r = *tc.randbfvCtx;
    TcCtxBounds b = tcCtxBound(r.bp, totalDegree);
    double maxBaby = -INFINITY, maxGiant = -INFINITY;
    for (auto &seed : seeds) {
        OPEPowers pw = buildPowersfromSeed(tc, seed);
        for (const auto &c : pw.babyPowers) { if (c) { maxBaby = std::max(maxBaby, log2Error(r, c)); } }
        for (const auto &c : pw.giantPowers) { if (c) { maxGiant = std::max(maxGiant, log2Error(r, c)); } }
    }
    double lb = std::log2(b.Bbaby), lg = std::log2(b.Bgiant);
    bool ok = maxBaby <= lb && maxGiant <= lg;
    printf("  [check] %-34s baby max log2|Err|=%.2f (bound %.2f)  giant max log2|Err|=%.2f (bound %.2f)  %s\n",
           "OPE powers (tcCtx)", maxBaby, lb, maxGiant, lg, ok ? "within bounds" : "EXCEEDS BOUND");
}
