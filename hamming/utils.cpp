#include "utils.h"


namespace hamming {

// Polar Encode to convert hamming distance to inner product
std::vector<int64_t> polarEncode(
    const std::vector<int64_t> &data
) {
    std::vector<int64_t> ret(data.size(), 0);
    for (uint32_t i = 0; i < data.size(); i++) {
        ret[i] = data[i] & 1 ? 1 : -1;
    }
    return ret;
}

std::vector<std::vector<int64_t>> polarEncodeDB(
    const std::vector<std::vector<int64_t>> &data
) {
    std::vector<std::vector<int64_t>> ret(data.size());
    #pragma omp parallel for
    for (uint32_t i = 0; i < data.size(); i++) {
        ret[i] = polarEncode(data[i]);
    }
    return ret;
}

// It generates random binary data of size (#numItem) X (dim)
std::vector<std::vector<int64_t>> genRandomBinaryData(
    uint32_t numItem,
    uint32_t dim
) {
    std::vector<std::vector<int64_t>> ret(
        numItem, std::vector<int64_t>(dim, 0)
    );

    #pragma omp parallel
    {
        std::bernoulli_distribution bit(0.5);
        
        #pragma omp for
        for (uint32_t i = 0; i < numItem; i++) {
            for (uint32_t j = 0; j < dim; j++) {
                ret[i][j] = bit(PseudoRandomNumberGenerator::GetPRNG());
            }
        }
    }
    return ret;
}

// Preprocessing for comparison circuits
std::vector<std::vector<int64_t>> makeLkupCompTable(
    NTTCTX &ctx,
    uint32_t dim,
    uint32_t thres
) {
    std::vector<std::vector<int64_t>> ret(ctx.prime, std::vector<int64_t>(thres, 0));
    // roots (-b) + P, P = {d - 2j : j < thres}: the receiver's share a = <x~, y~> - b is a root iff HD < thres
    int32_t d = (int32_t) dim;
    int32_t p = (int32_t) ctx.prime;

    #pragma omp parallel for
    for (uint32_t i = 0; i < ctx.prime; i++) {
        std::vector<int64_t> _tmp(thres);
        for (uint32_t j = 0; j < thres; j++) {
            _tmp[j] = (d - downToSint((int32_t)(i), p) - 2 * (int32_t)(j)) % p;
            _tmp[j] = liftToUint(_tmp[j], ctx.prime);
        }
        ret[i] = constructZeroPolySmall(ctx, _tmp);
    }
    return ret;
}

// Sender privacy: for polar-encoded x, y the inner product is s = dim - 2 HD(x, y), and the receiver
// holds a = s - r for the sender's share r. f_0 interpolates 1(HD < thres) on s = dim - 2h,
// h = 0..dim, and the table entry of r is f_r(X) = f_0(X + r), so that f_r(a) = 1(HD < thres)
std::vector<std::vector<int64_t>> makeLkupCompTableSP(
    NTTCTX &ctx,
    uint32_t dim,
    uint32_t thres
) {
    int64_t p = (int64_t)ctx.prime;
    uint32_t n = dim + 1;

    std::vector<int64_t> xs(n), ys(n);
    for (uint32_t h = 0; h < n; h++) {
        xs[h] = (int64_t)liftToUint((int64_t)dim - 2 * (int64_t)h, ctx.prime);
        ys[h] = h < thres ? 1 : 0;
    }
    LagBasis basis = makeLagBasis(ctx, xs);
    std::vector<int64_t> f0 = lagrangeInterp(ctx, basis, ys);
    for (int64_t &v : f0) { v = (int64_t)liftToUint(v, ctx.prime); }

    std::vector<std::vector<int64_t>> ret(ctx.prime);
    #pragma omp parallel for
    for (uint32_t i = 0; i < ctx.prime; i++) {
        // Horner in the polynomial ring: g = g * (X + i) + f0[j], j = n-1 .. 0
        int64_t c = (int64_t)i;
        std::vector<int64_t> g(n, 0);
        for (int64_t j = (int64_t)n - 1; j >= 0; j--) {
            for (int64_t k = (int64_t)n - 1 - j; k > 0; k--) {
                g[k] = (g[k-1] + c * g[k]) % p;
            }
            g[0] = (c * g[0] + f0[j]) % p;
        }
        for (uint32_t k = 0; k < n; k++) {
            g[k] = downToSint((uint64_t)g[k], ctx.prime);
        }
        ret[i] = std::move(g);
    }
    return ret;
}

// Fetch and Pack Comparison Polynomials
// numItems sender items in the slot layout of SlotLayout(dcCtx.ringDim, numItems, numQuery): every valid slot
// gets its own share r and the table entry of r; padding slots get share 0 and the zero polynomial.
// randScale multiplies the polynomial of every slot by its own nonzero random factor (the r of
// g_r(X) = r * prod (X - z) in Section 6.1); the sender-privacy table needs the plain indicator (randScale = false).
// TODO: Make lkupTable serializable from somewhere
PreComputed fetchCompCircuits(
    FHECTX &dcCtx,
    FHECTX &tcCtx,
    std::vector<std::vector<int64_t>> &lkupTable,
    uint32_t numItems,
    uint32_t numQuery,
    bool randScale
) {
    uint64_t prime = dcCtx.modulus;      // will be fixed to 65537
    uint32_t numCoeffs = lkupTable[0].size();
    uint32_t dcRingDim = dcCtx.ringDim;
    SlotLayout layout(dcRingDim, numItems, numQuery);
    uint64_t numSlots = layout.numSlots();

    // Sample them first
    std::vector<int64_t> rAll(numSlots, 0);
    std::vector<int64_t> idxAll(numSlots, -1);
    std::vector<int64_t> scaleAll(randScale ? numSlots : 0, 1);

    #pragma omp parallel for
    for (uint64_t s = 0; s < numSlots; s++) {
        if (!layout.valid(s)) { continue; }
        std::uniform_int_distribution<int64_t> dist(
            -(int64_t)(prime/2), (int64_t)(prime/2)
        );
        int64_t r = dist(PseudoRandomNumberGenerator::GetPRNG());
        rAll[s] = r;
        idxAll[s] = (int64_t) liftToUint(r, prime);
        if (randScale) {
            std::uniform_int_distribution<int64_t> nonzero(1, (int64_t)prime - 1);
            scaleAll[s] = nonzero(PseudoRandomNumberGenerator::GetPRNG());
        }
    }

    // Handle Shares
    uint32_t numChunksDc = layout.numChunks;
    std::vector<Plaintext> shares(numChunksDc);

    // Warm up the ctx
    { 
        std::vector<int64_t> dummy(dcRingDim, 42);
        (void)dcCtx.cc->MakePackedPlaintext(dummy);
    }

    #pragma omp parallel for
    for (uint32_t i = 0; i < numChunksDc; i++) {
        uint64_t lo = (uint64_t)i * dcRingDim;
        std::vector<int64_t> _tmp(rAll.begin() + lo, rAll.begin() + lo + dcRingDim);
        shares[i] = dcCtx.cc->MakePackedPlaintext(_tmp);
    }

    // Handle Coeffs
    uint32_t tcRingDim = tcCtx.ringDim;
    // The receiver repacks all numChunksDc * dcRingDim slots of [[a_x]] into tcCtx chunks
    // (recvOPEPrepare), so the coefficient chunks must cover the same number of slots.
    uint32_t numChunksTc = (numSlots + tcRingDim - 1) / tcRingDim;
    std::vector<std::vector<Plaintext>> compPolys(
        numChunksTc, std::vector<Plaintext>(numCoeffs)
    );

    // Warm up the ctx
    { 
        std::vector<int64_t> dummy(tcRingDim, 42);
        (void)tcCtx.cc->MakePackedPlaintext(dummy);
    }

    #pragma omp parallel for
    for (uint32_t i = 0; i < numChunksTc; i++) {
        uint64_t lo = (uint64_t)i * tcRingDim;
        for (uint32_t j = 0; j < numCoeffs; j++ ) {
            std::vector<int64_t> _tmpelt(tcRingDim, 0);
            for (uint32_t k = 0; k < tcRingDim && lo + k < numSlots; k++) {
                int64_t idx = idxAll[lo + k];
                if (idx < 0) { continue; }      // padding slot: zero polynomial
                int64_t c = lkupTable[idx][j];
                if (randScale) {
                    c = mulModSint(c, (uint64_t)scaleAll[lo + k], prime);
                }
                _tmpelt[k] = c;
            }
            compPolys[i][j] = tcCtx.cc->MakePackedPlaintext(_tmpelt);
        }
    }

    // Return Shares and Randomnesses
    return PreComputed { compPolys, shares };
}

} // namespace hamming