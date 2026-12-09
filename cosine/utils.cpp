#include "cosine/utils.h"

namespace cosine {

// q-bit quantization
// output values lie btw -2^q-1, 2^q-1
std::vector<int64_t> quantVec(
    const std::vector<double> &data,
    uint32_t qbit
) {
    uint32_t n = data.size();
    std::vector<int64_t> ret(n, 0);
    uint32_t twoOfQ = 1 << (qbit-1);

    for (uint32_t i = 0; i < n; i++) {
        // sgn(x_i)*floor(2*n * |x_i|)
        int64_t bit = data[i] >=0 ? 1 : -1;
        ret[i] = (int64_t)(
            (double)(bit) * (data[i]) * (double)(twoOfQ)
        ) * bit;
    }
    return ret;
}

// it maps the given integer to a real value in [-1, 1]
// Assume that x lies btw [-prime/2, prime/2]
std::vector<double> pullBackVec(
    const std::vector<int64_t> &data,
    uint32_t prime
) {
    uint32_t n = data.size();
    std::vector<double> ret(n, 0.0);
    double halpP = (double)(prime >> 1);
    for (uint32_t i = 0; i < n; i++ ) {
        ret[i] = (double)data[i] / halpP;
    }
    return ret;
}

// Generate Random Unit Vectors
std::vector<std::vector<double>> genRandomUnitVectorData(
    uint32_t numItem,
    uint32_t dim
) {
    std::vector<std::vector<double>> ret(numItem);

    #pragma omp parallel
    {
        std::normal_distribution dist(0.0, 1.0);
        #pragma omp for
        for (uint32_t i = 0; i < numItem; i++) {
            std::vector<double> _tmp(dim);
            for (uint32_t j = 0; j < dim; j++) {
                _tmp[j] = dist(PseudoRandomNumberGenerator::GetPRNG());
            }
            normalize(_tmp);
            ret[i] = _tmp;
        }
    }
    return ret;
}

// Preprocessing 

// Comparison polynomials of Eq. (1) on the quantized domain (Section 6.2): with M = 2^(q2-1), the receiver
// holds X = Qt(a) and the sender B = Qt(b) in [-M, M] (Qt = quant(., q2)), and a + b mod 2 in (tau, 1] becomes
// wrap(X + B) in (Qt(tau), M] with wrap into (-M, M] modulo 2M. Row i of the table is B = i (i <= M) or
// i - (2M + 1) (the index fetchCompCircuits takes, liftToUint(B, 2M + 1)); the polynomial interpolates
// the indicator on X = -M .. M as elements of Z_65537, where the receiver evaluates it.
std::vector<std::vector<int64_t>> makeLkupCompTable(
    NTTCTX &ctx,
    uint32_t dim,
    uint32_t q2,
    double thres
) {
    (void)dim;
    int64_t M = (int64_t)1 << (q2 - 1);
    uint32_t numPts = (uint32_t)(2 * M + 1);
    int64_t T = quant(thres, q2);

    std::vector<int64_t> xs(numPts);
    for (uint32_t k = 0; k < numPts; k++) {
        xs[k] = (int64_t)liftToUint((int64_t)k - M, ctx.prime);
    }
    LagBasis basis = makeLagBasis(ctx, xs);

    std::vector<std::vector<int64_t>> ret(numPts);
    for (uint32_t i = 0; i < numPts; i++) {
        int64_t B = (int64_t)i <= M ? (int64_t)i : (int64_t)i - (int64_t)numPts;
        std::vector<int64_t> ys(numPts, 0);
        for (uint32_t k = 0; k < numPts; k++) {
            int64_t S = ((int64_t)k - M) + B;
            while (S > M) { S -= 2 * M; }
            while (S <= -M) { S += 2 * M; }
            ys[k] = S > T ? 1 : 0;
        }
        ret[i] = lagrangeInterp(ctx, basis, ys);
    }
    return ret;
}

// numItems sender items in the slot layout of SlotLayout(dcCtx.ringDim, numItems, numQuery): every valid slot
// gets its own share r and the table entry of r; padding slots get share 0 and the zero polynomial
PreComputed fetchCompCircuits(
    FHECTX &dcCtx,
    FHECTX &tcCtx,
    std::vector<std::vector<int64_t>> &lkupTable,
    uint32_t numItems,
    uint32_t q2,
    uint32_t numQuery
) {
    uint32_t prime = dcCtx.modulus;  
    uint32_t numCoeffs = lkupTable[0].size();
    uint32_t twoPowQ2 = (1<<q2) + 1;
    uint32_t dcRingDim = dcCtx.ringDim;
    SlotLayout layout(dcRingDim, numItems, numQuery);
    uint64_t numSlots = layout.numSlots();

    // Sample them first
    std::vector<int64_t> rAll(numSlots, 0);
    std::vector<int64_t> idxAll(numSlots, -1);

    #pragma omp parallel for
    for (uint64_t s = 0; s < numSlots; s++) {
        if (!layout.valid(s)) { continue; }
        std::uniform_int_distribution<int64_t> dist(
            -(int64_t)(prime/2), (int64_t)(prime/2)
        );
        int64_t r = dist(PseudoRandomNumberGenerator::GetPRNG());            
        rAll[s] = r;
        
        // TODO: Convert this one to lkup table
        double pullBackR = (double)r / (prime >> 1);
        int64_t idxR = quant(pullBackR, q2);

        idxAll[s] = (int64_t) liftToUint(idxR, twoPowQ2);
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
                if (idx >= 0) { _tmpelt[k] = lkupTable[idx][j]; }   // padding slot: zero polynomial
            }
            compPolys[i][j] = tcCtx.cc->MakePackedPlaintext(_tmpelt);
        }
    }

    // Return Shares and Randomnesses
    return PreComputed { compPolys, shares };
}



// Parameter Selector w.r.t. q1 values 
uint64_t pickModulus(uint32_t q1) {
    switch (q1) {
        case 8:   return 40961;     // 5 * 8192 + 1
        case 9:   return 147457;    // 18 * 8192 + 1
        case 10:  return 557057;    // 68 * 8192 + 1
        case 11:  return 2236417;   // 273 * 8192 + 1
        case 12:  return 8404993;   // 1026 * 8192 + 1
        case 13:  return 33832961;  // 2065 * 16384 + 1
        case 14:  return 134250497; // 8194 * 16384 + 1
        case 15:  return 536903681; // 32770 * 8192 + 1
        default:  throw std::runtime_error("Unsupported q1 Value");
    }
}



} // namespace cosine 