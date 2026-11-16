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

// Table Range: [-2^q2-1, 2^q2-1] (we will use the "centered" representation)
std::vector<std::vector<int64_t>> makeLkupCompTable(
    NTTCTX &ctx,
    uint32_t dim,
    uint32_t q2,
    double thres
) {
    uint32_t powQ2 = (1<<(q2-1)); // for centering
    uint32_t twoPowQ2 = (1<<q2) + 1; // for lifting

    std::vector<std::vector<int64_t>> ret(twoPowQ2);
    uint32_t quantThres = liftToUint(quant(thres, q2), twoPowQ2);

    // Make Lagrange Basis
    // It is compatible with lifted [0, 2^q2 + 1] representation 
    std::vector<int64_t> xs(twoPowQ2);
    for (uint32_t i = 0; i < twoPowQ2; i++) {
        xs[i] = i;
    }
    LagBasis basis = makeLagBasis(ctx, xs);

    // "i" represents the offset in a lifted form
    for (uint32_t i = 0; i < twoPowQ2; i++) {
        std::vector<int64_t> _tmp(twoPowQ2, 0);

        uint32_t offset = modAdd(i, quantThres, twoPowQ2);

        for (uint32_t j = 0; j < powQ2 - quantThres; j++) {
            uint32_t idx = modAdd(offset, j, twoPowQ2); 
            _tmp[idx] = 1;
        }
        // Do Lagrange Interpolation
        ret[i] = lagrangeInterp(ctx, basis, _tmp);
    }
    return ret;
}

PreComputed fetchCompCircuits(
    FHECTX &dcCtx,
    FHECTX &tcCtx,
    std::vector<std::vector<int64_t>> &lkupTable,
    uint32_t numItems,
    uint32_t q2
) {
    uint32_t prime = dcCtx.modulus;  
    uint32_t numCoeffs = lkupTable[0].size();
    uint32_t twoPowQ2 = (1<<q2) + 1;

    // Sample them first
    std::vector<int64_t> rAll(numItems);
    std::vector<int64_t> idxAll(numItems);

    #pragma omp parallel for
    for (uint32_t i = 0; i < numItems; i++) {
        std::uniform_int_distribution<int64_t> dist(
            -(int64_t)(prime/2), (int64_t)(prime/2)
        );        
        int64_t r = dist(PseudoRandomNumberGenerator::GetPRNG());            
        rAll[i] = r;
        
        // TODO: Convert this one to lkup table
        double pullBackR = (double)r / (prime >> 1);
        int64_t idxR = quant(pullBackR, q2);

        idxAll[i] = (uint32_t) liftToUint(idxR, twoPowQ2);
    }

    // Handle Shares
    uint32_t dcRingDim = dcCtx.ringDim;
    uint32_t numChunksDc = (numItems + dcRingDim - 1) / dcRingDim;
    std::vector<Plaintext> shares(numChunksDc);

    // Warm up the ctx
    { 
        std::vector<int64_t> dummy(dcRingDim, 42);
        (void)dcCtx.cc->MakePackedPlaintext(dummy);
    }

    #pragma omp parallel for
    for (uint32_t i = 0; i < numChunksDc; i++) {
        uint32_t lo = i * dcRingDim;
        uint32_t hi = std::min(lo + dcRingDim, numItems);
        std::vector<int64_t> _tmp(rAll.begin() + lo, rAll.begin() + hi);
        _tmp.resize(dcRingDim, 0);
        shares[i] = dcCtx.cc->MakePackedPlaintext(_tmp);
    }

    // Handle Coeffs
    uint32_t tcRingDim = tcCtx.ringDim;
    // The receiver repacks all numChunksDc * dcRingDim slots of [[a_x]] into tcCtx chunks
    // (recvOPEPrepare), so the coefficient chunks must cover the same number of slots.
    uint32_t numChunksTc = (numChunksDc * dcRingDim + tcRingDim - 1) / tcRingDim;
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
        uint32_t lo = i * tcRingDim;
        uint32_t hi = std::min(lo + tcRingDim, numItems);
        uint32_t len = hi > lo ? hi - lo : 0;   // padding chunks get zero polynomials

        for (uint32_t j = 0; j < numCoeffs; j++ ) {
            std::vector<int64_t> _tmpelt(tcRingDim, 0);
            for (uint32_t k = 0; k < len; k++) { 
                _tmpelt[k] = lkupTable[idxAll[lo + k]][j];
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