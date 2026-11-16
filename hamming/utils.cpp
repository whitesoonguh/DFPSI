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
    int32_t d = (int32_t) dim;
    int32_t tau = (int32_t) thres;
    int32_t p = (int32_t) ctx.prime;

    #pragma omp parallel for
    for (uint32_t i = 0; i < ctx.prime; i++) {
        std::vector<int64_t> _tmp(thres);
        for (uint32_t j = 0; j < thres; j++) {
            _tmp[j] = (d - tau - downToSint((int32_t)(i), p)  - 2 * (int32_t)(j)) % p;
            _tmp[j] = liftToUint(_tmp[j], ctx.prime);
        }
        ret[i] = constructZeroPolySmall(ctx, _tmp);
    }
    return ret;
}

// Fetch and Pack Comparison Polynomials
// TODO: Make lkupTable serializable from somewhere
PreComputed fetchCompCircuits(
    FHECTX &dcCtx,
    FHECTX &tcCtx,
    std::vector<std::vector<int64_t>> &lkupTable,
    uint32_t numItems
) {
    uint32_t prime = dcCtx.modulus;      // will be fixed to 65537
    uint32_t numCoeffs = lkupTable[0].size();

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
        idxAll[i] = (uint32_t) liftToUint(r, prime);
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

} // namespace hamming