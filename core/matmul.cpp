#include "matmul.h"
#include <stdexcept>

// Matrix-Vector Product
std::vector<DiagChunk> diagEncode(
    FHECTX &ctx,
    const std::vector<std::vector<int64_t>> &data
) {
    // Each Chunk contains d ciphertexts (thus encoding N vectors)
    uint32_t ringDim = ctx.ringDim;
    uint32_t dim = ctx.dim;
    if (dim == 0 || (ringDim / 2) % dim != 0) {
        throw std::invalid_argument("diagEncode: dim must divide ringDim / 2");
    }

    // Assume that the data layout: data-major
    uint32_t numItems = data.size();
    uint32_t numChunks = (numItems  + ringDim - 1) / ringDim;

    std::vector<DiagChunk> ret(numChunks);

    // How much vectors are packed? 
    uint32_t howMuchPacked = ringDim / dim;

    // Warm-up
    { 
        std::vector<int64_t> dummy(ringDim, 42);
        (void)ctx.cc->MakePackedPlaintext(dummy);
    }

    // Encoding Start
    #pragma omp parallel for
    for (uint32_t i = 0; i < numChunks; i++) {
        // We will fetch N chunks 
        uint32_t offset = i * ringDim;
        std::vector<std::vector<int64_t>> _tmp(
            dim, std::vector<int64_t>(ringDim, 0)
        );     

        for (uint32_t j = 0; j < howMuchPacked; j++) {
            uint32_t base = offset + j * dim;
            
            for (uint32_t k = 0; k < dim; k++) {
                uint32_t row = base + k;
                // Zero-pad for incomplete chunks
                if (row >= numItems) { break; }
                // Cache the current row
                const std::vector<int64_t> &src = data[row];

                for (uint32_t l = 0, c = k; l < dim; l++) {
                    _tmp[l][j*dim + k] = src[c];
                    if (++c == dim) {
                        c = 0;
                    }
                }
            }
        }

        // Plaintext Encoding 
        std::vector<Plaintext> _ptxt(dim);
        for (uint32_t j = 0; j < dim; j++) {
            _ptxt[j] = ctx.cc->MakePackedPlaintext(_tmp[j]);
        }
        ret[i] = (DiagChunk {_ptxt, dim} );
    }
    return ret;
    // Done!
}

Ciphertext<DCRTPoly> _matVecMultInner(
    FHECTX &ctx,
    const DiagChunk &chunk,
    const std::vector<Ciphertext<DCRTPoly>> &expQuery
) {
    const std::vector<Plaintext> &payload = chunk.payload;
    uint32_t dim = chunk.dim;
    Ciphertext<DCRTPoly> ret = ctx.cc->EvalMult(expQuery[0], payload[0]);
    for (uint32_t i = 1; i < dim; i++) {
        ctx.cc->EvalAddInPlace(
            ret, ctx.cc->EvalMult(expQuery[i], payload[i])
        );
    }
    return ret;
}


std::vector<Ciphertext<DCRTPoly>> matVecMult(
    FHECTX &ctx,
    const std::vector<DiagChunk> &chunks,
    const Ciphertext<DCRTPoly> &query
) {
    // Assume that query vector is copyed over the d slots
    uint32_t numChunks = chunks.size();
    uint32_t dim = ctx.dim;
    std::vector<Ciphertext<DCRTPoly>> ret(numChunks);

    // We will use hoisting
    std::vector<Ciphertext<DCRTPoly>> expQuery(dim);
    std::shared_ptr<std::vector<DCRTPoly>> queryPrecomp = ctx.cc->EvalFastRotationPrecompute(query);

    expQuery[0] = query;
    #pragma omp parallel for
    for (uint32_t i = 1; i < dim; i++) {
        expQuery[i] = ctx.cc->EvalFastRotation(query, i, 2 * ctx.ringDim, queryPrecomp);
    }

    // All we need to do: pt * ct mul & adddition
    #pragma omp parallel for
    for (uint32_t i = 0; i < numChunks; i++) {
        ret[i] = _matVecMultInner(ctx, chunks[i], expQuery);
    }
    return ret;
    // Done!
}



// Matrix-Matrix multiplication
std::vector<DenseChunk> denseEncode(
    FHECTX &ctx, 
    const std::vector<std::vector<int64_t>> &data,
    uint32_t numQuery
) {
    // Each Chunk contains d ciphertexts (thus encoding N vectors)
    uint32_t ringDim = ctx.ringDim;
    uint32_t dim = ctx.dim;

    // Assume that the data layout: data-major
    uint32_t numItems = data.size();

    // Here, we pack ringDim / numQuery vectors
    if (numQuery == 0) {
        throw std::invalid_argument("denseEncode: numQuery must be positive");
    }
    uint32_t howMuchPacked = ringDim / numQuery;
    uint32_t numChunks = (numItems  + howMuchPacked - 1) / howMuchPacked;

    std::vector<DenseChunk> ret(numChunks);

    // Warm-up
    { 
        std::vector<int64_t> dummy(ringDim, 42);
        (void)ctx.cc->MakePackedPlaintext(dummy);
    }

    #pragma omp parallel for
    for (uint32_t i = 0; i < numChunks; i++) {
        uint32_t offset = i * howMuchPacked;
        std::vector<Plaintext> payload(dim);
        std::vector<int64_t> _tmp(ringDim);
        for (uint32_t j = 0; j < dim; j++) {
            for (uint32_t k = 0; k < ringDim; k++) {
                uint32_t currIdx = offset + (k % howMuchPacked);
                _tmp[k] = currIdx >= numItems ? 0 : data[currIdx][j];
            }
            payload[j] = ctx.cc->MakePackedPlaintext(_tmp);
        }
        ret[i] = DenseChunk {payload, dim};
    }
    return ret;
}


Ciphertext<DCRTPoly> _matMatMultInner(
    FHECTX &ctx,
    const DenseChunk &chunk,
    const std::vector<Ciphertext<DCRTPoly>> &query
) {
    uint32_t dim = chunk.dim;
    const std::vector<Plaintext> &payload = chunk.payload;

    Ciphertext<DCRTPoly> ret = ctx.cc->EvalMult(payload[0], query[0]);
    for (uint32_t i = 1; i < dim; i++) {
        ctx.cc->EvalAddInPlace(ret, ctx.cc->EvalMult(payload[i], query[i]));
    }
    return ret;
}

std::vector<Ciphertext<DCRTPoly>> matMatMult(
    FHECTX &ctx,
    const std::vector<DenseChunk> &chunks,
    const std::vector<Ciphertext<DCRTPoly>> &query
) {
    uint32_t numChunks = chunks.size();
    std::vector<Ciphertext<DCRTPoly>> ret(numChunks);
    
    #pragma omp parallel for
    for (uint32_t i = 0; i < numChunks; i++) {
        ret[i] = _matMatMultInner(ctx, chunks[i], query);
    }
    return ret;
}
 


SlotLayout::SlotLayout(uint32_t ringDim, uint32_t numItems, uint32_t numQuery)
    : ringDim(ringDim), numItems(numItems), numQuery(numQuery) {
    if (numQuery > ringDim) {
        throw std::runtime_error("SlotLayout: numQuery exceeds the ring dimension");
    }
    h = numQuery ? ringDim / numQuery : ringDim;
    numChunks = (numItems + h - 1) / h;
}

bool SlotLayout::valid(uint64_t s) const {
    uint64_t c = s / ringDim, k = s % ringDim;
    if (!numQuery) { return s < numItems; }
    return k < (uint64_t)numQuery * h && c * h + k % h < numItems;
}
