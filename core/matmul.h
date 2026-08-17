#ifndef _MATMUL_H
#define _MATMUL_H

#include "core/ctx.h"
#include "core/common.h"

// Useful Structs 
struct DiagChunk {
    std::vector<Plaintext> payload; // Diagonally Encoded Vectors
    uint32_t dim;                   // Dimension 
};

// Halevi-Shoup
std::vector<DiagChunk> diagEncode(
    FHECTX &ctx,
    const std::vector<std::vector<int64_t>> &data
);

std::vector<Ciphertext<DCRTPoly>> matVecMult(
    FHECTX &ctx,
    const std::vector<DiagChunk> &chunks,
    const Ciphertext<DCRTPoly> &query
);


// useful struct for Son et al's encoding
struct DenseChunk {
    std::vector<Plaintext> payload; // Packed ciphertexts with replications
    uint32_t dim;
};

std::vector<DenseChunk> denseEncode(
    FHECTX &ctx, 
    const std::vector<std::vector<int64_t>> &data,
    uint32_t numQuery
);

std::vector<Ciphertext<DCRTPoly>> matMatMult(
    FHECTX &ctx,
    const std::vector<DenseChunk> &chunks,
    const std::vector<Ciphertext<DCRTPoly>> &query
);


#endif