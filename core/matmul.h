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

// Slot layout of the distance ciphertexts [[a_x]]: numChunks chunks of ringDim slots. FPMT (numQuery = 0,
// diagEncode): slot k of chunk c is item c * ringDim + k. FPSI (denseEncode): slot k of chunk c is item
// c * h + (k mod h) against query k / h, h = ringDim / numQuery. valid(s) is false for padding slots.
struct SlotLayout {
    uint32_t ringDim;
    uint32_t numItems;
    uint32_t numQuery;
    uint32_t h;
    uint32_t numChunks;

    SlotLayout(uint32_t ringDim, uint32_t numItems, uint32_t numQuery);
    bool valid(uint64_t s) const;
    uint64_t numSlots() const { return (uint64_t)numChunks * ringDim; }
};


#endif