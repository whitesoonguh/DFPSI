#ifndef _CORE_PRECOMP_E_H
#define _CORE_PRECOMP_E_H

// Sender's offline randomness for the randomized DFPSI circuits
// (independent of the receiver's input, so generated before the query)

#include "core/common.h"
#include "core/ctx.h"
#include "core/matmul.h"
#include "randbfv/randbfv.h"

// Liftings for the PMultE gates of one chunk; the gates' outputs are only ever summed,
// so one smoothing error covers the sum (pmultSumParam)
struct LiftedChunk {
    std::vector<DCRTPoly> muHat;    // one per payload plaintext
    DCRTPoly eTildeSum;             // smoothing error of the chunk's sum
};

// Packed coefficients of one chunk's payload plaintexts, extracted once per DB
using PayloadCoeffs = std::vector<std::vector<uint32_t>>;

std::vector<PayloadCoeffs> payloadCoeffs(
    FHECTX &ctx,
    const std::vector<DiagChunk> &chunks
);

std::vector<PayloadCoeffs> payloadCoeffs(
    FHECTX &ctx,
    const std::vector<DenseChunk> &chunks
);

// Fresh per query, independent of the receiver's input (offline): the e~ of every chunk here, and mu_hat
// of the payload (depends on the sender's items) in liftChunkPayloads
std::vector<LiftedChunk> sampleChunkErrors(
    FHECTX &ctx,
    const std::vector<PayloadCoeffs> &coeffs,
    double B
);

void liftChunkPayloads(
    FHECTX &ctx,
    const std::vector<PayloadCoeffs> &coeffs,
    std::vector<LiftedChunk> &chunks
);

// OPE of one tcCtx chunk (mirrors PolyEvalBSGS)
struct LiftedOPE {
    std::vector<DCRTPoly> muHat;            // per coefficient; empty for PAdd constants
    std::vector<DCRTPoly> eTildeSum;        // one smoothing error per block (linear: one block)
    std::vector<MultEPrep> multEPrep;       // one per giant-step MultE, in evaluation order
};

std::vector<LiftedOPE> liftOPE(
    FHECTX &tc,
    const std::vector<std::vector<Plaintext>> &compPolys,
    uint32_t totalDegree
);

std::vector<Ciphertext<DCRTPoly>> sampleRands(
    FHECTX &ctx,
    size_t count
);

// Randomized gates on the path of one returned ciphertext (input to the statistical accounting):
// PMultE sums (one e~ each), MultE gates (each with two Rand and two PMultE e~), AutE gates
// (one Rand each) and the Rand added before sending
void printGateCountsE(
    const char *label,
    size_t pmultSums,
    size_t multE,
    size_t autE,
    size_t rands
);

// Sender's offline randomness for one protocol run
struct PreComputedE {
    std::vector<LiftedChunk> dcLiftings;            // dcCtx liftings of the DB
    std::vector<LiftedOPE> tcLiftings;              // tcCtx liftings + MultE material
    std::vector<Ciphertext<DCRTPoly>> dcRand;       // Rand for every [[a_x]]
    std::vector<Ciphertext<DCRTPoly>> tcRand;       // Rand for every [[d_x]]
};

PreComputedE precompE(
    FHECTX &dc,
    FHECTX &tc,
    uint32_t totalDegree,
    const std::vector<std::vector<Plaintext>> &compPolys,
    size_t numShares,
    std::vector<LiftedChunk> dcLiftings,
    bool withTcRand = true      // false on the sender-privacy path, which does not use tcRand
);

// Cosine sender privacy: r is multiplied into the comparison polynomials,
// r * sum_k f_k(a_k) = sum_k (r f_k)(a_k), so no multiplication follows the rotate-and-add
struct PreComputedSPE {
    int64_t r;                                      // random scalar (kept for the DFPSI_CHECK test)
    std::vector<std::vector<Plaintext>> compPolys;  // r * comparison polynomials (slot-wise mod t)
    std::vector<Ciphertext<DCRTPoly>> autRand;      // Rand for every AutE
    Ciphertext<DCRTPoly> outRand;                   // final Rand
};

PreComputedSPE precompSPE(
    FHECTX &tc,
    const std::vector<std::vector<Plaintext>> &compPolys
);

#endif
