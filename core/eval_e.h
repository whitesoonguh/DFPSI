#ifndef _CORE_EVAL_E_H
#define _CORE_EVAL_E_H

// Sender's online computation with randomized BFV ([HMS25]): the deterministic circuits with
// every plaintext multiplication -> PMultE, server-side ciphertext multiplication -> MultE,
// rotation of a server-dependent ciphertext -> AutE, and a Rand(pk) on every returned ciphertext

#include "core/common.h"
#include "core/ctx.h"
#include "core/exp_powers.h"
#include "core/precomp_e.h"

// dcCtx, FPMT: hoisted deterministic rotations of the query, dim PMultE, - share, + Rand
// (shares and rands may be empty: no share, no Rand, used by the naive protocol)
std::vector<Ciphertext<DCRTPoly>> distCompPMT_E(
    FHECTX &dc,
    const std::vector<LiftedChunk> &lifted,
    const Ciphertext<DCRTPoly> &query,
    std::vector<Plaintext> &shares,
    const std::vector<Ciphertext<DCRTPoly>> &rands
);

// dcCtx, FPSI: dim PMultE with the query ciphertexts, - share, + Rand
std::vector<Ciphertext<DCRTPoly>> distCompPSI_E(
    FHECTX &dc,
    const std::vector<LiftedChunk> &lifted,
    const std::vector<Ciphertext<DCRTPoly>> &query,
    std::vector<Plaintext> &shares,
    const std::vector<Ciphertext<DCRTPoly>> &rands
);

// tcCtx: deterministic powers from the receiver's seeds, randomized OPE, + Rand
// (rands may be empty: no Rand, used by the sender-privacy variant)
std::vector<Ciphertext<DCRTPoly>> opeComp_E(
    FHECTX &tc,
    std::vector<OPESeed> &seeds,
    const std::vector<LiftedOPE> &lifted,
    std::vector<std::vector<Plaintext>> &compPolys,
    const std::vector<Ciphertext<DCRTPoly>> &rands
);

// Cosine FPMT with sender privacy: sum, rotate-and-add with AutE, + Rand
// (compPolys and lifted are those of r * the comparison polynomials, see precompSPE)
Ciphertext<DCRTPoly> opeCompSP_E(
    FHECTX &tc,
    std::vector<OPESeed> &seeds,
    const std::vector<LiftedOPE> &lifted,
    std::vector<std::vector<Plaintext>> &compPolys,
    const PreComputedSPE &sp
);

#endif
