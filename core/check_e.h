#ifndef _CORE_CHECK_E_H
#define _CORE_CHECK_E_H

// Correctness checks of the randomized circuits (DFPSI_CHECK=1; never timed)

#include "core/common.h"
#include "core/ctx.h"
#include "core/exp_powers.h"

bool checkEnabled();

// Number of packed slots whose decryptions differ
size_t countDecryptMismatch(
    FHECTX &ctx,
    const std::vector<Ciphertext<DCRTPoly>> &a,
    const std::vector<Ciphertext<DCRTPoly>> &b
);

// max log2 |Err_sk(c)| over the ciphertexts, Err_sk(c) = [c0 + c1 s]_Delta
double maxLog2Error(
    FHECTX &ctx,
    const std::vector<Ciphertext<DCRTPoly>> &cts
);

// label, mismatching slots, max log2|Err|, log2(Delta/2)
void printCheck(
    const char *label,
    FHECTX &ctx,
    const std::vector<Ciphertext<DCRTPoly>> &randomized,
    const std::vector<Ciphertext<DCRTPoly>> &deterministic
);

// max log2|Err| of the OPE powers built from the receiver's seeds against the input bounds of the
// randomized OPE (tcCtxBound: Bbaby, Bgiant), which the PMultE parameters assume
void printPowerCheck(
    FHECTX &tc,
    std::vector<OPESeed> &seeds,
    uint32_t totalDegree
);

// Slots where randomized != r * reference (mod t), for outputs masked by a random scalar r
void printScaledCheck(
    const char *label,
    FHECTX &ctx,
    const Ciphertext<DCRTPoly> &randomized,
    const Ciphertext<DCRTPoly> &reference,
    int64_t r
);

#endif
