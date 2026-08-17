#ifndef _POLY_EVAL_H
#define _POLY_EVAL_H

#include "core/common.h"
#include "core/ctx.h"
#include "core/exp_powers.h"


Ciphertext<DCRTPoly> PolyEvalOPE (
    FHECTX &ctx,
    const OPEPowers &powers,
    std::vector<Plaintext> &coeffs
);


#endif