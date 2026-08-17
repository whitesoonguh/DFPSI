#ifndef _EXP_POWERS_H
#define _EXP_POWERS_H

#include "core/common.h"
#include "core/ctx.h"
#include "core/poly.h"


#define OPE_BSGS_CUTOFF 16
#define OPE_MAX_DEGREE 728

struct OPESeed {
    std::vector<Ciphertext<DCRTPoly>> babySeedCts;
    std::vector<Ciphertext<DCRTPoly>> giantSeedCts;
    uint32_t babyDegree;
    uint32_t giantDegree;
    uint32_t totalDegree;
    uint32_t type;
    uint32_t reqDepth;
};

struct OPEPowers {
    std::vector<Ciphertext<DCRTPoly>> babyPowers;
    std::vector<Ciphertext<DCRTPoly>> giantPowers;
    uint32_t babyDegree;
    uint32_t giantDegree;
    uint32_t totalDegree;
    uint32_t type;
    uint32_t reqDepth;
};

// Some hints for making contexts
uint32_t lkupBabyDegree(uint32_t totalDegree);
uint32_t lkupReqDepth(uint32_t totalDegree);

OPESeed buildSeed (
    FHECTX &ctx,
    const std::vector<int64_t> &payload,
    uint32_t totalDegree
);

OPEPowers buildPowersfromSeed(
    FHECTX &ctx,
    OPESeed &seed
);

#endif 