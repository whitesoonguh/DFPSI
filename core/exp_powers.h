#ifndef _EXP_POWERS_H
#define _EXP_POWERS_H

#include "core/common.h"
#include "core/ctx.h"
#include "core/poly.h"


#define OPE_MAX_DEGREE 728

struct OPESeed {
    std::vector<Ciphertext<DCRTPoly>> babySeedCts;
    std::vector<Ciphertext<DCRTPoly>> giantSeedCts;
    uint32_t babyDegree;
    uint32_t giantDegree;
    uint32_t totalDegree;
    uint32_t reqDepth;
};

struct OPEPowers {
    std::vector<Ciphertext<DCRTPoly>> babyPowers;
    std::vector<Ciphertext<DCRTPoly>> giantPowers;
    uint32_t babyDegree;
    uint32_t giantDegree;
    uint32_t totalDegree;
    uint32_t reqDepth;
};

// Some hints for making contexts
uint32_t lkupBabyDegree(uint32_t totalDegree);
uint32_t lkupReqDepth(uint32_t totalDegree);

// Seeds of the BSGS powers of one degree (buildSeed, buildPowersfromSeed and the bounds)
struct OPEPlan {
    uint32_t babyDegree;                // chunk size - 1 (Table 7 bucket)
    uint32_t babyTarget;                // highest baby power used: min(babyDegree, totalDegree)
    uint32_t giantDegree;               // giant powers used: x^{k (b+1)}, k = 1 .. giantDegree
    std::vector<uint32_t> babyExpons;   // seeds of x^1 .. x^babyTarget
    std::vector<uint32_t> giantExpons;  // seeds of giant powers 1 .. giantDegree, in units of b + 1
    uint32_t reqDepth;
};
OPEPlan opePlan(uint32_t totalDegree);

// Depth of the powers 1..target that extPowers builds from seeds at expons (UINT32_MAX: not reached)
uint32_t extPowersDepth(const std::vector<uint32_t> &expons, uint32_t target);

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