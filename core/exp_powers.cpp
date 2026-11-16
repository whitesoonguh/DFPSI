#include "exp_powers.h"
#include <map>
#include <mutex>


// Power maker 
// It automatically finds the extremal postage stamp solution
std::vector<Ciphertext<DCRTPoly>> extPowers(
    FHECTX &ctx,
    const std::vector<uint32_t> &expons,
    const std::vector<Ciphertext<DCRTPoly>> &ctxts,
    uint32_t target
) { 
    // output powers
    std::vector<Ciphertext<DCRTPoly>> powers(target + 1);
    // whether occupied or not
    std::vector<bool> has(target + 1, false);

    // assign inputs first
    for (uint32_t i = 0; i < expons.size(); i++) {
        if (expons[i] <= target) {
            powers[expons[i]] = ctxts[i];
            has[expons[i]] = true;
        }
    }
    // MAXLEVEL: 3; which would not be touched in our application
    for (uint32_t lvl = 0; lvl < 3; lvl++) {
        // which exponents are computable in the current level 
        std::vector<uint32_t> have;
        for (uint32_t k = 1; k <= target; k++) {
            if (has[k]) { have.push_back(k); }
        }
        if (have.size() == target) { break; } // Done!
        
        // Mark which exp can be computed
        std::vector<std::pair<uint32_t, uint32_t>> todo;
        std::vector<bool> mark(target + 1, false);
        for (uint32_t i = 0; i < have.size(); i++) {
            for (uint32_t j = i; j < have.size(); j++) {
                uint32_t e = have[i] + have[j];
                // Don't need to handle this case
                if (e > target || has[e] || mark[e]) { continue; }
                // we can compute e at the expense of 1 depth
                mark[e] = true;
                todo.push_back({have[i], have[j]});
            }
        }
        // Make powers
        for (auto &t : todo) {
            uint32_t e = t.first + t.second;
            powers[e] = (t.first == t.second) 
                ? ctx.cc->EvalSquare(powers[t.first]) 
                : ctx.cc->EvalMult(powers[t.first], powers[t.second]);
            has[e] = true;
        }
    }
    std::vector<Ciphertext<DCRTPoly>> ret(target);
    for (uint32_t k = 1; k <= target; k++) {ret[k-1] = powers[k];}
    return ret;
}

uint32_t lkupBabyDegree(uint32_t totalDegree) {
    uint32_t babyDegree;
    if (totalDegree <= 80) {
        babyDegree = 8;   
    }
    // babyDegree = 12
    else if (totalDegree <= 168) {
        babyDegree = 12;
    }
    // babyDegree = 16
    else if (totalDegree <= 288) {
        babyDegree = 16;
    }
    // babyDegree = 26
    else {
        babyDegree = 26;
    }
    return babyDegree;
}

uint32_t lkupReqDepth(uint32_t totalDegree) {
    return opePlan(totalDegree).reqDepth;
}


// Extremal postage-stamp bases of Table 7 (babyDegree -> seeds generating x^1 .. x^babyDegree)
std::vector<uint32_t> pickExpons(uint32_t babyDegree) {
    switch (babyDegree) {
        case 8: return {1,3,4};
        case 12: return {1,3,5,6};
        case 16: return {1,3,5,7,8};
        case 26: return {1,5,8};
        default: throw std::runtime_error("Unsupported babyDegree");
    }
}

uint32_t extPowersDepth(
    const std::vector<uint32_t> &expons,
    uint32_t target
) {
    std::vector<bool> has(target + 1, false);
    for (uint32_t e : expons) {
        if (e <= target) { has[e] = true; }
    }
    uint32_t depth = 0;
    for (uint32_t lvl = 0; lvl <= 3; lvl++) {
        std::vector<uint32_t> have;
        for (uint32_t k = 1; k <= target; k++) {
            if (has[k]) { have.push_back(k); }
        }
        if (have.size() == target) { return depth; }
        if (lvl == 3) { break; }
        std::vector<bool> mark(target + 1, false);
        for (size_t i = 0; i < have.size(); i++) {
            for (size_t j = i; j < have.size(); j++) {
                uint32_t e = have[i] + have[j];
                if (e > target || has[e] || mark[e]) { continue; }
                mark[e] = true;
                depth = lvl + 1;
            }
        }
        for (uint32_t k = 1; k <= target; k++) {
            if (mark[k]) { has[k] = true; }
        }
    }
    return UINT32_MAX;
}

// Fewest seeds generating x^1 .. x^target within maxDepth levels of extPowers: the Table 7 basis
// when target is its babyDegree, otherwise the lexicographically first smallest set
static std::vector<uint32_t> _minExpons(uint32_t target, uint32_t maxDepth) {
    if (target == 0) { return {}; }
    for (uint32_t b : {8u, 12u, 16u, 26u}) {
        if (target == b && extPowersDepth(pickExpons(b), b) <= maxDepth) { return pickExpons(b); }
    }
    static std::mutex mtx;
    static std::map<std::pair<uint32_t, uint32_t>, std::vector<uint32_t>> cache;
    std::lock_guard<std::mutex> lock(mtx);
    auto it = cache.find({target, maxDepth});
    if (it != cache.end()) { return it->second; }
    // 1 is never a sum of two exponents, so every basis contains it
    for (uint32_t size = 1; size <= target; size++) {
        std::vector<uint32_t> idx(size);
        for (uint32_t i = 0; i < size; i++) { idx[i] = i + 1; }
        while (true) {
            if (extPowersDepth(idx, target) <= maxDepth) {
                cache[{target, maxDepth}] = idx;
                return idx;
            }
            // next combination of size-1 elements from 2..target after the fixed 1
            int32_t p = (int32_t)size - 1;
            while (p >= 1 && idx[p] == target - (size - 1 - p)) { p--; }
            if (p < 1) { break; }
            idx[p]++;
            for (uint32_t q = p + 1; q < size; q++) { idx[q] = idx[q - 1] + 1; }
        }
    }
    throw std::runtime_error("no seed set for the OPE powers");
}

// BSGS of degree totalDegree: chunks of lkupBabyDegree + 1 coefficients (Table 7 bucket), and only
// the seeds of the powers the evaluation uses: baby powers x^1 .. x^min(babyDegree, totalDegree) and
// giant powers 1 .. totalDegree / (babyDegree + 1), each within the depth of the Table 7 basis
OPEPlan opePlan(uint32_t totalDegree) {
    OPEPlan p;
    p.babyDegree = lkupBabyDegree(totalDegree);
    p.babyTarget = std::min(p.babyDegree, totalDegree);
    p.giantDegree = totalDegree / (p.babyDegree + 1);
    uint32_t maxDepth = extPowersDepth(pickExpons(p.babyDegree), p.babyDegree);
    p.babyExpons = _minExpons(p.babyTarget, maxDepth);
    p.giantExpons = _minExpons(p.giantDegree, maxDepth);
    uint32_t dBaby = extPowersDepth(p.babyExpons, p.babyTarget);
    uint32_t dGiant = p.giantDegree ? extPowersDepth(p.giantExpons, p.giantDegree) : 0;
    p.reqDepth = std::max(dBaby, dGiant) + (p.giantDegree ? 1 : 0);
    return p;
}



// Seed to make OPE Powers
// Receiver's computation
OPESeed buildSeed (
    FHECTX &ctx,
    const std::vector<int64_t> &payload,
    uint32_t totalDegree
) {
     uint32_t babyDegree, giantDegree, reqDepth;

    // Up to 728
    if (totalDegree <= OPE_MAX_DEGREE) { 
        OPEPlan plan = opePlan(totalDegree);
        babyDegree = plan.babyDegree;
        reqDepth = plan.reqDepth;
        giantDegree = plan.giantDegree;
        std::vector<uint32_t> babyExpon = plan.babyExpons;
        std::vector<uint32_t> giantExpon = plan.giantExpons;
        // Multiply by the giant step size
        for (auto &v : giantExpon) {
            v *= (babyDegree + 1);
        }
        std::vector<Ciphertext<DCRTPoly>>babyCts(babyExpon.size());
        std::vector<Ciphertext<DCRTPoly>>giantCts(giantExpon.size());

        for (uint32_t i = 0; i < babyExpon.size(); i++) {
            std::vector<int64_t> _tmp = modExpVec(payload, babyExpon[i], ctx.modulus);
            babyCts[i] = ctx.cc->Encrypt(
                ctx.sk, ctx.cc->MakePackedPlaintext(_tmp)
            );
        }
        for (uint32_t i = 0; i < giantExpon.size(); i++) {
            std::vector<int64_t> _tmp = modExpVec(payload, giantExpon[i], ctx.modulus);
            giantCts[i] = ctx.cc->Encrypt(
                ctx.sk, ctx.cc->MakePackedPlaintext(_tmp)
            );
        }        
        return OPESeed { 
            babyCts, giantCts,
            babyDegree, giantDegree, totalDegree, reqDepth
        };        
    }
    else { throw std::runtime_error("Too large total degree..."); }
}


// Recover Powers from seeds
// Sender's Computation
OPEPowers buildPowersfromSeed(
    FHECTX &ctx,
    OPESeed &seed
) {
    uint32_t babyDegree = seed.babyDegree;
    uint32_t giantDegree = seed.giantDegree;
    uint32_t totalDegree = seed.totalDegree;
    uint32_t reqDepth = seed.reqDepth;
    OPEPlan plan = opePlan(totalDegree);
    auto babyPowers = extPowers(ctx, plan.babyExpons, seed.babySeedCts, plan.babyTarget);
    auto giantPowers = extPowers(ctx, plan.giantExpons, seed.giantSeedCts, giantDegree);
    return OPEPowers { 
        babyPowers, giantPowers,
        babyDegree, giantDegree, totalDegree, reqDepth
    };        
}