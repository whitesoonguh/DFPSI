#include "exp_powers.h"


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
    if (totalDegree <= 62) {
        babyDegree = 8;   
    }
    // babyDegree = 12
    else if (totalDegree <= 116) {
        babyDegree = 12;
    }
    // babyDegree = 16
    else if (totalDegree <= 168) {
        babyDegree = 16;
    }
    // babyDegree = 26
    else {
        babyDegree = 26;
    }
    return babyDegree;
}

uint32_t lkupReqDepth(uint32_t totalDegree) {
    uint32_t reqDepth;
    if (totalDegree <= OPE_BSGS_CUTOFF) {
        reqDepth = 0;
    }
    else if (totalDegree <= 62) {
        reqDepth = 1;
    }
    // babyDegree = 12
    else if (totalDegree <= 116) {
        reqDepth = 1;
    }
    // babyDegree = 16
    else if (totalDegree <= 168) {
        reqDepth = 1;
    }
    // babyDegree = 26
    else {
        reqDepth = 2;
    }
    return reqDepth;
}


std::vector<uint32_t> pickExpons(uint32_t babyDegree) {
    switch (babyDegree) {
        case 8: return {1,3,4};
        case 12: return {1,3,5,6};
        case 16: return {1,3,5,7,8};
        case 26: return {1,5,8};
        default: throw std::runtime_error("Unsupported babyDegree");
    }
}



// Seed to make OPE Powers
// Receiver's computation
OPESeed buildSeed (
    FHECTX &ctx,
    const std::vector<int64_t> &payload,
    uint32_t totalDegree
) {
    // Helper
     std::vector<Ciphertext<DCRTPoly>> babyPowers, giantPowers;
     uint32_t babyDegree, giantDegree, type, reqDepth;

    // For small degrees, let's do linear power generation
    if (totalDegree <= OPE_BSGS_CUTOFF) {
        std::vector<std::vector<int64_t>> expons = modSeqExpVec(payload, totalDegree, ctx.modulus);
        std::vector<Ciphertext<DCRTPoly>> babyPowers(totalDegree);
        babyPowers.resize(totalDegree);
        // Make powers
        for (uint32_t i = 0; i < totalDegree; i++) {
            Plaintext _tmp = ctx.cc->MakePackedPlaintext(expons[i]);
            babyPowers[i] = ctx.cc->Encrypt(ctx.sk, _tmp);
        }
        babyDegree = totalDegree;
        giantDegree = 0;
        type = 1;
        reqDepth = 0;
        return OPESeed { 
            babyPowers, giantPowers,
            babyDegree, giantDegree, totalDegree, type, reqDepth
        };
    }
    // Up to 728
    else if (totalDegree <= OPE_MAX_DEGREE) { 
        type = 2;
        babyDegree = lkupBabyDegree(totalDegree);
        reqDepth = lkupReqDepth(totalDegree);
        giantDegree = totalDegree / (babyDegree + 1);
        std::vector<uint32_t> babyExpon = pickExpons(babyDegree);
        // TODO: Customization
        std::vector<uint32_t> giantExpon = pickExpons(babyDegree);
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
            babyDegree, giantDegree, totalDegree, type, reqDepth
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
    uint32_t type = seed.type;
    uint32_t reqDepth = seed.reqDepth;
    // Linear -> Seed itself the OPEPowers
    if (seed.type == 1) {
        return OPEPowers {
            std::move(seed.babySeedCts), std::move(seed.giantSeedCts),
            babyDegree, giantDegree, totalDegree, type, reqDepth
        };
    }
    else if (seed.type == 2) {
        std::vector<uint32_t> expon = pickExpons(babyDegree);
        // std::vector<Ciphertext<DCRTPoly>>
        auto babyPowers = extPowers(ctx, expon, seed.babySeedCts, babyDegree);
        auto giantPowers = extPowers(ctx, expon, seed.giantSeedCts, giantDegree);
        return OPEPowers { 
            babyPowers, giantPowers,
            babyDegree, giantDegree, totalDegree, type, reqDepth
        };        
    }
    else {throw std::runtime_error("invalid OPESeed type"); }
}