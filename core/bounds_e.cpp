#include "bounds_e.h"
#include "core/exp_powers.h"

DcCtxBounds dcCtxBoundPMT(
    const BoundParams &bp,
    uint32_t dim
) {
    DcCtxBounds ret;
    // rotations of the receiver's query with public indices: no server input,
    // so the high-probability key-switching bound applies
    ret.Bin = boundFresh(bp) + boundKeySwitch(bp);
    // sum of dim PMultE; the share is a PAdd
    ret.Bout = boundPMultSum(bp, ret.Bin, dim);
    return ret;
}

DcCtxBounds dcCtxBoundPSI(
    const BoundParams &bp,
    uint32_t dim
) {
    DcCtxBounds ret;
    ret.Bin = boundFresh(bp);
    ret.Bout = boundPMultSum(bp, ret.Bin, dim);
    return ret;
}

// Powers are deterministic products of the receiver's seeds (no server input). Their bound is the
// input bound B of the PMultE gates ([HMS25] Lemma 8 needs ||e||_inf <= B), so it uses the worst-case
// expansion factor n of [HMS25] Table 1; OpenFHE's 2 sqrt(n) estimate was exceeded by measured powers
// (DFPSI_CHECK prints the measured power errors against these bounds). From the second level on, the
// relinearization digits depend on the relinearization key error through the earlier levels, so the
// key switching uses the worst-case bound B_prod of [HMS25] Table 1
double _boundPowers(
    const BoundParams &bp,
    uint32_t depth
) {
    double expansion = (double)bp.ringDim;
    double B = boundFresh(bp);
    for (uint32_t l = 0; l < depth; l++) {
        B = boundMult(bp, B, B, expansion, boundProd(bp));
    }
    return B;
}

TcCtxBounds tcCtxBound(
    const BoundParams &bp,
    uint32_t totalDegree
) {
    TcCtxBounds ret;
    // powers built by extPowers from the receiver's seeds (opePlan, as buildSeed)
    OPEPlan plan = opePlan(totalDegree);
    uint32_t babyDegree = plan.babyDegree;
    uint32_t giantDegree = plan.giantDegree;
    ret.Bbaby = _boundPowers(bp, extPowersDepth(plan.babyExpons, plan.babyTarget));
    ret.Bgiant = _boundPowers(bp, giantDegree ? extPowersDepth(plan.giantExpons, giantDegree) : 0);
    ret.Bin = boundPMultSum(bp, ret.Bbaby, babyDegree);
    ret.Bout = ret.Bin + giantDegree * std::max(
        boundMultE(bp, ret.Bin, ret.Bgiant), boundPMultSum(bp, ret.Bgiant, 1)
    );
    return ret;
}

TcCtxBoundsSP tcCtxBoundSP(
    const BoundParams &bp,
    uint32_t totalDegree,
    uint32_t numChunks
) {
    TcCtxBoundsSP ret;
    ret.Bsum = numChunks * tcCtxBound(bp, totalDegree).Bout;
    double B = ret.Bsum;
    // ret += AutE(ret)
    for (uint32_t i = 1; i < bp.ringDim; i <<= 1) {
        B = B + boundAut(bp, B + bp.Brand);
    }
    ret.Bout = B;
    return ret;
}


double boundPMultDet(
    const BoundParams &bp,
    double B
) {
    return (double)bp.ringDim * (double)(bp.modulus / 2) * B;
}

DcCtxBounds dcCtxBoundPMTDet(
    const BoundParams &bp,
    uint32_t dim
) {
    DcCtxBounds ret;
    ret.Bin = boundFresh(bp) + boundKeySwitch(bp);
    ret.Bout = dim * boundPMultDet(bp, ret.Bin);
    return ret;
}

DcCtxBounds dcCtxBoundPSIDet(
    const BoundParams &bp,
    uint32_t dim
) {
    DcCtxBounds ret;
    ret.Bin = boundFresh(bp);
    ret.Bout = dim * boundPMultDet(bp, ret.Bin);
    return ret;
}

// The giant-step products carry the sender's coefficients: worst-case expansion n and key switching
TcCtxBounds tcCtxBoundDet(
    const BoundParams &bp,
    uint32_t totalDegree
) {
    TcCtxBounds ret;
    OPEPlan plan = opePlan(totalDegree);
    uint32_t babyDegree = plan.babyDegree;
    uint32_t giantDegree = plan.giantDegree;
    ret.Bbaby = _boundPowers(bp, extPowersDepth(plan.babyExpons, plan.babyTarget));
    ret.Bgiant = _boundPowers(bp, giantDegree ? extPowersDepth(plan.giantExpons, giantDegree) : 0);
    ret.Bin = babyDegree * boundPMultDet(bp, ret.Bbaby);
    ret.Bout = ret.Bin + giantDegree * std::max(
        boundMult(bp, ret.Bin, ret.Bgiant, (double)bp.ringDim, boundProd(bp)), boundPMultDet(bp, ret.Bgiant)
    );
    return ret;
}

// Rotations of data-dependent ciphertexts: worst-case key switching; r is a constant polynomial
TcCtxBoundsSP tcCtxBoundSPDet(
    const BoundParams &bp,
    uint32_t totalDegree,
    uint32_t numChunks
) {
    TcCtxBoundsSP ret;
    ret.Bsum = numChunks * tcCtxBoundDet(bp, totalDegree).Bout;
    double B = ret.Bsum;
    for (uint32_t i = 1; i < bp.ringDim; i <<= 1) {
        B = B + (B + boundProd(bp));
    }
    ret.Bout = (double)(bp.modulus / 2) * B;
    return ret;
}
