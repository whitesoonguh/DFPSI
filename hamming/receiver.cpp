#include "fpsi.h"
#include <stdexcept>

namespace hamming {

// Receiver's Behavior
Ciphertext<DCRTPoly> recvPMTQuery(
    DFPSICTX &psictx,
    const std::vector<int64_t> &query
) {
    return _recvPMTQuery(psictx.dcCtx, query);
} 


Ciphertext<DCRTPoly> _recvPMTQuery(
    FHECTX &dcctx,
    const std::vector<int64_t> &query
) {
    uint32_t dim = query.size();    
    std::vector<int64_t> qq = polarEncode(query);
    
    std::vector<int64_t> _tmp(dcctx.ringDim, 0);
    for (uint32_t i = 0; i < dcctx.ringDim; i++) {
        _tmp[i] = qq[i % dim];
    }

    Ciphertext<DCRTPoly> ret = dcctx.cc->Encrypt(
        dcctx.sk, dcctx.cc->MakePackedPlaintext(_tmp)
    );
    return ret;
}

std::vector<Ciphertext<DCRTPoly>> recvPSIQuery(
    DFPSICTX &psictx,
    const std::vector<std::vector<int64_t>> &query    
) {
    return _recvPSIQuery(psictx.dcCtx, query);
} 


std::vector<Ciphertext<DCRTPoly>> _recvPSIQuery(
    FHECTX &dcctx,
    const std::vector<std::vector<int64_t>> &query    
) {
    uint32_t numQuery = query.size();
    if (numQuery == 0) {
        throw std::invalid_argument("FPSI query: numQuery must be positive");
    }
    uint32_t dim = query[0].size();
    uint32_t numRep = dcctx.ringDim / numQuery;     // howMuchPacked

    std::vector<Ciphertext<DCRTPoly>> ret(dim);
    // Warm-up
    { 
        std::vector<int64_t> dummy(dcctx.ringDim, 42);
        (void)dcctx.cc->MakePackedPlaintext(dummy);
    }

    #pragma omp parallel for
    for (uint32_t i = 0; i < dim; i++) {
        std::vector<int64_t> _tmp(dcctx.ringDim, 0);
        for (uint32_t j = 0; j < numQuery; j++) {
            int64_t v = query[j][i] & 1 ? 1 : -1;
            std::fill(_tmp.begin() + j * numRep, _tmp.begin() + (j + 1) * numRep, v);
        }
        Plaintext _ptxt = dcctx.cc->MakePackedPlaintext(_tmp);
        ret[i] = dcctx.cc->Encrypt(dcctx.sk, _ptxt);
    }
    return ret;
}

std::vector<OPESeed> recvOPEPrepare(
    DFPSICTX &psictx,
    const std::vector<Ciphertext<DCRTPoly>> &dists
) {    
    // First Decrypt 
    FHECTX &dcctx = psictx.dcCtx; 
    uint32_t numChunksDC = dists.size();
    uint32_t numTotalElts = numChunksDC * dcctx.ringDim;

    std::vector<int64_t> rawDists(numTotalElts, 0); 
    #pragma omp parallel for
    for (uint32_t i = 0; i < numChunksDC; i++) {
        Plaintext _ptxt;
        dcctx.cc->Decrypt(dcctx.sk, dists[i], &_ptxt);
        _ptxt->SetLength(dcctx.ringDim);
        const std::vector<int64_t> &vals = _ptxt->GetPackedValue();
        std::copy(vals.begin(), vals.end(), rawDists.begin() + i * dcctx.ringDim);
    }

    // Re-Pack and Prepare OPE
    FHECTX &tcctx = psictx.tcCtx;
    uint32_t numChunksTC = (numTotalElts + tcctx.ringDim - 1) / tcctx.ringDim;
    
    std::vector<OPESeed> ret(numChunksTC);
    #pragma omp parallel for
    for (uint32_t i = 0; i < numChunksTC; i++) {
        // Fetch values first 
        uint32_t m = std::min<uint32_t>((i+1) * tcctx.ringDim, numTotalElts);
        std::vector<int64_t> _tmp (
            rawDists.begin() + i * tcctx.ringDim, 
            rawDists.begin() + m
        );
        _tmp.resize(tcctx.ringDim, 0);
        ret[i] = buildSeed(tcctx, _tmp, psictx.totalDegree);
    }
    return ret;
}

std::vector<int64_t> _recvOPERetrieve(
    FHECTX &tcctx,
    const std::vector<Ciphertext<DCRTPoly>> &thress
) {
    uint32_t numTotalElts = tcctx.ringDim * thress.size();

    // Decrypt all and interpret Results
    std::vector<int64_t> ret(numTotalElts, 0);
    #pragma omp parallel for
    for (uint32_t i = 0; i < thress.size(); i++) {
        Plaintext _ptxt;
        tcctx.cc->Decrypt(tcctx.sk, thress[i], &_ptxt);
        _ptxt->SetLength(tcctx.ringDim);
        const std::vector<int64_t> &vals = _ptxt->GetPackedValue();
        std::copy(vals.begin(), vals.end(), ret.begin() + i * tcctx.ringDim);        
    }
    return ret;
}

std::vector<int64_t> recvOPERetrieve(
    DFPSICTX &psictx,
    const std::vector<Ciphertext<DCRTPoly>> &thress
) {
    return _recvOPERetrieve(psictx.tcCtx, thress);
}


} // namespace hamming