#ifndef _UTIL_H
#define _UTIL_H

#include "core/common.h"
#include "randbfv/randbfv.h"

struct FHECTX {
    CryptoContext<DCRTPoly> cc;
    PublicKey<DCRTPoly> pk;
    PrivateKey<DCRTPoly> sk;
    uint32_t ringDim;
    uint64_t modulus;
    uint32_t dim;
    std::shared_ptr<RANDBFVCTX> randbfvCtx;     // randomized BFV (initParamsE only)

    FHECTX() = default;
};  

FHECTX initParams (
    uint64_t modulus,   // ptxt modulus
    uint32_t depth,     // supported depth
    uint32_t dim,       // dim; need for rotation key
    bool rotKey         // do we need rotation keys?
);

// Setup Power Rotation Keys, e.g., 1, 2, 2^2, 2^3, ...
void setupLogRotkeys(
    CryptoContext<DCRTPoly> &cc,
    PrivateKey<DCRTPoly> &sk,
    uint32_t dim
);


#endif 