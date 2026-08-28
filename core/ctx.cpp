#include "ctx.h"

FHECTX initParams (
    uint64_t modulus,   // ptxt modulus
    uint32_t depth,     // supported depth
    uint32_t dim,       // dim; need for rotation key
    bool rotKey         // do we need rotation keys?
) {
    CCParams<CryptoContextBFVRNS> params;
    params.SetPlaintextModulus(modulus);
    params.SetMultiplicativeDepth(depth);
    params.SetKeySwitchTechnique(BV);
    params.SetDigitSize(30);
    // For AVX512ifma path in HEXL
    params.SetScalingModSize(50);                  
    // We use noise flooding for security 
    params.SetMultipartyMode(NOISE_FLOODING_MULTIPARTY);

    CryptoContext<DCRTPoly> cc = GenCryptoContext(params);
    cc->Enable(PKE);
    cc->Enable(KEYSWITCH);
    cc->Enable(LEVELEDSHE);
    cc->Enable(ADVANCEDSHE);
    cc->Enable(MULTIPARTY);

    KeyPair<DCRTPoly> keys = cc->KeyGen();
    cc->EvalMultKeyGen(keys.secretKey);

    std::cout << params << std::endl;
    std::cout << "CTXT MODULUS: " 
              << std::log2(cc->GetModulus().ConvertToDouble())
              << "bits" << std::endl;    

    // Make required rotation keys up to the dimension 
    if (rotKey) {
        std::vector<int> rotationFactors(dim-1);
        std::iota(rotationFactors.begin(), rotationFactors.end(), 1);
        cc->EvalRotateKeyGen(keys.secretKey, rotationFactors);
    }

    return FHECTX {
        cc, keys.publicKey, keys.secretKey, 
        cc->GetRingDimension(), modulus, dim
    };
    // Done!
}

// Setup Power Rotation Keys, e.g., 1, 2, 2^2, 2^3, ...
void setupLogRotkeys(
    CryptoContext<DCRTPoly> &cc,
    PrivateKey<DCRTPoly> &sk,
    uint32_t dim
) {
    std::vector<int> rotIndices;
    for (uint32_t i = 1; i < dim; i *=2 ) {
        rotIndices.push_back(i);
    }

    cc->EvalRotateKeyGen(sk, rotIndices);
}