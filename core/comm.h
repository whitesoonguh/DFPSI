#ifndef _CORE_COMM_H
#define _CORE_COMM_H

#include "core/common.h"
#include "core/exp_powers.h"

// include path may need an "openfhe/pke/" prefix depending on the install.
#include "ciphertext-ser.h"
#include "cryptocontext-ser.h"
#include "key/key-ser.h"
#include "scheme/bfvrns/bfvrns-ser.h"
#include <sstream>

using clk = std::chrono::steady_clock;
static inline double ms(clk::time_point a, clk::time_point b) {
    return std::chrono::duration<double, std::milli>(b - a).count();
};    

// MB = 10^6 bytes. The printed label is "MB"
inline double MB(size_t b) { return (double)b / 1.0e6; }
// kB = 10^3 bytes. The printed label is "kB"
inline double kB(size_t b) { return (double)b / 1.0e3; }

inline size_t sub(size_t a, size_t b) { return a > b ? a - b : 0; }

template <typename T>
inline size_t serBytes(const T& obj) {
    std::stringstream ss;
    lbcrypto::Serial::Serialize(obj, ss, lbcrypto::SerType::BINARY);
    return static_cast<size_t>(ss.tellp());
}

inline size_t serBytesSeeds(const std::vector<OPESeed> &seeds, size_t &nCt) {
    std::vector<Ciphertext<DCRTPoly>> flat;
    for (const auto &s : seeds) {
        flat.insert(flat.end(), s.babySeedCts.begin(),  s.babySeedCts.end());
        flat.insert(flat.end(), s.giantSeedCts.begin(), s.giantSeedCts.end());
    }
    nCt = flat.size();
    if (nCt == 0) return 0;
    return serBytes(flat) + 5 * sizeof(uint32_t);
}

inline size_t keyBytes(const CryptoContext<DCRTPoly> &cc) {
    using CCI = lbcrypto::CryptoContextImpl<lbcrypto::DCRTPoly>;
    std::stringstream ss;
    CCI::SerializeEvalMultKey(ss, lbcrypto::SerType::BINARY, cc);
    CCI::SerializeEvalAutomorphismKey(ss, lbcrypto::SerType::BINARY, cc);
    return static_cast<size_t>(ss.tellp());
}

#endif