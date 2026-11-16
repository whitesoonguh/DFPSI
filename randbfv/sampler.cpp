#include "sampler.h"

#include <cstring>
#include <sodium.h>

static_assert(crypto_stream_chacha20_NONCEBYTES == sizeof(uint64_t), "ChaCha20 nonce is the 64-bit fill counter");

// 64-bit words from a ChaCha20 keystream (libsodium crypto_stream_chacha20), one stream per thread:
// 256-bit key from OpenFHE's PRNG, nonce = number of the buffer fill
struct _ChaChaWords {
    unsigned char key[crypto_stream_chacha20_KEYBYTES];
    uint64_t nonce = 0;
    std::vector<uint64_t> buf = std::vector<uint64_t>(4096);
    size_t idx = 4096;

    _ChaChaWords() {
        static const int init = sodium_init();     // 0, or 1 if already initialized
        if (init < 0) { throw std::runtime_error("randbfv: sodium_init failed"); }
        PRNG &g = PseudoRandomNumberGenerator::GetPRNG();
        for (size_t i = 0; i < sizeof(key); i += sizeof(uint32_t)) {
            uint32_t w = g();
            std::memcpy(key + i, &w, sizeof(w));
        }
    }
};

uint64_t _randWord() {
    thread_local _ChaChaWords s;
    if (s.idx == s.buf.size()) {
        crypto_stream_chacha20((unsigned char *)s.buf.data(), s.buf.size() * sizeof(uint64_t),
                               (const unsigned char *)&s.nonce, s.key);
        s.nonce++;
        s.idx = 0;
    }
    return s.buf[s.idx++];
}

// Julia round(Int64, x): round to nearest, ties to even
int64_t _roundInt64(double x) {
    double r = std::nearbyint(x);
    if (!(r >= -9223372036854775808.0 && r < 9223372036854775808.0)) {
        throw std::domain_error("randbfv: rounded Gaussian sample does not fit in Int64");
    }
    return (int64_t)r;
}

// Julia searchsortedlast: number of entries <= u
int64_t _searchSortedLast(
    const std::vector<uint64_t> &table,
    uint64_t u
) {
    return (int64_t)(std::upper_bound(table.begin(), table.end(), u) - table.begin());
}


// CDTSampler
CDTSampler::CDTSampler(double center, double sigma) {
    cInt = (int64_t)std::floor(center);
    double cFrac = center - (double)cInt;
    tailLow = _roundInt64(center - CDT_TAILCUT * sigma);
    int64_t tailHigh = _roundInt64(center + CDT_TAILCUT * sigma);

    table.resize(tailHigh - tailLow + 1);
    double cdf = 0.0;
    for (int64_t i = 0; i <= tailHigh - tailLow; i++) {
        double xf = (double)(i + tailLow);
        double rho = std::exp(-M_PI * (xf - cFrac) * (xf - cFrac) / (sigma * sigma)) / sigma;
        cdf += rho;
        table[i] = cdf >= 1 ? UINT64_MAX : (uint64_t)std::nearbyint(cdf * CDT_NORM);
    }
}

int64_t CDTSampler::sample() const {
    return _searchSortedLast(table, _randWord()) + cInt + tailLow;
}


// TwinCDTSampler
// sampler.jl L233-252
std::vector<uint64_t> _computeCdt(double c, double sigma) {
    int64_t tailHi = (int64_t)std::ceil(CDT_TAILCUT * sigma);
    int64_t tailLo = -tailHi;
    int64_t tableSize = tailHi - tailLo + 1;

    std::vector<uint64_t> ret(tableSize);
    double cdf = 0.0;
    for (int64_t i = 0; i < tableSize; i++) {
        double x = (double)(i + tailLo);
        double rho = std::exp(-M_PI * (x - c) * (x - c) / (sigma * sigma)) / sigma;
        cdf += rho;
        ret[i] = cdf >= 1 ? UINT64_MAX : (uint64_t)std::nearbyint(cdf * CDT_NORM);
    }
    return ret;
}

TwinCDTSampler::TwinCDTSampler(double sigma) : sigma(sigma) {
    tables.resize(CDT_BASE);
    guide.resize(CDT_BASE);
    for (int64_t i = 0; i < CDT_BASE; i++) {
        tables[i] = _computeCdt((double)i / CDT_BASE, sigma);
        // guide[i][k] = number of entries <= k * 2^56, guide[i][256] = table size
        guide[i].resize(257);
        for (uint64_t k = 0; k < 256; k++) {
            guide[i][k] = (uint32_t)_searchSortedLast(tables[i], k << 56);
        }
        guide[i][256] = (uint32_t)tables[i].size();
    }
    tailHi = (int64_t)std::ceil(CDT_TAILCUT * sigma);
    tailLo = -tailHi;
}

int64_t TwinCDTSampler::sample(double centre) const {
    return sampleWithWord(centre, _randWord());
}

int64_t TwinCDTSampler::sampleWithWord(double centre, uint64_t u) const {
    double cfloor = std::floor(centre);
    int64_t c0 = (int64_t)std::floor(CDT_BASE * (centre - cfloor));
    int64_t c1 = (int64_t)std::ceil(CDT_BASE * (centre - cfloor));

    // Tables of the two neighbouring grid centres c0/256 <= centre - cfloor <= c1/256
    // c1 = 256 is the table of centre 0 shifted by +1 (fixed w.r.t. HIENAA)
    const std::vector<uint64_t> &t0 = tables[c0 % CDT_BASE];
    const std::vector<uint64_t> &t1 = tables[c1 % CDT_BASE];
    // entries before guide[k] are <= k * 2^56 <= u, entries from guide[k + 1] on are > u
    const std::vector<uint32_t> &g0 = guide[c0 % CDT_BASE];
    uint64_t k = u >> 56;
    int64_t i0 = (int64_t)(std::upper_bound(t0.begin() + g0[k], t0.begin() + g0[k + 1], u) - t0.begin());
    // searchsortedlast on t1 by scanning from i0 (exact since t1 is sorted)
    int64_t i1 = i0;
    while (i1 > 0 && t1[i1 - 1] > u) { i1--; }
    while (i1 < (int64_t)t1.size() && t1[i1] <= u) { i1++; }
    int64_t x0 = i0 + tailLo + c0 / CDT_BASE;
    int64_t x1 = i1 + tailLo + c1 / CDT_BASE;

    if (x0 == x1) { return x0 + (int64_t)cfloor; }

    // Tables disagree: CDF at the exact centre over x = tailLo .. x0
    // (fixed w.r.t. HIENAA L269, which summed up to the table index)
    double cfrac = centre - cfloor;
    double cdf = 0.0;
    for (int64_t x = tailLo; x <= x0; x++) {
        double xf = (double)x;
        cdf += std::exp(-M_PI * (xf - cfrac) * (xf - cfrac) / (sigma * sigma)) / sigma;
    }

    double p = (double)u / CDT_NORM;
    if (p < cdf) { return x0 + (int64_t)cfloor; }
    return x1 + (int64_t)cfloor;
}


// RGSampler: round to nearest, ties to even (see sampler.h for the split above std 2^20)
__int128 sampleRG(double tau) {
    thread_local std::normal_distribution<double> randn(0.0, 1.0);
    PRNG &g = PseudoRandomNumberGenerator::GetPRNG();
    double s = tau / std::sqrt(2.0 * M_PI);
    if (!(s <= std::ldexp(1.0, 120))) {
        throw std::domain_error("randbfv: rounded Gaussian std above 2^120 (Int128 range)");
    }
    if (s <= std::ldexp(1.0, 20)) {
        return (__int128)std::nearbyint(randn(g) * tau / std::sqrt(2.0 * M_PI));
    }

    // number L of lower draws, and s_0^2 = s^2 (1 - sum_{i=1..L} 2^(-38 i))
    int L = 0;
    double rest = 0.0;
    for (double w = s; w > std::ldexp(1.0, 20); w = std::ldexp(w, -19)) {
        L++;
        rest += std::ldexp(1.0, -38 * L);
    }
    double s0 = s * std::sqrt(1.0 - rest);

    // integer parts summed exactly, fractional parts (each in (-1, 1)) in double
    __int128 ip = 0;
    double fp = 0.0;
    for (int i = 0; i <= L; i++) {
        double x = randn(g) * (i == 0 ? s0 : std::ldexp(s, -19 * i));
        double xi = std::trunc(x);
        ip += (__int128)xi;
        fp += x - xi;
    }
    return ip + (__int128)std::nearbyint(fp);
}

static uint64_t _mulMod(uint64_t a, uint64_t b, uint64_t q) {
    return (uint64_t)((unsigned __int128)a * b % q);
}

static uint64_t _pow2Mod(int e, uint64_t q) {
    uint64_t r = 1 % q, b = 2 % q;
    for (; e > 0; e >>= 1) {
        if (e & 1) { r = _mulMod(r, b, q); }
        b = _mulMod(b, b, q);
    }
    return r;
}

// Residue of an integral double x mod q (exact: x = m 2^e with a 53-bit integer m)
static uint64_t _integralMod(double x, uint64_t q) {
    double a = std::fabs(x);
    uint64_t r;
    if (a < std::ldexp(1.0, 63)) {
        r = (uint64_t)a % q;
    }
    else {
        int e;
        double m = std::frexp(a, &e);                   // a = m 2^e, m in [1/2, 1)
        uint64_t mi = (uint64_t)std::ldexp(m, 53);     // a = mi 2^(e - 53), e - 53 >= 11
        r = _mulMod(mi % q, _pow2Mod(e - 53, q), q);
    }
    return (x < 0 && r != 0) ? q - r : r;
}

void sampleRGMod(
    double tau,
    const std::vector<uint64_t> &moduli,
    std::vector<uint64_t> &res
) {
    thread_local std::normal_distribution<double> randn(0.0, 1.0);
    PRNG &g = PseudoRandomNumberGenerator::GetPRNG();
    double s = tau / std::sqrt(2.0 * M_PI);

    // number L of lower draws, and s_0^2 = s^2 (1 - sum_{i=1..L} 2^(-38 i)), as sampleRG
    int L = 0;
    double rest = 0.0;
    for (double w = s; w > std::ldexp(1.0, 20); w = std::ldexp(w, -19)) {
        L++;
        rest += std::ldexp(1.0, -38 * L);
    }
    double s0 = s * std::sqrt(1.0 - rest);

    // integer parts reduced mod each q, fractional parts (each in (-1, 1)) summed in double
    res.assign(moduli.size(), 0);
    double fp = 0.0;
    for (int i = 0; i <= L; i++) {
        double x = randn(g) * (i == 0 ? s0 : std::ldexp(s, -19 * i));
        double xi = std::trunc(x);
        for (size_t k = 0; k < moduli.size(); k++) {
            res[k] = (res[k] + _integralMod(xi, moduli[k])) % moduli[k];
        }
        fp += x - xi;
    }
    double f = std::nearbyint(fp);
    for (size_t k = 0; k < moduli.size(); k++) {
        res[k] = (res[k] + _integralMod(f, moduli[k])) % moduli[k];
    }
}


DCRTPoly toDCRT(
    const std::shared_ptr<DCRTPoly::Params> &params,
    const std::vector<int64_t> &coeffs
) {
    // towers are filled whole, so no zero initialization; |x| < q (liftings, Rand) needs no division
    DCRTPoly ret(params, Format::COEFFICIENT, false);
    std::vector<NativePoly> &towers = ret.GetAllElements();
    for (size_t i = 0; i < towers.size(); i++) {
        const NativeInteger &qi = towers[i].GetModulus();
        int64_t q = (int64_t)qi.ConvertToInt<uint64_t>();
        NativeVector v(coeffs.size(), qi);
        for (size_t j = 0; j < coeffs.size(); j++) {
            int64_t x = coeffs[j];
            int64_t r = (x >= 0 && x < q) ? x : (x < 0 && x >= -q) ? x + q : ((x % q) + q) % q;
            v[j] = NativeInteger((uint64_t)r);
        }
        towers[i].SetValues(std::move(v), Format::COEFFICIENT);
    }
    ret.SetFormat(Format::EVALUATION);
    return ret;
}

DCRTPoly toDCRT(
    const std::shared_ptr<DCRTPoly::Params> &params,
    const std::vector<__int128> &coeffs
) {
    DCRTPoly ret(params, Format::COEFFICIENT, true);
    std::vector<NativePoly> &towers = ret.GetAllElements();
    for (size_t i = 0; i < towers.size(); i++) {
        __int128 q = (__int128)towers[i].GetModulus().ConvertToInt<uint64_t>();
        for (size_t j = 0; j < coeffs.size(); j++) {
            __int128 r = coeffs[j] % q;
            if (r < 0) { r += q; }
            towers[i][j] = NativeInteger((uint64_t)r);
        }
    }
    ret.SetFormat(Format::EVALUATION);
    return ret;
}
