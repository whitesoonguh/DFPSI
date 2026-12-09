#include "cosine/test.h"
#include "core/comm.h"
#include "core/check_e.h"


// It may be moved to test code in the future.

// DFPSI_CHECK (never timed): the outputs must be 0 or 1, and an output may differ from cos > thres only when
// |cos - thres| is within the bound of Theorem 3, sqrt(d) / 2^(n1-2) + d / 2^(2 n1 - 2) + xi / 2^(2 n1 - 1)
// + 1 / 2^(n2 - 2) with n1 = q1, n2 = q2 and xi = p - 2^(2 n1 - 1) + 1 for the plaintext modulus p of dcCtx
static double _thm3Bound(uint32_t dim, uint32_t q1, uint32_t q2, uint64_t p) {
    double xi = (double)p - std::ldexp(1.0, 2 * (int)q1 - 1) + 1.0;
    return std::sqrt((double)dim) / std::ldexp(1.0, (int)q1 - 2) + (double)dim / std::ldexp(1.0, 2 * (int)q1 - 2)
         + xi / std::ldexp(1.0, 2 * (int)q1 - 1) + 1.0 / std::ldexp(1.0, (int)q2 - 2);
}

static double _cosOf(const std::vector<double> &a, const std::vector<double> &b) {
    double s = 0;
    for (size_t i = 0; i < a.size(); i++) { s += a[i] * b[i]; }
    return s;
}

// DFPSI_CHECK (never timed): data[0] is replaced by an item with cos 0.6 to the query, so that the
// check sees a match: data[0] = 0.6 * query + 0.8 * u with u a unit vector orthogonal to query
static void _plantMatchesCos(
    std::vector<std::vector<double>> &data,
    const std::vector<double> &query
) {
    if (data.empty()) { return; }
    const double c = 0.6, s = 0.8;                  // s = sqrt(1 - c^2)
    std::vector<double> u = data[0];
    double proj = _cosOf(u, query);
    for (size_t j = 0; j < u.size(); j++) { u[j] -= proj * query[j]; }
    normalize(u);
    for (size_t j = 0; j < u.size(); j++) { data[0][j] = c * query[j] + s * u[j]; }
}

struct _CosTally {
    double bound = 0;
    size_t items = 0, agree = 0, nonBinary = 0, outside = 0;
    double maxGap = 0;
    void add(double c, double thres, int64_t out) {
        bool want = c > thres;
        items++;
        nonBinary += (out != 0 && out != 1);
        if (want == (out == 1)) { agree++; return; }
        double gap = std::fabs(c - thres);
        maxGap = std::max(maxGap, gap);
        outside += (gap > bound);
    }
    void print(const char *label) const {
        printf("\n=== DFPSI_CHECK: output = 1(cos > thres) up to the bound of Theorem 3 (%.4f) ===\n", bound);
        printf("  %-8s items %zu, agree with cos > thres %zu, disagree %zu (max |cos - thres| %.4f, beyond the bound %zu), "
               "outputs not in {0, 1} %zu   %s\n", label, items, agree, items - agree, maxGap, outside, nonBinary,
               (outside == 0 && nonBinary == 0) ? "ok" : "FAIL");
    }
};

// FPMT (diagonal encoding): output slot i is item i
static void _checkCosFPMT(
    const std::vector<int64_t> &ret,
    const std::vector<std::vector<double>> &data,
    const std::vector<double> &query,
    double thres,
    double bound
) {
    _CosTally tally;
    tally.bound = bound;
    for (size_t i = 0; i < data.size(); i++) { tally.add(_cosOf(data[i], query), thres, ret[i]); }
    tally.print("FPMT");
}

// FPSI (dense encoding): slot k of chunk c is item c * h + (k mod h) against query k / h, h = ringDim / numQuery
static void _checkCosFPSI(
    const std::vector<int64_t> &ret,
    const std::vector<std::vector<double>> &data,
    const std::vector<std::vector<double>> &query,
    double thres,
    uint32_t ringDim,
    double bound
) {
    size_t numQuery = query.size();
    size_t h = ringDim / numQuery;
    _CosTally tally;
    tally.bound = bound;
    for (size_t c = 0; c * h < data.size(); c++) {
        for (size_t k = 0; k < numQuery * h; k++) {
            size_t item = c * h + k % h;
            if (item >= data.size()) { continue; }
            tally.add(_cosOf(data[item], query[k / h]), thres, ret[c * ringDim + k]);
        }
    }
    tally.print("FPSI");
}

// Sender privacy: every slot holds r * (number of matches) with r != 0. The output must be nonzero if an item
// has cos > thres + bound and zero if every item has cos <= thres - bound; otherwise the check is undetermined.
static void _checkCosSP(
    const std::vector<int64_t> &ret,
    uint32_t ringDim,
    const std::vector<std::vector<double>> &data,
    const std::vector<double> &query,
    double thres,
    double bound
) {
    size_t sure = 0, possible = 0, unequal = 0;
    for (const auto &x : data) {
        double c = _cosOf(x, query);
        sure += (c > thres + bound);
        possible += (c > thres - bound);
    }
    for (uint32_t i = 0; i < ringDim; i++) { unequal += (ret[i] != ret[0]); }
    const char *verdict = unequal ? "FAIL"
                        : sure ? (ret[0] != 0 ? "ok" : "FAIL")
                        : possible == 0 ? (ret[0] == 0 ? "ok" : "FAIL") : "undetermined";
    printf("\n=== DFPSI_CHECK: sender privacy output = r * #matches in every slot ===\n");
    printf("  %-8s items with cos > thres + bound %zu, with cos > thres - bound %zu; slot 0 %s, slots differing from "
           "slot 0 %zu   %s\n", "SP", sure, possible, ret[0] ? "nonzero" : "zero", unequal, verdict);
}

void testFPMTCosine(
    uint32_t numItem,
    uint32_t dim,
    uint32_t q1,
    uint32_t q2,
    double thres
) {
    clk::time_point t0, t1;
    double tData, tCtx, tPrecomp, tDB, tQuery, tDist, tOPEPrep, tOPEComp, tFinal;

    std::cout << "<<< Data Generation >>>" << std::endl;
    t0 = clk::now();
    std::vector<double> query = genRandomUnitVectorData(1, dim)[0];
    std::vector<std::vector<double>> data = genRandomUnitVectorData(numItem, dim);
    t1 = clk::now(); tData = ms(t0, t1);

    std::cout << "<<< Context Generation >>>" << std::endl;
    t0 = clk::now();
    DFPSICTX psictx = makeContext(dim, q1, q2, thres, dcCtxBoundPMTDet);
    t1 = clk::now(); tCtx = ms(t0, t1);

    std::cout << "<<< Sender's PreComputation >>>" << std::endl;
    t0 = clk::now();
    PreComputed preComp = sendPrecompCircuit(psictx, numItem);
    t1 = clk::now(); tPrecomp = ms(t0, t1);

    t0 = clk::now();
    std::vector<DiagChunk> sendDB = sendPreparePMTDB(psictx, data);
    t1 = clk::now(); tDB = ms(t0, t1);

    std::cout << "<<< Receiver's Query >>>" << std::endl;
    t0 = clk::now();
    Ciphertext<DCRTPoly> ctQuery = recvPMTQuery(psictx, query);
    t1 = clk::now(); tQuery = ms(t0, t1);

    std::cout << "<<< Sender's Distance Computation >>>" << std::endl;
    t0 = clk::now();
    std::vector<Ciphertext<DCRTPoly>> dists = sendPMTDistComp(
        psictx, sendDB, ctQuery, preComp.shares
    );
    t1 = clk::now(); tDist = ms(t0, t1);

    std::cout << "<<< Receiver's OPE Preparation >>>" << std::endl;
    t0 = clk::now();
    std::vector<OPESeed> seeds = recvOPEPrepare(psictx, dists);
    t1 = clk::now(); tOPEPrep = ms(t0, t1);

    std::cout << "<<< Sender's OPE Computation >>>" << std::endl;
    size_t nSeedCt = 0;
    size_t cSeeds  = serBytesSeeds(seeds, nSeedCt);   // before the sender consumes it
    t0 = clk::now();
    std::vector<Ciphertext<DCRTPoly>> thress = sendOPEComp(psictx, seeds, preComp.compPolys);
    t1 = clk::now(); tOPEComp = ms(t0, t1);

    std::cout << "<<< Receiver's Finalization >>>" << std::endl;
    t0 = clk::now();
    std::vector<int64_t> ret = recvOPERetrieve(psictx, thress);
    t1 = clk::now(); tFinal = ms(t0, t1);
    if (checkEnabled()) { _checkCosFPMT(ret, data, query, thres, _thm3Bound(dim, q1, q2, psictx.dcCtx.modulus)); }

    double online = tQuery + tDist + tOPEPrep + tOPEComp + tFinal;
    printf("\n=== Timing (ms)  numItem=%u dim=%u q1=%u q2=%u thres=%f ===\n",
           numItem, dim, q1, q2, thres);
    printf("  %-28s %10.2f\n", "Data generation",      tData);
    printf("  %-28s %10.2f\n", "Context generation",   tCtx);
    printf("  --- offline ---\n");
    printf("  %-28s %10.2f\n", "Sender precomp circuit", tPrecomp);
    printf("  %-28s %10.2f\n", "Sender DB encode",       tDB);
    printf("  --- online ---\n");
    printf("  %-28s %10.2f\n", "Receiver query",         tQuery);
    printf("  %-28s %10.2f\n", "Sender dist comp",       tDist);
    printf("  %-28s %10.2f\n", "Receiver OPE prepare",   tOPEPrep);
    printf("  %-28s %10.2f\n", "Sender OPE comp",        tOPEComp);
    printf("  %-28s %10.2f\n", "Receiver finalize",      tFinal);
    printf("  %-28s %10.2f\n", "online total",           online);
    printf("  %-28s %10.2f\n", "offline total",          tPrecomp + tDB);

    // ===================== Communication =====================
    CryptoContext<DCRTPoly> ccDC = ctQuery->GetCryptoContext();
    CryptoContext<DCRTPoly> ccTC = thress[0]->GetCryptoContext();

    size_t ctxDC = serBytes(ccDC);
    size_t ctxTC = serBytes(ccTC);

    size_t cQuery  = serBytes(ctQuery);
    size_t cDists  = serBytes(dists);
    size_t cThress = serBytes(thress);

    size_t cSetup  = keyBytes(ccDC) + keyBytes(ccTC) + ctxDC + ctxTC;
    size_t payload = sub(cQuery, ctxDC) + sub(cDists, ctxDC)
                   + sub(cSeeds, ctxTC) + sub(cThress, ctxTC);

    printf("\n=== Communication  numItem=%u dim=%u q1=%u q2=%u thres=%f ===\n",
           numItem, dim, q1, q2, thres);
    printf("  ct counts: query=%d dists=%zu seeds=%zu thress=%zu\n",
           1, dists.size(), nSeedCt, thress.size());
    printf("  per ct:   dcCtx %.3f kB / tcCtx %.3f kB\n",
           kB(cDists / (dists.size() ? dists.size() : 1)),
           kB(cThress / (thress.size() ? thress.size() : 1)));
    printf("  ctx copy: dcCtx %.3f kB / tcCtx %.3f kB\n", kB(ctxDC), kB(ctxTC));
    printf("  --- offline (one-time) ---\n");
    printf("  %-28s %10.3f MB\n", "context + eval keys", MB(cSetup));
    printf("  --- online ---            %10s %10s\n", "raw", "payload");
    printf("  %-28s %10.3f %10.3f MB\n", "1 R->S query",  MB(cQuery),  MB(sub(cQuery, ctxDC)));
    printf("  %-28s %10.3f %10.3f MB\n", "2 S->R dists",  MB(cDists),  MB(sub(cDists, ctxDC)));
    printf("  %-28s %10.3f %10.3f MB\n", "3 R->S seeds",  MB(cSeeds),  MB(sub(cSeeds, ctxTC)));
    printf("  %-28s %10.3f %10.3f MB\n", "4 S->R thress", MB(cThress), MB(sub(cThress, ctxTC)));
    printf("  %-28s %21.3f MB\n", "online payload total", MB(payload));
}


void testFPSICosine(
    uint32_t numItem,
    uint32_t numQuery,
    uint32_t dim,
    uint32_t q1,
    uint32_t q2,
    double thres
) {
    using clk = std::chrono::steady_clock;
    auto ms = [](clk::time_point a, clk::time_point b) {
        return std::chrono::duration<double, std::milli>(b - a).count();
    };
    clk::time_point t0, t1;
    double tData, tCtx, tPrecomp, tDB, tQuery, tDist, tOPEPrep, tOPEComp, tFinal;

    // Data Setup
    std::cout << "<<< Data Generation >>>" << std::endl;
    t0 = clk::now();
    std::vector<std::vector<double>> query = genRandomUnitVectorData(numQuery, dim);
    std::vector<std::vector<double>> data = genRandomUnitVectorData(numItem, dim);
    t1 = clk::now(); tData = ms(t0, t1);

    // CTX Setup
    std::cout << "<<< Context Generation >>>" << std::endl;
    t0 = clk::now();
    DFPSICTX psictx = makeContext(dim, q1, q2, thres, dcCtxBoundPSIDet);
    t1 = clk::now(); tCtx = ms(t0, t1);

    // Sender's Preprocessing
    std::cout << "<<< Sender's PreComputation >>>" << std::endl;
    t0 = clk::now();
    PreComputed preComp = sendPrecompCircuit(psictx, numItem, numQuery);
    t1 = clk::now(); tPrecomp = ms(t0, t1);

    t0 = clk::now();
    std::vector<DenseChunk> sendDB = sendPreparePSIDB(psictx, data, numQuery);
    t1 = clk::now(); tDB = ms(t0, t1);

    // Receiver Encrypt Query ( Receiver --------> Sender)
    std::cout << "<<< Receiver's Query >>>" << std::endl;
    t0 = clk::now();
    std::vector<Ciphertext<DCRTPoly>> ctQuery = recvPSIQuery(psictx, query);
    t1 = clk::now(); tQuery = ms(t0, t1);

    // Sender Computes Distance ( Sender --------> Receiver )
    std::cout << "<<< Sender's Distance Computation >>>" << std::endl;
    t0 = clk::now();
    std::vector<Ciphertext<DCRTPoly>> dists = sendPSIDistComp(
        psictx, sendDB, ctQuery, preComp.shares
    );
    t1 = clk::now(); tDist = ms(t0, t1);

    // Receiver OPE Preparation ( Receiver --------> Sender )
    std::cout << "<<< Receiver's OPE Preparation >>>" << std::endl;
    t0 = clk::now();
    std::vector<OPESeed> seeds = recvOPEPrepare(psictx, dists);
    t1 = clk::now(); tOPEPrep = ms(t0, t1);

    // Sender OPE Computation ( Sender ---------> Receiver )
    std::cout << "<<< Sender's OPE Computation >>>" << std::endl;
    size_t nSeedCt = 0;
    size_t cSeeds  = serBytesSeeds(seeds, nSeedCt);   // before the sender consumes it
    t0 = clk::now();
    std::vector<Ciphertext<DCRTPoly>> thress = sendOPEComp(psictx, seeds, preComp.compPolys);
    t1 = clk::now(); tOPEComp = ms(t0, t1);

    // Receiver Finalization
    std::cout << "<<< Receiver's Finalization >>>" << std::endl;
    t0 = clk::now();
    std::vector<int64_t> ret = recvOPERetrieve(psictx, thress);
    t1 = clk::now(); tFinal = ms(t0, t1);
    if (checkEnabled()) { _checkCosFPSI(ret, data, query, thres, psictx.dcCtx.ringDim, _thm3Bound(dim, q1, q2, psictx.dcCtx.modulus)); }

    double online = tQuery + tDist + tOPEPrep + tOPEComp + tFinal;
    printf("\n=== Timing (ms)  numItem=%u numQuery=%u dim=%u q1=%u q2=%u thres=%f ===\n",
           numItem, numQuery, dim, q1, q2, thres);
    printf("  %-28s %10.2f\n", "Data generation",        tData);
    printf("  %-28s %10.2f\n", "Context generation",     tCtx);
    printf("  --- offline ---\n");
    printf("  %-28s %10.2f\n", "Sender precomp circuit", tPrecomp);
    printf("  %-28s %10.2f\n", "Sender DB encode",       tDB);
    printf("  --- online ---\n");
    printf("  %-28s %10.2f\n", "Receiver query",         tQuery);
    printf("  %-28s %10.2f\n", "Sender dist comp",       tDist);
    printf("  %-28s %10.2f\n", "Receiver OPE prepare",   tOPEPrep);
    printf("  %-28s %10.2f\n", "Sender OPE comp",        tOPEComp);
    printf("  %-28s %10.2f\n", "Receiver finalize",      tFinal);
    printf("  %-28s %10.2f\n", "online total",           online);
    printf("  %-28s %10.2f\n", "offline total",          tPrecomp + tDB);

    // ===================== Communication =====================
    CryptoContext<DCRTPoly> ccDC = ctQuery[0]->GetCryptoContext();
    CryptoContext<DCRTPoly> ccTC = thress[0]->GetCryptoContext();

    size_t ctxDC = serBytes(ccDC);
    size_t ctxTC = serBytes(ccTC);

    size_t cQuery  = serBytes(ctQuery);
    size_t cDists  = serBytes(dists);
    size_t cThress = serBytes(thress);

    size_t cSetup  = keyBytes(ccDC) + keyBytes(ccTC) + ctxDC + ctxTC;
    size_t payload = sub(cQuery, ctxDC) + sub(cDists, ctxDC)
                   + sub(cSeeds, ctxTC) + sub(cThress, ctxTC);

    printf("\n=== Communication  numItem=%u numQuery=%u dim=%u q1=%u q2=%u thres=%f ===\n",
           numItem, numQuery, dim, q1, q2, thres);
    printf("  ct counts: query=%zu dists=%zu seeds=%zu thress=%zu\n",
           ctQuery.size(), dists.size(), nSeedCt, thress.size());
    printf("  per ct:   dcCtx %.3f kB / tcCtx %.3f kB\n",
           kB(cDists / (dists.size() ? dists.size() : 1)),
           kB(cThress / (thress.size() ? thress.size() : 1)));
    printf("  ctx copy: dcCtx %.3f kB / tcCtx %.3f kB\n", kB(ctxDC), kB(ctxTC));
    printf("  --- offline (one-time) ---\n");
    printf("  %-28s %10.3f MB\n", "context + eval keys", MB(cSetup));
    printf("  --- online ---            %10s %10s\n", "raw", "payload");
    printf("  %-28s %10.3f %10.3f MB\n", "1 R->S query",  MB(cQuery),  MB(sub(cQuery, ctxDC)));
    printf("  %-28s %10.3f %10.3f MB\n", "2 S->R dists",  MB(cDists),  MB(sub(cDists, ctxDC)));
    printf("  %-28s %10.3f %10.3f MB\n", "3 R->S seeds",  MB(cSeeds),  MB(sub(cSeeds, ctxTC)));
    printf("  %-28s %10.3f %10.3f MB\n", "4 S->R thress", MB(cThress), MB(sub(cThress, ctxTC)));
    printf("  %-28s %21.3f MB\n", "online payload total", MB(payload));
}



// Sender Privacy
void testFPMTCosineSP(
    uint32_t numItem,
    uint32_t dim,
    uint32_t q1,
    uint32_t q2,
    double thres
) {
    clk::time_point t0, t1;
    double tData, tCtx, tPrecomp, tDB, tQuery, tDist, tOPEPrep, tOPEComp, tFinal;

    std::cout << "<<< Data Generation >>>" << std::endl;
    t0 = clk::now();
    std::vector<double> query = genRandomUnitVectorData(1, dim)[0];
    std::vector<std::vector<double>> data = genRandomUnitVectorData(numItem, dim);
    t1 = clk::now(); tData = ms(t0, t1);
    if (checkEnabled()) { _plantMatchesCos(data, query); }

    std::cout << "<<< Context Generation >>>" << std::endl;
    t0 = clk::now();
    DFPSICTX psictx = makeContext(dim, q1, q2, thres, dcCtxBoundPMTDet, numItem);
    // Now we need rotation keys for tcCtx
    setupLogRotkeys(
       psictx.tcCtx.cc, psictx.tcCtx.sk, psictx.tcCtx.ringDim
    );
    t1 = clk::now(); tCtx = ms(t0, t1);

    std::cout << "<<< Sender's PreComputation >>>" << std::endl;
    t0 = clk::now();
    PreComputed preComp = sendPrecompCircuit(psictx, numItem);
    t1 = clk::now(); tPrecomp = ms(t0, t1);

    t0 = clk::now();
    std::vector<DiagChunk> sendDB = sendPreparePMTDB(psictx, data);
    t1 = clk::now(); tDB = ms(t0, t1);

    std::cout << "<<< Receiver's Query >>>" << std::endl;
    t0 = clk::now();
    Ciphertext<DCRTPoly> ctQuery = recvPMTQuery(psictx, query);
    t1 = clk::now(); tQuery = ms(t0, t1);

    std::cout << "<<< Sender's Distance Computation >>>" << std::endl;
    t0 = clk::now();
    std::vector<Ciphertext<DCRTPoly>> dists = sendPMTDistComp(
        psictx, sendDB, ctQuery, preComp.shares
    );
    t1 = clk::now(); tDist = ms(t0, t1);

    std::cout << "<<< Receiver's OPE Preparation >>>" << std::endl;
    t0 = clk::now();
    std::vector<OPESeed> seeds = recvOPEPrepare(psictx, dists);
    t1 = clk::now(); tOPEPrep = ms(t0, t1);

    std::cout << "<<< Sender's OPE Computation >>>" << std::endl;
    size_t nSeedCt = 0;
    size_t cSeeds  = serBytesSeeds(seeds, nSeedCt);   // before the sender consumes it
    t0 = clk::now();
    Ciphertext<DCRTPoly> thress = sendOPECompSPFPMT(psictx, seeds, preComp.compPolys);
    t1 = clk::now(); tOPEComp = ms(t0, t1);

    std::cout << "<<< Receiver's Finalization >>>" << std::endl;
    t0 = clk::now();
    std::vector<int64_t> ret = recvOPERetrieve(psictx, {thress});
    t1 = clk::now(); tFinal = ms(t0, t1);
    if (checkEnabled()) { _checkCosSP(ret, psictx.tcCtx.ringDim, data, query, thres, _thm3Bound(dim, q1, q2, psictx.dcCtx.modulus)); }

    double online = tQuery + tDist + tOPEPrep + tOPEComp + tFinal;
    printf("\n=== Timing (ms)  numItem=%u dim=%u q1=%u q2=%u thres=%f ===\n",
           numItem, dim, q1, q2, thres);
    printf("  %-28s %10.2f\n", "Data generation",      tData);
    printf("  %-28s %10.2f\n", "Context generation",   tCtx);
    printf("  --- offline ---\n");
    printf("  %-28s %10.2f\n", "Sender precomp circuit", tPrecomp);
    printf("  %-28s %10.2f\n", "Sender DB encode",       tDB);
    printf("  --- online ---\n");
    printf("  %-28s %10.2f\n", "Receiver query",         tQuery);
    printf("  %-28s %10.2f\n", "Sender dist comp",       tDist);
    printf("  %-28s %10.2f\n", "Receiver OPE prepare",   tOPEPrep);
    printf("  %-28s %10.2f\n", "Sender OPE comp",        tOPEComp);
    printf("  %-28s %10.2f\n", "Receiver finalize",      tFinal);
    printf("  %-28s %10.2f\n", "online total",           online);
    printf("  %-28s %10.2f\n", "offline total",          tPrecomp + tDB);

    // ===================== Communication =====================
    CryptoContext<DCRTPoly> ccDC = ctQuery->GetCryptoContext();
    CryptoContext<DCRTPoly> ccTC = thress->GetCryptoContext();

    size_t ctxDC = serBytes(ccDC);
    size_t ctxTC = serBytes(ccTC);

    size_t cQuery  = serBytes(ctQuery);
    size_t cDists  = serBytes(dists);
    size_t cThress = serBytes(thress);

    size_t cSetup  = keyBytes(ccDC) + keyBytes(ccTC) + ctxDC + ctxTC;
    size_t payload = sub(cQuery, ctxDC) + sub(cDists, ctxDC)
                   + sub(cSeeds, ctxTC) + sub(cThress, ctxTC);

    printf("\n=== Communication  numItem=%u dim=%u q1=%u q2=%u thres=%f ===\n",
           numItem, dim, q1, q2, thres);
    printf("  ct counts: query=%d dists=%zu seeds=%zu thress=%zu\n",
           1, dists.size(), nSeedCt, (size_t)1);
    printf("  per ct:   dcCtx %.3f kB / tcCtx %.3f kB\n",
           kB(cDists / (dists.size() ? dists.size() : (size_t)1)),
           kB(cThress / (1 ? 1 : 1)));
    printf("  ctx copy: dcCtx %.3f kB / tcCtx %.3f kB\n", kB(ctxDC), kB(ctxTC));
    printf("  --- offline (one-time) ---\n");
    printf("  %-28s %10.3f MB\n", "context + eval keys", MB(cSetup));
    printf("  --- online ---            %10s %10s\n", "raw", "payload");
    printf("  %-28s %10.3f %10.3f MB\n", "1 R->S query",  MB(cQuery),  MB(sub(cQuery, ctxDC)));
    printf("  %-28s %10.3f %10.3f MB\n", "2 S->R dists",  MB(cDists),  MB(sub(cDists, ctxDC)));
    printf("  %-28s %10.3f %10.3f MB\n", "3 R->S seeds",  MB(cSeeds),  MB(sub(cSeeds, ctxTC)));
    printf("  %-28s %10.3f %10.3f MB\n", "4 S->R thress", MB(cThress), MB(sub(cThress, ctxTC)));
    printf("  %-28s %21.3f MB\n", "online payload total", MB(payload));
}


// Randomized ([HMS25]) versions of the tests above: same steps, with the sender's offline
// randomness and the E functions; DFPSI_CHECK=1 compares against the original functions.
void testFPMTCosineE(
    uint32_t numItem,
    uint32_t dim,
    uint32_t q1,
    uint32_t q2,
    double thres
) {
    clk::time_point t0, t1;
    double tData, tCtx, tPrecomp, tDB, tRand, tQuery, tDist, tOPEPrep, tOPEComp, tFinal;

    std::cout << "<<< Data Generation >>>" << std::endl;
    t0 = clk::now();
    std::vector<double> query = genRandomUnitVectorData(1, dim)[0];
    std::vector<std::vector<double>> data = genRandomUnitVectorData(numItem, dim);
    t1 = clk::now(); tData = ms(t0, t1);

    std::cout << "<<< Context Generation >>>" << std::endl;
    t0 = clk::now();
    DFPSICTX psictx = makeContextE(dim, q1, q2, thres, dcCtxBoundPMT);
    t1 = clk::now(); tCtx = ms(t0, t1);

    std::cout << "<<< Sender's PreComputation >>>" << std::endl;
    t0 = clk::now();
    PreComputed preComp = sendPrecompCircuit(psictx, numItem);
    t1 = clk::now(); tPrecomp = ms(t0, t1);

    t0 = clk::now();
    std::vector<DiagChunk> sendDB = sendPreparePMTDB(psictx, data);
    std::vector<PayloadCoeffs> dbCoeffs = payloadCoeffs(psictx.dcCtx, sendDB);
    t1 = clk::now(); tDB = ms(t0, t1);

    std::cout << "<<< Sender's Randomness (offline) >>>" << std::endl;
    t0 = clk::now();
    PreComputedE preCompE = sendPrecompPMTE(psictx, preComp, dbCoeffs);
    t1 = clk::now(); tRand = ms(t0, t1);

    std::cout << "<<< Sender's DB Lifting >>>" << std::endl;
    t0 = clk::now();
    liftChunkPayloads(psictx.dcCtx, dbCoeffs, preCompE.dcLiftings);
    t1 = clk::now(); tDB += ms(t0, t1);

    std::cout << "<<< Receiver's Query >>>" << std::endl;
    t0 = clk::now();
    Ciphertext<DCRTPoly> ctQuery = recvPMTQuery(psictx, query);
    t1 = clk::now(); tQuery = ms(t0, t1);

    std::cout << "<<< Sender's Distance Computation >>>" << std::endl;
    t0 = clk::now();
    std::vector<Ciphertext<DCRTPoly>> dists = sendPMTDistCompE(
        psictx, preCompE, ctQuery, preComp.shares
    );
    t1 = clk::now(); tDist = ms(t0, t1);

    std::cout << "<<< Receiver's OPE Preparation >>>" << std::endl;
    t0 = clk::now();
    std::vector<OPESeed> seeds = recvOPEPrepare(psictx, dists);
    t1 = clk::now(); tOPEPrep = ms(t0, t1);

    std::cout << "<<< Sender's OPE Computation >>>" << std::endl;
    size_t nSeedCt = 0;
    size_t cSeeds  = serBytesSeeds(seeds, nSeedCt);   // before the sender consumes it
    t0 = clk::now();
    std::vector<Ciphertext<DCRTPoly>> thress = sendOPECompE(psictx, seeds, preCompE, preComp.compPolys);
    t1 = clk::now(); tOPEComp = ms(t0, t1);

    std::cout << "<<< Receiver's Finalization >>>" << std::endl;
    t0 = clk::now();
    std::vector<int64_t> ret = recvOPERetrieve(psictx, thress);
    t1 = clk::now(); tFinal = ms(t0, t1);
    if (checkEnabled()) { _checkCosFPMT(ret, data, query, thres, _thm3Bound(dim, q1, q2, psictx.dcCtx.modulus)); }

    double online = tQuery + tDist + tOPEPrep + tOPEComp + tFinal;
    printf("\n=== Timing (ms)  numItem=%u dim=%u q1=%u q2=%u thres=%f ===\n",
           numItem, dim, q1, q2, thres);
    printf("  %-28s %10.2f\n", "Data generation",      tData);
    printf("  %-28s %10.2f\n", "Context generation",   tCtx);
    printf("  --- offline ---\n");
    printf("  %-28s %10.2f\n", "Sender precomp circuit", tPrecomp);
    printf("  %-28s %10.2f\n", "Sender DB encode",       tDB);
    printf("  %-28s %10.2f\n", "Sender randomness",      tRand);
    printf("  --- online ---\n");
    printf("  %-28s %10.2f\n", "Receiver query",         tQuery);
    printf("  %-28s %10.2f\n", "Sender dist comp",       tDist);
    printf("  %-28s %10.2f\n", "Receiver OPE prepare",   tOPEPrep);
    printf("  %-28s %10.2f\n", "Sender OPE comp",        tOPEComp);
    printf("  %-28s %10.2f\n", "Receiver finalize",      tFinal);
    printf("  %-28s %10.2f\n", "online total",           online);
    printf("  %-28s %10.2f\n", "offline total",          tPrecomp + tDB + tRand);

    // ===================== Communication =====================
    CryptoContext<DCRTPoly> ccDC = ctQuery->GetCryptoContext();
    CryptoContext<DCRTPoly> ccTC = thress[0]->GetCryptoContext();

    size_t ctxDC = serBytes(ccDC);
    size_t ctxTC = serBytes(ccTC);

    size_t cQuery  = serBytes(ctQuery);
    size_t cDists  = serBytes(dists);
    size_t cThress = serBytes(thress);

    size_t cSetup  = keyBytes(ccDC) + keyBytes(ccTC) + ctxDC + ctxTC;
    size_t payload = sub(cQuery, ctxDC) + sub(cDists, ctxDC)
                   + sub(cSeeds, ctxTC) + sub(cThress, ctxTC);

    printf("\n=== Communication  numItem=%u dim=%u q1=%u q2=%u thres=%f ===\n",
           numItem, dim, q1, q2, thres);
    printf("  ct counts: query=%d dists=%zu seeds=%zu thress=%zu\n",
           1, dists.size(), nSeedCt, thress.size());
    printf("  per ct:   dcCtx %.3f kB / tcCtx %.3f kB\n",
           kB(cDists / (dists.size() ? dists.size() : 1)),
           kB(cThress / (thress.size() ? thress.size() : 1)));
    printf("  ctx copy: dcCtx %.3f kB / tcCtx %.3f kB\n", kB(ctxDC), kB(ctxTC));
    printf("  --- offline (one-time) ---\n");
    printf("  %-28s %10.3f MB\n", "context + eval keys", MB(cSetup));
    printf("  %-28s %10.3f MB\n", "public keys (Rand)", MB(sub(serBytes(psictx.dcCtx.pk), ctxDC) + sub(serBytes(psictx.tcCtx.pk), ctxTC)));
    printf("  --- online ---            %10s %10s\n", "raw", "payload");
    printf("  %-28s %10.3f %10.3f MB\n", "1 R->S query",  MB(cQuery),  MB(sub(cQuery, ctxDC)));
    printf("  %-28s %10.3f %10.3f MB\n", "2 S->R dists",  MB(cDists),  MB(sub(cDists, ctxDC)));
    printf("  %-28s %10.3f %10.3f MB\n", "3 R->S seeds",  MB(cSeeds),  MB(sub(cSeeds, ctxTC)));
    printf("  %-28s %10.3f %10.3f MB\n", "4 S->R thress", MB(cThress), MB(sub(cThress, ctxTC)));
    printf("  %-28s %21.3f MB\n", "online payload total", MB(payload));
    printf("  --- randomized gates per returned ciphertext ---\n");
    printGateCountsE("[[a_x]] (dcCtx)", 1, 0, 0, 1);
    printGateCountsE("[[d_x]] (tcCtx)", preCompE.tcLiftings[0].eTildeSum.size(), preCompE.tcLiftings[0].multEPrep.size(), 0, 1);

    if (checkEnabled()) {
        printf("\n=== DFPSI_CHECK: randomized vs deterministic circuit on the same inputs ===\n");
        std::vector<Ciphertext<DCRTPoly>> distsDet = sendPMTDistComp(psictx, sendDB, ctQuery, preComp.shares);
        printCheck("[[a_x]] (dcCtx)", psictx.dcCtx, dists, distsDet);
        printPowerCheck(psictx.tcCtx, seeds, psictx.totalDegree);
        std::vector<Ciphertext<DCRTPoly>> thressDet = sendOPEComp(psictx, seeds, preComp.compPolys);
        printCheck("[[d_x]] (tcCtx)", psictx.tcCtx, thress, thressDet);
    }
}


void testFPSICosineE(
    uint32_t numItem,
    uint32_t numQuery,
    uint32_t dim,
    uint32_t q1,
    uint32_t q2,
    double thres
) {
    using clk = std::chrono::steady_clock;
    auto ms = [](clk::time_point a, clk::time_point b) {
        return std::chrono::duration<double, std::milli>(b - a).count();
    };
    clk::time_point t0, t1;
    double tData, tCtx, tPrecomp, tDB, tRand, tQuery, tDist, tOPEPrep, tOPEComp, tFinal;

    // Data Setup
    std::cout << "<<< Data Generation >>>" << std::endl;
    t0 = clk::now();
    std::vector<std::vector<double>> query = genRandomUnitVectorData(numQuery, dim);
    std::vector<std::vector<double>> data = genRandomUnitVectorData(numItem, dim);
    t1 = clk::now(); tData = ms(t0, t1);

    // CTX Setup
    std::cout << "<<< Context Generation >>>" << std::endl;
    t0 = clk::now();
    DFPSICTX psictx = makeContextE(dim, q1, q2, thres, dcCtxBoundPSI);
    t1 = clk::now(); tCtx = ms(t0, t1);

    // Sender's Preprocessing
    std::cout << "<<< Sender's PreComputation >>>" << std::endl;
    t0 = clk::now();
    PreComputed preComp = sendPrecompCircuit(psictx, numItem, numQuery);
    t1 = clk::now(); tPrecomp = ms(t0, t1);

    t0 = clk::now();
    std::vector<DenseChunk> sendDB = sendPreparePSIDB(psictx, data, numQuery);
    std::vector<PayloadCoeffs> dbCoeffs = payloadCoeffs(psictx.dcCtx, sendDB);
    t1 = clk::now(); tDB = ms(t0, t1);

    std::cout << "<<< Sender's Randomness (offline) >>>" << std::endl;
    t0 = clk::now();
    PreComputedE preCompE = sendPrecompPSIE(psictx, preComp, dbCoeffs);
    t1 = clk::now(); tRand = ms(t0, t1);

    std::cout << "<<< Sender's DB Lifting >>>" << std::endl;
    t0 = clk::now();
    liftChunkPayloads(psictx.dcCtx, dbCoeffs, preCompE.dcLiftings);
    t1 = clk::now(); tDB += ms(t0, t1);

    // Receiver Encrypt Query ( Receiver --------> Sender)
    std::cout << "<<< Receiver's Query >>>" << std::endl;
    t0 = clk::now();
    std::vector<Ciphertext<DCRTPoly>> ctQuery = recvPSIQuery(psictx, query);
    t1 = clk::now(); tQuery = ms(t0, t1);

    // Sender Computes Distance ( Sender --------> Receiver )
    std::cout << "<<< Sender's Distance Computation >>>" << std::endl;
    t0 = clk::now();
    std::vector<Ciphertext<DCRTPoly>> dists = sendPSIDistCompE(
        psictx, preCompE, ctQuery, preComp.shares
    );
    t1 = clk::now(); tDist = ms(t0, t1);

    // Receiver OPE Preparation ( Receiver --------> Sender )
    std::cout << "<<< Receiver's OPE Preparation >>>" << std::endl;
    t0 = clk::now();
    std::vector<OPESeed> seeds = recvOPEPrepare(psictx, dists);
    t1 = clk::now(); tOPEPrep = ms(t0, t1);

    // Sender OPE Computation ( Sender ---------> Receiver )
    std::cout << "<<< Sender's OPE Computation >>>" << std::endl;
    size_t nSeedCt = 0;
    size_t cSeeds  = serBytesSeeds(seeds, nSeedCt);   // before the sender consumes it
    t0 = clk::now();
    std::vector<Ciphertext<DCRTPoly>> thress = sendOPECompE(psictx, seeds, preCompE, preComp.compPolys);
    t1 = clk::now(); tOPEComp = ms(t0, t1);

    // Receiver Finalization
    std::cout << "<<< Receiver's Finalization >>>" << std::endl;
    t0 = clk::now();
    std::vector<int64_t> ret = recvOPERetrieve(psictx, thress);
    t1 = clk::now(); tFinal = ms(t0, t1);
    if (checkEnabled()) { _checkCosFPSI(ret, data, query, thres, psictx.dcCtx.ringDim, _thm3Bound(dim, q1, q2, psictx.dcCtx.modulus)); }

    double online = tQuery + tDist + tOPEPrep + tOPEComp + tFinal;
    printf("\n=== Timing (ms)  numItem=%u numQuery=%u dim=%u q1=%u q2=%u thres=%f ===\n",
           numItem, numQuery, dim, q1, q2, thres);
    printf("  %-28s %10.2f\n", "Data generation",        tData);
    printf("  %-28s %10.2f\n", "Context generation",     tCtx);
    printf("  --- offline ---\n");
    printf("  %-28s %10.2f\n", "Sender precomp circuit", tPrecomp);
    printf("  %-28s %10.2f\n", "Sender DB encode",       tDB);
    printf("  %-28s %10.2f\n", "Sender randomness",      tRand);
    printf("  --- online ---\n");
    printf("  %-28s %10.2f\n", "Receiver query",         tQuery);
    printf("  %-28s %10.2f\n", "Sender dist comp",       tDist);
    printf("  %-28s %10.2f\n", "Receiver OPE prepare",   tOPEPrep);
    printf("  %-28s %10.2f\n", "Sender OPE comp",        tOPEComp);
    printf("  %-28s %10.2f\n", "Receiver finalize",      tFinal);
    printf("  %-28s %10.2f\n", "online total",           online);
    printf("  %-28s %10.2f\n", "offline total",          tPrecomp + tDB + tRand);

    // ===================== Communication =====================
    CryptoContext<DCRTPoly> ccDC = ctQuery[0]->GetCryptoContext();
    CryptoContext<DCRTPoly> ccTC = thress[0]->GetCryptoContext();

    size_t ctxDC = serBytes(ccDC);
    size_t ctxTC = serBytes(ccTC);

    size_t cQuery  = serBytes(ctQuery);
    size_t cDists  = serBytes(dists);
    size_t cThress = serBytes(thress);

    size_t cSetup  = keyBytes(ccDC) + keyBytes(ccTC) + ctxDC + ctxTC;
    size_t payload = sub(cQuery, ctxDC) + sub(cDists, ctxDC)
                   + sub(cSeeds, ctxTC) + sub(cThress, ctxTC);

    printf("\n=== Communication  numItem=%u numQuery=%u dim=%u q1=%u q2=%u thres=%f ===\n",
           numItem, numQuery, dim, q1, q2, thres);
    printf("  ct counts: query=%zu dists=%zu seeds=%zu thress=%zu\n",
           ctQuery.size(), dists.size(), nSeedCt, thress.size());
    printf("  per ct:   dcCtx %.3f kB / tcCtx %.3f kB\n",
           kB(cDists / (dists.size() ? dists.size() : 1)),
           kB(cThress / (thress.size() ? thress.size() : 1)));
    printf("  ctx copy: dcCtx %.3f kB / tcCtx %.3f kB\n", kB(ctxDC), kB(ctxTC));
    printf("  --- offline (one-time) ---\n");
    printf("  %-28s %10.3f MB\n", "context + eval keys", MB(cSetup));
    printf("  %-28s %10.3f MB\n", "public keys (Rand)", MB(sub(serBytes(psictx.dcCtx.pk), ctxDC) + sub(serBytes(psictx.tcCtx.pk), ctxTC)));
    printf("  --- online ---            %10s %10s\n", "raw", "payload");
    printf("  %-28s %10.3f %10.3f MB\n", "1 R->S query",  MB(cQuery),  MB(sub(cQuery, ctxDC)));
    printf("  %-28s %10.3f %10.3f MB\n", "2 S->R dists",  MB(cDists),  MB(sub(cDists, ctxDC)));
    printf("  %-28s %10.3f %10.3f MB\n", "3 R->S seeds",  MB(cSeeds),  MB(sub(cSeeds, ctxTC)));
    printf("  %-28s %10.3f %10.3f MB\n", "4 S->R thress", MB(cThress), MB(sub(cThress, ctxTC)));
    printf("  %-28s %21.3f MB\n", "online payload total", MB(payload));
    printf("  --- randomized gates per returned ciphertext ---\n");
    printGateCountsE("[[a_x]] (dcCtx)", 1, 0, 0, 1);
    printGateCountsE("[[d_x]] (tcCtx)", preCompE.tcLiftings[0].eTildeSum.size(), preCompE.tcLiftings[0].multEPrep.size(), 0, 1);

    if (checkEnabled()) {
        printf("\n=== DFPSI_CHECK: randomized vs deterministic circuit on the same inputs ===\n");
        std::vector<Ciphertext<DCRTPoly>> distsDet = sendPSIDistComp(psictx, sendDB, ctQuery, preComp.shares);
        printCheck("[[a_x]] (dcCtx)", psictx.dcCtx, dists, distsDet);
        printPowerCheck(psictx.tcCtx, seeds, psictx.totalDegree);
        std::vector<Ciphertext<DCRTPoly>> thressDet = sendOPEComp(psictx, seeds, preComp.compPolys);
        printCheck("[[d_x]] (tcCtx)", psictx.tcCtx, thress, thressDet);
    }
}


void testFPMTCosineSPE(
    uint32_t numItem,
    uint32_t dim,
    uint32_t q1,
    uint32_t q2,
    double thres
) {
    clk::time_point t0, t1;
    double tData, tCtx, tPrecomp, tDB, tRand, tQuery, tDist, tOPEPrep, tOPEComp, tFinal;

    std::cout << "<<< Data Generation >>>" << std::endl;
    t0 = clk::now();
    std::vector<double> query = genRandomUnitVectorData(1, dim)[0];
    std::vector<std::vector<double>> data = genRandomUnitVectorData(numItem, dim);
    t1 = clk::now(); tData = ms(t0, t1);
    if (checkEnabled()) { _plantMatchesCos(data, query); }

    std::cout << "<<< Context Generation >>>" << std::endl;
    t0 = clk::now();
    DFPSICTX psictx = makeContextE(dim, q1, q2, thres, dcCtxBoundPMT, numItem);
    // Now we need rotation keys for tcCtx
    setupLogRotkeys(
       psictx.tcCtx.cc, psictx.tcCtx.sk, psictx.tcCtx.ringDim
    );
    t1 = clk::now(); tCtx = ms(t0, t1);

    std::cout << "<<< Sender's PreComputation >>>" << std::endl;
    t0 = clk::now();
    PreComputed preComp = sendPrecompCircuit(psictx, numItem);
    t1 = clk::now(); tPrecomp = ms(t0, t1);

    t0 = clk::now();
    std::vector<DiagChunk> sendDB = sendPreparePMTDB(psictx, data);
    std::vector<PayloadCoeffs> dbCoeffs = payloadCoeffs(psictx.dcCtx, sendDB);
    t1 = clk::now(); tDB = ms(t0, t1);

    std::cout << "<<< Sender's Randomness (offline) >>>" << std::endl;
    t0 = clk::now();
    PreComputedSPE preCompSPE = precompSPE(psictx.tcCtx, preComp.compPolys);
    PreComputedE preCompE = sendPrecompPMTE(psictx, PreComputed{preCompSPE.compPolys, preComp.shares}, dbCoeffs, false);
    t1 = clk::now(); tRand = ms(t0, t1);

    std::cout << "<<< Sender's DB Lifting >>>" << std::endl;
    t0 = clk::now();
    liftChunkPayloads(psictx.dcCtx, dbCoeffs, preCompE.dcLiftings);
    t1 = clk::now(); tDB += ms(t0, t1);

    std::cout << "<<< Receiver's Query >>>" << std::endl;
    t0 = clk::now();
    Ciphertext<DCRTPoly> ctQuery = recvPMTQuery(psictx, query);
    t1 = clk::now(); tQuery = ms(t0, t1);

    std::cout << "<<< Sender's Distance Computation >>>" << std::endl;
    t0 = clk::now();
    std::vector<Ciphertext<DCRTPoly>> dists = sendPMTDistCompE(
        psictx, preCompE, ctQuery, preComp.shares
    );
    t1 = clk::now(); tDist = ms(t0, t1);

    std::cout << "<<< Receiver's OPE Preparation >>>" << std::endl;
    t0 = clk::now();
    std::vector<OPESeed> seeds = recvOPEPrepare(psictx, dists);
    t1 = clk::now(); tOPEPrep = ms(t0, t1);

    std::cout << "<<< Sender's OPE Computation >>>" << std::endl;
    size_t nSeedCt = 0;
    size_t cSeeds  = serBytesSeeds(seeds, nSeedCt);   // before the sender consumes it
    t0 = clk::now();
    Ciphertext<DCRTPoly> thress = sendOPECompSPFPMTE(psictx, seeds, preCompE, preCompSPE, preCompSPE.compPolys);
    t1 = clk::now(); tOPEComp = ms(t0, t1);

    std::cout << "<<< Receiver's Finalization >>>" << std::endl;
    t0 = clk::now();
    std::vector<int64_t> ret = recvOPERetrieve(psictx, {thress});
    t1 = clk::now(); tFinal = ms(t0, t1);
    if (checkEnabled()) { _checkCosSP(ret, psictx.tcCtx.ringDim, data, query, thres, _thm3Bound(dim, q1, q2, psictx.dcCtx.modulus)); }

    double online = tQuery + tDist + tOPEPrep + tOPEComp + tFinal;
    printf("\n=== Timing (ms)  numItem=%u dim=%u q1=%u q2=%u thres=%f ===\n",
           numItem, dim, q1, q2, thres);
    printf("  %-28s %10.2f\n", "Data generation",      tData);
    printf("  %-28s %10.2f\n", "Context generation",   tCtx);
    printf("  --- offline ---\n");
    printf("  %-28s %10.2f\n", "Sender precomp circuit", tPrecomp);
    printf("  %-28s %10.2f\n", "Sender DB encode",       tDB);
    printf("  %-28s %10.2f\n", "Sender randomness",      tRand);
    printf("  --- online ---\n");
    printf("  %-28s %10.2f\n", "Receiver query",         tQuery);
    printf("  %-28s %10.2f\n", "Sender dist comp",       tDist);
    printf("  %-28s %10.2f\n", "Receiver OPE prepare",   tOPEPrep);
    printf("  %-28s %10.2f\n", "Sender OPE comp",        tOPEComp);
    printf("  %-28s %10.2f\n", "Receiver finalize",      tFinal);
    printf("  %-28s %10.2f\n", "online total",           online);
    printf("  %-28s %10.2f\n", "offline total",          tPrecomp + tDB + tRand);

    // ===================== Communication =====================
    CryptoContext<DCRTPoly> ccDC = ctQuery->GetCryptoContext();
    CryptoContext<DCRTPoly> ccTC = thress->GetCryptoContext();

    size_t ctxDC = serBytes(ccDC);
    size_t ctxTC = serBytes(ccTC);

    size_t cQuery  = serBytes(ctQuery);
    size_t cDists  = serBytes(dists);
    size_t cThress = serBytes(thress);

    size_t cSetup  = keyBytes(ccDC) + keyBytes(ccTC) + ctxDC + ctxTC;
    size_t payload = sub(cQuery, ctxDC) + sub(cDists, ctxDC)
                   + sub(cSeeds, ctxTC) + sub(cThress, ctxTC);

    printf("\n=== Communication  numItem=%u dim=%u q1=%u q2=%u thres=%f ===\n",
           numItem, dim, q1, q2, thres);
    printf("  ct counts: query=%d dists=%zu seeds=%zu thress=%zu\n",
           1, dists.size(), nSeedCt, (size_t)1);
    printf("  per ct:   dcCtx %.3f kB / tcCtx %.3f kB\n",
           kB(cDists / (dists.size() ? dists.size() : (size_t)1)),
           kB(cThress / (1 ? 1 : 1)));
    printf("  ctx copy: dcCtx %.3f kB / tcCtx %.3f kB\n", kB(ctxDC), kB(ctxTC));
    printf("  --- offline (one-time) ---\n");
    printf("  %-28s %10.3f MB\n", "context + eval keys", MB(cSetup));
    printf("  %-28s %10.3f MB\n", "public keys (Rand)", MB(sub(serBytes(psictx.dcCtx.pk), ctxDC) + sub(serBytes(psictx.tcCtx.pk), ctxTC)));
    printf("  --- online ---            %10s %10s\n", "raw", "payload");
    printf("  %-28s %10.3f %10.3f MB\n", "1 R->S query",  MB(cQuery),  MB(sub(cQuery, ctxDC)));
    printf("  %-28s %10.3f %10.3f MB\n", "2 S->R dists",  MB(cDists),  MB(sub(cDists, ctxDC)));
    printf("  %-28s %10.3f %10.3f MB\n", "3 R->S seeds",  MB(cSeeds),  MB(sub(cSeeds, ctxTC)));
    printf("  %-28s %10.3f %10.3f MB\n", "4 S->R thress", MB(cThress), MB(sub(cThress, ctxTC)));
    printf("  %-28s %21.3f MB\n", "online payload total", MB(payload));
    printf("  --- randomized gates per returned ciphertext ---\n");
    {
        size_t sums = 0, mults = 0;
        for (const LiftedOPE &lo : preCompE.tcLiftings) { sums += lo.eTildeSum.size(); mults += lo.multEPrep.size(); }
        printGateCountsE("[[a_x]] (dcCtx)", 1, 0, 0, 1);
        printGateCountsE("SP output (tcCtx)", sums, mults, preCompSPE.autRand.size(), 1);
    }

    if (checkEnabled()) {
        printf("\n=== DFPSI_CHECK: randomized vs deterministic circuit on the same inputs ===\n");
        std::vector<Ciphertext<DCRTPoly>> distsDet = sendPMTDistComp(psictx, sendDB, ctQuery, preComp.shares);
        printCheck("[[a_x]] (dcCtx)", psictx.dcCtx, dists, distsDet);
        printPowerCheck(psictx.tcCtx, seeds, psictx.totalDegree);
        // reference: the original SP steps (sum of the chunks, rotate-and-add) on the original OPE
        // outputs, without the final mask; the randomized output must equal r * reference in every slot
        std::vector<Ciphertext<DCRTPoly>> opeDet = sendOPEComp(psictx, seeds, preComp.compPolys);
        Ciphertext<DCRTPoly> sumDet = opeDet[0];
        for (size_t i = 1; i < opeDet.size(); i++) psictx.tcCtx.cc->EvalAddInPlace(sumDet, opeDet[i]);
        for (uint32_t i = 1; i < psictx.tcCtx.ringDim; i <<= 1)
            psictx.tcCtx.cc->EvalAddInPlace(sumDet, psictx.tcCtx.cc->EvalRotate(sumDet, i));
        printScaledCheck("SP output (tcCtx)", psictx.tcCtx, thress, sumDet, preCompSPE.r);
    }
}
