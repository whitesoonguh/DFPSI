#include "hamming/test.h"
#include "core/check_e.h"

// DFPSI_CHECK (never timed): items within the threshold planted at data[0], data[1] (HD 0, thres - 1)
// and a non-match at data[2] (HD thres); the index-only outputs must be 0 exactly on HD < thres
static void _plantMatches(
    std::vector<std::vector<int64_t>> &data,
    const std::vector<int64_t> &query,
    uint32_t thres
) {
    const uint32_t hd[3] = {0, thres - 1, thres};
    for (uint32_t k = 0; k < 3 && k < data.size(); k++) {
        data[k] = query;
        for (uint32_t i = 0; i < hd[k] && i < query.size(); i++) { data[k][i] ^= 1; }
    }
}

static uint32_t _hd(const std::vector<int64_t> &a, const std::vector<int64_t> &b) {
    uint32_t ret = 0;
    for (size_t i = 0; i < a.size(); i++) { ret += (uint32_t)((a[i] ^ b[i]) & 1); }
    return ret;
}

static void _printMatchCheck(const char *label, size_t within, size_t zeros, size_t wrong) {
    printf("\n=== DFPSI_CHECK: index-only output = 0 iff HD < thres ===\n");
    printf("  %-8s items within thres %zu, zero outputs %zu, wrong items %zu   %s\n",
           label, within, zeros, wrong, wrong ? "FAIL" : "ok");
}

// FPMT (diagonal encoding): output slot i is item i
static void _checkMatchesFPMT(
    const std::vector<int64_t> &ret,
    const std::vector<std::vector<int64_t>> &data,
    const std::vector<int64_t> &query,
    uint32_t thres
) {
    size_t within = 0, zeros = 0, wrong = 0;
    for (size_t i = 0; i < data.size(); i++) {
        bool m = _hd(data[i], query) < thres;
        bool z = ret[i] == 0;
        within += m; zeros += z; wrong += (m != z);
    }
    _printMatchCheck("FPMT", within, zeros, wrong);
}

// FPSI (dense encoding, ringDim / numQuery items per chunk): slot k of chunk c is item
// c * h + (k mod h) against query k / h, h = ringDim / numQuery
static void _checkMatchesFPSI(
    const std::vector<int64_t> &ret,
    const std::vector<std::vector<int64_t>> &data,
    const std::vector<std::vector<int64_t>> &query,
    uint32_t thres,
    uint32_t ringDim
) {
    size_t numQuery = query.size();
    size_t h = ringDim / numQuery;
    size_t within = 0, zeros = 0, wrong = 0;
    for (size_t c = 0; c * h < data.size(); c++) {
        for (size_t k = 0; k < numQuery * h; k++) {
            size_t item = c * h + k % h;
            if (item >= data.size()) { continue; }
            bool m = _hd(data[item], query[k / h]) < thres;
            bool z = ret[c * ringDim + k] == 0;
            within += m; zeros += z; wrong += (m != z);
        }
    }
    _printMatchCheck("FPSI", within, zeros, wrong);
}

// Sender privacy, untimed reference: the original SP steps (sum of the chunks, rotate-and-add) on the
// original OPE outputs, without the final mask r
static Ciphertext<DCRTPoly> _spUnmasked(
    DFPSICTX &psictx,
    std::vector<OPESeed> &seeds,
    std::vector<std::vector<Plaintext>> &compPolys
) {
    std::vector<Ciphertext<DCRTPoly>> ope = sendOPEComp(psictx, seeds, compPolys);
    Ciphertext<DCRTPoly> sum = ope[0];
    for (size_t i = 1; i < ope.size(); i++) psictx.tcCtx.cc->EvalAddInPlace(sum, ope[i]);
    for (uint32_t i = 1; i < psictx.tcCtx.ringDim; i <<= 1)
        psictx.tcCtx.cc->EvalAddInPlace(sum, psictx.tcCtx.cc->EvalRotate(sum, i));
    return sum;
}

// Sender privacy: the unmasked sum must be #{x : HD(x, y) < thres} mod p in every slot, and the output
// (r times it, r != 0) equal in all slots and nonzero iff the count is nonzero mod p
static void _checkMatchesSP(
    const std::vector<int64_t> &ret,
    const std::vector<int64_t> &unmasked,
    uint32_t ringDim,
    const std::vector<std::vector<int64_t>> &data,
    const std::vector<int64_t> &query,
    uint32_t thres,
    uint64_t p
) {
    size_t within = 0, unequal = 0, wrongSum = 0;
    for (const auto &x : data) { within += _hd(x, query) < thres; }
    int64_t want = (int64_t)downToSint((uint64_t)(within % p), p);
    for (uint32_t i = 0; i < ringDim; i++) {
        unequal += (ret[i] != ret[0]);
        wrongSum += (unmasked[i] != want);
    }
    bool ok = !unequal && !wrongSum && ((ret[0] != 0) == (within % p != 0));
    printf("\n=== DFPSI_CHECK: sender privacy output = r * #(HD < thres) in every slot ===\n");
    printf("  %-8s items within thres %zu; unmasked sum slots != count %zu; output slot 0 %s, slots differing "
           "from slot 0 %zu   %s\n", "SP", within, wrongSum, ret[0] ? "nonzero" : "zero", unequal, ok ? "ok" : "FAIL");
}

// It may be moved to test code in the future.
void testFPMTHamming(
    uint32_t numItem,
    uint32_t dim,
    uint32_t thres
) {
    clk::time_point t0, t1;
    double tData, tCtx, tPrecomp, tDB, tQuery, tDist, tOPEPrep, tOPEComp, tFinal;

    std::cout << "<<< Data Generation >>>" << std::endl;
    t0 = clk::now();
    std::vector<int64_t> query = genRandomBinaryData(1, dim)[0];
    std::vector<std::vector<int64_t>> data = genRandomBinaryData(numItem, dim);
    t1 = clk::now(); tData = ms(t0, t1);
    if (checkEnabled()) { _plantMatches(data, query, thres); }

    std::cout << "<<< Context Generation >>>" << std::endl;
    t0 = clk::now();
    DFPSICTX psictx = makeContext(65537, dim, thres, dcCtxBoundPMTDet);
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
    t0 = clk::now();
    std::vector<Ciphertext<DCRTPoly>> thress = sendOPEComp(psictx, seeds, preComp.compPolys);
    t1 = clk::now(); tOPEComp = ms(t0, t1);

    std::cout << "<<< Receiver's Finalization >>>" << std::endl;
    t0 = clk::now();
    std::vector<int64_t> ret = recvOPERetrieve(psictx, thress);
    t1 = clk::now(); tFinal = ms(t0, t1);
    if (checkEnabled()) { _checkMatchesFPMT(ret, data, query, thres); }

    double online = tQuery + tDist + tOPEPrep + tOPEComp + tFinal;
    printf("\n=== Timing (ms)  numItem=%u dim=%u thres=%u ===\n", numItem, dim, thres);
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

    size_t nSeedCt = 0;
    size_t cQuery  = serBytes(ctQuery);
    size_t cDists  = serBytes(dists);
    size_t cSeeds  = serBytesSeeds(seeds, nSeedCt);
    size_t cThress = serBytes(thress);

    size_t cSetup  = keyBytes(ccDC) + keyBytes(ccTC) + ctxDC + ctxTC;
    size_t payload = sub(cQuery, ctxDC) + sub(cDists, ctxDC)
                   + sub(cSeeds, ctxTC) + sub(cThress, ctxTC);

    printf("\n=== Communication  numItem=%u dim=%u thres=%u ===\n", numItem, dim, thres);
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


void testFPSIHamming(
    uint32_t numItem,
    uint32_t numQuery,
    uint32_t dim,
    uint32_t thres
) {
    clk::time_point t0, t1;
    double tData, tCtx, tPrecomp, tDB, tQuery, tDist, tOPEPrep, tOPEComp, tFinal;

    // Data Setup
    std::cout << "<<< Data Generation >>>" << std::endl;
    t0 = clk::now();
    std::vector<std::vector<int64_t>> query = genRandomBinaryData(numQuery, dim);
    std::vector<std::vector<int64_t>> data = genRandomBinaryData(numItem, dim);
    t1 = clk::now(); tData = ms(t0, t1);
    if (checkEnabled()) { _plantMatches(data, query[0], thres); }

    // CTX Setup
    std::cout << "<<< Context Generation >>>" << std::endl;
    t0 = clk::now();
    DFPSICTX psictx = makeContext(65537, dim, thres, dcCtxBoundPSIDet);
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
    t0 = clk::now();
    std::vector<Ciphertext<DCRTPoly>> thress = sendOPEComp(psictx, seeds, preComp.compPolys);
    t1 = clk::now(); tOPEComp = ms(t0, t1);


    // Receiver Finalization
    std::cout << "<<< Receiver's Finalization >>>" << std::endl;
    t0 = clk::now();
    std::vector<int64_t> ret = recvOPERetrieve(psictx, thress);
    t1 = clk::now(); tFinal = ms(t0, t1);
    if (checkEnabled()) { _checkMatchesFPSI(ret, data, query, thres, psictx.dcCtx.ringDim); }

    double online = tQuery + tDist + tOPEPrep + tOPEComp + tFinal;
    printf("\n=== Timing (ms)  numItem=%u numQuery=%u dim=%u thres=%u ===\n",
           numItem, numQuery, dim, thres);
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

    size_t nSeedCt = 0;
    size_t cQuery  = serBytes(ctQuery);
    size_t cDists  = serBytes(dists);
    size_t cSeeds  = serBytesSeeds(seeds, nSeedCt);
    size_t cThress = serBytes(thress);

    size_t cSetup  = keyBytes(ccDC) + keyBytes(ccTC) + ctxDC + ctxTC;
    size_t payload = sub(cQuery, ctxDC) + sub(cDists, ctxDC)
                   + sub(cSeeds, ctxTC) + sub(cThress, ctxTC);


    printf("\n=== Communication  numItem=%u numQuery=%u dim=%u thres=%u ===\n",
           numItem, numQuery, dim, thres);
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



// test code for the naive method
void testFPMTHammingNaive(
    uint32_t numItem,
    uint32_t dim,
    uint32_t thres
) {
    clk::time_point t0, t1;
    double tData, tCtx, tDB, tQuery, tDist, tThresComp, tFinal;

    std::cout << "<<< Data Generation >>>" << std::endl;
    t0 = clk::now();
    std::vector<int64_t> query = genRandomBinaryData(1, dim)[0];
    std::vector<std::vector<int64_t>> data = genRandomBinaryData(numItem, dim);
    t1 = clk::now(); tData = ms(t0, t1);
    if (checkEnabled()) { _plantMatches(data, query, thres); }

    std::cout << "<<< Context Generation >>>" << std::endl;
    t0 = clk::now();
    // Required Depth:  \log (thres) + 1
    uint32_t reqDepth = 1u + (thres <= 1 ? 0u : 64u - (uint32_t)__builtin_clzll((uint64_t)thres - 1));
    FHECTX ctx = initParams(65537, reqDepth, dim, true);
    t1 = clk::now(); tCtx = ms(t0, t1);

    std::cout << "<<< Sender's PreComputation >>>" << std::endl;
    t0 = clk::now();
    std::vector<DiagChunk> sendDB = diagEncode(ctx, polarEncodeDB(data));
    t1 = clk::now(); tDB = ms(t0, t1);

    std::cout << "<<< Receiver's Query >>>" << std::endl;
    t0 = clk::now();
    Ciphertext<DCRTPoly> ctQuery = _recvPMTQuery(ctx, query);
    t1 = clk::now(); tQuery = ms(t0, t1);

    std::cout << "<<< Sender's Distance Computation >>>" << std::endl;
    t0 = clk::now();
    std::vector<Ciphertext<DCRTPoly>> dists = matVecMult(ctx, sendDB, ctQuery);
    t1 = clk::now(); tDist = ms(t0, t1);

    std::cout << "<<< Sender's Threshold Computation >>>" << std::endl;
    t0 = clk::now();
    std::vector<Ciphertext<DCRTPoly>> thress = sendThresholdEvalNaive(ctx, dists, thres);
    t1 = clk::now(); tThresComp = ms(t0, t1);

    std::cout << "<<< Receiver's Finalization >>>" << std::endl;
    t0 = clk::now();
    std::vector<int64_t> ret = _recvOPERetrieve(ctx, thress);
    t1 = clk::now(); tFinal = ms(t0, t1);
    if (checkEnabled()) { _checkMatchesFPMT(ret, data, query, thres); }

    double online = tQuery + tDist + tThresComp + tFinal;
    printf("\n=== Timing (ms)  numItem=%u dim=%u thres=%u ===\n", numItem, dim, thres);
    printf("  %-28s %10.2f\n", "Data generation",      tData);
    printf("  %-28s %10.2f\n", "Context generation",   tCtx);
    printf("  --- offline ---\n");
    printf("  %-28s %10.2f\n", "Sender DB encode",       tDB);
    printf("  --- online ---\n");
    printf("  %-28s %10.2f\n", "Receiver query",         tQuery);
    printf("  %-28s %10.2f\n", "Sender dist comp",       tDist);
    printf("  %-28s %10.2f\n", "Sender threshold comp",  tThresComp);
    printf("  %-28s %10.2f\n", "Receiver finalize",      tFinal);
    printf("  %-28s %10.2f\n", "online total",           online);
    printf("  %-28s %10.2f\n", "offline total",          tDB);

    // ===================== Communication =====================
    // dists stays local to the sender.
    CryptoContext<DCRTPoly> cc = ctQuery->GetCryptoContext();
    size_t ctxB = serBytes(cc);

    size_t cQuery  = serBytes(ctQuery);
    size_t cThress = serBytes(thress);
    size_t cSetup  = keyBytes(cc) + ctxB;
    size_t payload = sub(cQuery, ctxB) + sub(cThress, ctxB);

    printf("\n=== Communication  numItem=%u dim=%u thres=%u ===\n", numItem, dim, thres);
    printf("  ct counts: query=%d thress=%zu  dists_local=%zu\n",
           1, thress.size(), dists.size());
    printf("  per ct:   %.3f kB\n",
           kB(cThress / (thress.size() ? thress.size() : 1)));           
    printf("  ctx copy: %.3f kB\n", kB(ctxB));
    printf("  --- offline (one-time) ---\n");
    printf("  %-28s %10.3f MB\n", "context + eval keys", MB(cSetup));
    printf("  --- online ---            %10s %10s\n", "raw", "payload");
    printf("  %-28s %10.3f %10.3f MB\n", "1 R->S query",  MB(cQuery),  MB(sub(cQuery, ctxB)));
    printf("  %-28s %10.3f %10.3f MB\n", "2 S->R thress", MB(cThress), MB(sub(cThress, ctxB)));
    printf("  %-28s %21.3f MB\n", "online payload total", MB(payload));
}


void testFPSIHammingNaive(
    uint32_t numItem,
    uint32_t numQuery,
    uint32_t dim,
    uint32_t thres    
) {
    clk::time_point t0, t1;
    double tData, tCtx, tDB, tQuery, tDist, tThresComp, tFinal;

    std::cout << "<<< Data Generation >>>" << std::endl;
    t0 = clk::now();
    std::vector<std::vector<int64_t>> query = genRandomBinaryData(numQuery, dim);
    std::vector<std::vector<int64_t>> data = genRandomBinaryData(numItem, dim);
    t1 = clk::now(); tData = ms(t0, t1);
    if (checkEnabled()) { _plantMatches(data, query[0], thres); }
    
    std::cout << "<<< Context Generation >>>" << std::endl;
    t0 = clk::now();
    // Required Depth:  \log (thres) + 1
    uint32_t reqDepth = 1u + (thres <= 1 ? 0u : 64u - (uint32_t)__builtin_clzll((uint64_t)thres - 1));
    FHECTX ctx = initParams(65537, reqDepth, dim, true);
    t1 = clk::now(); tCtx = ms(t0, t1);

    std::cout << "<<< Sender's PreComputation >>>" << std::endl;
    t0 = clk::now();
    std::vector<DenseChunk> sendDB = denseEncode(ctx, polarEncodeDB(data), numQuery);
    t1 = clk::now(); tDB = ms(t0, t1);

    std::cout << "<<< Receiver's Query >>>" << std::endl;
    t0 = clk::now();
    std::vector<Ciphertext<DCRTPoly>> ctQuery = _recvPSIQuery(ctx, query);
    t1 = clk::now(); tQuery = ms(t0, t1);

    std::cout << "<<< Sender's Distance Computation >>>" << std::endl;
    t0 = clk::now();
    std::vector<Ciphertext<DCRTPoly>> dists = matMatMult(ctx, sendDB, ctQuery);
    t1 = clk::now(); tDist = ms(t0, t1);

    std::cout << "<<< Sender's Threshold Computation >>>" << std::endl;
    t0 = clk::now();
    std::vector<Ciphertext<DCRTPoly>> thress = sendThresholdEvalNaive(ctx, dists, thres);
    t1 = clk::now(); tThresComp = ms(t0, t1);

    std::cout << "<<< Receiver's Finalization >>>" << std::endl;
    t0 = clk::now();
    std::vector<int64_t> ret = _recvOPERetrieve(ctx, thress);
    t1 = clk::now(); tFinal = ms(t0, t1);
    if (checkEnabled()) { _checkMatchesFPSI(ret, data, query, thres, ctx.ringDim); }

    double online = tQuery + tDist + tThresComp + tFinal;
    printf("\n=== Timing (ms)  numItem=%u dim=%u thres=%u ===\n", numItem, dim, thres);
    printf("  %-28s %10.2f\n", "Data generation",      tData);
    printf("  %-28s %10.2f\n", "Context generation",   tCtx);
    printf("  --- offline ---\n");
    printf("  %-28s %10.2f\n", "Sender DB encode",       tDB);
    printf("  --- online ---\n");
    printf("  %-28s %10.2f\n", "Receiver query",         tQuery);
    printf("  %-28s %10.2f\n", "Sender dist comp",       tDist);
    printf("  %-28s %10.2f\n", "Sender threshold comp",  tThresComp);
    printf("  %-28s %10.2f\n", "Receiver finalize",      tFinal);
    printf("  %-28s %10.2f\n", "online total",           online);
    printf("  %-28s %10.2f\n", "offline total",          tDB);

    // ===================== Communication =====================
    // dists stays local to the sender.
    CryptoContext<DCRTPoly> cc = ctQuery[0]->GetCryptoContext();
    size_t ctxB = serBytes(cc);

    size_t cQuery  = serBytes(ctQuery);
    size_t cThress = serBytes(thress);
    size_t cSetup  = keyBytes(cc) + ctxB;
    size_t payload = sub(cQuery, ctxB) + sub(cThress, ctxB);

    printf("\n=== Communication  numItem=%u numQuery=%u dim=%u thres=%u ===\n",
           numItem, numQuery, dim, thres);
    printf("  ct counts: query=%zu thress=%zu  dists_local=%zu\n",
           ctQuery.size(), thress.size(), dists.size());
    printf("  per ct:   %.3f kB\n",
           kB(cThress / (thress.size() ? thress.size() : 1)));           
    printf("  ctx copy: %.3f kB\n", kB(ctxB));
    printf("  --- offline (one-time) ---\n");
    printf("  %-28s %10.3f MB\n", "context + eval keys", MB(cSetup));
    printf("  --- online ---            %10s %10s\n", "raw", "payload");
    printf("  %-28s %10.3f %10.3f MB\n", "1 R->S query",  MB(cQuery),  MB(sub(cQuery, ctxB)));
    printf("  %-28s %10.3f %10.3f MB\n", "2 S->R thress", MB(cThress), MB(sub(cThress, ctxB)));
    printf("  %-28s %21.3f MB\n", "online payload total", MB(payload));
}


// Randomized ([HMS25]) versions of testFPMTHamming / testFPSIHamming: same steps, with the
// sender's offline randomness and the E functions; DFPSI_CHECK=1 compares against the
// original functions on the same inputs.
void testFPMTHammingE(
    uint32_t numItem,
    uint32_t dim,
    uint32_t thres
) {
    clk::time_point t0, t1;
    double tData, tCtx, tPrecomp, tDB, tRand, tQuery, tDist, tOPEPrep, tOPEComp, tFinal;

    std::cout << "<<< Data Generation >>>" << std::endl;
    t0 = clk::now();
    std::vector<int64_t> query = genRandomBinaryData(1, dim)[0];
    std::vector<std::vector<int64_t>> data = genRandomBinaryData(numItem, dim);
    t1 = clk::now(); tData = ms(t0, t1);
    if (checkEnabled()) { _plantMatches(data, query, thres); }

    std::cout << "<<< Context Generation >>>" << std::endl;
    t0 = clk::now();
    DFPSICTX psictx = makeContextE(65537, dim, thres, dcCtxBoundPMT);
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
    t0 = clk::now();
    std::vector<Ciphertext<DCRTPoly>> thress = sendOPECompE(psictx, seeds, preCompE, preComp.compPolys);
    t1 = clk::now(); tOPEComp = ms(t0, t1);

    std::cout << "<<< Receiver's Finalization >>>" << std::endl;
    t0 = clk::now();
    std::vector<int64_t> ret = recvOPERetrieve(psictx, thress);
    t1 = clk::now(); tFinal = ms(t0, t1);
    if (checkEnabled()) { _checkMatchesFPMT(ret, data, query, thres); }

    double online = tQuery + tDist + tOPEPrep + tOPEComp + tFinal;
    printf("\n=== Timing (ms)  numItem=%u dim=%u thres=%u ===\n", numItem, dim, thres);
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

    size_t nSeedCt = 0;
    size_t cQuery  = serBytes(ctQuery);
    size_t cDists  = serBytes(dists);
    size_t cSeeds  = serBytesSeeds(seeds, nSeedCt);
    size_t cThress = serBytes(thress);

    size_t cSetup  = keyBytes(ccDC) + keyBytes(ccTC) + ctxDC + ctxTC;
    size_t payload = sub(cQuery, ctxDC) + sub(cDists, ctxDC)
                   + sub(cSeeds, ctxTC) + sub(cThress, ctxTC);

    printf("\n=== Communication  numItem=%u dim=%u thres=%u ===\n", numItem, dim, thres);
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


void testFPSIHammingE(
    uint32_t numItem,
    uint32_t numQuery,
    uint32_t dim,
    uint32_t thres
) {
    clk::time_point t0, t1;
    double tData, tCtx, tPrecomp, tDB, tRand, tQuery, tDist, tOPEPrep, tOPEComp, tFinal;

    // Data Setup
    std::cout << "<<< Data Generation >>>" << std::endl;
    t0 = clk::now();
    std::vector<std::vector<int64_t>> query = genRandomBinaryData(numQuery, dim);
    std::vector<std::vector<int64_t>> data = genRandomBinaryData(numItem, dim);
    t1 = clk::now(); tData = ms(t0, t1);
    if (checkEnabled()) { _plantMatches(data, query[0], thres); }

    // CTX Setup
    std::cout << "<<< Context Generation >>>" << std::endl;
    t0 = clk::now();
    DFPSICTX psictx = makeContextE(65537, dim, thres, dcCtxBoundPSI);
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
    t0 = clk::now();
    std::vector<Ciphertext<DCRTPoly>> thress = sendOPECompE(psictx, seeds, preCompE, preComp.compPolys);
    t1 = clk::now(); tOPEComp = ms(t0, t1);


    // Receiver Finalization
    std::cout << "<<< Receiver's Finalization >>>" << std::endl;
    t0 = clk::now();
    std::vector<int64_t> ret = recvOPERetrieve(psictx, thress);
    t1 = clk::now(); tFinal = ms(t0, t1);
    if (checkEnabled()) { _checkMatchesFPSI(ret, data, query, thres, psictx.dcCtx.ringDim); }

    double online = tQuery + tDist + tOPEPrep + tOPEComp + tFinal;
    printf("\n=== Timing (ms)  numItem=%u numQuery=%u dim=%u thres=%u ===\n",
           numItem, numQuery, dim, thres);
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

    size_t nSeedCt = 0;
    size_t cQuery  = serBytes(ctQuery);
    size_t cDists  = serBytes(dists);
    size_t cSeeds  = serBytesSeeds(seeds, nSeedCt);
    size_t cThress = serBytes(thress);

    size_t cSetup  = keyBytes(ccDC) + keyBytes(ccTC) + ctxDC + ctxTC;
    size_t payload = sub(cQuery, ctxDC) + sub(cDists, ctxDC)
                   + sub(cSeeds, ctxTC) + sub(cThress, ctxTC);


    printf("\n=== Communication  numItem=%u numQuery=%u dim=%u thres=%u ===\n",
           numItem, numQuery, dim, thres);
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


// Randomized ([HMS25]) naive method
void testFPMTHammingNaiveE(
    uint32_t numItem,
    uint32_t dim,
    uint32_t thres
) {
    clk::time_point t0, t1;
    double tData, tCtx, tDB, tRand, tQuery, tThresComp, tFinal;

    std::cout << "<<< Data Generation >>>" << std::endl;
    t0 = clk::now();
    std::vector<int64_t> query = genRandomBinaryData(1, dim)[0];
    std::vector<std::vector<int64_t>> data = genRandomBinaryData(numItem, dim);
    t1 = clk::now(); tData = ms(t0, t1);
    if (checkEnabled()) { _plantMatches(data, query, thres); }

    std::cout << "<<< Context Generation >>>" << std::endl;
    t0 = clk::now();
    FHECTX ctx = makeNaiveContextE(65537, dim, thres);
    t1 = clk::now(); tCtx = ms(t0, t1);

    std::cout << "<<< Sender's PreComputation >>>" << std::endl;
    t0 = clk::now();
    std::vector<DiagChunk> sendDB = diagEncode(ctx, polarEncodeDB(data));
    std::vector<PayloadCoeffs> dbCoeffs = payloadCoeffs(ctx, sendDB);
    t1 = clk::now(); tDB = ms(t0, t1);

    std::cout << "<<< Sender's Randomness (offline) >>>" << std::endl;
    t0 = clk::now();
    PreComputedNaiveE pre = sendPrecompNaiveE(ctx, dbCoeffs, thres);
    t1 = clk::now(); tRand = ms(t0, t1);

    std::cout << "<<< Sender's DB Lifting >>>" << std::endl;
    t0 = clk::now();
    liftChunkPayloads(ctx, dbCoeffs, pre.liftings);
    t1 = clk::now(); tDB += ms(t0, t1);

    std::cout << "<<< Receiver's Query >>>" << std::endl;
    t0 = clk::now();
    Ciphertext<DCRTPoly> ctQuery = _recvPMTQuery(ctx, query);
    t1 = clk::now(); tQuery = ms(t0, t1);

    // distance computation and threshold comparison in one circuit
    std::cout << "<<< Sender's Threshold Computation >>>" << std::endl;
    t0 = clk::now();
    std::vector<Ciphertext<DCRTPoly>> thress = sendThresholdEvalNaiveE(ctx, pre, ctQuery, thres);
    t1 = clk::now(); tThresComp = ms(t0, t1);

    std::cout << "<<< Receiver's Finalization >>>" << std::endl;
    t0 = clk::now();
    std::vector<int64_t> ret = _recvOPERetrieve(ctx, thress);
    t1 = clk::now(); tFinal = ms(t0, t1);
    if (checkEnabled()) { _checkMatchesFPMT(ret, data, query, thres); }

    double online = tQuery + tThresComp + tFinal;
    printf("\n=== Timing (ms)  numItem=%u dim=%u thres=%u ===\n", numItem, dim, thres);
    printf("  %-28s %10.2f\n", "Data generation",      tData);
    printf("  %-28s %10.2f\n", "Context generation",   tCtx);
    printf("  --- offline ---\n");
    printf("  %-28s %10.2f\n", "Sender DB encode",       tDB);
    printf("  %-28s %10.2f\n", "Sender randomness",      tRand);
    printf("  --- online ---\n");
    printf("  %-28s %10.2f\n", "Receiver query",         tQuery);
    printf("  %-28s %10.2f\n", "Sender threshold comp",  tThresComp);
    printf("  %-28s %10.2f\n", "Receiver finalize",      tFinal);
    printf("  %-28s %10.2f\n", "online total",           online);
    printf("  %-28s %10.2f\n", "offline total",          tDB + tRand);

    // ===================== Communication =====================
    CryptoContext<DCRTPoly> cc = ctQuery->GetCryptoContext();
    size_t ctxB = serBytes(cc);

    size_t cQuery  = serBytes(ctQuery);
    size_t cThress = serBytes(thress);
    size_t cSetup  = keyBytes(cc) + ctxB;
    size_t payload = sub(cQuery, ctxB) + sub(cThress, ctxB);

    printf("\n=== Communication  numItem=%u dim=%u thres=%u ===\n", numItem, dim, thres);
    printf("  ct counts: query=%d thress=%zu\n", 1, thress.size());
    printf("  per ct:   %.3f kB\n",
           kB(cThress / (thress.size() ? thress.size() : 1)));
    printf("  ctx copy: %.3f kB\n", kB(ctxB));
    printf("  --- offline (one-time) ---\n");
    printf("  %-28s %10.3f MB\n", "context + eval keys", MB(cSetup));
    printf("  %-28s %10.3f MB\n", "public keys (Rand)", MB(sub(serBytes(ctx.pk), ctxB)));
    printf("  --- online ---            %10s %10s\n", "raw", "payload");
    printf("  %-28s %10.3f %10.3f MB\n", "1 R->S query",  MB(cQuery),  MB(sub(cQuery, ctxB)));
    printf("  %-28s %10.3f %10.3f MB\n", "2 S->R thress", MB(cThress), MB(sub(cThress, ctxB)));
    printf("  %-28s %21.3f MB\n", "online payload total", MB(payload));
    printf("  --- randomized gates per returned ciphertext ---\n");
    printGateCountsE("naive output", 1, pre.multEPrep[0].size(), 0, 1);

    if (checkEnabled()) {
        printf("\n=== DFPSI_CHECK: randomized vs deterministic circuit on the same inputs ===\n");
        std::vector<Ciphertext<DCRTPoly>> distsDet = matVecMult(ctx, sendDB, ctQuery);
        std::vector<Ciphertext<DCRTPoly>> thressDet = sendThresholdEvalNaive(ctx, distsDet, thres);
        printCheck("naive output", ctx, thress, thressDet);
    }
}


// Sender privacy (FPMT, Section 5.3) with the comparison polynomials of Section 6.1 (degree dim)
void testFPMTHammingSP(
    uint32_t numItem,
    uint32_t dim,
    uint32_t thres
) {
    clk::time_point t0, t1;
    double tData, tCtx, tPrecomp, tDB, tQuery, tDist, tOPEPrep, tOPEComp, tFinal;

    std::cout << "<<< Data Generation >>>" << std::endl;
    t0 = clk::now();
    std::vector<int64_t> query = genRandomBinaryData(1, dim)[0];
    std::vector<std::vector<int64_t>> data = genRandomBinaryData(numItem, dim);
    t1 = clk::now(); tData = ms(t0, t1);
    if (checkEnabled()) { _plantMatches(data, query, thres); }

    std::cout << "<<< Context Generation >>>" << std::endl;
    t0 = clk::now();
    DFPSICTX psictx = makeContext(65537, dim, thres, dcCtxBoundPMTDet, numItem);
    // Now we need rotation keys for tcCtx
    setupLogRotkeys(
       psictx.tcCtx.cc, psictx.tcCtx.sk, psictx.tcCtx.ringDim
    );
    t1 = clk::now(); tCtx = ms(t0, t1);

    std::cout << "<<< Sender's PreComputation >>>" << std::endl;
    t0 = clk::now();
    PreComputed preComp = sendPrecompCircuitSP(psictx, numItem);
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
    if (checkEnabled()) {
        std::vector<int64_t> unmasked = recvOPERetrieve(psictx, {_spUnmasked(psictx, seeds, preComp.compPolys)});
        _checkMatchesSP(ret, unmasked, psictx.tcCtx.ringDim, data, query, thres, psictx.tcCtx.modulus);
    }

    double online = tQuery + tDist + tOPEPrep + tOPEComp + tFinal;
    printf("\n=== Timing (ms)  numItem=%u dim=%u thres=%u ===\n", numItem, dim, thres);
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

    printf("\n=== Communication  numItem=%u dim=%u thres=%u ===\n", numItem, dim, thres);
    printf("  ct counts: query=%d dists=%zu seeds=%zu thress=%zu\n",
           1, dists.size(), nSeedCt, (size_t)1);
    printf("  per ct:   dcCtx %.3f kB / tcCtx %.3f kB\n",
           kB(cDists / (dists.size() ? dists.size() : (size_t)1)), kB(cThress));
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


void testFPMTHammingSPE(
    uint32_t numItem,
    uint32_t dim,
    uint32_t thres
) {
    clk::time_point t0, t1;
    double tData, tCtx, tPrecomp, tDB, tRand, tQuery, tDist, tOPEPrep, tOPEComp, tFinal;

    std::cout << "<<< Data Generation >>>" << std::endl;
    t0 = clk::now();
    std::vector<int64_t> query = genRandomBinaryData(1, dim)[0];
    std::vector<std::vector<int64_t>> data = genRandomBinaryData(numItem, dim);
    t1 = clk::now(); tData = ms(t0, t1);
    if (checkEnabled()) { _plantMatches(data, query, thres); }

    std::cout << "<<< Context Generation >>>" << std::endl;
    t0 = clk::now();
    DFPSICTX psictx = makeContextE(65537, dim, thres, dcCtxBoundPMT, numItem);
    // Now we need rotation keys for tcCtx
    setupLogRotkeys(
       psictx.tcCtx.cc, psictx.tcCtx.sk, psictx.tcCtx.ringDim
    );
    t1 = clk::now(); tCtx = ms(t0, t1);

    std::cout << "<<< Sender's PreComputation >>>" << std::endl;
    t0 = clk::now();
    PreComputed preComp = sendPrecompCircuitSP(psictx, numItem);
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
    if (checkEnabled()) {
        std::vector<int64_t> unmasked = recvOPERetrieve(psictx, {_spUnmasked(psictx, seeds, preComp.compPolys)});
        _checkMatchesSP(ret, unmasked, psictx.tcCtx.ringDim, data, query, thres, psictx.tcCtx.modulus);
    }

    double online = tQuery + tDist + tOPEPrep + tOPEComp + tFinal;
    printf("\n=== Timing (ms)  numItem=%u dim=%u thres=%u ===\n", numItem, dim, thres);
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

    printf("\n=== Communication  numItem=%u dim=%u thres=%u ===\n", numItem, dim, thres);
    printf("  ct counts: query=%d dists=%zu seeds=%zu thress=%zu\n",
           1, dists.size(), nSeedCt, (size_t)1);
    printf("  per ct:   dcCtx %.3f kB / tcCtx %.3f kB\n",
           kB(cDists / (dists.size() ? dists.size() : (size_t)1)), kB(cThress));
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
        // the randomized output must equal r * (unmasked original SP output) in every slot
        printScaledCheck("SP output (tcCtx)", psictx.tcCtx, thress, _spUnmasked(psictx, seeds, preComp.compPolys), preCompSPE.r);
    }
}
