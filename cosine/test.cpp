#include "cosine/test.h"
#include "core/comm.h"
#include "core/check_e.h"


// It may be moved to test code in the future.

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
    DFPSICTX psictx = makeContext(dim, q1, q2, thres);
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
    (void)ret;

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
    DFPSICTX psictx = makeContext(dim, q1, q2, thres);
    t1 = clk::now(); tCtx = ms(t0, t1);

    // Sender's Preprocessing
    std::cout << "<<< Sender's PreComputation >>>" << std::endl;
    t0 = clk::now();
    PreComputed preComp = sendPrecompCircuit(psictx, numItem * numQuery);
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
    (void)ret;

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

    std::cout << "<<< Context Generation >>>" << std::endl;
    t0 = clk::now();
    DFPSICTX psictx = makeContext(dim, q1, q2, thres);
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
    (void)ret;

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
    (void)ret;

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
    PreComputed preComp = sendPrecompCircuit(psictx, numItem * numQuery);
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
    (void)ret;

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
    PreComputedE preCompE = sendPrecompPMTE(psictx, PreComputed{preCompSPE.compPolys, preComp.shares}, dbCoeffs);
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
    (void)ret;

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
