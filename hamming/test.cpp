#include "hamming/test.h"
#include "core/check_e.h"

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

    std::cout << "<<< Context Generation >>>" << std::endl;
    t0 = clk::now();
    DFPSICTX psictx = makeContext(65537, dim, thres);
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
    (void)ret;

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

    // CTX Setup
    std::cout << "<<< Context Generation >>>" << std::endl;
    t0 = clk::now();
    DFPSICTX psictx = makeContext(65537, dim, thres);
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

    std::cout << "<<< Context Generation >>>" << std::endl;
    t0 = clk::now();
    // Required Depth:  \log (thres) + 1
    uint32_t reqDepth = 1u + (thres <= 1 ? 0u : 64u - (uint32_t)__builtin_clzll((uint64_t)thres - 1));
    FHECTX ctx = initParams(65537, reqDepth, dim, true);
    t1 = clk::now(); tCtx = ms(t0, t1);

    std::cout << "<<< Sender's PreComputation >>>" << std::endl;
    t0 = clk::now();
    std::vector<DiagChunk> sendDB = diagEncode(ctx, data);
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
    (void)ret;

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
    
    std::cout << "<<< Context Generation >>>" << std::endl;
    t0 = clk::now();
    // Required Depth:  \log (thres) + 1
    uint32_t reqDepth = 1u + (thres <= 1 ? 0u : 64u - (uint32_t)__builtin_clzll((uint64_t)thres - 1));
    FHECTX ctx = initParams(65537, reqDepth, dim, true);
    t1 = clk::now(); tCtx = ms(t0, t1);

    std::cout << "<<< Sender's PreComputation >>>" << std::endl;
    t0 = clk::now();
    std::vector<DenseChunk> sendDB = denseEncode(ctx, data, numQuery);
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
    (void)ret;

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
    (void)ret;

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

    // CTX Setup
    std::cout << "<<< Context Generation >>>" << std::endl;
    t0 = clk::now();
    DFPSICTX psictx = makeContextE(65537, dim, thres, dcCtxBoundPSI);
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

    std::cout << "<<< Context Generation >>>" << std::endl;
    t0 = clk::now();
    FHECTX ctx = makeNaiveContextE(65537, dim, thres);
    t1 = clk::now(); tCtx = ms(t0, t1);

    std::cout << "<<< Sender's PreComputation >>>" << std::endl;
    t0 = clk::now();
    std::vector<DiagChunk> sendDB = diagEncode(ctx, data);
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
    (void)ret;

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
