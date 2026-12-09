#include "core/common.h"
#include "core/ctx.h"
#include "core/ctx_e.h"
#include "core/comm.h"
#include "cosine/utils.h"
#include "cosine/fpsi.h"
#include "hamming/utils.h"
#include "hamming/fpsi.h"

#include <iostream>
#include <chrono>
#include <cstdint>
#include <cstdlib>
#include <string>

// One row per randomized context: the parameters (Table 8) and the key generation time (Table 14)
// of the contexts the randomized protocols build for the paper's settings
static void _printCtxRow(const char *setting, const char *which, FHECTX &ctx) {
    RANDBFVCTX &r = *ctx.randbfvCtx;
    Plaintext _ptxt = ctx.cc->MakePackedPlaintext(std::vector<int64_t>(ctx.ringDim, 42));
    Ciphertext<DCRTPoly> _ctxt = ctx.cc->Encrypt(ctx.sk, _ptxt);
    double ctKB = kB(sub(serBytes(_ctxt), serBytes(ctx.cc)));
    printf("CTXROW %-24s %-10s t=%llu n=%u limbs=%zu log2Q=%.2f ct_kB=%.3f keygen_ms=%.1f\n",
           setting, which, (unsigned long long)r.modulus, r.ringDim, r.moduli.size(), r.bp.logQ,
           ctKB, r.keygenMs);
    fflush(stdout);
}

// OpenFHE keeps every context's evaluation keys in static maps until they are cleared
static void _releaseKeys() {
    CryptoContextImpl<DCRTPoly>::ClearEvalMultKeys();
    CryptoContextImpl<DCRTPoly>::ClearEvalAutomorphismKeys();
    CryptoContextFactory<DCRTPoly>::ReleaseAllContexts();
}

static void _benchRandContexts() {
    std::cout << "[Bench R] Randomized ([HMS25]) contexts: parameters and key generation time" << std::endl;
    std::cout << "  (dcCtx with rotation keys 1..d-1 for FPMT and none for FPSI, as the protocols generate them)" << std::endl;
    char label[64];
    {
        using namespace hamming;
        // FPMT: Table 9-11 (d, tau), Table 4 (512, 7), Table 6a upper (256, 79/86)
        const uint32_t pmt[][2] = {
            {512, 8}, {512, 16}, {512, 32}, {512, 64}, {512, 128}, {512, 256},
            {64, 16}, {128, 32}, {256, 64}, {1024, 256}, {512, 7}, {256, 79}, {256, 86}
        };
        for (auto &s : pmt) {
            snprintf(label, sizeof(label), "ham FPMT d=%u tau=%u", s[0], s[1]);
            DFPSICTX c = makeContextE(65537, s[0], s[1], dcCtxBoundPMT);
            _printCtxRow(label, "dcCtx(R)", c.dcCtx);
            _printCtxRow(label, "tcCtx", c.tcCtx);
            _releaseKeys();
        }
        // FPSI: Table 5
        snprintf(label, sizeof(label), "ham FPSI d=128 tau=4");
        DFPSICTX c = makeContextE(65537, 128, 4, dcCtxBoundPSI);
        _printCtxRow(label, "dcCtx(R)", c.dcCtx);
        _printCtxRow(label, "tcCtx", c.tcCtx);
        _releaseKeys();
        // naive (Table 2), without the rotation keys (d = 512 needs 511 of them at this size)
        for (uint32_t tau : {8u, 32u, 128u}) {
            snprintf(label, sizeof(label), "ham naive d=512 tau=%u", tau);
            FHECTX nc = makeNaiveContextE(65537, 512, tau, false);
            _printCtxRow(label, "naiveCtx", nc);
            _releaseKeys();
        }
    }
    {
        using namespace cosine;
        const uint32_t prec[][2] = {{11, 5}, {15, 5}, {11, 8}, {15, 8}};
        for (auto &q : prec) {
            snprintf(label, sizeof(label), "cos FPMT (%u,%u)", q[0], q[1]);
            DFPSICTX c = makeContextE(512, q[0], q[1], 0.3, dcCtxBoundPMT);
            _printCtxRow(label, "dcCtx(R)", c.dcCtx);
            _printCtxRow(label, "tcCtx", c.tcCtx);

            snprintf(label, sizeof(label), "cos FPSI (%u,%u)", q[0], q[1]);
            DFPSICTX f = makeContextE(512, q[0], q[1], 0.3, dcCtxBoundPSI);
            _printCtxRow(label, "dcCtx(R)", f.dcCtx);
            _printCtxRow(label, "tcCtx", f.tcCtx);

            snprintf(label, sizeof(label), "cos SP N=2^16 (%u,%u)", q[0], q[1]);
            DFPSICTX sp = makeContextE(512, q[0], q[1], 0.3, dcCtxBoundPMT, 1u << 16);
            _printCtxRow(label, "tcCtx(SP)", sp.tcCtx);
            _releaseKeys();
        }
    }
}

int main(int argc, char* argv[]) {
    if (argc > 1 && std::string(argv[1]) == "rand") {
        _benchRandContexts();
        return 0;
    }
    // Bench #4 packs this many masking values (Table 13: 2^24)
    uint32_t numItems = 1u << 24;
    if (argc > 1) {
        char *end = nullptr;
        unsigned long long v = std::strtoull(argv[1], &end, 10);
        if (argc > 2 || *end != '\0' || v == 0 || v > UINT32_MAX) {
            std::cerr << "Usage: " << argv[0] << " [rand | <numItems>]\n"
                      << "  (no argument): Bench #1-#3 with randomized ([HMS25]) contexts per depth (Tables 8, 14), Bench #4\n"
                      << "                 with the randomized contexts and 2^24 masking values (Table 13)\n"
                      << "  <numItems>   : the same with <numItems> masking values in Bench #4\n"
                      << "  rand         : randomized ([HMS25]) contexts, parameters and key generation (Tables 8, 14)" << std::endl;
            return 1;
        }
        numItems = (uint32_t)v;
    }

    // Benchmark #1 
    {
        std::cout << "[Bench #1] Ciphertext Size" << std::endl;
        for (uint32_t i = 0; i < 9; i++) {
            // Setup ctxt
            FHECTX ctx = initParamsE(65537, i, 512, false);

            // Dummy ctxt
            Plaintext _ptxt = ctx.cc->MakePackedPlaintext(
                std::vector<int64_t>(ctx.ringDim, 42)
            );
            Ciphertext<DCRTPoly> _ctxt = ctx.cc->Encrypt(ctx.sk, _ptxt);
            
            auto sizeByte = serBytes(_ctxt);

            std::cout << "[Depth " << i <<"]" << MB(sizeByte) << "MB" << std::endl;
        }
    }   

    // Benchmark #2
    {   
        std::cout << "[Bench #2] Ciphertext Size per Setting" << std::endl;
        for (uint32_t i = 9; i < 16; i++) {
            // Setup ctxt
            uint64_t modulus = cosine::pickModulus(i);

            FHECTX ctx = initParamsE(modulus, 0, 512, false);

            // Dummy ctxt
            Plaintext _ptxt = ctx.cc->MakePackedPlaintext(
                std::vector<int64_t>(ctx.ringDim, 42)
            );
            Ciphertext<DCRTPoly> _ctxt = ctx.cc->Encrypt(ctx.sk, _ptxt);
            
            auto sizeByte = serBytes(_ctxt);
                        std::cout << "[q1 " << i <<"]" << MB(sizeByte) << "MB" << std::endl;
        }
    }

    // Benchmark #3 (Single Threaded)
    {
        std::cout << "[Bench #3] FHE Setup Time Measurement" << std::endl;
        clk::time_point t0, t1;
        double elapsed;

        // With rotation
        t0 = clk::now();
        FHECTX ctx = initParamsE(65537, 0, 512, true);
        t1 = clk::now(); elapsed = ms(t0, t1);

        std::cout << "[Depth 0; Rot: true] " << elapsed << "ms" << std::endl;

        // Depth
        for (uint32_t i = 0; i < 8; i++) {
            // Without rotation
            t0 = clk::now();
            FHECTX ctx = initParamsE(65537, i, 512, false);
            t1 = clk::now(); elapsed = ms(t0, t1);
            std::cout << "[Depth " << i << "; Rot: false] " << elapsed << "ms" << std::endl;
        }
    }
    
    // Benchmark #4
    {
        // the randomized ([HMS25]) contexts the FPMT protocols use (makeContextE)
        std::cout << "[Bench #4] Precomputation Time (numItems = " << numItems << ")" << std::endl;
        // Case 1: Hamming Distance
        clk::time_point t0, t1;
        double tSetup, tFetch;

        // tau = 79
        {
            using namespace hamming;
            DFPSICTX psictx = makeContextE(65537, 256, 79, dcCtxBoundPMT);
            // Setup
            t0 = clk::now();
            auto table = makeLkupCompTable(
                psictx.nttCtx, 256, 79
            );
            t1 = clk::now(); tSetup = ms(t0, t1);

            // Fetch
            t0 = clk::now();
            auto fetched = fetchCompCircuits(
                psictx.dcCtx, psictx.tcCtx, table, numItems, 0, true
            );
            t1 = clk::now(); tFetch = ms(t0, t1);            
            std::cout << "[Hamming; tau=79] " 
                      << tSetup << "ms / "   
                      << tFetch << "ms"
                      << std::endl;
        }

        // tau = 86
        {
            using namespace hamming;
            DFPSICTX psictx = makeContextE(65537, 256, 86, dcCtxBoundPMT);
            // Setup
            t0 = clk::now();
            auto table = makeLkupCompTable(
                psictx.nttCtx, 256, 86
            );
            t1 = clk::now(); tSetup = ms(t0, t1);

            // Fetch
            t0 = clk::now();
            auto fetched = fetchCompCircuits(
                psictx.dcCtx, psictx.tcCtx, table, numItems, 0, true
            );
            t1 = clk::now(); tFetch = ms(t0, t1);            
            std::cout << "[Hamming; tau=86] " 
                      << tSetup << "ms / "   
                      << tFetch << "ms"
                      << std::endl;
        }


        // case 2: Cosine Similarity
        {
            using namespace cosine;
            DFPSICTX psictx = makeContextE(512, 11, 5, 0.3, dcCtxBoundPMT);
            // Setup
            t0 = clk::now();
            auto table = makeLkupCompTable(
                psictx.nttCtx, 512, 5, 0.3
            );
            t1 = clk::now(); tSetup = ms(t0, t1);

            // Fetch
            t0 = clk::now();
            auto fetched = fetchCompCircuits(
                psictx.dcCtx, psictx.tcCtx, table, numItems, 5
            );
            t1 = clk::now(); tFetch = ms(t0, t1);            
            std::cout << "[Cosine; n2=5] " 
                      << tSetup << "ms / "   
                      << tFetch << "ms"
                      << std::endl;            
        }

        {
            using namespace cosine;
            DFPSICTX psictx = makeContextE(512, 11, 8, 0.3, dcCtxBoundPMT);
            // Setup
            t0 = clk::now();
            auto table = makeLkupCompTable(
                psictx.nttCtx, 512, 8, 0.3
            );
            t1 = clk::now(); tSetup = ms(t0, t1);

            // Fetch
            t0 = clk::now();
            auto fetched = fetchCompCircuits(
                psictx.dcCtx, psictx.tcCtx, table, numItems, 8
            );
            t1 = clk::now(); tFetch = ms(t0, t1);            
            std::cout << "[Cosine; n2=8] " 
                      << tSetup << "ms / "   
                      << tFetch << "ms"
                      << std::endl;            
        }
    }
}