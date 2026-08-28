#include "core/common.h"
#include "core/ctx.h"
#include "core/comm.h"
#include "cosine/utils.h"
#include "cosine/fpsi.h"
#include "hamming/utils.h"
#include "hamming/fpsi.h"

#include <iostream>
#include <chrono>

int main() {

    // Benchmark #1 
    {
        std::cout << "[Bench #1] Ciphertext Size" << std::endl;
        for (uint32_t i = 0; i < 9; i++) {
            // Setup ctxt
            FHECTX ctx = initParams(65537, i, 512, false);

            // Dummy ctxt
            Plaintext _ptxt = ctx.cc->MakePackedPlaintext(
                std::vector<int64_t>(42, ctx.ringDim)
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

            FHECTX ctx = initParams(modulus, 0, 512, false);

            // Dummy ctxt
            Plaintext _ptxt = ctx.cc->MakePackedPlaintext(
                std::vector<int64_t>(42, ctx.ringDim)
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
        FHECTX ctx = initParams(65537, 0, 512, true);
        t1 = clk::now(); elapsed = ms(t0, t1);

        std::cout << "[Depth 0; Rot: true] " << elapsed << "ms" << std::endl;

        // Depth
        for (uint32_t i = 0; i < 8; i++) {
            // Without rotation
            t0 = clk::now();
            FHECTX ctx = initParams(65537, i, 512, false);
            t1 = clk::now(); elapsed = ms(t0, t1);
            std::cout << "[Depth " << i << "; Rot: false] " << elapsed << "ms" << std::endl;
        }
    }
    
    // Benchmark #4
    {
        std::cout << "[Bench #4] Precomputation Time" << std::endl;
        // Case 1: Hamming Distance
        clk::time_point t0, t1;
        double tSetup, tFetch;
        uint32_t numItems = 1<<24;

        // tau = 78
        {
            using namespace hamming;
            DFPSICTX psictx = makeContext(65537, 256, 78);
            // Setup
            t0 = clk::now();
            auto table = makeLkupCompTable(
                psictx.nttCtx, 256, 78
            );
            t1 = clk::now(); tSetup = ms(t0, t1);

            // Fetch
            t0 = clk::now();
            auto fetched = fetchCompCircuits(
                psictx.dcCtx, psictx.tcCtx, table, numItems
            );
            t1 = clk::now(); tFetch = ms(t0, t1);            
            std::cout << "[Hamming; tau=78] " 
                      << tSetup << "ms / "   
                      << tFetch << "ms"
                      << std::endl;
        }

        // tau = 86
        {
            using namespace hamming;
            DFPSICTX psictx = makeContext(65537, 256, 78);
            // Setup
            t0 = clk::now();
            auto table = makeLkupCompTable(
                psictx.nttCtx, 256, 86
            );
            t1 = clk::now(); tSetup = ms(t0, t1);

            // Fetch
            t0 = clk::now();
            auto fetched = fetchCompCircuits(
                psictx.dcCtx, psictx.tcCtx, table, numItems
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
            DFPSICTX psictx = makeContext(512, 11, 5, 0.3);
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
            DFPSICTX psictx = makeContext(512, 11, 8, 0.3);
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