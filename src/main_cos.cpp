#include "cosine/test.h"
#include <iostream>
#include <string>

int main(int argc, char* argv[]) {
    if (argc < 7) {
        std::cerr << "Usage: " << argv[0]
                  << " <numItem> <dim> <q1> <q2> <thres> <mode> [numQuery]\n"
                  << "  mode 0: FPMT cosine\n"
                  << "  mode 1: FPSI cosine  (needs numQuery)\n" 
                  << "  mode 2: FPMT cosine w/ SP\n"
                  << "  mode 3: FPMT cosine, randomized [HMS25]\n"
                  << "  mode 4: FPSI cosine, randomized [HMS25] (needs numQuery)\n"
                  << "  mode 5: FPMT cosine w/ SP, randomized [HMS25]" << std::endl;
        return 1;
    }
    uint32_t numItem  = std::stoi(argv[1]);
    uint32_t dim      = std::stoi(argv[2]);
    uint32_t q1       = std::stoi(argv[3]);
    uint32_t q2       = std::stoi(argv[4]);
    double   thres    = std::stod(argv[5]);
    uint32_t mode     = std::stoi(argv[6]);
    uint32_t numQuery = (argc > 7) ? std::stoi(argv[7]) : 1;

    if (mode == 0) {
        testFPMTCosine(numItem, dim, q1, q2, thres);
        return 0;
    }
    else if (mode == 1) {
        testFPSICosine(numItem, numQuery, dim, q1, q2, thres);
        return 0;
    }
    else if (mode == 2) {
        testFPMTCosineSP(numItem, dim, q1, q2, thres);
        return 0;
    }    
    else if (mode == 3) {
        testFPMTCosineE(numItem, dim, q1, q2, thres);
        return 0;
    }
    else if (mode == 4) {
        testFPSICosineE(numItem, numQuery, dim, q1, q2, thres);
        return 0;
    }
    else if (mode == 5) {
        testFPMTCosineSPE(numItem, dim, q1, q2, thres);
        return 0;
    }
    std::cerr << "unknown mode: " << mode << std::endl;
    return 1;
}