#include "hamming/test.h"
#include <iostream>
#include <string>

int main(int argc, char* argv[]) {
    if (argc < 5) {
        std::cerr << "Usage: " << argv[0]
                  << " <numItem> <dim> <thres> <mode> [numQuery]\n"
                  << "  mode 0: FPMT ours\n"
                  << "  mode 1: FPMT naive\n"
                  << "  mode 2: FPSI ours   (needs numQuery)\n"
                  << "  mode 3: FPSI naive  (needs numQuery)\n"
                  << "  mode 4: FPMT ours, randomized [HMS25]\n"
                  << "  mode 5: FPSI ours, randomized [HMS25] (needs numQuery)\n"
                  << "  mode 6: FPMT naive, randomized [HMS25]" << std::endl;
        return 1;
    }
    uint32_t numItem  = std::stoi(argv[1]);
    uint32_t dim      = std::stoi(argv[2]);
    uint32_t thres    = std::stoi(argv[3]);
    uint32_t mode     = std::stoi(argv[4]);
    uint32_t numQuery = (argc > 5) ? std::stoi(argv[5]) : 1;

    if (mode == 0) {
        testFPMTHamming(numItem, dim, thres);
        return 0;
    }
    else if (mode == 1) {
        testFPMTHammingNaive(numItem, dim, thres);
        return 0;
    }
    else if (mode == 2) {
        testFPSIHamming(numItem, numQuery, dim, thres);
        return 0;
    }
    else if (mode == 3) {
        testFPSIHammingNaive(numItem, numQuery, dim, thres);
        return 0;
    }
    else if (mode == 4) {
        testFPMTHammingE(numItem, dim, thres);
        return 0;
    }
    else if (mode == 5) {
        testFPSIHammingE(numItem, numQuery, dim, thres);
        return 0;
    }
    else if (mode == 6) {
        testFPMTHammingNaiveE(numItem, dim, thres);
        return 0;
    }
    std::cerr << "unknown mode: " << mode << std::endl;
    return 1;
}