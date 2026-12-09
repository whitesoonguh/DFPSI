#include "hamming/test.h"
#include <iostream>
#include <string>
#include <stdexcept>

int main(int argc, char* argv[]) {
    if (argc < 5) {
        std::cerr << "Usage: " << argv[0]
                  << " <numItem> <dim> <thres> <mode> [numQuery]\n"
                  << "  mode 0: FPMT ours, randomized [HMS25]\n"
                  << "  mode 1: FPSI ours, randomized [HMS25] (needs numQuery)\n"
                  << "  mode 2: FPMT naive, randomized [HMS25]\n"
                  << "  mode 3: FPMT ours w/ SP, randomized [HMS25]\n"
                  << "  mode 4: FPMT ours (legacy: original BFV)\n"
                  << "  mode 5: FPMT naive (legacy: original BFV)\n"
                  << "  mode 6: FPSI ours   (needs numQuery) (legacy: original BFV)\n"
                  << "  mode 7: FPSI naive  (needs numQuery) (legacy: original BFV)\n"
                  << "  mode 8: FPMT ours w/ SP (legacy: original BFV)" << std::endl;
        return 1;
    }
    uint32_t numItem  = std::stoi(argv[1]);
    uint32_t dim      = std::stoi(argv[2]);
    uint32_t thres    = std::stoi(argv[3]);
    uint32_t mode     = std::stoi(argv[4]);
    uint32_t numQuery = (argc > 5) ? std::stoi(argv[5]) : 1;
    if ((mode == 1 || mode == 6 || mode == 7) && argc <= 5) {
        throw std::invalid_argument("FPSI modes (1, 6, 7) need numQuery");
    }

    if (mode == 0) {
        testFPMTHammingE(numItem, dim, thres);
        return 0;
    }
    else if (mode == 1) {
        testFPSIHammingE(numItem, numQuery, dim, thres);
        return 0;
    }
    else if (mode == 2) {
        testFPMTHammingNaiveE(numItem, dim, thres);
        return 0;
    }
    else if (mode == 3) {
        testFPMTHammingSPE(numItem, dim, thres);
        return 0;
    }
    else if (mode == 4) {
        testFPMTHamming(numItem, dim, thres);
        return 0;
    }
    else if (mode == 5) {
        testFPMTHammingNaive(numItem, dim, thres);
        return 0;
    }
    else if (mode == 6) {
        testFPSIHamming(numItem, numQuery, dim, thres);
        return 0;
    }
    else if (mode == 7) {
        testFPSIHammingNaive(numItem, numQuery, dim, thres);
        return 0;
    }
    else if (mode == 8) {
        testFPMTHammingSP(numItem, dim, thres);
        return 0;
    }
    std::cerr << "unknown mode: " << mode << std::endl;
    return 1;
}