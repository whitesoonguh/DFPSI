#include "cosine/test.h"
#include <iostream>
#include <string>
#include <stdexcept>

int main(int argc, char* argv[]) {
    if (argc < 7) {
        std::cerr << "Usage: " << argv[0]
                  << " <numItem> <dim> <q1> <q2> <thres> <mode> [numQuery]\n"
                  << "  mode 0: FPMT cosine, randomized [HMS25]\n"
                  << "  mode 1: FPSI cosine, randomized [HMS25] (needs numQuery)\n"
                  << "  mode 2: FPMT cosine w/ SP, randomized [HMS25]\n"
                  << "  mode 3: FPMT cosine (legacy: original BFV)\n"
                  << "  mode 4: FPSI cosine  (needs numQuery) (legacy: original BFV)\n"
                  << "  mode 5: FPMT cosine w/ SP (legacy: original BFV)" << std::endl;
        return 1;
    }
    uint32_t numItem  = std::stoi(argv[1]);
    uint32_t dim      = std::stoi(argv[2]);
    uint32_t q1       = std::stoi(argv[3]);
    uint32_t q2       = std::stoi(argv[4]);
    double   thres    = std::stod(argv[5]);
    uint32_t mode     = std::stoi(argv[6]);
    uint32_t numQuery = (argc > 7) ? std::stoi(argv[7]) : 1;
    if ((mode == 1 || mode == 4) && argc <= 7) {
        throw std::invalid_argument("FPSI modes (1, 4) need numQuery");
    }

    if (mode == 0) {
        testFPMTCosineE(numItem, dim, q1, q2, thres);
        return 0;
    }
    else if (mode == 1) {
        testFPSICosineE(numItem, numQuery, dim, q1, q2, thres);
        return 0;
    }
    else if (mode == 2) {
        testFPMTCosineSPE(numItem, dim, q1, q2, thres);
        return 0;
    }
    else if (mode == 3) {
        testFPMTCosine(numItem, dim, q1, q2, thres);
        return 0;
    }
    else if (mode == 4) {
        testFPSICosine(numItem, numQuery, dim, q1, q2, thres);
        return 0;
    }
    else if (mode == 5) {
        testFPMTCosineSP(numItem, dim, q1, q2, thres);
        return 0;
    }
    std::cerr << "unknown mode: " << mode << std::endl;
    return 1;
}