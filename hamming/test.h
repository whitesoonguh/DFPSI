#ifndef _HAM_TEST_H
#define _HAM_TEST_H

#include "hamming/fpsi.h"
#include "hamming/utils.h"
#include "core/comm.h"

using namespace hamming;

void testFPMTHamming(
    uint32_t numItem,
    uint32_t dim,
    uint32_t thres
);

void testFPSIHamming(
    uint32_t numItem,
    uint32_t numQuery,
    uint32_t dim,
    uint32_t thres
);

void testFPMTHammingNaive(
    uint32_t numItem,
    uint32_t dim,
    uint32_t thres
);

void testFPSIHammingNaive(
    uint32_t numItem,
    uint32_t numQuery,
    uint32_t dim,
    uint32_t thres    
);

#endif 