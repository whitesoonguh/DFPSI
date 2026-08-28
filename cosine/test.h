#ifndef _COSINE_TEST_H
#define _COSINE_TEST_H

#include "cosine/fpsi.h"
#include "cosine/utils.h"
#include "core/comm.h"

using namespace cosine;

void testFPMTCosine(
    uint32_t numItem,
    uint32_t dim,
    uint32_t q1,
    uint32_t q2,
    double thres
);

void testFPSICosine(
    uint32_t numItem,
    uint32_t numQuery,
    uint32_t dim,
    uint32_t q1,
    uint32_t q2,
    double thres
);

// Sender Privacy
void testFPMTCosineSP(
    uint32_t numItem,
    uint32_t dim,
    uint32_t q1,
    uint32_t q2,
    double thres
);


#endif 