#ifndef _OWNPF_H
#define _OWNPF_H

#include "zkacc.h"
#include "utils.h"

// Helpers
G1 memWitGen(
    PCS &pcs,
    FrVec &S,
    Fr n
);

tuple<G1, G1> nonMemWitGen(
    PCS &pcs,
    FrVec &S,
    Fr n    
);


// Ownership Proofs
struct OwnPf {
    ZKAccSetup &setup;
    ZKMP &piMP;
    PoK2 &piPoK;

    void init(ZKAccSetup &setup);

    void prove(
        G2 C_id, G2 C_A, Fr n, 
        FrVec &A, Fr id, Fr r, Fr delta
    );
};

// Non-ownership proof (Fig. 13): Pi_NMP for A_sus = Com(pp, S_sus) and A
struct NonOwnPf {
    ZKAccSetup &setup;
    ZKNMP &piNMP;

    void init(ZKAccSetup &setup);

    void prove(
        G2 C_A, Fr n,
        FrVec &A, Fr delta
    );
};

bool OwnPf_verify(OwnPf *pi);
bool NonOwnPf_verify(NonOwnPf *pi);

#endif 