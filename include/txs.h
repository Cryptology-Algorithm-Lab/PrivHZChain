#ifndef _TXS_H
#define _TXS_H

#include "zkacc.h"
#include <chrono>

using namespace std;
using namespace std::chrono;

// Transaction Structures
struct Tx_Base {
    Fr Adr;
    G2 C;  
    G2 A;  
};

struct Tx_Entry {
    Tx_Base Tx_out;
    ZKMP PoA;
};

struct Tx_Exit {
    Tx_Base Tx_out1;
    Tx_Base Tx_out2;
    PoK2 PoID;
    ZKMP PoA;
    ZKSP PoQ;
};

struct Tx_Trans {
    Tx_Base Tx_out1;
    Tx_Base Tx_out2;
    PoK2 PoID;
    ZKMP PoA1;
    ZKMP PoA2;
    ZKSP PoQ;
};

struct Tx_Summary {
    // Input: reference to the previous output (Entry or previous Summary)
    Tx_Base Tx_in;
    // Report (L, v, T): local chain, local ID list version, reported Transfer Txs
    uint32_t L;
    uint32_t v;
    vector<uint32_t> T;
    // m = |previous I_loc| (public)
    uint32_t m;
    Tx_Base Tx_out1;
    Tx_Base Tx_out2;
    PoKn PoID;
    AZKMP PoAgg;
    ZKMP PoA;
};

// Ledger of a local chain L (test data)
// trans: Transfer Txs in ledger order. Sender output = Tx_out1, receiver output = Tx_out2.
// utxo: unspent outputs of the local manager (Entry / Summary outputs)
struct Ledger_Trans {
    Tx_Base Tx_out1;
    Tx_Base Tx_out2;
    bool finalized;
    uint32_t v;
};

struct Ledger {
    uint32_t L;
    vector<Ledger_Trans> trans;
    vector<Tx_Base> utxo;
};

// Stage timers (us) and failure reason of Summary generation / verification
struct Tx_Summary_Log {
    double match_us = 0, regional_poly_us = 0, local_witness_us = 0, txcom_address_us = 0;
    double poid_prove_us = 0, azkmp_prove_us = 0, poa_prove_us = 0;
    double ledger_check_us = 0, output_check_us = 0;
    double poid_verify_us = 0, azkmp_verify_us = 0, poa_verify_us = 0, verify_core_us = 0;
    string fail;
};

// Adr' = H(C'_loc, (C_i)_i, A)
Fr Tx_Summary_Adr(G2 &C_locp, vector<G2> &C_Is, G2 &A);

// Transcation Generation
Tx_Entry Tx_Entry_Gen (
    // Public Input
    PCS &pcs, G2 C_A,
    // Private Input
    FrVec &SNs, Fr id, G1 wit,
    // Provide Internal Randomnesses
    Fr gamma, Fr delta
);

Tx_Exit Tx_Exit_Gen (
    // Public Input
    Tx_Base &Tx_in, PCS &pcs, G2 C_A,
    // Private Input
    FrVec &S, FrVec &S_1, FrVec &S_2, Fr id, G1 wit, Fr gamma, Fr delta,
    // Provide Internal Randomnesses
    Fr gammap, Fr delta1, Fr delta2    
);

Tx_Trans Tx_Trans_Gen (
    // Public Inputs
    Tx_Base &Tx_in, PCS &pcs, G2 C_A,
    // Private Inputs
    FrVec &S, FrVec &S_1, FrVec &S_2, Fr id1, Fr id2, 
    G1 wit1, G1 wit2, Fr gamma, Fr delta,
    // Provide Internal Randomnesses
    Fr gamma1, Fr gamma2, Fr delta1, Fr delta2    
);

Tx_Summary Tx_Summary_Gen (
    // Public Inputs
    Tx_Base &Tx_in, PCS &pcs, AZKMPCRS &crs, Ledger &ledger, uint32_t v, vector<uint32_t> &T, G2 C_A,
    // Private Inputs
    FrVec &I_loc_prev, Fr gamma_loc, FrVec &I_loc, G1 wit_loc, FrVec &gamma_Is,
    // Provide Internal Randomnesses
    Fr gamma_locp,
    // Stage timers
    Tx_Summary_Log *log = nullptr
);

// Transaction Verification
bool Tx_Entry_Vrfy (
    Tx_Entry &tx, PCS &pcs
);

bool Tx_Exit_Vrfy (
    Tx_Exit &tx, PCS &pcs
);

bool Tx_Trans_Vrfy (
    Tx_Trans &tx, PCS &pcs
);

bool Tx_Summary_Vrfy (
    Tx_Summary &tx, PCS &pcs, AZKMPCRS &crs, Ledger &ledger, G2 C_A,
    Tx_Summary_Log *log = nullptr
);

// Encoding of outputs and Summary Txs (mcl IoSerialize; see zkacc.h)
string encodeTxBase(Tx_Base &tx);
bool decodeTxBase(Reader &rd, Tx_Base &tx);

// Summary Tx: Tx_in.Adr (reference), L, v, |T|, T, m, Tx_out1, Tx_out2, PoID, AZKMP, PoA.
// (C_i)_i is not transmitted; the verifier restores it from the ledger through T.
string encodeSummary(Tx_Summary &tx);
bool decodeSummary(const string &buf, Tx_Summary &tx);

#endif 