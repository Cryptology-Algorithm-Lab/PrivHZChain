#include "txs.h"

#define DEBUG 0
#define VERBOSE 0

// Entry Transcaction
Tx_Entry Tx_Entry_Gen (
    // Public Input
    PCS &pcs, G2 C_A,
    // Private Input
    FrVec &SNs, Fr id, G1 wit,
    // Provide Internal Randomnesses
    Fr gamma, Fr delta
) {
    // TxCom
    auto time1 = chrono::steady_clock::now();

    G2 C = pcs.commit_g2({id, 1}) + pcs.pp.h2si[0] * gamma;
    G2 A = pcs.commit_g2(constructMemPoly(pcs.pp.nttctx, SNs)) + pcs.pp.h2si[0] * delta;
    string buf = C.getStr() + A.getStr(); 
    Fr Adr; Adr.setHashOf(buf);
    Tx_Base Tx_out = {Adr, C, A};

    auto time2 = chrono::steady_clock::now();

    // TxPrv
    ZKAccSetup setup;
    setup.setup_from_pcs(pcs);
    ZKMP PoA(setup); PoA.prove(C, C_A, wit, gamma, Fr(0));

    auto time3 = chrono::steady_clock::now();


#if VERBOSE
    auto t_Com = duration_cast<microseconds>(time2-time1).count();
    auto t_Prv = duration_cast<microseconds>(time3-time2).count();

    cout << "TxEntryGEN - \t\t"
         << "TxCom: " << t_Com << "us \t\t"
         << "TxPrv: " << t_Prv << "us" << endl;
#endif 

    // Done
    return Tx_Entry {
        Tx_out, PoA
    };
}

bool Tx_Entry_Vrfy (
    Tx_Entry &tx, PCS &pcs
) {
    // Check the PoA
    bool checkPoA = ZKMP_verify(&tx.PoA);

#if DEBUG    
    cout << checkPoA << endl;
#endif

    return (checkPoA);
}

// Exit Transaction
Tx_Exit Tx_Exit_Gen (
    // Public Input
    Tx_Base &Tx_in, PCS &pcs, G2 C_A,
    // Private Input
    FrVec &S, FrVec &S_1, FrVec &S_2, Fr id, G1 wit, Fr gamma, Fr delta,
    // Provide Internal Randomnesses
    Fr gammap, Fr delta1, Fr delta2    
) {

    auto time0 = chrono::steady_clock::now();

    // Line 1
    G1 w1 = pcs.commit_g1(constructMemPolyBatch(pcs.pp.nttctx, S, S_1));
    G1 w2 = pcs.commit_g1(constructMemPolyBatch(pcs.pp.nttctx, S, S_2));

    // TxCom
    auto time1 = chrono::steady_clock::now();

    G2 Cp = pcs.commit_g2({id, 1}) + pcs.pp.h2si[0] * gammap;
    G2 A1 = pcs.commit_g2(constructMemPoly(pcs.pp.nttctx, S_1)) + pcs.pp.h2si[0] * delta1;
    G2 A2 = pcs.commit_g2(constructMemPoly(pcs.pp.nttctx, S_2)) + pcs.pp.h2si[0] * delta2;

    string buf = Cp.getStr() + A2.getStr();
    Fr Adr; Adr.setHashOf(buf);
    Tx_Base Tx_out1; Tx_out1.Adr.clear(); Tx_out1.C.clear(); Tx_out1.A = A1;   // (null, null, A_1)
    Tx_Base Tx_out2 = {Adr, Cp, A2};

    auto time2 = chrono::steady_clock::now();

    // TxPrv
    ZKAccSetup setup; setup.setup_from_pcs(pcs);
    PoK2 PoID(setup);
    ZKMP PoA(setup); ZKSP PoQ(setup);
    PoID.prove(Tx_in.C - pcs.pp.g2si[1], id, gamma);
    PoA.prove(Cp, C_A, wit, gammap, Fr(0));
    PoQ.prove(A1, A2, Tx_in.A, w1, w2, delta1, delta2, delta);

    auto time3 = chrono::steady_clock::now();    


#if VERBOSE
    auto t_MWG = duration_cast<microseconds>(time1-time0).count();
    auto t_Com = duration_cast<microseconds>(time2-time1).count();
    auto t_Prv = duration_cast<microseconds>(time3-time2).count();

    cout << "TxExitGEN - \t\t"
         << "MWG: " << t_MWG << "us \t\t"
         << "TxCom: " << t_Com << "us \t\t"
         << "TxPrv: " << t_Prv << "us" << endl;
#endif 

    return Tx_Exit {
        Tx_out1, Tx_out2,
        PoID, PoA, PoQ
    };
}

bool Tx_Exit_Vrfy (
    Tx_Exit &tx, PCS &pcs
) {
    // Check PoID
    bool checkPoID = PoK2_verify(&tx.PoID);

    // Check PoA
    bool checkPoA = ZKMP_verify(&tx.PoA);

    // Check PoQ
    bool checkPoQ = ZKSP_verify(&tx.PoQ);

#if DEBUG        
    cout << checkPoID << checkPoA << checkPoQ << endl;    
#endif    

    return (checkPoID & checkPoA & checkPoQ);
}


// Transfer Transaction
Tx_Trans Tx_Trans_Gen (
    // Public Inputs
    Tx_Base &Tx_in, PCS &pcs, G2 C_A,
    // Private Inputs
    FrVec &S, FrVec &S_1, FrVec &S_2, Fr id1, Fr id2, 
    G1 wit1, G1 wit2, Fr gamma, Fr delta,
    // Provide Internal Randomnesses
    Fr gamma1, Fr gamma2, Fr delta1, Fr delta2    
) {
    auto time0 = chrono::steady_clock::now();

    // Line 1
    G1 w1 = pcs.commit_g1(constructMemPolyBatch(pcs.pp.nttctx, S, S_1));
    G1 w2 = pcs.commit_g1(constructMemPolyBatch(pcs.pp.nttctx, S, S_2));    

    // TxCom
    auto time1 = chrono::steady_clock::now();

    G2 C1 = pcs.commit_g2({id1, 1}) + pcs.pp.h2si[0] * gamma1;
    G2 C2 = pcs.commit_g2({id2, 1}) + pcs.pp.h2si[0] * gamma2;
    G2 A1 = pcs.commit_g2(constructMemPoly(pcs.pp.nttctx, S_1)) + pcs.pp.h2si[0] * delta1;
    G2 A2 = pcs.commit_g2(constructMemPoly(pcs.pp.nttctx, S_2)) + pcs.pp.h2si[0] * delta2;
    string buf1 = C1.getStr() + A1.getStr();
    string buf2 = C2.getStr() + A2.getStr();
    Fr Adr1, Adr2; Adr1.setHashOf(buf1); Adr2.setHashOf(buf2);
    Tx_Base Tx_out1 = {Adr1, C1, A1}; Tx_Base Tx_out2 = {Adr2, C2, A2};

    auto time2 = chrono::steady_clock::now();

    // TxPrv
    ZKAccSetup setup; setup.setup_from_pcs(pcs);
    PoK2 PoID(setup);
    ZKMP PoA1(setup); ZKMP PoA2(setup); ZKSP PoQ(setup);
    PoID.prove(Tx_in.C - pcs.pp.g2si[1], id1, gamma);
    PoA1.prove(C1, C_A, wit1, gamma1, Fr(0));
    PoA2.prove(C2, C_A, wit2, gamma2, Fr(0));
    PoQ.prove(A1, A2, Tx_in.A, w1, w2, delta1, delta2, delta);
    
    auto time3 = chrono::steady_clock::now();

#if VERBOSE
    auto t_MWG = duration_cast<microseconds>(time1-time0).count();
    auto t_Com = duration_cast<microseconds>(time2-time1).count();
    auto t_Prv = duration_cast<microseconds>(time3-time2).count();

    cout << "TxTransGEN - \t\t"
         << "MWG: " << t_MWG << "us \t\t"
         << "TxCom: " << t_Com << "us \t\t"
         << "TxPrv: " << t_Prv << "us" << endl;
#endif 

    return Tx_Trans {
        Tx_out1, Tx_out2,
        PoID, PoA1, PoA2, PoQ
    };
}

bool Tx_Trans_Vrfy (
    Tx_Trans &tx, PCS &pcs
) {
    // Check PoID
    bool checkPoID = PoK2_verify(&tx.PoID);

    // Check PoA
    bool checkPoA1 = ZKMP_verify(&tx.PoA1);
    bool checkPoA2 = ZKMP_verify(&tx.PoA2);

    // Check PoQ
    bool checkPoQ = ZKSP_verify(&tx.PoQ);

#if DEBUG        
    cout << checkPoID << checkPoA1 << checkPoA2 << checkPoQ << endl;
#endif

    return (checkPoID & checkPoA1 & checkPoA2 & checkPoQ);
}


// Summary Transaction
// Adr' = H(C'_loc, (C_i)_i, A)
Fr Tx_Summary_Adr(G2 &C_locp, vector<G2> &C_Is, G2 &A) {
    string buf = C_locp.getStr();
    for (uint32_t i = 0; i < C_Is.size(); i++) {
        buf += C_Is[i].getStr();
    }
    buf += A.getStr();
    Fr Adr; Adr.setHashOf(buf);
    return Adr;
}

static double elapsed_us(chrono::steady_clock::time_point a, chrono::steady_clock::time_point b) {
    return duration_cast<nanoseconds>(b - a).count() / 1000.0;
}

Tx_Summary Tx_Summary_Gen (
    // Public Inputs
    Tx_Base &Tx_in, PCS &pcs, AZKMPCRS &crs, Ledger &ledger, uint32_t v, vector<uint32_t> &T, G2 C_A,
    // Private Inputs
    FrVec &I_loc_prev, Fr gamma_loc, FrVec &I_loc, G1 wit_loc, FrVec &gamma_Is,
    // Provide Internal Randomnesses
    Fr gamma_locp,
    // Stage timers
    Tx_Summary_Log *log
) {
    uint32_t numTrans = T.size();
    uint32_t numComs = 2 * numTrans;
    uint32_t m = I_loc_prev.size();

    auto time0 = chrono::steady_clock::now();

    // Read sender and receiver ID commitments (C_{2j-1}, C_{2j}) from each reported Transfer
    vector<G2> C_Is(numComs);
    for (uint32_t j = 0; j < numTrans; j++) {
        C_Is[2*j] = ledger.trans[T[j]].Tx_out1.C;
        C_Is[2*j+1] = ledger.trans[T[j]].Tx_out2.C;
    }

    // ID matching: find id_i in I_loc with C_i = g2^{s+id_i} h2^{r_i}
    if (gamma_Is.size() != numComs) throw std::runtime_error("Summary: commitment randomness missing");
    mcl::fp::WindowMethod<G2> wmG2; wmG2.init(pcs.pp.g2si[0], 256, 4);
    vector<string> idKeys(I_loc.size());
    #pragma omp parallel for
    for (uint32_t j = 0; j < I_loc.size(); j++) {
        G2 _tmp;
        wmG2.mul(_tmp, I_loc[j]);
        idKeys[j] = _tmp.getStr(mcl::IoSerialize);
    }
    unordered_map<string, uint32_t> idTable;
    for (uint32_t j = 0; j < I_loc.size(); j++) {
        idTable[idKeys[j]] = j;
    }
    vector<string> comKeys(numComs);
    #pragma omp parallel for
    for (uint32_t i = 0; i < numComs; i++) {
        G2 _tmp = C_Is[i] - pcs.pp.h2si[0] * gamma_Is[i] - pcs.pp.g2si[1];
        comKeys[i] = _tmp.getStr(mcl::IoSerialize);
    }
    FrVec ids(numComs);
    for (uint32_t i = 0; i < numComs; i++) {
        auto it = idTable.find(comKeys[i]);
        if (it == idTable.end()) throw std::runtime_error("Summary: ID not found in current list");
        ids[i] = I_loc[it->second];
    }

    auto time1 = chrono::steady_clock::now();

    // Characteristic polynomials of the previous and current local ID lists
    FrVec prevPoly = constructMemPoly(pcs.pp.nttctx, I_loc_prev);
    FrVec curPoly = constructMemPoly(pcs.pp.nttctx, I_loc);

    auto time2 = chrono::steady_clock::now();

    // Local witnesses w_i = g1^{q_i(s)}, q_i(X) = I_loc(X) / (X + id_i), from the public powers in pp
    vector<G1> W_Is(numComs);
    #pragma omp parallel for
    for (uint32_t i = 0; i < numComs; i++) {
        FrvT_2 divret = PolyDiv(curPoly, {ids[i], 1});
        W_Is[i] = pcs.commit_g1(get<0>(divret));
    }

    // TxCom
    auto time3 = chrono::steady_clock::now();

    G2 C_locp = pcs.commit_g2(curPoly) + pcs.pp.h2si[0] * gamma_locp;
    Fr Adr = Tx_Summary_Adr(C_locp, C_Is, Tx_in.A);
    Tx_Base Tx_out1 = {Adr, C_locp, Tx_in.A};
    Tx_Base Tx_out2; Tx_out2.Adr.clear(); Tx_out2.C.clear(); Tx_out2.A.clear();

    auto time4 = chrono::steady_clock::now();

    // TxPrv
    ZKAccSetup setup; setup.setup_from_pcs(pcs);

    // PoID on the previous list: D = C_loc / g2^{s^m}, opening the lower m coefficients and r_loc
    PoKn PoID;
    FrVec lowCoeffs(prevPoly.begin(), prevPoly.begin() + m);
    PoID.prove(pcs, Tx_in.C - pcs.pp.g2si[m], lowCoeffs, gamma_loc);

    auto time5 = chrono::steady_clock::now();

    // AZKMP with C_A = C'_loc, r_A = r'_loc
    AZKMP PoAgg(setup, crs);
    PoAgg.prove(C_Is, C_locp, W_Is, gamma_Is, gamma_locp);

    auto time6 = chrono::steady_clock::now();

    // PoA for C'_loc and C_Aut with (w'_loc, r'_loc, 0)
    ZKMP PoA(setup);
    PoA.prove(C_locp, C_A, wit_loc, gamma_locp, Fr(0));

    auto time7 = chrono::steady_clock::now();

    if (log) {
        log->match_us = elapsed_us(time0, time1);
        log->regional_poly_us = elapsed_us(time1, time2);
        log->local_witness_us = elapsed_us(time2, time3);
        log->txcom_address_us = elapsed_us(time3, time4);
        log->poid_prove_us = elapsed_us(time4, time5);
        log->azkmp_prove_us = elapsed_us(time5, time6);
        log->poa_prove_us = elapsed_us(time6, time7);
    }

#if VERBOSE
    auto t_Com = duration_cast<microseconds>(time4-time0).count();
    auto t_Prv = duration_cast<microseconds>(time7-time4).count();

    cout << "TxSummary - \t\t"
         << "TxCom: " << t_Com << "us \t\t"
         << "TxPrv: " << t_Prv << "us" << endl;
#endif 

    return Tx_Summary {
        Tx_in, ledger.L, v, T, m,
        Tx_out1, Tx_out2,
        PoID, PoAgg, PoA
    };
}

bool Tx_Summary_Vrfy (
    Tx_Summary &tx, PCS &pcs, AZKMPCRS &crs, Ledger &ledger, G2 C_A,
    Tx_Summary_Log *log
) {
    Tx_Summary_Log _log;
    if (!log) log = &_log;
    auto reject = [&](const char *why) { log->fail = why; return false; };

    uint32_t numTrans = tx.T.size();
    uint32_t numComs = 2 * numTrans;

    auto time0 = chrono::steady_clock::now();

    // Ledger check
    if (tx.L != ledger.L) return reject("wrong local chain");
    if (numTrans < 1 || numComs > crs.Nmax) return reject("batch size out of range");
    for (uint32_t j = 0; j < numTrans; j++) {
        if (tx.T[j] >= ledger.trans.size()) return reject("unknown Transfer reference");
        if (j > 0 && tx.T[j] == tx.T[j-1]) return reject("duplicate Transfer reference");
        if (j > 0 && tx.T[j] < tx.T[j-1]) return reject("Transfer references not in ledger order");
        if (!ledger.trans[tx.T[j]].finalized) return reject("Transfer not finalized");
        if (ledger.trans[tx.T[j]].v != tx.v) return reject("Transfer not under list version v");
    }
    bool found = false;
    for (uint32_t i = 0; i < ledger.utxo.size(); i++) {
        if (ledger.utxo[i].Adr == tx.Tx_in.Adr) {
            tx.Tx_in = ledger.utxo[i];
            found = true;
            break;
        }
    }
    if (!found) return reject("input spent or unknown");
    vector<G2> C_Is(numComs);
    for (uint32_t j = 0; j < numTrans; j++) {
        C_Is[2*j] = ledger.trans[tx.T[j]].Tx_out1.C;
        C_Is[2*j+1] = ledger.trans[tx.T[j]].Tx_out2.C;
    }

    auto time1 = chrono::steady_clock::now();

    // Output check
    Fr Adr = Tx_Summary_Adr(tx.Tx_out1.C, C_Is, tx.Tx_in.A);
    if (!(tx.Tx_out1.Adr == Adr)) return reject("wrong address");
    if (!(tx.Tx_out1.A == tx.Tx_in.A)) return reject("SN accumulator changed");
    if (!tx.Tx_out2.Adr.isZero() || !tx.Tx_out2.C.isZero() || !tx.Tx_out2.A.isZero())
        return reject("second output not null");

    auto time2 = chrono::steady_clock::now();

    // Statements
    if (tx.m >= pcs.pp.g2si.size() || tx.PoID.zs.size() != tx.m + 1) return reject("wrong PoID length");
    tx.PoID.P = tx.Tx_in.C - pcs.pp.g2si[tx.m];
    tx.PoAgg.C_I = C_Is;
    tx.PoAgg.C_A = tx.Tx_out1.C;
    tx.PoA.C_I = tx.Tx_out1.C;
    tx.PoA.C_A = C_A;

    // Check PoID
    auto time3 = chrono::steady_clock::now();
    bool checkPoID = PoKn_verify(pcs, &tx.PoID);

    // Check PoAgg
    auto time4 = chrono::steady_clock::now();
    bool checkAgg = AZKMP_verify(&tx.PoAgg, crs);

    // Check PoA
    auto time5 = chrono::steady_clock::now();
    bool checkPoA = ZKMP_verify(&tx.PoA);
    auto time6 = chrono::steady_clock::now();

    log->ledger_check_us = elapsed_us(time0, time1);
    log->output_check_us = elapsed_us(time1, time2);
    log->poid_verify_us = elapsed_us(time3, time4);
    log->azkmp_verify_us = elapsed_us(time4, time5);
    log->poa_verify_us = elapsed_us(time5, time6);
    log->verify_core_us = elapsed_us(time3, time6);

#if DEBUG        
    cout << checkPoID << checkPoA << checkAgg << endl;
#endif    

    if (!checkPoID) return reject("PoID failed");
    if (!checkAgg) return reject("AZKMP failed");
    if (!checkPoA) return reject("PoA failed");
    return true;
}


// Tx_Base
string encodeTxBase(Tx_Base &tx) {
    return tx.Adr.getStr(mcl::IoSerialize) + tx.C.getStr(mcl::IoSerialize) + tx.A.getStr(mcl::IoSerialize);
}

bool decodeTxBase(Reader &rd, Tx_Base &tx) {
    return getFr(rd, tx.Adr) && getG2(rd, tx.C) && getG2(rd, tx.A);
}

// Summary Tx
string encodeSummary(Tx_Summary &tx) {
    string out = tx.Tx_in.Adr.getStr(mcl::IoSerialize);
    putU32(out, tx.L);
    putU32(out, tx.v);
    putU32(out, tx.T.size());
    for (uint32_t j = 0; j < tx.T.size(); j++) putU32(out, tx.T[j]);
    putU32(out, tx.m);
    out += encodeTxBase(tx.Tx_out1);
    out += encodeTxBase(tx.Tx_out2);
    out += encodePoKn(tx.PoID);
    out += encodeAZKMP(tx.PoAgg);
    out += encodeZKMP(tx.PoA);
    return out;
}

bool decodeSummary(const string &buf, Tx_Summary &tx) {
    Reader rd(buf);
    uint32_t numTrans;
    if (!(getFr(rd, tx.Tx_in.Adr) && getU32(rd, tx.L) && getU32(rd, tx.v) && getU32(rd, numTrans))) return false;
    // |T| is bounded by the remaining length before allocating
    if ((size_t)numTrans * 4 > buf.size() - rd.pos) return false;
    tx.T.resize(numTrans);
    for (uint32_t j = 0; j < numTrans; j++) if (!getU32(rd, tx.T[j])) return false;
    if (!getU32(rd, tx.m)) return false;
    if ((size_t)tx.m * 32 > buf.size() - rd.pos) return false;   // Fr is 32 B
    if (!(decodeTxBase(rd, tx.Tx_out1) && decodeTxBase(rd, tx.Tx_out2))) return false;
    if (!decodePoKn(rd, tx.m, tx.PoID)) return false;
    if (!decodeAZKMP(rd, 2 * numTrans, tx.PoAgg)) return false;
    if (!decodeZKMP(rd, tx.PoA)) return false;
    return rd.done();
}
