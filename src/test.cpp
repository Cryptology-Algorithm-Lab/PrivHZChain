#include "test.h"

#include <algorithm>
#include <numeric>
#include <utility>
#include <string>
#include <vector>
#include <filesystem>
#include <sstream>
#include <functional>
#include <type_traits>
#include <ctime>
#include <omp.h>
#include <sys/utsname.h>
#include <sys/syscall.h>
#include <unistd.h>
#include <dirent.h>
#include <thread>
#include <atomic>

using Clock = std::chrono::steady_clock;

static inline double us_since(Clock::time_point a, Clock::time_point b) {
    return std::chrono::duration_cast<std::chrono::nanoseconds>(b - a).count() / 1000.0;
}

// ===== Run configuration =====
// Sizes and repetitions follow cases.csv (fromGPT kit). --smoke shrinks them for a functional run.
struct Config {
    std::string device = "server";
    std::string dir = ".";
    std::string run_id;
    std::string command;
    int threads = 0;
    std::vector<uint32_t> ks = {128, 256, 512, 1024};
    uint32_t k_max = 1024;
    uint32_t global_ids = 4242;
    uint32_t m_list = 2048;
    uint32_t check_k = 128;
    uint32_t transfers = 0;       // --transfers N: only the batch cases with N transfers (k = 2N), e.g. the first 64-transfer check
    int warmups = 5;
    int repeats = 30;
    int setup_reps = 10;
    std::vector<uint32_t> gm_vals = {5000, 20000, 80000, 320000};
    std::vector<uint32_t> sn_vals = {250, 500, 1000, 2000};
    int legacy_reps = 1000;
    std::vector<uint32_t> tx_vals = {256, 512, 1024, 2048};   // TxGenTest sizes of the earlier code
    int mcl_threads = 0;          // threads observed running one mulVecMT call (runs.csv mcl_threads)

    void smoke() {
        ks = {2, 4}; k_max = 4; global_ids = 16; m_list = 8; check_k = 4;
        warmups = 1; repeats = 2; setup_reps = 2;
        gm_vals = {16, 32}; sn_vals = {4, 8}; legacy_reps = 2; tx_vals = {8, 16};
    }
} g_cfg;

// ===== Measurements (measurements.csv, statistics.csv, runs.csv) =====
struct Meas {
    std::string run_id, device;
    std::string case_id, sample_id, dataset_id;
    int iteration, warmup;
    std::string metric;
    double value;
    std::string unit;
    int accepted;                  // 1, 0, or -1 (not applicable)
    std::string failure_reason, note;
};

struct RunInfo {
    std::string case_id;
    std::string run_id, device;
    int threads = 0, mcl_threads = 0;
    std::string k_max, global_ids, m_prev, m_current, transfers_N, commitments_k, unique_ids;
    std::string sn_count, suspension_set_size, crs_id, gt_bytes, commitment_list_mode, note;
    std::string cache_policy = "none", preprocessing = "none";
    std::string normalization;     // per_commitment / per_transfer (besides batch)
    uint32_t denominator = 1;
};

static std::string csvField(const std::string &s) {
    if (s.find_first_of(",\"\n") == std::string::npos) return s;
    std::string out = "\"";
    for (char ch : s) { if (ch == '"') out += '"'; out += ch; }
    return out + "\"";
}

static std::string num(double v) {
    std::ostringstream os; os << std::fixed << std::setprecision(3) << v; return os.str();
}

static std::string fmt(double v, const std::string &unit) {
    if (std::isnan(v)) return "";
    if (unit != "us" && v == std::floor(v)) { std::ostringstream os; os << std::fixed << std::setprecision(0) << v; return os.str(); }
    return num(v);
}

struct Stat {
    long n_valid = 0, n_failed = 0;
    double mean = 0, median = 0, sd = 0, p95 = 0, min = 0, max = 0;
};

// p95 = ceil(0.95 n)-th value after sorting; sample standard deviation (n - 1)
static Stat stats(std::vector<double> s, long failed) {
    Stat r; r.n_valid = s.size(); r.n_failed = failed;
    if (s.empty()) return r;
    std::sort(s.begin(), s.end());
    size_t n = s.size();
    r.min = s.front(); r.max = s.back();
    r.mean = std::accumulate(s.begin(), s.end(), 0.0) / n;
    r.median = (n % 2) ? s[n / 2] : (s[n / 2 - 1] + s[n / 2]) / 2;
    r.p95 = s[(n * 95 + 99) / 100 - 1];
    double acc = 0;
    for (double x : s) acc += (x - r.mean) * (x - r.mean);
    r.sd = (n > 1) ? std::sqrt(acc / (n - 1)) : 0;
    return r;
}

struct Bench {
    std::vector<Meas> rows;
    std::vector<RunInfo> runs;
    bool verbose = true;

    void add(const std::string &case_id, const std::string &sample_id, const std::string &dataset_id,
             int iteration, int warmup, const std::string &metric, double value, const std::string &unit,
             int accepted = -1, const std::string &fail = "", const std::string &note = "") {
        rows.push_back(Meas{g_cfg.run_id, g_cfg.device, case_id, sample_id, dataset_id, iteration, warmup,
                            metric, value, unit, accepted, fail, note});
    }

    void run(RunInfo info) {
        for (auto &r : runs) if (r.case_id == info.case_id && r.run_id == g_cfg.run_id) return;
        info.run_id = g_cfg.run_id; info.device = g_cfg.device; info.threads = omp_get_max_threads();
        info.mcl_threads = g_cfg.mcl_threads;
        runs.push_back(info);
    }

    // Tests kept from the earlier code (checklist section 4 re-measurement: Table II, Fig. 14, Table III).
    // Not cases of cases.csv: written to the test log only, not to the CSV files.
    void record(const std::string& test, long size, const std::string& metric, std::vector<double> s) {
        Stat st = stats(s, 0);
        std::cout << "  [" << test << "] size=" << size << " " << metric << "_us: mean " << num(st.mean) << " median " << num(st.median)
                  << " p95 " << num(st.p95) << " sd " << num(st.sd) << " min " << num(st.min) << " max " << num(st.max)
                  << " n " << st.n_valid << " (" << g_cfg.device << ", " << omp_get_max_threads() << " threads)" << std::endl;
    }

    void value(const std::string& test, long size, const std::string& metric, double v) {
        std::cout << "  [" << test << "] size=" << size << " " << metric << "_us: " << num(v) << " n 1 ("
                  << g_cfg.device << ", " << omp_get_max_threads() << " threads)" << std::endl;
    }

    // Groups of (case_id, metric, unit) over non-warmup rows, in order of first appearance
    std::vector<std::tuple<std::string, std::string, std::string, std::string>> groups() const {
        std::vector<std::tuple<std::string, std::string, std::string, std::string>> g;
        for (auto &r : rows) {
            auto key = std::make_tuple(r.run_id, r.case_id, r.metric, r.unit);
            if (std::find(g.begin(), g.end(), key) == g.end()) g.push_back(key);
        }
        return g;
    }

    Stat statOf(const std::string &rid, const std::string &cid, const std::string &metric) const {
        std::vector<double> v; long failed = 0;
        for (auto &r : rows) {
            if (r.run_id != rid || r.case_id != cid || r.metric != metric || r.warmup) continue;
            if (r.accepted == 0) failed++; else v.push_back(r.value);
        }
        return stats(v, failed);
    }

    const RunInfo *info(const std::string &rid, const std::string &cid) const {
        for (auto &r : runs) if (r.case_id == cid && r.run_id == rid) return &r;
        return nullptr;
    }

    void dumpConsole() const {
        if (!verbose) return;
        std::cout << "\n========================= BENCHMARK SUMMARY =========================\n";
        std::cout << std::left << std::setw(26) << "run" << std::setw(22) << "case" << std::setw(22) << "metric" << std::right
                  << std::setw(15) << "mean" << std::setw(15) << "median" << std::setw(15) << "p95"
                  << std::setw(7) << "n" << std::setw(7) << "fail" << std::setw(7) << "unit" << "\n";
        for (auto &[rid, cid, metric, unit] : groups()) {
            Stat s = statOf(rid, cid, metric);
            std::cout << std::left << std::setw(26) << rid << std::setw(22) << cid << std::setw(22) << metric << std::right
                      << std::setw(15) << fmt(s.mean, unit) << std::setw(15) << fmt(s.median, unit)
                      << std::setw(15) << fmt(s.p95, unit) << std::setw(7) << s.n_valid
                      << std::setw(7) << s.n_failed << std::setw(7) << unit << "\n";
        }
    }

    void dumpCsv(const std::string &prefix) const;
};

static Bench g_bench;

static std::string readProc(const char *path, const char *key) {
    std::ifstream f(path); std::string line;
    while (std::getline(f, line)) {
        if (line.rfind(key, 0) == 0) {
            size_t p = line.find(':');
            if (p == std::string::npos) return "";
            size_t q = line.find_first_not_of(" \t", p + 1);
            return q == std::string::npos ? "" : line.substr(q);
        }
    }
    return "";
}

// Opens one of the kit's CSV files (same name and header). A new file starts with the UTF-8 BOM and
// the header; an existing file is appended to, so the server and laptop runs can share one file.
static std::ofstream openCsv(const std::string &path, const std::string &header) {
    bool exists = std::filesystem::exists(path);
    std::ofstream f(path, std::ios::app);
    if (!exists) f << "\xEF\xBB\xBF" << header << "\r\n";
    return f;
}

void Bench::dumpCsv(const std::string &prefix) const {
    std::vector<const Meas *> sel;
    for (auto &r : rows) sel.push_back(&r);

    std::ofstream fm = openCsv(prefix + "measurements.csv",
        "run_id,case_id,sample_id,dataset_id,device,iteration,warmup,metric,value,unit,accepted,failure_reason,note");
    for (auto *rp : sel) {
        const Meas &r = *rp;
        fm << r.run_id << "," << csvField(r.case_id) << "," << csvField(r.sample_id) << ","
           << csvField(r.dataset_id) << "," << r.device << "," << r.iteration << "," << r.warmup << ","
           << r.metric << "," << fmt(r.value, r.unit) << "," << r.unit << ","
           << (r.accepted < 0 ? "" : std::to_string(r.accepted)) << "," << csvField(r.failure_reason) << ","
           << csvField(r.note) << "\r\n";
    }

    std::ofstream fs = openCsv(prefix + "statistics.csv",
        "run_id,case_id,device,metric,unit,n_valid,n_failed,mean,median,sample_stddev,p95,min,max,normalization,denominator");
    for (auto &[rid, cid, metric, unit] : groups()) {
        Stat s = statOf(rid, cid, metric);
        const RunInfo *ri = info(rid, cid);
        std::string device = ri ? ri->device : "";
        std::vector<std::pair<std::string, uint32_t>> norms = {{"batch", 1}};
        if (ri && !ri->normalization.empty()) norms.push_back({ri->normalization, ri->denominator});
        for (auto &[norm, den] : norms) {
            fs << rid << "," << csvField(cid) << "," << device << "," << metric << "," << unit << ","
               << s.n_valid << "," << s.n_failed << ",";
            if (s.n_valid == 0) fs << ",,,,,,";
            else fs << fmt(s.mean / den, unit) << "," << fmt(s.median / den, unit) << "," << fmt(s.sd / den, unit) << ","
                    << fmt(s.p95 / den, unit) << "," << fmt(s.min / den, unit) << "," << fmt(s.max / den, unit) << ",";
            fs << norm << "," << den << "\r\n";
        }
    }

    struct utsname u; uname(&u);
    std::string os = std::string(u.sysname) + " " + u.release;
    std::string cpu = readProc("/proc/cpuinfo", "model name");
    std::string mem = readProc("/proc/meminfo", "MemTotal");
    std::string ram = mem.empty() ? "" : num(std::stod(mem) * 1024.0 / 1e9);
    std::ofstream fr = openCsv(prefix + "runs.csv",
        "run_id,case_id,device,cpu,ram_gb,os,compiler,build_flags,code_commit,mcl_commit,omp_threads,mcl_threads,curve,k_max,global_ids,m_prev,m_current,transfers_N,commitments_k,unique_ids,sn_count,suspension_set_size,crs_id,cache_policy,preprocessing,encoding,gt_bytes,commitment_list_mode,command,note");
    for (auto &r : runs) {
        bool used = false;
        for (auto *m : sel) if (m->run_id == r.run_id && m->case_id == r.case_id) { used = true; break; }
        if (!used) continue;
        fr << r.run_id << "," << csvField(r.case_id) << "," << r.device << "," << csvField(cpu) << ","
           << ram << "," << csvField(os) << "," << csvField(std::string("gcc ") + __VERSION__) << ","
           << csvField(PRIVHZCHAIN_BUILD_FLAGS) << "," << PRIVHZCHAIN_COMMIT << "," << PRIVHZCHAIN_MCL_COMMIT << ","
           << r.threads << "," << r.mcl_threads << ",BLS12-381,"
           << r.k_max << "," << r.global_ids << "," << r.m_prev << "," << r.m_current << ","
           << r.transfers_N << "," << r.commitments_k << "," << r.unique_ids << ","
           << r.sn_count << "," << r.suspension_set_size << "," << r.crs_id << ","
           << csvField(r.cache_policy) << "," << csvField(r.preprocessing) << ","
           << "mcl IoSerialize (Fr 32 B / G1 48 B / G2 96 B / GT 576 B; counts u32 LE),"
           << r.gt_bytes << "," << csvField(r.commitment_list_mode) << "," << csvField(g_cfg.command) << ","
           << csvField(r.note + (r.note.empty() ? "" : "; ") +
                       "mcl_threads = threads observed running one mulVecMT call with cpuN = omp_threads "
                       "(/proc/self/task state R, maximum over samples); inside parallel loops mcl gets cpuN = 1") << "\r\n";
    }
    std::cout << "[bench] appended " << sel.size() << " measurement rows to " << prefix
              << "{measurements,statistics,runs}.csv\n";
}

// throws if any verify returns false
template <class P, class V>
static std::pair<std::vector<double>, std::vector<double>>
benchProveVerify(int iters, P prove, V verify) {
    std::vector<double> ps, vs;
    ps.reserve(iters);
    vs.reserve(iters);
    for (int i = 0; i < iters; ++i) {
        auto t0 = Clock::now(); prove();
        auto t1 = Clock::now(); bool ok = verify();
        auto t2 = Clock::now();
        if (!ok) throw std::runtime_error("verification failed");
        ps.push_back(us_since(t0, t1));
        vs.push_back(us_since(t1, t2));
    }
    return {ps, vs};
}

// ===== Test vectors (server writes, laptop reads; file I/O is outside every timer) =====
static std::string vecPath(const std::string &name) { return g_cfg.dir + "/testvectors/" + name; }

static void writeFile(const std::string &path, const std::string &data) {
    std::ofstream f(path, std::ios::binary);
    f.write(data.data(), data.size());
    if (!f) throw std::runtime_error("cannot write " + path);
}

static std::string readFile(const std::string &path) {
    std::ifstream f(path, std::ios::binary);
    if (!f) throw std::runtime_error("cannot read " + path);
    return std::string(std::istreambuf_iterator<char>(f), std::istreambuf_iterator<char>());
}

// Samples: warmups, count, then (length, bytes) per sample
static std::string packSamples(int warmups, const std::vector<std::string> &samples) {
    std::string out;
    putU32(out, warmups); putU32(out, samples.size());
    for (auto &s : samples) { putU32(out, s.size()); out += s; }
    return out;
}

static std::vector<std::string> unpackSamples(const std::string &buf, int &warmups) {
    Reader rd(buf); uint32_t w, n, len;
    if (!getU32(rd, w) || !getU32(rd, n)) throw std::runtime_error("bad sample file");
    warmups = w;
    std::vector<std::string> out;
    for (uint32_t i = 0; i < n; i++) {
        if (!getU32(rd, len) || rd.pos + len > buf.size()) throw std::runtime_error("bad sample file");
        out.push_back(buf.substr(rd.pos, len)); rd.pos += len;
    }
    return out;
}

// pp = ({g1^{s^i}, g2^{s^i}}_i, h2) as in Section IV-A; g and h are derived by setup_from_pcs; s is not stored
static std::string encodePP(PCS &pcs) {
    std::string out; putU32(out, pcs.pp.g1si.size());
    for (auto &x : pcs.pp.g1si) out += x.getStr(mcl::IoSerialize);
    for (auto &x : pcs.pp.g2si) out += x.getStr(mcl::IoSerialize);
    out += pcs.pp.h2si[0].getStr(mcl::IoSerialize);
    return out;
}

static void decodePP(Reader &rd, PCS &pcs) {
    uint32_t n;
    if (!getU32(rd, n) || (size_t)n * 144 + 96 > rd.buf.size() - rd.pos) throw std::runtime_error("bad pp file");
    pcs.pp.g1si.resize(n); pcs.pp.g2si.resize(n); pcs.pp.h2si.resize(1);
    for (auto &x : pcs.pp.g1si) if (!getG1(rd, x)) throw std::runtime_error("bad pp file");
    for (auto &x : pcs.pp.g2si) if (!getG2(rd, x)) throw std::runtime_error("bad pp file");
    if (!getG2(rd, pcs.pp.h2si[0])) throw std::runtime_error("bad pp file");
    pcs.pp.nttctx.init(n);
}

static std::string hexOf(const std::string &s) {
    static const char *h = "0123456789abcdef";
    std::string out;
    for (unsigned char ch : s) { out += h[ch >> 4]; out += h[ch & 15]; }
    return out;
}
void ZKMP_test() {
    cout << "<<< ZKMP TEST >>>" << endl;

    PCS pcs; pcs.setup(8);
    ZKAccSetup setup; setup.setup_from_pcs(pcs);

    FrVec A = {120, 274, 225, 85, 15, 1};
    FrVec I = {1, 1};

    G2 C_A = pcs.commit_g2(A);
    G2 C_I = pcs.commit_g2(I);
    Fr r_I; r_I.setByCSPRNG();
    Fr r_A; r_A.setByCSPRNG();
    C_I = C_I + setup.h2 * r_I;
    C_A = C_A + setup.h2 * r_A;

    G1 pi_I = pcs.commit_g1(PolyLongDiv(A, I));

    ZKMP zkmp(setup);

    auto [ps, vs] = benchProveVerify(g_cfg.legacy_reps,
        [&] { zkmp.prove(C_I, C_A, pi_I, r_I, r_A); },
        [&] { return ZKMP_verify(&zkmp); });

    g_bench.record("ZKMP", 8, "prove",  ps);
    g_bench.record("ZKMP", 8, "verify", vs);
}

void ZKNMP_test() {
    cout << "<<< ZKNMP TEST >>>" << endl;

    PCS pcs; pcs.setup(8);
    ZKAccSetup setup; setup.setup_from_pcs(pcs);

    FrVec polyA = {6, 11, 6, 1};
    FrVec polyI = {4, 1};

    FrvT_3 out = xGCD(pcs.pp.nttctx, polyA, polyI);
    FrVec alpha = get<0>(out);
    FrVec beta  = get<1>(out);

    G1 w_A = pcs.commit_g1(alpha);
    G1 w_I = pcs.commit_g1(beta);

    G2 C_I = pcs.commit_g2(polyI);
    G2 C_A = pcs.commit_g2(polyA);

    Fr r_I; r_I.setByCSPRNG();
    Fr r_A; r_A.setByCSPRNG();
    C_I = C_I + setup.h2 * r_I;
    C_A = C_A + setup.h2 * r_A;

    ZKNMP nmp(setup);

    auto [ps, vs] = benchProveVerify(g_cfg.legacy_reps,
        [&] { nmp.prove(C_I, C_A, w_I, w_A, r_I, r_A); },
        [&] { return ZKNMP_verify(&nmp); });

    g_bench.record("ZKNMP", 8, "prove",  ps);
    g_bench.record("ZKNMP", 8, "verify", vs);
}

void ZKSP_test() {
    cout << "<<< ZKSP TEST >>>" << endl;

    PCS pcs; pcs.setup(8);
    ZKAccSetup setup; setup.setup_from_pcs(pcs);

    FrVec Ax = {24, -50, 35, -10, 1};
    FrVec Ix = {2, -3, 1};
    FrVec Jx = {12, -7, 1};

    G2 C_A = pcs.commit_g2(Ax);
    G2 C_I = pcs.commit_g2(Ix);
    G2 C_J = pcs.commit_g2(Jx);

    G1 pi_I = pcs.commit_g1(PolyLongDiv(Ax, Ix));
    G1 pi_J = pcs.commit_g1(PolyLongDiv(Ax, Jx));

    Fr r_A; r_A.setByCSPRNG();
    Fr r_I; r_I.setByCSPRNG();
    Fr r_J; r_J.setByCSPRNG();

    C_A = C_A + setup.h2 * r_A;
    C_I = C_I + setup.h2 * r_I;
    C_J = C_J + setup.h2 * r_J;

    ZKSP pi3(setup);

    auto [ps, vs] = benchProveVerify(g_cfg.legacy_reps,
        [&] { pi3.prove(C_I, C_J, C_A, pi_I, pi_J, r_I, r_J, r_A); },
        [&] { return ZKSP_verify(&pi3); });

    g_bench.record("ZKSP", 8, "prove",  ps);
    g_bench.record("ZKSP", 8, "verify", vs);
}

void TxGenTest() {
    cout << "<<< TxGen TEST >>>" << endl;

    for (auto val : g_cfg.tx_vals) {
        cout << "  # Txs: " << val << endl;

        PCS pcs; pcs.setup(4243);

        FrVec IDSet(4242);
        for (uint32_t i = 0; i < 4242; i++) IDSet[i].setByCSPRNG();
        Fr id1 = IDSet[42];
        Fr id2 = IDSet[56];
        G1 wit1 = memWitGen(pcs, IDSet, id1);
        G1 wit2 = memWitGen(pcs, IDSet, id2);
        G2 C_A  = pcs.commit_g2(constructMemPoly(pcs.pp.nttctx, IDSet));

        FrVec SN(val);
        for (uint32_t i = 0; i < val; i++) SN[i].setByCSPRNG();
        FrVec S1 = FrVec(SN.begin(), SN.begin() + val / 5);
        FrVec S2 = FrVec(SN.begin() + val / 5, SN.end());

        Fr gamma, delta; gamma.setByCSPRNG(); delta.setByCSPRNG();
        auto a0 = Clock::now();
        Tx_Entry TxEntry = Tx_Entry_Gen(pcs, C_A, SN, id1, wit1, gamma, delta);
        auto a1 = Clock::now();
        bool entry_vrfy = Tx_Entry_Vrfy(TxEntry, pcs);
        auto a2 = Clock::now();
        if (!entry_vrfy) throw std::runtime_error("Tx_Entry verify failed");
        g_bench.value("TxGen", val, "entry_gen",    us_since(a0, a1));
        g_bench.value("TxGen", val, "entry_verify", us_since(a1, a2));

        Fr gamma1, gamma2, delta1, delta2;
        gamma1.setByCSPRNG(); gamma2.setByCSPRNG();
        delta1.setByCSPRNG(); delta2.setByCSPRNG();
        a0 = Clock::now();
        Tx_Trans TxTrans = Tx_Trans_Gen(
            TxEntry.Tx_out, pcs, C_A, SN, S1, S2, id1, id2, wit1, wit2,
            gamma, delta, gamma1, gamma2, delta1, delta2);
        a1 = Clock::now();
        bool trans_vrfy = Tx_Trans_Vrfy(TxTrans, pcs);
        a2 = Clock::now();
        if (!trans_vrfy) throw std::runtime_error("Tx_Trans verify failed");
        g_bench.value("TxGen", val, "transfer_gen",    us_since(a0, a1));
        g_bench.value("TxGen", val, "transfer_verify", us_since(a1, a2));

        Fr gammap; gammap.setByCSPRNG();
        a0 = Clock::now();
        Tx_Exit TxExit = Tx_Exit_Gen(
            TxEntry.Tx_out, pcs, C_A, SN, S1, S2, id1, wit1, gamma, delta,
            gammap, delta1, delta2);
        a1 = Clock::now();
        bool exit_vrfy = Tx_Exit_Vrfy(TxExit, pcs);
        a2 = Clock::now();
        if (!exit_vrfy) throw std::runtime_error("Tx_Exit verify failed");
        g_bench.value("TxGen", val, "exit_gen",    us_since(a0, a1));
        g_bench.value("TxGen", val, "exit_verify", us_since(a1, a2));
    }
}

// ===== Datasets (cases.csv: global 4242 IDs, previous/current local lists 2048, k = 2N) =====
enum Variant { BASE, REPEAT_ID, NEW_ENROLL };

// Adr <- H(C, A) (Fig. 9), hashed as in Tx_Entry_Gen
static Fr outputAdr(G2 &C, G2 &A) {
    string buf = C.getStr() + A.getStr();
    Fr Adr; Adr.setHashOf(buf);
    return Adr;
}

// Transfer output (Adr, C, A) for ID id with commitment randomness r; A hides one random SN
static Tx_Base transferOutput(PCS &pcs, Fr id, Fr r) {
    Fr sn, delta; sn.setByCSPRNG(); delta.setByCSPRNG();
    G2 C = pcs.commit_g2({id, 1}) + pcs.pp.h2si[0] * r;
    G2 A = pcs.commit_g2({sn, 1}) + pcs.pp.h2si[0] * delta;
    return Tx_Base{outputAdr(C, A), C, A};
}

struct Dataset {
    std::string id;
    uint32_t k = 0, N = 0;
    // Public part (written to the vector file)
    Ledger ledger;
    uint32_t v = 1;
    vector<uint32_t> T;
    G2 C_A;                    // C_Aut
    G2 C_locp;                 // C'_loc of the standalone AZKMP / ZKMP statement
    vector<G2> C_Is;           // first k commitments of the reported Transfers
    string digest;             // CRS digest
    uint32_t n_global = 0, n_prev = 0, n_cur = 0, unique_ids = 0;
    // Private part (server only)
    FrVec IDSet, I_loc_prev, I_loc, ids, gamma_Is, r_Is;
    Fr gamma_loc, gamma_locp;
    G1 wit_loc;
    vector<G1> W_Is;
};

static Dataset makeDataset(PCS &pcs, AZKMPCRS &crs, const std::string &id, uint32_t k, Variant var) {
    Dataset d; d.id = id; d.k = k; d.N = (k + 1) / 2;
    uint32_t m = g_cfg.m_list;
    uint32_t global = g_cfg.global_ids + (var == NEW_ENROLL ? 1 : 0);
    uint32_t numComs = 2 * d.N;

    d.IDSet.resize(global);
    for (auto &x : d.IDSet) x.setByCSPRNG();
    d.I_loc_prev.assign(d.IDSet.begin(), d.IDSet.begin() + m);
    d.I_loc = d.I_loc_prev;
    if (var == NEW_ENROLL) d.I_loc.push_back(d.IDSet[m]);

    // GM: C_Aut (r = 0) and the witness w'_loc of the whole current local list
    d.C_A = pcs.commit_g2(constructMemPoly(pcs.pp.nttctx, d.IDSet));
    FrVec M = d.IDSet, L = d.I_loc;
    d.wit_loc = pcs.commit_g1(constructMemPolyBatch(pcs.pp.nttctx, M, L));

    // IDs of the reported outputs: distinct (base), each ID in two Transfers (repeat), or including the new ID
    d.ids.resize(numComs);
    for (uint32_t i = 0; i < numComs; i++)
        d.ids[i] = (var == REPEAT_ID) ? d.I_loc[i % d.N] : d.I_loc[i];
    if (var == NEW_ENROLL) d.ids[0] = d.I_loc[m];
    // Distinct IDs among the k commitments of the statement
    { FrVec u(d.ids.begin(), d.ids.begin() + k); std::sort(u.begin(), u.end(), [](const Fr &a, const Fr &b) { return a.getStr() < b.getStr(); });
      d.unique_ids = std::unique(u.begin(), u.end()) - u.begin(); }

    // Ledger: N finalized Transfers under list version v, in ledger order
    d.ledger.L = 1;
    d.gamma_Is.resize(numComs);
    for (uint32_t j = 0; j < d.N; j++) {
        d.gamma_Is[2*j].setByCSPRNG(); d.gamma_Is[2*j+1].setByCSPRNG();
        Tx_Base out1 = transferOutput(pcs, d.ids[2*j], d.gamma_Is[2*j]);
        Tx_Base out2 = transferOutput(pcs, d.ids[2*j+1], d.gamma_Is[2*j+1]);
        d.ledger.trans.push_back(Ledger_Trans{out1, out2, true, d.v});
        d.T.push_back(j);
    }

    // Dedicated Entry of the local manager: (Adr, C_loc, A) with the previous list and a separate SN accumulator
    d.gamma_loc.setByCSPRNG();
    G2 C_loc = pcs.commit_g2(constructMemPoly(pcs.pp.nttctx, d.I_loc_prev)) + pcs.pp.h2si[0] * d.gamma_loc;
    Fr sn, delta; sn.setByCSPRNG(); delta.setByCSPRNG();
    G2 A = pcs.commit_g2({sn, 1}) + pcs.pp.h2si[0] * delta;
    d.ledger.utxo.push_back(Tx_Base{outputAdr(C_loc, A), C_loc, A});

    // Standalone AZKMP / ZKMP statement: the same commitments, C'_loc with a fixed r'_loc, prepared local witnesses
    FrVec curPoly = constructMemPoly(pcs.pp.nttctx, d.I_loc);
    d.gamma_locp.setByCSPRNG();
    d.C_locp = pcs.commit_g2(curPoly) + pcs.pp.h2si[0] * d.gamma_locp;
    d.C_Is.resize(k); d.W_Is.resize(k);
    for (uint32_t i = 0; i < k; i++) {
        d.C_Is[i] = (i % 2 == 0) ? d.ledger.trans[i / 2].Tx_out1.C : d.ledger.trans[i / 2].Tx_out2.C;
        FrvT_2 divret = PolyDiv(curPoly, {d.ids[i], 1});
        d.W_Is[i] = pcs.commit_g1(get<0>(divret));
    }
    d.r_Is.assign(d.gamma_Is.begin(), d.gamma_Is.begin() + k);
    d.n_global = global; d.n_prev = d.I_loc_prev.size(); d.n_cur = d.I_loc.size();
    d.digest = crs.digest;
    return d;
}

// Dataset file (named by the cases.csv condition): pp, then the public part of the dataset
static std::string encodeDataset(Dataset &d, PCS &pcs) {
    std::string out = encodePP(pcs);
    putU32(out, d.k); putU32(out, d.ledger.L); putU32(out, d.v);
    putU32(out, d.n_global); putU32(out, d.n_prev); putU32(out, d.n_cur); putU32(out, d.unique_ids);
    putU32(out, d.ledger.trans.size());
    for (auto &t : d.ledger.trans) {
        out += encodeTxBase(t.Tx_out1) + encodeTxBase(t.Tx_out2);
        putU32(out, t.finalized); putU32(out, t.v);
    }
    putU32(out, d.ledger.utxo.size());
    for (auto &o : d.ledger.utxo) out += encodeTxBase(o);
    putU32(out, d.T.size());
    for (auto t : d.T) putU32(out, t);
    out += d.C_A.getStr(mcl::IoSerialize) + d.C_locp.getStr(mcl::IoSerialize);
    out += d.digest;
    return out;
}

static Dataset decodeDataset(const std::string &id, const std::string &buf, PCS *pcs = nullptr) {
    Dataset d; d.id = id;
    Reader rd(buf); uint32_t n, x;
    if (pcs) decodePP(rd, *pcs);
    else {
        if (!getU32(rd, n) || (size_t)n * 144 + 96 > buf.size() - rd.pos) throw std::runtime_error("bad dataset file " + id);
        rd.pos += (size_t)n * 144 + 96;
    }
    bool ok = getU32(rd, d.k) && getU32(rd, d.ledger.L) && getU32(rd, d.v) &&
              getU32(rd, d.n_global) && getU32(rd, d.n_prev) && getU32(rd, d.n_cur) && getU32(rd, d.unique_ids) &&
              getU32(rd, n);
    for (uint32_t j = 0; ok && j < n; j++) {
        Ledger_Trans t;
        ok = decodeTxBase(rd, t.Tx_out1) && decodeTxBase(rd, t.Tx_out2) && getU32(rd, x) && getU32(rd, t.v);
        t.finalized = (x != 0);
        d.ledger.trans.push_back(t);
    }
    ok = ok && getU32(rd, n);
    for (uint32_t j = 0; ok && j < n; j++) { Tx_Base o; ok = decodeTxBase(rd, o); d.ledger.utxo.push_back(o); }
    ok = ok && getU32(rd, n);
    for (uint32_t j = 0; ok && j < n; j++) { ok = getU32(rd, x); d.T.push_back(x); }
    ok = ok && getG2(rd, d.C_A) && getG2(rd, d.C_locp) && rd.pos + 32 == buf.size();
    if (!ok) throw std::runtime_error("bad dataset file " + id);
    d.digest = buf.substr(rd.pos);
    d.N = d.T.size();
    d.C_Is.resize(d.k);
    for (uint32_t i = 0; i < d.k; i++)
        d.C_Is[i] = (i % 2 == 0) ? d.ledger.trans[d.T[i / 2]].Tx_out1.C : d.ledger.trans[d.T[i / 2]].Tx_out2.C;
    return d;
}

static RunInfo runInfo(const std::string &cid, Dataset &d, bool summary, const std::string &crs_id, double digest_us = 0) {
    RunInfo r; r.case_id = cid;
    r.k_max = std::to_string(g_cfg.k_max);
    r.global_ids = std::to_string(d.n_global);
    r.m_prev = summary ? std::to_string(d.n_prev) : "";
    r.m_current = std::to_string(d.n_cur);
    r.transfers_N = summary ? std::to_string(d.N) : "";
    r.commitments_k = std::to_string(summary ? 2 * d.N : d.k);
    r.unique_ids = d.unique_ids ? std::to_string(d.unique_ids) : "";
    r.crs_id = crs_id;
    r.gt_bytes = "576";
    r.commitment_list_mode = summary ? "restored from ledger through T (not transmitted)" : "statement input";
    r.normalization = summary ? "per_transfer" : "per_commitment";
    if (!crs_id.empty()) {
        r.preprocessing = "CRS digest H(pp, g) computed once in AZKMPCRS::setup in " + num(digest_us) +
                          " us on this device (inside crs_gen_us of the CRS case) and reused by every AZKMP proof and verification";
        r.cache_policy = "CRS digest cached for the run";
    }
    if (summary) r.cache_policy += "; ID table, characteristic polynomials and local witnesses recomputed per Summary";
    r.note = "multi-pairing: one millerLoopVec and one finalExp per pairing product (ZKMP prove 2 / verify 3 terms; AZKMP prove 2 / verify k+2 terms); no pairing precomputation";
    r.denominator = summary ? d.N : d.k;
    return r;
}

static Tx_Summary emptySummary(ZKAccSetup &setup, AZKMPCRS &crs) {
    return Tx_Summary{Tx_Base(), 0, 0, {}, 0, Tx_Base(), Tx_Base(), PoKn(), AZKMP(setup, crs), ZKMP(setup)};
}

static std::string sampleId(const std::string &base, int it) {
    return base + "-s" + std::to_string(it);
}

// ===== Server: AZKMP (A), individual ZKMP batch (Z), Summary (T) =====
static void AZKMP_server(Dataset &d, ZKAccSetup &setup, AZKMPCRS &crs,
                         const std::string &base, const std::string &cid, int W, int R) {
    cout << "<<< AZKMP " << cid << " (k=" << d.k << ") >>>" << endl;
    g_bench.run(runInfo(cid, d, false, hexOf(crs.digest).substr(0, 16), crs.digest_us));
    std::string header = "PrivHZChain_Manager";   // bogus header: PrivHZChain_{Role}
    AZKMP azkmp(setup, crs);
    std::vector<std::string> samples;
    size_t input_bytes = d.C_locp.getStr(mcl::IoSerialize).size();
    for (auto &C : d.C_Is) input_bytes += C.getStr(mcl::IoSerialize).size();
    for (int it = 0; it < W + R; it++) {
        std::string sid = sampleId(base, it); int wu = it < W;
        // Witness and opening randomness preparation (request p.2, 01), timed apart from the proof:
        // w_i = g1^{q_i(s)}, q_i(X) = I_loc(X) / (X + id_i), from the public powers in pp
        auto p0 = Clock::now();
        FrVec curPoly = constructMemPoly(setup.pcs->pp.nttctx, d.I_loc);
        std::vector<G1> W_Is(d.k);
        #pragma omp parallel for
        for (uint32_t i = 0; i < d.k; i++) {
            FrvT_2 divret = PolyDiv(curPoly, {d.ids[i], 1});
            W_Is[i] = setup.pcs->commit_g1(get<0>(divret));
        }
        FrVec r_Is(d.gamma_Is.begin(), d.gamma_Is.begin() + d.k);
        auto p1 = Clock::now();
        if (W_Is != d.W_Is) throw std::runtime_error("AZKMP: prepared witnesses differ");

        auto t0 = Clock::now();
        azkmp.prove(d.C_Is, d.C_locp, W_Is, r_Is, d.gamma_locp);
        auto t1 = Clock::now();
        std::string bytes = encodeAZKMP(azkmp);
        auto t2 = Clock::now();

        AZKMP chk(setup, crs); chk.C_I = d.C_Is; chk.C_A = d.C_locp;
        Reader rd(bytes);
        int ok = decodeAZKMP(rd, d.k, chk) && rd.done() && AZKMP_verify(&chk, crs);
        std::string fail = ok ? "" : "server verification failed";
        g_bench.add(cid, sid, d.id, it, wu, "prove_us", us_since(t0, t1), "us", ok, fail);
        g_bench.add(cid, sid, d.id, it, wu, "local_witness_us", us_since(p0, p1), "us", ok, fail,
                    "witness and opening randomness preparation, apart from prove_us");
        g_bench.add(cid, sid, d.id, it, wu, "encode_us", us_since(t1, t2), "us", ok, fail);
        g_bench.add(cid, sid, d.id, it, wu, "proof_bytes", bytes.size(), "B", ok, fail);
        g_bench.add(cid, sid, d.id, it, wu, "external_input_bytes", input_bytes, "B", ok, fail,
                    "public input (C_i)_i and C'_loc, not in proof_bytes");
        g_bench.add(cid, sid, d.id, it, wu, "gt_bytes", azkmp.msg.R_3.getStr(mcl::IoSerialize).size(), "B", ok, fail);
        g_bench.add(cid, sid, d.id, it, wu, "framed_bytes", header.size() + bytes.size(), "B", ok, fail,
                    "bogus header " + header);
        if (cid.rfind("check_", 0) == 0) g_bench.add(cid, sid, d.id, it, wu, "accept", ok, "count", ok, fail);
        samples.push_back(bytes);
    }
    writeFile(vecPath(cid + ".bin"), packSamples(W, samples));
}

static void ZKMP_batch_server(Dataset &d, ZKAccSetup &setup, AZKMPCRS &crs,
                              const std::string &base, const std::string &cid, int W, int R) {
    cout << "<<< ZKMP x k " << cid << " (k=" << d.k << ") >>>" << endl;
    g_bench.run(runInfo(cid, d, false, ""));
    std::vector<ZKMP> zs(d.k, ZKMP(setup));
    std::vector<std::string> samples;
    for (int it = 0; it < W + R; it++) {
        std::string sid = sampleId(base, it); int wu = it < W;
        // Sum of the k individual proof times (each proof timed on its own, one after another)
        double prove_sum = 0;
        for (uint32_t i = 0; i < d.k; i++) {
            auto a = Clock::now();
            zs[i].prove(d.C_Is[i], d.C_locp, d.W_Is[i], d.gamma_Is[i], d.gamma_locp);
            prove_sum += us_since(a, Clock::now());
        }
        auto t1 = Clock::now();
        std::vector<std::string> parts(d.k);
        #pragma omp parallel for
        for (uint32_t i = 0; i < d.k; i++) parts[i] = encodeZKMP(zs[i]);
        std::string bytes;
        for (uint32_t i = 0; i < d.k; i++) bytes += parts[i];
        auto t2 = Clock::now();

        Reader rd(bytes); int ok = 1;
        for (uint32_t i = 0; i < d.k && ok; i++) {
            ZKMP chk(setup); chk.C_I = d.C_Is[i]; chk.C_A = d.C_locp;
            ok = decodeZKMP(rd, chk) && ZKMP_verify(&chk);
        }
        ok = ok && rd.done();
        std::string fail = ok ? "" : "server verification failed";
        g_bench.add(cid, sid, d.id, it, wu, "prove_us", prove_sum, "us", ok, fail,
                    "sum of k individual proof times");
        g_bench.add(cid, sid, d.id, it, wu, "encode_us", us_since(t1, t2), "us", ok, fail);
        g_bench.add(cid, sid, d.id, it, wu, "proof_bytes", bytes.size(), "B", ok, fail);
        samples.push_back(bytes);
    }
    writeFile(vecPath(cid + ".bin"), packSamples(W, samples));
}

static void Summary_server(Dataset &d, PCS &pcs, ZKAccSetup &setup, AZKMPCRS &crs,
                           const std::string &base, const std::string &cid, int W, int R) {
    cout << "<<< Summary " << cid << " (N=" << d.N << ", k=" << 2 * d.N << ") >>>" << endl;
    g_bench.run(runInfo(cid, d, true, hexOf(crs.digest).substr(0, 16), crs.digest_us));
    std::vector<std::string> samples;
    for (int it = 0; it < W + R; it++) {
        std::string sid = sampleId(base, it); int wu = it < W;
        // Each repetition starts from an identical, independent ledger snapshot
        Ledger snap = d.ledger;
        Tx_Base Tx_in = snap.utxo[0];
        Fr gamma_locp; gamma_locp.setByCSPRNG();
        Tx_Summary_Log log;
        std::string bytes;
        try {
            auto t0 = Clock::now();
            Tx_Summary tx = Tx_Summary_Gen(Tx_in, pcs, crs, snap, d.v, d.T, d.C_A,
                                           d.I_loc_prev, d.gamma_loc, d.I_loc, d.wit_loc, d.gamma_Is,
                                           gamma_locp, &log);
            auto t1 = Clock::now();
            bytes = encodeSummary(tx);
            auto t2 = Clock::now();

            // Sizes: three proof payloads, whole Tx, and inputs restored from the ledger (input C, A and (C_i)_i)
            size_t poid = encodePoKn(tx.PoID).size(), agg = encodeAZKMP(tx.PoAgg).size(), poa = encodeZKMP(tx.PoA).size();
            size_t ext = Tx_in.C.getStr(mcl::IoSerialize).size() + Tx_in.A.getStr(mcl::IoSerialize).size();
            for (uint32_t j = 0; j < d.N; j++)
                ext += snap.trans[d.T[j]].Tx_out1.C.getStr(mcl::IoSerialize).size() +
                       snap.trans[d.T[j]].Tx_out2.C.getStr(mcl::IoSerialize).size();

            Tx_Summary chk = emptySummary(setup, crs);
            Ledger snap2 = d.ledger;
            int ok = decodeSummary(bytes, chk) && Tx_Summary_Vrfy(chk, pcs, crs, snap2, d.C_A);
            std::string fail = ok ? "" : "server verification failed";
            auto add = [&](const char *metric, double v, const char *unit) {
                g_bench.add(cid, sid, d.id, it, wu, metric, v, unit, ok, fail);
            };
            add("summary_gen_us", us_since(t0, t1), "us");
            add("match_us", log.match_us, "us");
            add("regional_poly_us", log.regional_poly_us, "us");
            add("local_witness_us", log.local_witness_us, "us");
            add("txcom_address_us", log.txcom_address_us, "us");
            add("poid_prove_us", log.poid_prove_us, "us");
            add("azkmp_prove_us", log.azkmp_prove_us, "us");
            add("poa_prove_us", log.poa_prove_us, "us");
            add("encode_us", us_since(t1, t2), "us");
            add("poid_bytes", poid, "B");
            add("azkmp_bytes", agg, "B");
            add("poa_bytes", poa, "B");
            add("proofs_bytes", poid + agg + poa, "B");
            add("summary_bytes", bytes.size(), "B");
            add("external_input_bytes", ext, "B");
            if (cid.rfind("check_", 0) == 0) add("accept", ok, "count");
        } catch (const std::exception &e) {
            // Generation aborted (missing r_i or unmatched ID): kept apart from the timing samples
            g_bench.add(cid, sid, d.id, it, wu, "summary_gen_us", std::nan(""), "us", 0, e.what());
        }
        samples.push_back(bytes);
    }
    writeFile(vecPath(cid + ".bin"), packSamples(W, samples));
}

// ===== Laptop: decode and verify the server's encoded proofs / Txs from memory =====
static void AZKMP_laptop(Dataset &d, ZKAccSetup &setup, AZKMPCRS &crs, const std::string &base, const std::string &cid,
                         const std::string &src) {
    cout << "<<< AZKMP verify " << cid << " (k=" << d.k << ") >>>" << endl;
    g_bench.run(runInfo(cid, d, false, hexOf(crs.digest).substr(0, 16), crs.digest_us));
    int W; auto samples = unpackSamples(readFile(vecPath(src + ".bin")), W);
    for (size_t it = 0; it < samples.size(); it++) {
        std::string sid = sampleId(base, it); int wu = (int)it < W;
        AZKMP pi(setup, crs); pi.C_I = d.C_Is; pi.C_A = d.C_locp;
        auto t0 = Clock::now();
        Reader rd(samples[it]);
        bool dec = decodeAZKMP(rd, d.k, pi) && rd.done();
        auto t1 = Clock::now();
        bool ok = dec && AZKMP_verify(&pi, crs);
        auto t2 = Clock::now();
        std::string fail = !dec ? "decode failed" : (!ok ? "verification failed" : "");
        g_bench.add(cid, sid, d.id, it, wu, "verify_total_us", us_since(t0, t2), "us", ok, fail);
        g_bench.add(cid, sid, d.id, it, wu, "decode_validate_us", us_since(t0, t1), "us", ok, fail);
        if (dec) g_bench.add(cid, sid, d.id, it, wu, "verify_core_us", us_since(t1, t2), "us", ok, fail);
        if (cid.rfind("check_", 0) == 0) g_bench.add(cid, sid, d.id, it, wu, "accept", ok, "count", ok, fail);
    }
}

static void ZKMP_batch_laptop(Dataset &d, ZKAccSetup &setup, const std::string &base, const std::string &cid,
                              const std::string &src) {
    cout << "<<< ZKMP x k verify " << cid << " (k=" << d.k << ") >>>" << endl;
    g_bench.run(runInfo(cid, d, false, ""));
    int W; auto samples = unpackSamples(readFile(vecPath(src + ".bin")), W);
    std::vector<ZKMP> zs(d.k, ZKMP(setup));
    for (uint32_t i = 0; i < d.k; i++) { zs[i].C_I = d.C_Is[i]; zs[i].C_A = d.C_locp; }
    for (size_t it = 0; it < samples.size(); it++) {
        std::string sid = sampleId(base, it); int wu = (int)it < W;
        auto t0 = Clock::now();
        Reader rd(samples[it]);
        bool dec = true;
        for (uint32_t i = 0; i < d.k && dec; i++) dec = decodeZKMP(rd, zs[i]);
        dec = dec && rd.done();
        auto t1 = Clock::now();
        bool ok = dec;
        for (uint32_t i = 0; i < d.k && ok; i++) ok = ZKMP_verify(&zs[i]);
        auto t2 = Clock::now();
        std::string fail = !dec ? "decode failed" : (!ok ? "verification failed" : "");
        g_bench.add(cid, sid, d.id, it, wu, "verify_total_us", us_since(t0, t2), "us", ok, fail);
        g_bench.add(cid, sid, d.id, it, wu, "decode_validate_us", us_since(t0, t1), "us", ok, fail);
        if (dec) g_bench.add(cid, sid, d.id, it, wu, "verify_core_us", us_since(t1, t2), "us", ok, fail);
    }
}

static void Summary_laptop(Dataset &d, PCS &pcs, ZKAccSetup &setup, AZKMPCRS &crs,
                           const std::string &base, const std::string &cid, const std::string &src) {
    cout << "<<< Summary verify " << cid << " (N=" << d.N << ", k=" << 2 * d.N << ") >>>" << endl;
    g_bench.run(runInfo(cid, d, true, hexOf(crs.digest).substr(0, 16), crs.digest_us));
    int W; auto samples = unpackSamples(readFile(vecPath(src + ".bin")), W);
    for (size_t it = 0; it < samples.size(); it++) {
        std::string sid = sampleId(base, it); int wu = (int)it < W;
        Ledger snap = d.ledger;
        Tx_Summary tx = emptySummary(setup, crs);
        Tx_Summary_Log log;
        auto t0 = Clock::now();
        bool dec = decodeSummary(samples[it], tx);
        auto t1 = Clock::now();
        bool ok = dec && Tx_Summary_Vrfy(tx, pcs, crs, snap, d.C_A, &log);
        auto t2 = Clock::now();
        std::string fail = !dec ? "decode failed" : log.fail;
        auto add = [&](const char *metric, double v) {
            g_bench.add(cid, sid, d.id, it, wu, metric, v, "us", ok, fail);
        };
        add("verify_total_us", us_since(t0, t2));
        add("decode_validate_us", us_since(t0, t1));
        if (ok) {
            add("ledger_check_us", log.ledger_check_us);
            add("output_check_us", log.output_check_us);
            add("poid_verify_us", log.poid_verify_us);
            add("azkmp_verify_us", log.azkmp_verify_us);
            add("poa_verify_us", log.poa_verify_us);
            add("verify_core_us", log.verify_core_us);
        }
        if (cid.rfind("check_", 0) == 0) g_bench.add(cid, sid, d.id, it, wu, "accept", ok, "count", ok, fail);
    }
}

// ===== AZKMP CRS (one-time setup; independent setup per trial) =====
static void CRS_test(ZKAccSetup &setup) {
    {
        uint32_t n = g_cfg.k_max;
        std::string cid = "CRS";
        cout << "<<< AZKMP CRS " << cid << " (k_max=" << n << ") >>>" << endl;
        AZKMPCRS crs;
        std::string digest_times;
        for (int it = 0; it < g_cfg.setup_reps; it++) {
            auto t0 = Clock::now();
            crs.setup(setup, n);
            auto t1 = Clock::now();
            size_t bytes = crs.g_A.getStr(mcl::IoSerialize).size() + crs.g_delta.getStr(mcl::IoSerialize).size();
            for (uint32_t i = 0; i < n; i++)
                bytes += crs.g_tau[i].getStr(mcl::IoSerialize).size() + crs.g_r[i].getStr(mcl::IoSerialize).size();
            std::string sid = sampleId(cid, it);
            g_bench.add(cid, sid, "", it, 0, "crs_gen_us", us_since(t0, t1), "us");
            g_bench.add(cid, sid, "", it, 0, "crs_bytes", bytes, "B");
            g_bench.add(cid, sid, "", it, 0, "base_count", crs.g_tau.size() + crs.g_r.size() + 2, "count");
            digest_times += (it ? "; " : "") + num(crs.digest_us);
        }
        RunInfo ri; ri.case_id = cid; ri.k_max = std::to_string(n);
        ri.crs_id = hexOf(crs.digest).substr(0, 16);
        ri.preprocessing = "digest H(pp, g) computed in setup (inside crs_gen_us), reused by every proof and verification; "
                           "digest time per trial (us): " + digest_times;
        ri.note = "pp of degree " + std::to_string(setup.pcs->pp.g1si.size() - 1) + " (same pp as the A/Z/T cases)";
        g_bench.run(ri);
    }
}

// ===== GM setup (Fig. 15(b)): one ID commitment and one witness, not all IDs =====
static void GM_test() {
    for (uint32_t n : g_cfg.gm_vals) {
        std::string cid = "GM" + std::to_string(n);
        cout << "<<< GM setup " << cid << " >>>" << endl;
        for (int j = 0; j < g_cfg.setup_reps; j++) {
            FrVec IDset(n);
            for (uint32_t k = 0; k < n; k++) IDset[k].setByCSPRNG();

            auto s0 = Clock::now();
            auto a0 = Clock::now();
            PCS pcs; pcs.setup(n + 1);
            ZKAccSetup setup; setup.setup_from_pcs(pcs);
            auto a1 = Clock::now();
            double t_pp = us_since(a0, a1);

            Fr s = pcs.s;

            a0 = Clock::now();
            std::vector<Fr> part(omp_get_max_threads(), Fr(1));
            #pragma omp parallel for schedule(static)
            for (uint32_t k = 0; k < IDset.size(); k++) part[omp_get_thread_num()] *= (s + IDset[k]);
            Fr Ax = 1;
            for (auto &p : part) Ax = Ax * p;
            G2 C_A = setup.g2si[0] * Ax;
            a1 = Clock::now();
            double t_acc = us_since(a0, a1);

            a0 = Clock::now();
            Fr id = IDset[rand() % n];
            Fr Ix = s + id;
            G2 C_id = setup.g2 * (s + id);
            a1 = Clock::now();
            double t_idc = us_since(a0, a1);

            a0 = Clock::now();
            G1 wit = setup.g1 * (Ax / Ix);
            a1 = Clock::now();
            double t_wit = us_since(a0, a1);
            auto s1 = Clock::now();

            std::string sid = sampleId(cid, j);
            g_bench.add(cid, sid, "", j, 0, "pp_us", t_pp, "us");
            g_bench.add(cid, sid, "", j, 0, "acc_us", t_acc, "us");
            g_bench.add(cid, sid, "", j, 0, "id_commit_one_us", t_idc, "us");
            g_bench.add(cid, sid, "", j, 0, "witness_one_us", t_wit, "us");
            g_bench.add(cid, sid, "", j, 0, "setup_total_us", us_since(s0, s1), "us");
        }
        RunInfo ri; ri.case_id = cid; ri.global_ids = std::to_string(n);
        ri.note = "id_commit_one_us and witness_one_us cover one ID (per person), not all IDs";
        g_bench.run(ri);
    }
}

// ===== Ownership / non-ownership proofs (Fig. 15(c)); single target n =====
static std::string encodeOf(ZKMP &pi) { return encodeZKMP(pi); }
static std::string encodeOf(ZKNMP &pi) { return encodeZKNMP(pi); }
static bool decodeOf(Reader &rd, ZKMP &pi) { return decodeZKMP(rd, pi); }
static bool decodeOf(Reader &rd, ZKNMP &pi) { return decodeZKNMP(rd, pi); }

template <class Proof, class MP, class VerifyMP>
static void OwnershipRun(const std::string &name, uint32_t val, Fr n, VerifyMP verifyMP) {
    std::string cid = name + std::to_string(val);
    cout << "<<< " << cid << " >>>" << endl;
    PCS pcs; pcs.setup(val);
    ZKAccSetup setup; setup.setup_from_pcs(pcs);
    MP mp(setup);
    PoK2 pipok(setup);
    constexpr bool own = std::is_same<Proof, OwnPf>::value;   // OwnPf: PoK2 + Pi_MP; NonOwnPf (Fig. 13): Pi_NMP only

    FrVec A(val);
    for (uint32_t i = 0; i < val; i++) A[i] = Fr(i + 2);
    FrVec APoly = constructMemPoly(pcs.pp.nttctx, A);

    Fr id = 424242; FrVec idPoly = {id, 1};
    G2 C_id = pcs.commit_g2(idPoly);
    G2 C_A  = pcs.commit_g2(APoly);
    Fr r, delta; r.setByCSPRNG(); delta.setByCSPRNG();
    C_id = C_id + setup.h2 * r;
    C_A  = C_A  + setup.h2 * delta;

    // Verifier's statement
    PoK2 vpok(setup); vpok.C = C_id - setup.g2si[1];
    MP vmp(setup); vmp.C_I = pcs.commit_g2({n, 1}); vmp.C_A = C_A;

    int W = g_cfg.warmups;
    for (int it = 0; it < W + g_cfg.repeats; it++) {
        std::string sid = sampleId(cid, it); int wu = it < W;
        auto t0 = Clock::now();
        if constexpr (own) { OwnPf proof = {setup, mp, pipok}; proof.prove(C_id, C_A, n, A, id, r, delta); }
        else { NonOwnPf proof = {setup, mp}; proof.prove(C_A, n, A, delta); }
        auto t1 = Clock::now();
        std::string bytes = (own ? encodePoK2(pipok) : std::string()) + encodeOf(mp);

        auto t2 = Clock::now();
        Reader rd(bytes);
        bool dec = (!own || decodePoK2(rd, vpok)) && decodeOf(rd, vmp) && rd.done();
        auto t3 = Clock::now();
        bool ok = dec && (!own || PoK2_verify(&vpok)) && verifyMP(&vmp);
        auto t4 = Clock::now();
        std::string fail = !dec ? "decode failed" : (!ok ? "verification failed" : "");
        g_bench.add(cid, sid, "", it, wu, "prove_us", us_since(t0, t1), "us", ok, fail);
        g_bench.add(cid, sid, "", it, wu, "verify_total_us", us_since(t2, t4), "us", ok, fail);
        if (dec) g_bench.add(cid, sid, "", it, wu, "verify_core_us", us_since(t3, t4), "us", ok, fail);
    }
    RunInfo ri; ri.case_id = cid; ri.sn_count = std::to_string(val); ri.suspension_set_size = "1";
    ri.note = "single target n (|S_sus| = 1)";
    g_bench.run(ri);
}

void OwnPf_test() {
    for (uint32_t val : g_cfg.sn_vals) OwnershipRun<OwnPf, ZKMP>("OwnPf", val, Fr(2), ZKMP_verify);
}

void NonOwnPf_test() {
    for (uint32_t val : g_cfg.sn_vals) OwnershipRun<NonOwnPf, ZKNMP>("NonOwnPf", val, Fr(1), ZKNMP_verify);
}

// ===== Functional checks =====
struct Check { std::string name; std::string condition; uint32_t k; Variant var; bool summary; };

static std::vector<Check> checks() {
    return {{"check_repeat_ID", "repeat_ID", g_cfg.check_k, REPEAT_ID, true},
            {"check_new_enrollment", "new_enrollment", g_cfg.check_k, NEW_ENROLL, true},
            {"check_smallest", "smallest", 2, BASE, true},
            {"check_k1", "single_statement", 1, BASE, false}};
}

// Inputs that must be rejected (checklist section 2); run on both devices
static void RejectTest(PCS &pcs, ZKAccSetup &setup, AZKMPCRS &crs) {
    cout << "<<< Rejection checks >>>" << endl;
    auto record = [&](const std::string &name, bool accepted, const std::string &why) {
        cout << "  " << std::left << std::setw(28) << name << (accepted ? "ACCEPTED (unexpected)" : "rejected: " + why) << endl;
    };

    Dataset d = makeDataset(pcs, crs, "", 4, BASE);

    // AZKMP: valid proof bytes for the standalone statement
    AZKMP azkmp(setup, crs);
    azkmp.prove(d.C_Is, d.C_locp, d.W_Is, d.r_Is, d.gamma_locp);
    std::string abytes = encodeAZKMP(azkmp);
    auto azkmpCheck = [&](const std::string &bytes, AZKMPCRS &c, G2 C_A, std::string &why) {
        AZKMP pi(setup, c); pi.C_I = d.C_Is; pi.C_A = C_A;
        Reader rd(bytes);
        if (!(decodeAZKMP(rd, d.k, pi) && rd.done())) { why = "decode failed"; return false; }
        if (!AZKMP_verify(&pi, c)) { why = "verification failed"; return false; }
        return true;
    };
    std::string why;
    if (!azkmpCheck(abytes, crs, d.C_locp, why)) throw std::runtime_error("valid AZKMP rejected: " + why);

    AZKMPCRS small; small.setup(setup, d.k / 2);
    try { AZKMP pi(setup, small); pi.prove(d.C_Is, d.C_locp, d.W_Is, d.r_Is, d.gamma_locp); record("kmax_exceeded_prove", true, ""); }
    catch (const std::exception &e) { record("kmax_exceeded_prove", false, e.what()); }
    { bool ok = azkmpCheck(abytes, small, d.C_locp, why); record("kmax_exceeded_verify", ok, why); }
    { bool ok = azkmpCheck(abytes.substr(0, abytes.size() - 1), crs, d.C_locp, why); record("wrong_length_truncated", ok, why); }
    { bool ok = azkmpCheck(abytes + std::string(1, '\0'), crs, d.C_locp, why); record("wrong_length_extra", ok, why); }
    { std::string b = abytes; for (int i = 0; i < 48; i++) b[i] = (char)0xff;
      bool ok = azkmpCheck(b, crs, d.C_locp, why); record("bad_encoding_point", ok, why); }
    { std::string b = abytes; size_t p = b.size() - 5 * 32; for (int i = 0; i < 32; i++) b[p + i] = (char)0xff;
      bool ok = azkmpCheck(b, crs, d.C_locp, why); record("bad_encoding_scalar", ok, why); }
    { bool ok = azkmpCheck(abytes, crs, d.C_locp + pcs.pp.h2si[0], why); record("different_statement", ok, why); }
    { AZKMPCRS other; other.setup(setup, g_cfg.k_max + 1);
      bool ok = azkmpCheck(abytes, other, d.C_locp, why); record("different_CRS", ok, why); }
    { AZKMP pi(setup, crs); pi.C_I = d.C_Is; pi.C_A = d.C_locp; Reader rd(abytes); decodeAZKMP(rd, d.k, pi);
      pi.response.s_r_A += Fr(1);
      bool ok = AZKMP_verify(&pi, crs); record("modified_proof_element", ok, ok ? "" : "verification failed"); }

    // Summary generation must abort
    auto gen = [&](Ledger &ledger, FrVec &gamma_Is) {
        Tx_Base Tx_in = ledger.utxo[0];
        Fr gamma_locp; gamma_locp.setByCSPRNG();
        return Tx_Summary_Gen(Tx_in, pcs, crs, ledger, d.v, d.T, d.C_A, d.I_loc_prev, d.gamma_loc,
                              d.I_loc, d.wit_loc, gamma_Is, gamma_locp);
    };
    try { Ledger l = d.ledger; FrVec g(d.gamma_Is.begin(), d.gamma_Is.end() - 1); gen(l, g); record("r_i_missing", true, ""); }
    catch (const std::exception &e) { record("r_i_missing", false, e.what()); }
    try { Ledger l = d.ledger; FrVec g = d.gamma_Is;
          l.trans[0].Tx_out1 = transferOutput(pcs, d.IDSet[g_cfg.m_list], g[0]);
          gen(l, g); record("ID_not_in_current_list", true, ""); }
    catch (const std::exception &e) { record("ID_not_in_current_list", false, e.what()); }

    // Complete Summary verification must reject
    Ledger l0 = d.ledger;
    Tx_Summary tvalid = gen(l0, d.gamma_Is);
    std::string tbytes = encodeSummary(tvalid);
    auto summaryCheck = [&](Ledger ledger, std::function<void(Tx_Summary &)> modify, std::string &why) {
        Tx_Summary tx = emptySummary(setup, crs);
        if (!decodeSummary(tbytes, tx)) { why = "decode failed"; return false; }
        modify(tx);
        Tx_Summary_Log log;
        bool ok = Tx_Summary_Vrfy(tx, pcs, crs, ledger, d.C_A, &log);
        why = log.fail;
        return ok;
    };
    auto none = [](Tx_Summary &) {};
    if (!summaryCheck(d.ledger, none, why)) throw std::runtime_error("valid Summary rejected: " + why);
    { bool ok = summaryCheck(d.ledger, [](Tx_Summary &tx) { tx.T = {0, 0}; }, why); record("duplicate_reference", ok, why); }
    { bool ok = summaryCheck(d.ledger, [](Tx_Summary &tx) { tx.T = {1, 0}; }, why); record("ledger_order", ok, why); }
    { Ledger l = d.ledger; l.trans[1].finalized = false;
      bool ok = summaryCheck(l, none, why); record("not_finalized", ok, why); }
    { Ledger l = d.ledger; l.utxo.clear();
      bool ok = summaryCheck(l, none, why); record("spent_input", ok, why); }
    { bool ok = summaryCheck(d.ledger, [&](Tx_Summary &tx) { tx.Tx_out1.A = tx.Tx_out1.A + pcs.pp.h2si[0]; }, why);
      record("changed_A", ok, why); }
    { bool ok = summaryCheck(d.ledger, [&](Tx_Summary &tx) { tx.Tx_out2.A = pcs.pp.g2si[0]; }, why);
      record("second_output_not_null", ok, why); }
    { bool ok = summaryCheck(d.ledger, [](Tx_Summary &tx) { tx.PoID.zs[0] += Fr(1); }, why);
      record("modified_PoID", ok, why); }
    { bool ok = summaryCheck(d.ledger, [](Tx_Summary &tx) { tx.PoA.response.s_r_A += Fr(1); }, why);
      record("modified_PoA", ok, why); }
}

// Threads of this process in state R while mulVecMT(cpuN = numThreads()) runs (the caller included):
// /proc/self/task/*/stat sampled by a separate thread, which is not counted; maximum over the samples
static int observeMclThreads() {
    const size_t n = 1 << 16;
    std::vector<G1> P(n); std::vector<Fr> x(n);
    hashAndMapToG1(P[0], "PrivHZChain-mcl-threads");
    for (size_t i = 1; i < n; i++) P[i] = P[i - 1] + P[0];
    for (auto &v : x) v.setByCSPRNG();

    std::atomic<bool> done(false);
    int peak = 0;
    std::thread sampler([&] {
        long self = syscall(SYS_gettid);
        while (!done) {
            int running = 0;
            DIR *dir = opendir("/proc/self/task");
            if (!dir) return;
            while (struct dirent *e = readdir(dir)) {
                if (e->d_name[0] == '.' || atol(e->d_name) == self) continue;
                std::ifstream f(std::string("/proc/self/task/") + e->d_name + "/stat");
                std::string s; std::getline(f, s);
                size_t p = s.rfind(')');
                if (p != std::string::npos && p + 2 < s.size() && s[p + 2] == 'R') running++;
            }
            closedir(dir);
            peak = std::max(peak, running);
        }
    });
    G1 z;
    for (int r = 0; r < 5; r++) G1::mulVecMT(z, P.data(), x.data(), n, numThreads());
    done = true;
    sampler.join();
    return peak;
}

// Checklist section 1: start from the dedicated Entry and consume only the first output of the previous Summary.
// Entry -> Summary 1 (T = {0, 1}) -> ledger update -> Summary 2 (T = {2, 3}); run on both devices
static void SummaryChainTest(PCS &pcs, ZKAccSetup &setup, AZKMPCRS &crs) {
    cout << "<<< Summary chain checks >>>" << endl;
    auto record = [&](const std::string &name, bool accepted, bool expected, const std::string &why) {
        cout << "  " << std::left << std::setw(40) << name
             << (accepted ? (expected ? "accepted" : "ACCEPTED (unexpected)")
                          : (expected ? "REJECTED (unexpected): " : "rejected: ") + why) << endl;
        if (expected && !accepted) throw std::runtime_error("valid Summary chain step rejected: " + name + ": " + why);
    };

    // Four finalized Transfers (k = 8 commitments) under list version v; utxo[0] = dedicated Entry output
    Dataset d = makeDataset(pcs, crs, "", 8, BASE);
    auto verify = [&](Tx_Summary &tx, Ledger ledger, std::string &why) {
        Tx_Summary chk = emptySummary(setup, crs);
        if (!decodeSummary(encodeSummary(tx), chk)) { why = "decode failed"; return false; }
        Tx_Summary_Log log;
        bool ok = Tx_Summary_Vrfy(chk, pcs, crs, ledger, d.C_A, &log);
        why = log.fail;
        return ok;
    };
    std::string why;

    // Summary 1 consumes the Entry output; previous list I_loc_prev with r_loc
    std::vector<uint32_t> T1 = {0, 1}, T2 = {2, 3};
    FrVec g1(d.gamma_Is.begin(), d.gamma_Is.begin() + 4), g2(d.gamma_Is.begin() + 4, d.gamma_Is.end());
    Fr r1; r1.setByCSPRNG();
    Tx_Base entry = d.ledger.utxo[0];
    Tx_Summary s1 = Tx_Summary_Gen(entry, pcs, crs, d.ledger, d.v, T1, d.C_A,
                                   d.I_loc_prev, d.gamma_loc, d.I_loc, d.wit_loc, g1, r1);
    { bool ok = verify(s1, d.ledger, why); record("Summary 1 consumes Entry", ok, true, why); }

    // Ledger after Summary 1: the Entry output is spent, the first output of Summary 1 is unspent
    Ledger after1 = d.ledger;
    after1.utxo.clear();
    after1.utxo.push_back(s1.Tx_out1);

    // Summary 2 consumes the first output of Summary 1; its previous list is the list of C'_loc (r'_loc of Summary 1)
    Fr r2; r2.setByCSPRNG();
    Tx_Summary s2 = Tx_Summary_Gen(s1.Tx_out1, pcs, crs, after1, d.v, T2, d.C_A,
                                   d.I_loc, r1, d.I_loc, d.wit_loc, g2, r2);
    { bool ok = verify(s2, after1, why); record("Summary 2 consumes Summary 1 output 1", ok, true, why); }

    // Must be rejected: Summary 2 before Summary 1 is on the ledger, the spent Entry again, the null second output
    { bool ok = verify(s2, d.ledger, why); record("Summary 2 before Summary 1", ok, false, why); }
    { Tx_Summary s = Tx_Summary_Gen(entry, pcs, crs, after1, d.v, T2, d.C_A,
                                    d.I_loc_prev, d.gamma_loc, d.I_loc, d.wit_loc, g2, r2);
      bool ok = verify(s, after1, why); record("Entry spent again after Summary 1", ok, false, why); }
    { Tx_Summary s = s2; s.Tx_in = s1.Tx_out2;
      bool ok = verify(s, after1, why); record("Summary 1 output 2 (null) consumed", ok, false, why); }
}

static void usage(const char* prog) {
    std::cerr << "usage: " << prog
              << " [--mode local|server|all] [--dir DIR] [--threads N] [--transfers N] [--smoke] [--verbose|--no-verbose]\n"
              << "  --mode server  CRS, AZKMP / ZKMP x k / Summary generation (k = 128, 256, 512, 1024),\n"
              << "                 functional checks, GM setup; writes test vectors to DIR/testvectors\n"
              << "  --mode local   verifies DIR/testvectors (AZKMP, ZKMP x k, Summary, functional checks),\n"
              << "                 OwnPf, NonOwnPf; ZKMP, ZKSP, ZKNMP, TxGen (test log only)\n"
              << "  --mode all     server, then local (default)\n"
              << "  --threads N    OpenMP and MCL threads (default: server 20, local 1)\n"
              << "  --transfers N  only the A/Z/T cases with N transfers (k = 2N), e.g. 64 for the first check\n"
              << "  --smoke        tiny sizes and repetitions for a functional run\n"
              << "  Outputs: DIR/{measurements,statistics,runs}.csv (cases of cases.csv), DIR/test_<device>.log, appended\n";
}

// Copies everything printed to the console into the test log as well
struct TeeBuf : std::streambuf {
    std::streambuf *a, *b;
    TeeBuf(std::streambuf *a, std::streambuf *b) : a(a), b(b) {}
    int overflow(int c) override {
        if (c == EOF) return 0;
        return (a->sputc(c) == EOF || b->sputc(c) == EOF) ? EOF : c;
    }
    int sync() override { return (a->pubsync() == 0 && b->pubsync() == 0) ? 0 : -1; }
};

static std::string pairedCondition(uint32_t k) { return "paired_k" + std::to_string(k) + "_distinct"; }

static void run_server() {
    std::filesystem::create_directories(g_cfg.dir + "/testvectors");
    PCS pcs; pcs.setup(g_cfg.global_ids + 1);
    ZKAccSetup setup; setup.setup_from_pcs(pcs);

    if (!g_cfg.transfers) CRS_test(setup);

    AZKMPCRS crs; crs.setup(setup, g_cfg.k_max);
    int W = g_cfg.warmups, R = g_cfg.repeats;
    for (uint32_t k : g_cfg.ks) {
        std::string ks = std::to_string(k);
        Dataset d = makeDataset(pcs, crs, pairedCondition(k), k, BASE);
        writeFile(vecPath(d.id + ".bin"), encodeDataset(d, pcs));
        AZKMP_server(d, setup, crs, "A" + ks, "A" + ks + "-P", W, R);
        ZKMP_batch_server(d, setup, crs, "Z" + ks, "Z" + ks + "-P", W, R);
        Summary_server(d, pcs, setup, crs, "T" + ks, "T" + ks + "-P", W, R);
    }
    if (g_cfg.transfers) return;
    for (auto &c : checks()) {
        Dataset d = makeDataset(pcs, crs, c.condition, c.k, c.var);
        writeFile(vecPath(d.id + ".bin"), encodeDataset(d, pcs));
        if (c.summary) Summary_server(d, pcs, setup, crs, c.name, c.name, 0, 1);
        else AZKMP_server(d, setup, crs, c.name, c.name, 0, 1);
    }
    RejectTest(pcs, setup, crs);
    SummaryChainTest(pcs, setup, crs);
    GM_test();
}

static void run_local() {
    PCS pcs;
    std::string first = pairedCondition(g_cfg.ks[0]);
    decodeDataset(first, readFile(vecPath(first + ".bin")), &pcs);
    ZKAccSetup setup; setup.setup_from_pcs(pcs);
    AZKMPCRS crs; crs.setup(setup, g_cfg.k_max);

    auto load = [&](const std::string &id) {
        Dataset d = decodeDataset(id, readFile(vecPath(id + ".bin")));
        if (d.digest != crs.digest) throw std::runtime_error("CRS digest differs from the server's: " + id);
        return d;
    };
    for (uint32_t k : g_cfg.ks) {
        std::string ks = std::to_string(k);
        Dataset d = load(pairedCondition(k));
        AZKMP_laptop(d, setup, crs, "A" + ks, "A" + ks + "-V", "A" + ks + "-P");
        ZKMP_batch_laptop(d, setup, "Z" + ks, "Z" + ks + "-V", "Z" + ks + "-P");
        Summary_laptop(d, pcs, setup, crs, "T" + ks, "T" + ks + "-V", "T" + ks + "-P");
    }
    if (g_cfg.transfers) return;
    for (auto &c : checks()) {
        Dataset d = load(c.condition);
        if (c.summary) Summary_laptop(d, pcs, setup, crs, c.name, c.name, c.name);
        else AZKMP_laptop(d, setup, crs, c.name, c.name, c.name);
    }
    RejectTest(pcs, setup, crs);
    SummaryChainTest(pcs, setup, crs);
    // Checklist section 4 re-measurement (earlier tests, earlier local order; results in the test log)
    ZKMP_test();
    ZKSP_test();
    ZKNMP_test();
    OwnPf_test();
    NonOwnPf_test();
    TxGenTest();
}

int main(int argc, char** argv) {
    initPairing(mcl::BLS12_381);

    std::string mode = "all";
    bool verbose = true;

    for (int i = 0; i < argc; ++i) g_cfg.command += (i ? " " : "") + std::string(argv[i]);
    for (int i = 1; i < argc; ++i) {
        std::string a = argv[i];
        if (a == "--mode" && i + 1 < argc) {
            mode = argv[++i];
        } else if (a.rfind("--mode=", 0) == 0) {
            mode = a.substr(7);
        } else if (a == "--dir" && i + 1 < argc) {
            g_cfg.dir = argv[++i];
        } else if (a == "--threads" && i + 1 < argc) {
            g_cfg.threads = std::stoi(argv[++i]);
        } else if (a == "--transfers" && i + 1 < argc) {
            g_cfg.transfers = std::stoi(argv[++i]);
        } else if (a == "--smoke") {
            g_cfg.smoke();
        } else if (a == "--verbose") {
            verbose = true;
        } else if (a == "--no-verbose") {
            verbose = false;
        } else if (a.rfind("--verbose=", 0) == 0) {
            std::string v = a.substr(10);
            verbose = (v == "1" || v == "true" || v == "on" || v == "yes");
        } else if (a == "-h" || a == "--help") {
            usage(argv[0]);
            return 0;
        } else {
            std::cerr << "unknown arg: " << a << "\n";
            usage(argv[0]);
            return 1;
        }
    }

    if (g_cfg.transfers) {
        if (2 * g_cfg.transfers > g_cfg.k_max) { std::cerr << "--transfers: 2N exceeds k_max " << g_cfg.k_max << "\n"; return 1; }
        g_cfg.ks = {2 * g_cfg.transfers};
    }

    std::vector<std::string> phases;
    if (mode == "server") phases = {"server"};
    else if (mode == "local") phases = {"laptop"};
    else if (mode == "all") phases = {"server", "laptop"};
    else {
        std::cerr << "unknown mode: " << mode << " (expected local|server|all)\n";
        usage(argv[0]);
        return 1;
    }

    // Test log of each device: DIR/test_<device>.log (appended)
    std::filesystem::create_directories(g_cfg.dir);
    std::streambuf *console = std::cout.rdbuf();
    std::unique_ptr<std::ofstream> logFile;
    std::unique_ptr<TeeBuf> tee;
    for (auto &device : phases) {
        g_cfg.device = device;
        std::cout.rdbuf(console);
        logFile = std::make_unique<std::ofstream>(g_cfg.dir + "/test_" + device + ".log", std::ios::app);
        tee = std::make_unique<TeeBuf>(console, logFile->rdbuf());
        std::cout.rdbuf(tee.get());
        int threads = g_cfg.threads ? g_cfg.threads : (device == "server" ? 20 : 1);
        omp_set_num_threads(threads);
        char ts[32]; std::time_t now = std::time(nullptr);
        std::strftime(ts, sizeof(ts), "%Y%m%dT%H%M%S", std::localtime(&now));
        g_cfg.run_id = device + "-" + ts;
        g_bench.verbose = verbose;
        g_cfg.mcl_threads = observeMclThreads();
        cout << "=== " << device << " (run_id " << g_cfg.run_id << ", threads " << threads
             << ", observed mcl threads " << g_cfg.mcl_threads << ") ===" << endl;

        if (device == "server") run_server(); else run_local();
    }
    g_bench.dumpConsole();
    g_bench.dumpCsv(g_cfg.dir + "/");
    std::cout.flush();
    std::cout.rdbuf(console);
    return 0;
}
