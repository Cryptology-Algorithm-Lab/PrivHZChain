# Privacy-Preserving Monitoring of Controlled Substance Supply Chains Using Hierarchical Blockchain and ZKP

A reference implementation of the hidden accumulator and the zero-knowledge proof systems for set relations (membership, non-membership, set-split, and aggregated membership) that power PrivHZChain, together with the Entry / Transfer / Exit / Summary transactions and the (non-)ownership proofs used for investigation.

## Requirements

- A C++17 compiler: GCC ≥ 10 or Clang (older GCC fails to build mcl's AVX-512 MSM unit; see [Building with Docker](#building-with-docker))
- CMake ≥ 3.16
- OpenMP — the setup, witness-generation, and some MSM loops in `zkacc` (manager-side) are parallelized with `#pragma omp parallel for`
- [herumi/mcl](https://github.com/herumi/mcl) for the BLS12-381 curve

### Obtaining mcl

The build pulls mcl in via `add_subdirectory(mcl)`, so you only need the source tree at `./mcl` — no separate mcl build step is required (it is compiled as part of this project). Every machine uses the same mcl commit as the Docker build (`ccdc0d7`). From the project root:

```bash
git clone https://github.com/herumi/mcl
git -C mcl checkout ccdc0d7fe0ec0e62fd4557a8a88ce15342bad135
```

The build needs no root privileges, and neither does running `build/test`: results are written to `--dir` as the current user.

No GMP is needed: the BLS12-381 path in mcl uses its own assembly backend.

## Building

A standard out-of-source CMake build:

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j
```

This produces the benchmark executable at `build/test`.

The project's own sources compile with `-O2` and `-march=native` by default, so the binary uses the build machine's instruction set; build it on the machine that runs it (the Docker image likewise). mcl is compiled with its own options and selects its AVX-512 code at run time either way. To build without `-march=native`:

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release -DPRIVHZCHAIN_NATIVE=OFF
cmake --build build -j
```

## Building with Docker

If you would rather not install a toolchain or clone mcl by hand, build everything in a container. The provided `Dockerfile` is based on Ubuntu 24.04 (GCC 13), fetches mcl at commit `ccdc0d7` at build time, and compiles both mcl and this project — nothing extra needs to live in your tree.

From the project root (with `Dockerfile` and `.dockerignore` present):

```bash
docker build -t privhzchain .
```

This produces an image with the benchmark built at `/app/build/test`. Run it with the same flags as the native binary:

```bash
# server: generation; CSVs and test vectors are written to ./out on the host
docker run --rm --user "$(id -u):$(id -g)" -v "$PWD/out":/out -w /out privhzchain \
    /app/build/test --mode server --dir /out

# laptop: copy the server's out/testvectors into ./out/testvectors first, then verify
docker run --rm --user "$(id -u):$(id -g)" -v "$PWD/out":/out -w /out privhzchain \
    /app/build/test --mode local --dir /out
```

Results are kept only in the mounted folder (`-v`); without it they are removed with the container. `--user "$(id -u):$(id -g)"` runs the benchmark as the host user, so the result files belong to you and no root privileges are needed to read or delete them (the container otherwise runs as root and its files are owned by root). With rootless Docker, leave `--user` out: the container's root already maps to your user.

Ubuntu 24.04's GCC 13 also sidesteps a build failure seen on older toolchains: GCC < 10 (e.g. the GCC 9 shipped with Ubuntu 20.04) lacks an intrinsic used by mcl's AVX-512 IFMA MSM unit (`msm_avx.cpp`), so mcl does not compile there.

## Running the benchmarks

```bash
./build/test [--mode local|server|all] [--dir DIR] [--threads N] [--smoke] [--verbose|--no-verbose]
```

- `--mode server` runs the manager-side workloads (generation) and writes test vectors to `DIR/testvectors`.
- `--mode local` reads `DIR/testvectors` (public data only), decodes and verifies them, and runs the participant-/peer-side workloads.
- `--mode all` (default) runs `server`, then `local`, in one process.
- `--threads N` sets the OpenMP and MCL thread count (default: 20 for `server`, 1 for `local`).
- `--transfers N` runs only the A/Z/T cases with N transfers (k = 2N) on either device, e.g. `--transfers 64` for the first server → laptop check of the measurement request.
- `--smoke` shrinks every size and repetition count for a quick functional run.
- `--verbose` prints the summary table; `--no-verbose` suppresses it.

`DIR/testvectors` holds the public data the laptop verifies: one file per dataset, named by its `cases.csv` condition (e.g. `paired_k128_distinct.bin`: public parameters, ledger, statement and CRS digest), and one file per server case, named by its case id (e.g. `A128-P.bin`: the encoded proofs or Summary Txs of every repetition). For the two-machine setup, run `--mode server` on the server, copy `DIR/testvectors` to the laptop, and run `--mode local` there with the same `--dir` layout. File transfer and disk reads are outside every timer: verification is timed from the encoded bytes in memory to the decision.

Results are appended to `DIR/measurements.csv` (one row per metric and repetition), `DIR/statistics.csv` (valid repetitions after warm-ups; mean, median, sample standard deviation, p95 = ceil(0.95 n)-th value, min, max; batch and per-commitment / per-transfer rows) and `DIR/runs.csv` (environment, commits, thread counts and input sizes), in the column layout of the measurement kit (UTF-8 BOM, CRLF line ends); a new file starts with the header. `mcl_threads` is the number of threads observed running one `mulVecMT` call with the run's thread count (sampled from `/proc/self/task`); `preprocessing` records the time of the CRS digest H(pp, g) computed once and reused by every AZKMP proof and verification. These files hold exactly the cases of the kit's `cases.csv`; `dataset_id` is the `cases.csv` condition of the cases that share a public input (A/Z/T and the functional checks) and is left blank where it does not apply. The console output of each device (progress, rejection checks, Summary chain checks, summary table, and on the laptop the earlier ZKMP / ZKSP / ZKNMP and Entry / Transfer / Exit tests) is also appended to the test log `DIR/test_server.log` or `DIR/test_laptop.log`. The `device` column is `server` or `laptop`, and every run has its own `run_id`. Times are in microseconds; sizes are in bytes.

Proofs and transactions are encoded with mcl `IoSerialize` (Fr 32 B, G1 48 B, G2 96 B, GT 576 B; counts as 4-byte little-endian integers). Decoding checks the exact length, the canonical encoding and group membership. A Summary Tx carries (L, v, T), the input reference, both outputs and the three proofs; the ID commitments (C_i) are not transmitted and are restored from the ledger through T.

## Benchmark catalog

Benchmarks are grouped by which entity performs the work in the protocol. Sizes and repetitions follow the R2-3-69 measurement plan: k = 128, 256, 512, 1024 ID commitments (N = k/2 transfers), 4,242 global IDs, previous and current local lists of 2,048 IDs, k_max = 1,024, 5 warm-ups and 30 valid repetitions (10 for one-time setups).

### `server` — Global Manager (setup) and Local Managers (generation)

| Case             | What it measures                                                                                                   |
| ---------------- | ------------------------------------------------------------------------------------------------------------------ |
| `CRS`            | AZKMP CRS generation (k_max = 1,024): time, bytes, base count                                                      |
| `A<k>-P`         | Aggregated membership proof (`ΠAMP`): witness and opening randomness preparation, prove, encode, proof / GT / framed bytes, public input bytes |
| `Z<k>-P`         | k individual ZK membership proofs on the same statements and witnesses: prove, encode, bytes                       |
| `T<k>-P`         | Summary Tx generation from ID matching to Tx assembly, with stage timers, encode time, proof / Tx / reference sizes |
| `check_*`        | Functional checks (repeated ID, new enrollment, smallest Summary, k = 1); rejection and Summary chain checks in the log |
| `GM<n>`          | Global-manager setup: public parameters, accumulator, one ID commitment, one witness, total                        |

### `local` — Blockchain Peers (verification) and Permitted Participants

| Case                        | What it measures                                                                           |
| --------------------------- | ------------------------------------------------------------------------------------------ |
| `A<k>-V`, `Z<k>-V`          | Verification of the server's encoded proofs: total, decoding and validation, core          |
| `T<k>-V`                    | Complete Summary verification: decoding, ledger check, output check, PoID / AZKMP / PoA    |
| `check_*`                   | Functional checks on the server's test vectors, the rejection checks and the Summary chain checks |
| `OwnPf<n>`, `NonOwnPf<n>`   | Ownership / non-ownership proofs for investigation: prove, verify (total and core)         |
| `ZKMP`, `ZKSP`, `ZKNMP`, `TxGen` | Earlier tests, re-measured after the FS hash change (Table II, Fig. 14, Table III): prove / verify (size = 8), Entry / Transfer / Exit generation and verification (size = number of SNs: 256, 512, 1024, 2048); statistics in the test log only |

## Repository layout

```
include/        public headers
  poly.h          polynomial arithmetic over Fr (NTT-backed multiply, division, xGCD, ...)
  utils.h         characteristic-polynomial construction helpers
  zkacc.h         hidden accumulator + ZK (non-)membership / set-split / aggregated proofs, proof encoding
  ownpf.h         (non-)ownership proofs and (non-)membership witness generation
  txs.h           Entry / Transfer / Exit / Summary transactions, Summary encoding
  test.h          benchmark entry points
src/            implementations matching the headers above (main() lives in test.cpp)
CMakeLists.txt  build configuration
```