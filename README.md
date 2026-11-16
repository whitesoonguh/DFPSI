# Concretely Efficient High-Dimensional Fuzzy PSI for Cosine Similarity and Hamming Distance

## Introduction

This repository implements **Concretely Efficient High-Dimensional Fuzzy PSI for Cosine Similarity and Hamming Distance**, an FHE-based fuzzy private set intersection (FPSI) implementation for high-dimensional feature vectors and flexible matching thresholds.

The current codebase supports:

- Hamming-distance fuzzy private membership test (FPMT) and FPSI;
- Cosine-similarity FPMT and FPSI;
- OpenFHE with the Intel HEXL backend;
- Native finite-field polynomial utilities used by the protocol implementation.

The codebase is written in C++17 and uses OpenMP for multi-threading.

## OpenFHE

The repository provides `build_openfhe.sh` to stage and build a HEXL-enabled OpenFHE through the official `openfhe-configurator` workflow.

## Randomized BFV Extension

To achieve ciphertext simulatability, `randbfv/` adds randomized BFV (RandBFV) evaluation following Hwang–Min–Song, "Ciphertext-Simulatable HE from BFV with Randomized Evaluation" [HMS25] on top of OpenFHE BFVRNS, and `core/*_e.*`, `hamming/*`, `cosine/*` add `*E` variants of the sender functions that use it. The `randbfv/` implementation is ported from the authors' Julia implementation: https://github.com/SNUCP/simct

- RandBFV needs t | Q. The first RNS limb is q_0 = t·p (< 2^50), the other limbs are 50-bit primes.
- OpenFHE must be patched for t | Q: `build_openfhe.sh` applies the corresponding patch `randbfv/openfhe_patch/patch_t_divides_q.py`.

For more detailed implementations of homomorphic opeartions and theoretical analyses, e.g., noise bound or security analysis, please refer to [HMS25] or their original implementation.

## Building

### Prerequisites

A Linux build environment with the following tools is expected:

- CMake 3.16.3 or newer for the standard OpenFHE build path
- GCC/g++ with C++17 support
- Git
- Make
- Python 3
- OpenMP support
- libsodium (headers and library, e.g. `libsodium-dev`)

### 1. Build OpenFHE + HEXL

From the repository root, run:

```bash
bash build_openfhe.sh
```

The number of parallel compile jobs is `JOBS` (default: the smaller of `nproc` and the available memory in GB / 2), e.g. `JOBS=4 bash build_openfhe.sh`.

If `./openfhe-configurator` does not exist, the helper clones it automatically. It then stages the HEXL-enabled OpenFHE configuration, applies the t | Q patch of `randbfv/openfhe_patch/patch_t_divides_q.py`, builds OpenFHE, and installs the dependencies under:

```text
openfhe-configurator/openfhe-staging/install
```

### 2. Build DFPSI

```bash
cmake -S . -B build -DCMAKE_BUILD_TYPE=Release
cmake --build build -j4
```

The default CMake configuration searches the dependency prefix produced by `build_openfhe.sh`, so `OpenFHE_DIR` does not need to be specified for the standard repository layout. This prefix is searched first, before `OpenFHE_DIR`, `OpenFHE_ROOT` or `CMAKE_PREFIX_PATH` from the environment, and CMake stops with an error if the OpenFHE it finds lacks the t | Q patch (the configure output prints the OpenFHE include directory and `OpenFHE t | Q patch (randbfv): found in ...`).

For an external OpenFHE/HEXL installation, either set the package variables directly or override the dependency prefix, for example:

```bash
cmake -S . -B build \
  -DCMAKE_BUILD_TYPE=Release \
  -DDFPSI_OPENFHE_ROOT=/path/to/install-prefix
```

The build produces four executables:

```text
build/main_ham
build/main_cos
build/main_misc
build/test_randbfv
```

### Build the Docker Image

For convenience, we also provide the docker images that contain DFPSI with OpenFHE backends. From the repository root, run:

```bash
docker build -t dfpsi .
```

The image build runs `build_openfhe.sh` (with the t | Q patch), builds DFPSI with the same CMake configuration as above (libsodium from `libsodium-dev`), and runs `build/test_randbfv`; a failed check fails the image build.

Now you can start an interactive shell with:

```bash
docker run --rm -it dfpsi
```

## Usage

### Scripts for Reproduction

We provide useful scripts at `scripts/`

The results are saved at `results`; you can find the summarized `.csv` file for online computation/communication, as well as the whole raw logs.

`scripts/run_revision.sh` is the only experiment script; it runs every experiment of the paper with the randomized version only (`VARIANTS="rand"`) (`REPS` repetitions, default 1), step by step (`STEPS`, see its header; `DRYRUN=1` lists the planned runs):

| step | experiments |
|---|---|
| `misc` | `main_misc` (Tables 8, 13, 14) and `main_misc rand` (randomized contexts: parameters and key generation) |
| `ham` | Hamming axes `n d tau` (Fig. 5a, Tables 9–11), `cmp_fpmt cmp_fpsi` (Tables 4, 5, 15, 16), `app1` (Table 6a), `abl` (Table 2), `mt` with `SCALE_THREADS` (Table 3) |
| `cos` | cosine axes `n` (Fig. 5b, Table 12), `cmp_fpmt cmp_fpsi` (Tables 6, 17), `bio` (Table 6a), `sp` (Table 18), `mt` with `SCALE_THREADS` (Table 3) |

- Each run is one row of `metrics.csv`: online and offline time, sender randomness, per-phase times, online and setup communication (including the public keys of the randomized version), ciphertext sizes and, for the randomized version, the context parameters and key generation times (`scripts/parse_metrics.awk`).
- `scripts/summarize.py <metrics.csv>` writes `summary.csv`: mean and sample std over the repetitions and the end-to-end latency `online + 8·comm/bandwidth + (messages/2)·RTT` for LAN (10 Gbps, 0.2 ms) and WAN (200 Mbps, 80 ms); `messages` is 4 for the decoupled protocols and 2 for the naive one.

### Hamming Distance

```text
main_ham <numItem> <dim> <thres> <mode> [numQuery]
```

Modes:

- `0`: FPMT, proposed implementation
- `1`: FPMT, naive implementation
- `2`: FPSI, proposed implementation
- `3`: FPSI, naive implementation
- `4`: FPMT, proposed implementation with randomized BFV
- `5`: FPSI, proposed implementation with randomized BFV
- `6`: FPMT, naive implementation with randomized BFV

`numQuery` is used by the FPSI modes. If omitted, the current executable defaults it to `1`.

Example invocations:

```bash
./build/main_ham 1048576 512 128 0
./build/main_ham 65536 512 128 1
./build/main_ham 1024 128 4 2 1024
./build/main_ham 1024 512 128 4 3 1024
```

### Cosine Similarity

```text
main_cos <numItem> <dim> <q1> <q2> <thres> <mode> [numQuery]
```

Modes:

- `0`: cosine-similarity FPMT
- `1`: cosine-similarity FPSI
- `2`: cosine-similarity FPMT with sender privacy
- `3`: cosine-similarity FPMT with randomized BFV
- `4`: cosine-similarity FPSI with randomized BFV
- `5`: cosine-similarity FPMT with sender privacy and randomized BFV

`numQuery` is used by FPSI mode and defaults to `1` if omitted.

Example invocations:

```bash
./build/main_cos 65536 512 11 5 0.30 0
./build/main_cos 256 512 11 5 0.30 1 256
./build/main_cos 65536 512 11 5 0.30 2
```

The current cosine implementation provides plaintext-modulus presets for `q1` values from `9` through `15`.

### Miscellaneous

We provide `build/main_misc` to test additional benchmarks, including offline/preprocessing cost measurement. You can simply run this executable to see the results. `build/main_misc rand` prints, for every setting of the paper, the parameters (t, n, limbs, log Q, ciphertext size) and the key generation time of the contexts the randomized protocols build (`CTXROW` lines; the dcCtx rows include the rotation keys, the naive rows do not).

### Quantization with Real-World Data

In `quant_real_data/`, we provide useful `.ipynb` notebooks for processing real-world data with the proposed mixed-precision quantization. You can follow the instruction once you prepare the datasets/libraries required for each qunatization. You can find detailed explanations at the paragraph `Real-World Datasets Used in the Paper`.

## Core Building Blocks

### Fast Polynomial Evaluation

The protocol uses receiver-assisted oblivious polynomial evaluation with Baby-Step--Giant-Step (BSGS) evaluation for every degree.

For BSGS, the coefficients are split into chunks of b + 1, with b = 8, 12, 16, 26 for total degree D up to 80, 168, 288, 728 (`lkupBabyDegree` in `core/exp_powers.cpp`). The receiver sends only the seeds of the powers the evaluation uses (`opePlan`): baby powers x^1 .. x^min(b, D) and giant powers x^{k(b+1)}, k = 1 .. floor(D / (b + 1)), each from the fewest seeds that reach them within the depth of the Table 7 basis of b (the Table 7 basis itself when the baby target is b). The supported total degree is up to `728`.

For Hamming distance, the polynomial degree is the Hamming threshold supplied to the executable. For cosine similarity, the implementation sets the degree to

```text
2^q2 + 1
```

so the current preset table supports `q2 <= 9`.

### Fast Inner Products

The implementation contains two packed inner-product paths in `core/matmul.cpp`:

- a diagonal matrix-vector encoding with hoisted OpenFHE rotations (`diagEncode` / `matVecMult`);
- a dense packed matrix-matrix-style encoding (`denseEncode` / `matMatMult`).

These paths are used by the FPMT/FPSI implementations according to their packing requirements.

## Repository Layout

```text
core/             FHE context, polynomial operations, OPE, and packed matrix operations, and their randomized BFV variants (`*_e.*`)
randbfv/          Randomized BFV on OpenFHE BFVRNS, the OpenFHE t | Q patch (`openfhe_patch/`), and its test (`test_randbfv.cpp`)
hamming/          Hamming-distance FPMT/FPSI implementation
cosine/           Cosine-similarity FPMT/FPSI implementation
src/              Command-line entry points (`main_ham`, `main_cos`, `main_misc`)
scripts/          Experiment script (`run_revision.sh`) and its result parsing (`parse_metrics.awk`, `summarize.py`)
quant_real_data/  Provides some example codes for processing real-world data with the proposed quantization.
```

## Real-World Datasets Used in the Paper

The paper evaluates data from several application domains. The datasets/libraries referenced by the experimental study include:

- **Copyright:** MIRFLICKR-1M and Meta PDQ;
- **Face:** LFW with InsightFace/ArcFace features;
- **Fingerprint:** FVC2004 DB2 with fixed-length fingerprint extractors.

Dataset downloaders and feature-extraction scripts are not included in the current repository snapshot.

### Public resources referenced by the experiments

- **Copyright:** MIRFLICKR-1M — https://press.liacs.nl/mirflickr/mirdownload.html
- **Copyright feature extraction:** Meta PDQ — https://developers.facebook.com/docs/threat-exchange/
- **Face:** LFW / InsightFace — https://github.com/deepinsight/insightface/tree/master/recognition/_datasets_
- **Face feature extraction:** InsightFace model zoo (ArcFace / IResNet100 / Glint360K) — https://github.com/deepinsight/insightface/tree/master/model_zoo
- **Fingerprint:** FVC2004 DB2 — https://github.com/robertvazan/fingerprint-datasets#fvc2004-db2-b
- **Fingerprint feature extraction:** fixed-length fingerprint extractors — https://github.com/tim-rohwedder/fixed-length-fingerprint-extractors

## External Comparison Implementations

The comparison implementations referenced by the paper are maintained separately from this repository:

- Blass and Noubir [BN26] — https://zenodo.org/records/17936990
- Rausch, Chatel, and Lueks [RCL26] — https://zenodo.org/records/19480020
- Son et al. [SPK+26] — https://github.com/Cryptology-Algorithm-Lab/FPHC
- Gao et al. [GQL+24] — https://github.com/ql70ql70/Fuzzy-Private-Set-Intersection-from-Fuzzy-Mapping
- Bui and Cong [BC25] — https://github.com/kc1212/flash-psi

## References

- **[BN26]** E. O. Blass and G. Noubir. *Assumption-free fuzzy PSI via predicate encryption*. USENIX Security 2026.
- **[RCL26]** T. Rausch, S. Chatel, and W. Lueks. *xDup: Privacy-Preserving Deduplication for Humanitarian Organizations using Fuzzy PSI*. IEEE S&P 2026.
- **[SPK+26]** H. Son, S. Paik, Y. Kim, S. Kim, H. Chung, and J. H. Seo. *Doubly efficient fuzzy private set intersection for high-dimensional data with cosine similarity*. IEEE Access, 2026.
- **[GQL+24]** Y. Gao, L. Qi, X. Liu, Y. Luo, and L. Wang. *Efficient fuzzy private set intersection from fuzzy mapping*. ASIACRYPT 2024.
- **[BC25]** D. Bui and K. Cong. *Efficient fuzzy labeled PSI from vector ring-OLE*. CANS 2025.
- **[HMS25]** I. Hwang, S. Min, and Y. Song. *Ciphertext-Simulatable HE from BFV with Randomized Evaluation*. Cryptology ePrint Archive, 2025/203.

## AI Use Disclosure

The authors used Anthropic Claude Opus 5.5 and OpenAI ChatGPT 5.6 Sol to clean up the README file and write benchmark codes. All the core building blocks are written by the authors, and we audited and confirmed all the AI-generated contents in the codebase.
