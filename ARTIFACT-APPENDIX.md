# Artifact Appendix

Paper title: **Concretely Efficient High-Dimensional Fuzzy PSI for Cosine Similarity and Hamming Distance**

Requested Badge(s):
  - [ ] **Available**
  - [ ] **Functional**
  - [ ] **Reproduced**

## Description

An artifact for "Concretely Efficient High-Dimensional Fuzzy PSI for Cosine Similarity and Hamming Distance". The goal of this artifact is to reproduce experimental results for the proposed DFPSI protocol in the paper.

###### Authors

- Seunghun Paik (Hanyang University)
- Nirajan Koirala (University of Notre Dame)
- Jack Nero (University of Notre Dame)
- Hyunjung Son (Hanyang Univeristy)
- Yunki Kim (Hanyang Univeristy)
- Jae Hong Seo (Hanyang University)
- Taeho Jung (University of Notre Dame)


### Security/Privacy Issues and Ethical Concerns

This artifact would not incur any security and privacy issues. We attest that we thoroughly read the ethics discussions in the conference call for papers, the detailed submission instructions, and the ethics guidelines. We attest that the research team considered the ethics of this research, that the authors believe the research was done ethically, and that the team's next step plans are ethical. More precisely, we utilized public benchmark datasets for experiments on real-world deployment scenarios in Section 7.3 of the paper, and we provide details about the public datasets we used, including (i) how each dataset was collected, (ii) how each dataset was processed for evaluation in Appendix B.3 of the paper, and (iii) how to obtain these datasets in `README.md`. We also declare that all the experiments except for Section 7.3 of the paper were done with synthetic data without involving any human-subject data.


## Basic Requirements

### Hardware Requirements

For running the full experiment, we need a hardware setting with >= 256GB of RAM and a multi-threaded CPU (>= 48 threads). To compensate for this, we made two version of experimental scripts: `exp_reduced.sh` and `exp_full.sh`. All the claimed results in the paper were obtained from a server with a Intel Xeon Gold 5412U CPU (2.10 GHz; 24 cores & 48 threads) and a 512 GB of RAM.

###### Hardware Requirements for Reduced Experiments

- At least 12 GB of RAM
- Supports multi-threading with at least 4 threads.

###### Hardware Requirements for Full Experiments

- At least 256 GB of RAM
- Supports multi-threading with at least 48 threads.

(Optional) This artifact can take advantage of SIMD intrinstics, e.g., `avx2`. For the best performance, a CPU supporting `avx512-ifma` instruction is preferred. Our ciphertext limb choices are selected to fully utilize `HEXL` with this instruction.


### Software Requirements

A Linux (Ubuntu 22.04 or newer) build environment with the following tools is expected:

- CMake 3.16.3 or newer (for the standard OpenFHE build)
- GCC/g++ with C++17 support
- Git/Make (for downloading/building OpenFHE and HEXL)
- Python 3 (for patching the OpenFHE to support randomized BFV)
- OpenMP support (for multi-threading)
- libsodium (headers and library, e.g. `libsodium-dev`)

Under these environments, the provided script `build_openfhe.sh` automatically installs and prepares third-party dependencies, e.g., OpenFHE (v1.5.0) and HEXL.


### Estimated Time and Storage Consumption

We used the following two hardware settings for alpha-test

- A laptop with a Intel Core Ultra X7 358H CPU and a 32 GB of RAM
- A server with a Intel Xeon Gold 5412U CPU and a 512 GB of RAM

Note that we reported the results from the server at the paper.


###### Estimated Time

For building the repository, we used 4 threads.
- Time for building directly from the repository: approx 7-10 mins
- Time for buliding from Docker: approx 8-10 mins

###### Experiment Time at Laptop (exp_reduced.sh)

Due to the memory constraints, we only ran exp_reduced.sh on a laptop.

- `exp_reduced.sh`: approx 15-20 mins

###### Experiment Time at the Server (exp_reduced/exp_full)

- `exp_reduced.sh`: approx 15-20 mins
- `exp_full.sh`: approx 1.5-2 hours

###### Estimated Storage Consumption

- Building directly from the repository: < 500 MB of Storage
- Building from Docker : < 2 GB of Storage

## Environment

### Accessibility

You can access to the artifact from the following GitHub repository

- https://github.com/whitesoonguh/DFPSI

### Set Up the Environment

**You can find detailed setup instructions in README.md. Please refer to `Building` Section**

If `docker` is available, you can instead follow the quick start below:

```bash
docker build -t dfpsi .
```

The image build runs `build_openfhe.sh` (with the randomized BFV patch), builds DFPSI with the same CMake configuration as above (libsodium from `libsodium-dev`), and runs `build/test_randbfv`; a failed check fails the image build.

Now you can start an interactive shell with:

```bash
docker run --rm -it -v "$PWD/results:/dfpsi/results" dfpsi
```

The scripts write to `/dfpsi/results` in the container; the volume keeps them in `./results` on the host after the container exits.

You may need `sudo` previledge depending on the environment setup.

### Testing the Environment 

Sanity of the built randomized BFV is checked by `build/test_randbfv` (run inside the Docker image build; after a native build, run `./build/test_randbfv`). If everything goes well, then the following message must be shown (note that some numbers, e.g., log2 max|Err|, may differ due to the randomness):

```text
== context: t=65537 n=4096 q0=t*17179549697, limbs: 1125896148492289(50.0b) 1125899906826241(50.0b)
   log2 Q = 100.00, log2 Delta = 84.00, log2(Delta/2) = 83.00
   Rand: sigma_r = 91.17, tau_r = 2053420.15, log2 B_rand = 23.44
   eta(Z^n) = 4.971, log2 B_fresh = 5.46, log2 B_prod(BV) = 37.04
== deterministic BFV on t | Q (patched OpenFHE)
  Enc_sk(x)                  mismatches    0/4096   log2 max|Err| =   3.58   log2 bound =   5.46
  Enc_pk(z)                  mismatches    0/4096   log2 max|Err| =   9.76   log2 bound =    nan
  EvalAdd(ct, pt)            mismatches    0/4096   log2 max|Err| =   3.58   log2 bound =   5.46
  EvalMult(ct, pt)           mismatches    0/4096   log2 max|Err| =  23.98   log2 bound =    nan
  EvalMult(ct, ct)           mismatches    0/4096   log2 max|Err| =  35.96   log2 bound =  45.46
  EvalRotate(ct, 1)          mismatches    0/4096   log2 max|Err| =  24.30   log2 bound =  29.75
== randomized operations
  Rand(pk) alone (msg 0)     mismatches    0/4096   log2 max|Err| =  21.50   log2 bound =  23.44
  Enc(x) + Rand              mismatches    0/4096   log2 max|Err| =  21.50   log2 bound =  23.44
  PMultE params for B = 2^5.46: sigma = 2^21.32, tau = 2^35.78, log2 B_pmult = 38.25
  PMultE(Enc(x), y)          mismatches    0/4096   log2 max|Err| =  36.34   log2 bound =  38.25
  AutE(Enc(x), 1)            mismatches    0/4096   log2 max|Err| =  24.09   log2 bound =  29.77
  MultE(Enc(x), Enc(z))      mismatches    0/4096   log2 max|Err| =  47.87   log2 bound =  63.44
== PMultE error spread does not depend on the plaintext (same input ciphertext)
  mu = 0   log2 std(Err) over 4 samples = 34.450   (deterministic EvalMult: -inf)
  mu = 1   log2 std(Err) over 4 samples = 34.445   (deterministic EvalMult: 1.675)
  mu = y   log2 std(Err) over 4 samples = 34.455   (deterministic EvalMult: 22.210)
== rounded Gaussian e~ (sampleRG): std and low bits, 2^16 samples each
  tau = 2^ 35.78   std / (tau / sqrt(2 pi)) = 0.9959   odd = 0.5029   = 0 mod 2^16: 0.00003   ok
  tau = 2^ 70.00   std / (tau / sqrt(2 pi)) = 1.0043   odd = 0.4998   = 0 mod 2^16: 0.00003   ok
  tau = 2^103.00   std / (tau / sqrt(2 pi)) = 1.0021   odd = 0.4994   = 0 mod 2^16: 0.00000   ok
== rounded Gaussian e~ above 2^120 (sampleRGMod, residues mod 6 limbs, CRT): std and low bits, 2^12 samples each
  tau = 2^125.00   std / (tau / sqrt(2 pi)) = 0.9845   odd = 0.4963   = 0 mod 2^16: 0.00000   ok
  tau = 2^160.00   std / (tau / sqrt(2 pi)) = 1.0023   odd = 0.5012   = 0 mod 2^16: 0.00000   ok
  tau = 2^220.00   std / (tau / sqrt(2 pi)) = 0.9942   odd = 0.4905   = 0 mod 2^16: 0.00024   ok
== lifting mu_hat <- D_{mu + tZ^n, sigma} ([HMS25] PMultE): mu_hat = mu mod t, mean 0, std sigma / sqrt(2 pi), 2^8 polynomials
  mu_hat != mu mod t: 0   mean -1353.9 (|mean| / t = 0.0207)   std / (sigma / sqrt(2 pi)) = 0.9998   ok
== lifting and Rand samplers (ChaCha20 words): mean and std, 2^20 samples each
  lifting I at centre 0.5      mean +0.5234 (want +0.5000)   std / (s / sqrt(2 pi)) = 1.0015   ok
  lifting I at centre 0.3      mean +0.3159 (want +0.3000)   std / (s / sqrt(2 pi)) = 0.9999   ok
  Rand e1/e2 (CDTSampler)      mean -0.0534 (want +0.0000)   std / (s / sqrt(2 pi)) = 0.9995   ok
== lifting sampler: guide-table search vs full search (same random words)
  mismatches 0 / 1102338 words   ok
== toDCRT(int64) vs Int128 reduction mod each limb
  mismatches 0   ok
ALL CORRECT
```

## Artifact Evaluation

### Main Results and Claims

The goal of this artifact is to reproduce all the results reported in Sections 7.1, 7.2, Table 6a (Section 7.3), Table 8 (Appendix B), and Appendix C.

### Experiments

Results are written to `results/` (see `Usage` in `README.md`).

#### Experiment 1: Reduced Experimental Results

- Time: 20 compute-minutes

```bash
bash scripts/exp_reduced.sh
```

Experiment 2 with N ≤ 2^16 (except N = 100K in Tables 4 and 15), at most 4 threads, excluding the naive protocol without OPE (Table 2).

Differences from Experiment 2:

- Fig. 5, Tables 9 and 12: N = 2^14, 2^15, 2^16.
- Table 2: DFPSI only.
- Table 3: N = 2^16 with 1 and 4 threads.
- Tables 4 and 15: N = 10K, 100K. Tables 5 and 16: M = N = 2^8, 2^10.
- Table 6a: N = 2^16.
- Table 13: 2^20 masking values instead of 2^24.
- 4 threads instead of 48 threads.

#### Experiment 2: Full Experimental Results

- Time: 2 compute-hours

```bash
bash scripts/exp_full.sh
```

All the experiments of the paper: Fig. 5, Tables 2–6, 6a, 8–18. Only the rows of DFPSI are produced in Tables 4–6 and 15–17.


## Limitations

- This artifact is research-purpose only; extra care and audits are needed for its practical deployments.

    - This artifact focuses on correctly implementing the prescribed protocol with optimizations. A more thorough implementation-level audits (e.g., side-channel resistance) are not conducted.
    - As claimed in the paper, the proposed DFPSI is secure against semi-honest adversaries only. We leave achieving the malicious security as an open problem. This aspect must be carefully taken into account when deploying DFPSI for practical application scenarios.
    - This artifact does not consider other feasible adversaries outside the ideal functionality, e.g., malformed inputs, man-in-the-middle attack, or external adversaries.

- We estimated the communication latency between parties under a specific network settings (e.g., LAN - 10 Gbps bandwith and 0.2 ms RTT latency), and actual communications is currently not implemented.


## Notes on Reusability

The proposed patch for OpenFHE to support randomized BFV could be reusable for other FHE-based secure MPC protocol design using C++; see `randbfv` for more details.
Although the proposed evaluation script fixes the parameter setting we experimented in the paper, you can vary the parameters in the executables inside `build`. Examples of the variable parameters include

- Set sizes for both parties.
- The data dimension and threshold.
- quantization precisions (q1=9,...,15, and q2=4,...,9)

In addition, as noted in Section 8 of the paper, our protocol can be extended to several variants, e.g., HE-2PC hybrid protocol design or integration with PIR.
