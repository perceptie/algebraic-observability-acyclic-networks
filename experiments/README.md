# Computational Studies (E1--E8)

This directory contains the benchmark scripts, C++20/Boost kernels, verification programs and recorded results for studies E1–E8 in the article by Zixi Wang and Weimin Wu, *Extremal path counts and rigidity in partially observed series-parallel networks*.

The [exact maximization code](../code/exact_split.py), [matched CPU timings for three exact methods](../code/split_timings.json) and [distance-layer calculations](../code/path_counts.py) accompany these studies. The split timings in supplementary Table S8 are a separate sample on an Apple M2 Pro.

## Reference hardware and provenance

All eight studies were executed from a clean result directory on a shared Linux server equipped with an **Intel Xeon Platinum 8280L CPU @ 2.60 GHz** (56 physical cores / 112 logical CPUs), Python 3.12.3, `g++ 13.3.0`, and Boost Graph headers, using `OMP_NUM_THREADS=1` and `OPENBLAS_NUM_THREADS=1`.

The portable release preserves the link to the original measurements.

- All **21 scientific CSV, TSV, and gzipped data tables** in `results/` are byte-identical to the reference benchmark run and match every embedded data-file SHA-256 digest.
- The server hostname recorded in the JSON metadata receipts has been anonymized to `linux-xeon-8280l`, and environment-variable prefixes (`BENCH_*`) and host checks in the Python/C++ runners have been generalized for Linux machines with the listed dependencies and CPU settings.
- The `SHA256SUMS` manifest here covers all 68 portable files. Run receipts retain the original source fingerprints. Of 91 file references, 59 match directly and 32 name earlier versions of 12 source files. [The mapping](../code/source_fingerprints.csv) distinguishes these from their portable counterparts. The compressed E5 timing JSON differs from the run archive in `metadata.host` after decompression.

The portable `common.thresholds` implements the cutoffs for $r\ge2$ and positive budget. It corrects the second cutoff at $b=3$ from zero to one. In $1+s+u+v$, retaining $s$ leaves a response of one and requires two exclusions. The E2 sample reused for the E6 observation ladder starts at budget five, and the E4 scalar sweep starts at four. The additional small catalogs in E6 include lower budgets and use separate checks. The original rows are unchanged. Use `code/verify_examples.py` and `code/verify_ensemble.py` in the repository root to check the boundary and replay all E2 comparisons.

## Summary of studies E1–E8

| Study | Scope | Key verified outputs |
|---|---|---|
| **E1** | Linear TTSP repair & graph baselines | At $L=9{,}999$, median paired speedups over exact graph reduction are 88.38x (unit) and 87.98x (heterogeneous); at $L=999{,}999$, median tree repair latencies are 988.71 ms and 981.05 ms. 60,000 full-coefficient oracle checks, 640 relabeled trees under three costs, and 1 deep chain pass with 0 discrepancies. |
| **E2** | Rigidity landscape | 18,000 trees, 108,000 sampled queries, 432,000 query--radius rows (106,593 distinct numbered tree--record pairs, 102,055 distinct labeled polynomial--record pairs). All five strict integer sufficient rules achieve 0 false positives. |
| **E3** | Phase transitions & hierarchy | Exact integer extrema $M_r(b)$, critical windows, finite periodicity, and rational root bracketing for the multi-budget combinatorial-arithmetic crossover brackets ($k=1,\ldots,8$). |
| **E4** | Adversarial & scalar verification | All 7 standalone mathematical checkers (`original_checks/`), 46,449 scalar inequalities, 5,097 exhaustive one- to three-variable grammar queries, 6,000,000 sampled radius comparisons, 1,070,180 cross-side unit pairs, and 9 physical TTSP path enumerations pass with 0 violations. |
| **E5** | Sublinear online, dynamic, erasure & all-$k$ equality | At $L=999{,}999$, unit-cost median online latencies for $m=1,5,20,100$ are 1.104 / 6.652 / 27.797 / 163.223 us (heterogeneous: 1.117 / 6.723 / 27.877 / 165.108 us); dynamic weight/insert/remove medians are 49.872 / 24.961 / 15.232 us. 100,000 static, 12,000 dynamic, 1,332,019 erasure, and 1,273,908 equality checks pass with 0 discrepancies. |
| **E6** | Receiver identifiability ladder & weight boundaries | 11-level zero-false-positive observation ladder over all 432,000 E2 rows (lifting rigidity recall from 3.35% / 4.84% to 77.26% at Level I and 100.00% at Level II, also achieved with the record size and two counts), plus 32,128 small polynomials, 45 rational graphs, and 250 stochastic trees. |
| **E7** | Non-TTSP hosts, planar NP-hardness & chord backbones | 3,478 hosts classified, 34,814,296 query–radius pairs on 3,002 non-TTSP hosts (853 exceedances on 399 hosts, 0 monitored-backbone violations); 270 paired backbone benchmarks on 255 distinct weighted inputs, excluding shared candidate construction (backbone & cograph DP solve 270/270 with medians 4.424 ms / 11.438 ms vs. 234/270 reduced B&B and 0/270 naive B&B at a 0.50 s soft cutoff); monitored chains solve 90/90; planar & treewidth port audits pass with 0 discrepancies. |
| **E8** | Lattice correction, IEEE 754 `binary64` audit & frontier scaling | On the saddle ray $r=2^3,\ldots,2^{14}$, 80-digit `Decimal` arithmetic gives full-sample log–log slopes of $-0.9615$ for the raw error (12 points), $-1.1390$ after Richardson extrapolation (11) and $-1.9666$ after lattice correction (12). The last five points give $-1.0186$, $-0.5869$ and $-1.7168$, respectively. The two window errors in the $L_\infty$ norm have slopes of $-0.4993$ and $-0.5002$ on the last five scales. Other tests cover `binary64` rounding/overflow boundaries ($b=99, 105, 1025$) and C++20 frontier enumeration through $b=16$ (14,590,594 fixed-budget states, 100,791,482 gate-merge trials, 28.03 s for the last step, 3.62 GiB peak RSS, 22,746 decisions with 6,120 positive certificates and 0 false positives). |

## Verification and reruns

### Portable verification

Run from the repository root with Python 3.9 or later. The single command includes table reconstruction, exact maximization, layer enumeration, E2 replay and the independent E8 checks.

```sh
python3 -B code/check_release.py
```

### Full Linux Re-Execution of E1--E8
Reruns replace files under `results/`. Run from a separate writable copy of `experiments/`. Use CPython 3.12.x with assertions enabled (the E1–E4 receipt check tests this version explicitly), `g++` with C++20 support, Boost Graph headers, Git, `taskset` and `lscpu`. The receipts read the x86 `model name` field in `/proc/cpuinfo` and require CPU topology and affinity information. Git must be on `PATH` even outside a working tree. Start with empty temporary directories. Match `BENCH_TIMING_WORKERS` to the physical cores available to the process. The commands below reflect the reference machine.

The reference environment was Linux x86_64 with CPython 3.12.3 and glibc 2.39. E3 hashes floating-point summaries as well as exact integer results. A different mathematical library can change the final bit of a logarithm and hence the digest, even when the integer maximum and all maximizing budgets agree. Keep the reference files intact. Use the portable check for comparisons with the recorded results and a separate copy for fresh timing or cross-platform runs.

```sh
export PYTHONDONTWRITEBYTECODE=1 OMP_NUM_THREADS=1 OPENBLAS_NUM_THREADS=1
export BENCH_WORKERS=32 BENCH_E6_SHARDS=8
mkdir -p tmp_run tmp_e5 tmp_e6 tmp_e7
export TMPDIR="$PWD/tmp_run"

BENCH_WORKERS=48 BENCH_TIMING_WORKERS=8 python3 exp1_algorithm_benchmark.py
python3 exp2_rigidity_landscape.py
python3 exp3_phase_and_hierarchy.py
python3 exp4_adversarial_verification.py
python3 verify_results.py
TMPDIR="$PWD/tmp_e6" python3 exp6_identifiability_and_weights.py all
BENCH_TIMING_WORKERS=10 TMPDIR="$PWD/tmp_e5" python3 exp5_sublinear_dynamic_erasure.py all
BENCH_TIMING_WORKERS=10 TMPDIR="$PWD/tmp_e7" python3 exp7_nonsp_dags.py
python3 exp8_jcam_numerical_analysis.py
```

The E1, E5 and E7 timing phases pin single-threaded workers to distinct physical cores. E1 graph baselines use a 30 s per-call cap, E7 branch-and-bound baselines a 0.50 s soft cutoff, and E8 frontier scaling a 60 s observation window. The original times are specific to that host. Reruns create a different timing sample.

## Data File Index (`results/`)

| Study | Result files | Contents |
|---|---|---|
| E1 | `exp1_algorithm_benchmark.json`, `exp1_scalability.csv`, `exp1_gaps.csv.gz` | Per-instance timing, paired optimality costs, post-repair responses, greedy overheads |
| E2 | `exp2_rigidity_landscape.json`, `exp2_landscape_full.csv.gz`, `exp2_landscape_samples.csv` | 18,000 trees, 108,000 queries, 432,000 query--radius rows, 6,000 stratified plot samples |
| E3 | `exp3_phase_and_hierarchy.json`, `exp3_{kernels,hierarchy,hierarchy_joint,crossover}.csv.gz` | Exact integer extrema, tie sets, local kernels, envelopes, and 5,432 crossover grid rows |
| E4 | `exp4_adversarial_verification.json`, `exp4_scalar.csv.gz` | Seven-checker replay, 15,483 scalar pairs (46,449 inequalities), grammar & adversarial audits |
| E5 | `exp5_sublinear_dynamic_erasure.json`, `exp5_{online,dynamic}_timing.csv`, `exp5_timing_samples.json.gz`, `exp5_equality_{polynomials,equalities}.tsv.gz` | Online/dynamic latencies, erasure census, and all-$k$ bidirectional equality tables |
| E6 | `exp6_identifiability_ladder.json`, `exp6_ladder_summary.csv`, `exp6_reconstructed_queries.csv.gz`, `exp6_rational_stochastic.csv` | 11-level receiver ladder, 32,128 small polynomials, 45 rational graphs, 250 stochastic trees |
| E7 | `exp7_nonsp_dags.json`, `exp7_backbone_bench.csv`, `exp7_host_census.csv` | 270 paired backbone benchmarks among 296 timing rows, 3,478 host census, planar/port/treewidth audits |
| E8 | `exp8_jcam_numerical_analysis.json`, `exp8_asymptotic_convergence.csv`, `exp8_float64_failure.csv`, `exp8_frontier_scaling.csv` | 80-digit saddle/window convergence, `binary64` rounding/overflow boundaries, frontier scaling |
| Check | `verify_results.json` | E1--E4 digest audit and independent small-scale cross-checks |
