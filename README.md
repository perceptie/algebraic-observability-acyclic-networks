# Extremal path counts and rigidity in partially observed series-parallel networks

Code, exact numerical results, and TikZ/PGFPlots figure sources for the article by Zixi Wang and Weimin Wu. The code and experimental datasets preserve the frozen benchmark release.

A nonempty record names some monitored edges of a source-to-sink path. The response counts paths containing those edges and at most `r` other monitored edges. We study integer two-terminal series-parallel networks with an unmonitored path and a singleton witness for every monitored edge. The budget `b` counts paths carrying exactly one label.

Release tag for this paper: `paper-20261227`.

## Try the two boundary cases

```sh
python3 code/path_counts.py 9 2 --count 63
python3 code/path_counts.py 12 6 --empty-paths 2 --distance 3 --table
```

At budget nine and radius two the maximum is **66**. In [Figure 1](figures/fig01_paths.pdf) a single forbidden pair leaves 63 paths and two disjoint forbidden pairs leave 60. For every radius at least two, a response strictly above 21/22 of the maximum certifies a product law for every nonempty label set and unit singleton counts for every unreported label. Strictly above 10/11, at most one exclusion is needed. Both equality cases matter for exact arithmetic.

The second example distinguishes a prescribed repair distance from a lower bound on that distance. At budget 12, radius six and two unmonitored paths, the largest response requiring exactly three exclusions is **848**. Allowing any finite distance of at least three raises it to **849**, attained only at distance ten. See [Figure 3](figures/fig03_layers.pdf) and [the integer calculations](code/path_counts.py).

## Reusing a fixed radius

The two panels of [Figure 2](figures/fig02_split.pdf) can be checked with the [integer solver](code/exact_split.py). For each radius of at least three, one truncated sum and three Pascal updates give three starting values. From `table.start` onward, increasing the budget by three triples the maximum and preserves every optimal outside budget. The first such budget can precede `table.k` by one.

Run the following in Python from the `code/` directory.

```python
from exact_split import FixedRadius

for r in (22, 23):
    table = FixedRadius(r)
    b = table.k + 2
    count, splits = table.maximum(b)
    assert table.maximum(b + 3) == (3 * count, splits)
    print(r, b, splits, table.start)
```

The two optimal outside budgets are 70 at radius 22 and 71 at radius 23. The respective starting budgets are 71 and 74.

## Verify the results

Use Python 3.9 or later with assertions enabled. No network or external packages are needed for these checks.

```sh
python3 -B code/check_release.py
```

The [verification guide](code/README.md) lists all individual commands and the scope of each comparison. In particular, [the two-candidate rule](code/exact_split.py) is checked against a scan on 133,126 inputs, and direct polynomial enumeration checks both finite distance maxima through budget seven. [A third check](code/verify_chords.py) counts paths directly on graphs with extra edges and verifies constructions attaining the hidden-chord bound. [The summary script](code/report_tables.py) reconstructs the empirical tables and convergence rates from the recorded results.

| Question | Evidence |
|---|---|
| Can integer equality be misclassified in binary64? | [Rounding probes](experiments/results/exp8_float64_failure.csv) and the two-sided comparison in [verify_examples.py](code/verify_examples.py) |
| What does the residue rule save over the clipped general bound? | [Three exact solvers](code/benchmark_split.py) with [matched CPU measurements](code/split_timings.json) |
| Does the lattice correction remove the leading error? | [High-precision results](experiments/results/exp8_asymptotic_convergence.csv) and [independent checks](code/verify_e8_supplements.py) |
| How accurate are the two transition formulas? | [Maximum errors before and after correction](code/window_errors.csv) and [replay of every integer point](code/window_errors.py) |
| Which measurements identify a rigid network? | [E6 comparisons](experiments/results/exp6_ladder_summary.csv) and [replay of the seeded records](code/verify_ensemble.py) |
| What does it cost to compute the exact sets? | [Fixed-budget enumeration](experiments/results/exp8_frontier_scaling.csv) |
| When does a repair index help? | [Tree benchmarks](experiments/results/exp1_scalability.csv) and [online queries](experiments/results/exp5_online_timing.csv) |
| How much does reducing a graph before solving help? | [Paired backbone runs](experiments/results/exp7_backbone_bench.csv), including separate graph construction times |

The [experimental protocol](experiments/README.md) documents the E1–E8 Linux runs. The [68-file manifest](experiments/SHA256SUMS) and [source mapping](code/source_fingerprints.csv) distinguish the reference measurements from the portable scripts. The [matched comparison of three integer algorithms](code/split_timings.json) was run separately on an Apple M2 Pro. Regenerating figures reads the recorded measurements. Rerun the experiments in a separate copy to preserve those files.

In [the E3 data](experiments/results/exp3_crossover.csv.gz), `comparison` is the sign of the balanced maximum minus the finite arithmetic maximum. The tag `arithmetic_dominates_all_gamma` includes irreparable records in the limiting comparison. The two comparisons differ for distance eight.

## Rebuild the figures

[Figures](figures/) contains the 14 vector PDFs used in this edition. The [figure guide](figure_sources/README.md) maps them to the scripts, input files and computational steps. The plotting measurements come from the archived runs.

```sh
python3 -B figure_sources/checks/verify_inputs.py
python3 -B figure_sources/build.py --trace --out rebuilt
python3 -B figure_sources/checks/verify.py rebuilt
```

The figure sources use Python, TikZ and PGFPlots. The reference build used Python 3.12 and TeX Live 2026. The analysis checks above require no TeX installation.

The project code is distributed under the [MIT license](LICENSE). The supplied elsarticle class retains its own license notice.
