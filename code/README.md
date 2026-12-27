# Exact path counts and verification

These programs use Python 3.9 or later with the standard library. Run the examples from the repository root. Leave assertions enabled. The complete read-only replay takes one command.

```sh
python3 -B code/check_release.py
```

## Calculating the bounds

```sh
python3 code/path_counts.py 9 2 --count 63
python3 code/path_counts.py 12 6 --empty-paths 2 --distance 3 --table
```

The first command finds 66 and the two optimal outside budgets 4 and 6. The strict tests certify at most one exclusion. Equality at the stronger cutoff gives no certificate of rigidity. They assume an integer two-terminal series-parallel network with an unmonitored path and a singleton witness for every label. The commands accept supplied counts and budgets. They cannot verify the input network from these integers.

The exact API requires integer inputs and rejects floating-point counts, even if they look integral. The command-line option `--count` reads decimal digits directly, including counts longer than 4,300 digits.

The second command prints the split rows in Table 1. At budget 12 and radius 6 the maximum is 1,696. For two unmonitored paths the maximum with exactly three exclusions needed is 848. With at least three exclusions and a finite repair it is 849. The irreparable maximum is 494.

- [exact_split.py](exact_split.py) implements Algorithm 1. `maximum(b,r)` returns the integer maximum together with **all** optimizing outside budgets in increasing order. For `r >= 3` there are at most two candidates. The choice uses integer cubics and one binomial prefix sum. `certify(b,r,count)` returns the two strict certificates for radii at least two.
- For repeated budgets at a fixed `r >= 3`, construct `table = FixedRadius(r)` from `exact_split`. One sum and three Pascal updates cover every `b >= table.k`. Use `table.maximum(b)` for any positive budget. It falls back to the single-input calculation below the range of the table. `table.value_start` is the first budget from which increasing `b` by three always triples the maximum. `table.start` is the first from which the same increment also always preserves the full optimizer set.
- [path_counts.py](path_counts.py) also evaluates the balanced products by the coefficient recurrence in Section S2. It scans the budget splits when a distance is supplied. A dash denotes an empty class. The number of unmonitored paths defaults to one.
- [restriction_distance.py](restriction_distance.py) constructs a minimum restriction on a supplied formula. Several optimal restrictions may have the same cost.

## Portable checks

| Command under `code/` | Evidence and scope |
|---|---|
| [verify_exact_split.py](verify_exact_split.py) | Independent recurrence for partition products and Pascal rows on 133,126 inputs, complete optimizing sets, 133,096 short-interval and fixed-radius checks, 254 first stable budgets, 12 archived maxima, 392 strict margin probes, 196 deliberately rejected float inputs and an 8,113-digit count round trip |
| [verify_layers.py](verify_layers.py) | 13,202 balanced sums, 109,200 split rows, all 501,678 ordered coefficient-vector and nonempty record pairs through budget seven, 1,764 tests each for exact distance and the finite tail, plus 31,442 local inequalities |
| [verify_chords.py](verify_chords.py) | Direct path enumeration on every forward graph, spanning TTSP backbone and nonempty monitor set through five ordered vertices. The coverage condition holds on 52,784 witnessed triples. A separate family attains the distortion bound for 0–12 hidden chords. |
| [window_errors.py](window_errors.py) | All 2,069 budget-window and 1,457 central-window grid points at 80 decimal digits. Check the 18 E8 maxima before correction and the new [summary of both approximations](window_errors.csv). Use `--csv` to print the summary. Each row fixes the parameter named in the second column and maximizes over the other integer parameter. The final columns give the first and last locations of the corrected maximum, the number of tied points and the error. On the flat side of the budget window, equal heights are identified by exact multiplication by powers of three. Tied budgets differ by steps of three. |
| [verify_transition.py](verify_transition.py) | First correction on the constrained side of the saddle window at 12 realized coordinates, five central mass identities, five lower-bound probes at the saddle floor and eight central probes of both parities |
| [verify_examples.py](verify_examples.py) | Direct polynomial constructions, 18 networks sharing extension observations within each family, small-budget cutoffs and the two-sided binary64 comparison on saved integers |
| [verify_ensemble.py](verify_ensemble.py) | Rebuild the E2 trees from seeds, check 432,000 responses and cutoffs, test the report-size rule and count distinct inputs |
| [report_tables.py](report_tables.py) | Recompute the empirical summaries in Tables 2, 3 and S1–S6, the error slopes and the E8 witness totals. The log-gamma flags are from the recorded platform. |
| [verify_provenance.py](verify_provenance.py) | Verify 68 portable files and 91 references to file hashes. The [mapping](source_fingerprints.csv) identifies the 12 sources changed for portability. The optional `--original DIRECTORY` compares the actual execution archive, including the timing data and all 21 scientific tables, if available. |
| [verify_e8_supplements.py](verify_e8_supplements.py) | Reverse scan of 12 dyadic inputs, 80-digit power normalizations within `1e-73` of the archive, direct polynomial enumeration at budgets 2–5 and agreement with a separate Python recurrence on all 354 keys and minimum constants |

### Matched comparison of three exact algorithms

```sh
python3 code/benchmark_split.py --check
python3 code/benchmark_split.py --run new_times.json
```

The first command checks [split_timings.json](split_timings.json), including the two source hashes, all recorded optimum sets, the SHA-256 of each maximum in unsigned big-endian form and the block sizes. It prints the medians used in supplementary Table S8. The full replay with [check_release.py](check_release.py) also checks the recorded clock and time unit before running the comparisons. The second command produces a new file on the current machine. It refuses to overwrite an existing file.

The reference comparison used one unpinned CPython 3.9.6 process on a shared Apple M2 Pro. After one warm-up per method, the 12 matched blocks use all six method orders twice. Divide the elapsed `process_time_ns` by the calls per block to obtain the per-call CPU times. Ratios and inclusive quartiles use paired blocks before rounding.

The short interval follows from clipping a general mode bound of Glasby and Paseman, as derived in Section S1. It spans at most nine integers. It and the direct rule share the cubic search and the shorter-tail summation. The incremental scan updates the preceding prefix and binomial coefficient, tracking each residue until a strict three-step decrease. A separate explicit scan first checks the direct rule and the incremental scan on 2,310 inputs, and the short interval on the 2,280 with radius at least three. The [Linux E1–E8 measurements](../experiments/README.md) are a separate data set.

### Mathematical regression tests

`python3 code/run_all.py` runs the following seven checks and compares every saved mathematical field, allowing only the top-level Python version string to change.

| Checker | Role |
|---|---|
| `check_analytic_gap.py` | Complete rational coefficient identities for the first uniform threshold |
| `check_vandermonde_independently.py` | Separate binomial-basis reconstruction |
| `check_support_boundary.py` | Full expansion of the equal-budget arithmetic example |
| `check_second_layer_ratio_certificate.py` | 455-row comparison, with partition-product DP comparison |
| `check_restriction_distance.py` | Full-coefficient brute-force comparison with the tree algorithm, bounded local inequalities |
| `check_second_layer_exact.py` | Kernel identities and attaining constructions |
| `check_second_layer_boundary.py` | Entire-polynomial reconstruction for local and global second-layer equality |

### The finite certificate

The local inequalities in Theorem 3.4 give analytic proofs at all radii at least two. The [455 archived rows](results/check_second_layer_ratio_certificate.json) independently check the comparison with two intersecting forbidden pairs. The auxiliary envelope is denoted by `T` in the JSON and by $T_r(b)$ in supplementary Section S1. It can exceed the attainable maximum at distance two.

For `2 <= r <= 14` and `4 <= b <= 4*r+6`, each row stores the unrestricted maximum, the auxiliary envelope, their exact ratio, the margin `10*M - 11*T` and both sets of maximizing outside budgets. The [independent verifier](verify_saved_certificate.py) builds partition products by dynamic programming and counts choices with Pascal recursion. On the three special labels the allowed choices give the polynomial `1 + 3z + z²`. The verifier compares each saved field and finds zero margin at (2,9) and (2,12) within this grid. The run-time copies in `experiments/original_checks/` retain their historical numbering.

## Domains of the seven checks

### Generation and reference protocol

- **Bounded grammar.** On disjoint variable sets, combine child formulas by sum or product, then apply positive integer scaling and nonnegative integer constant padding. The cap applies to **every coefficient of each intermediate and final polynomial, including the constant term**. Full labelled coefficient vectors are deduplicated within each family. The distance family has `(n_max, C) = (3, 4)`; the boundary families have `(3, 8)`, `(4, 3)` and `(5, 2)`. Families are not deduplicated against one another.
- **Samples.** Recursively split the variable list, choose sum or product gates, and apply random integer padding and scaling. The distance checker makes 600 attempts on 4–6 variables with seed `20261010`, accepting 314 witness records without a budget cap. The boundary checker makes 5,000 attempts on 4–7 variables with seed `20261011`, accepting 1,549 witness records with first-order budget at most 80. Neither sample is deduplicated. All bounded and sampled records are tested at every nonempty received set.
- **Perturbations.** Start from the three two-block types, `t = 4, 5, 6`, and retained partitions `(1)`, `(2)`, `(3)`, `(2, 2)`, `(3, 2)`, `(3, 3)`: 54 starting queries. Include each original and variants that add one, add two, or multiply by two at one subtree at a time, including constant nodes. Retain witness outputs with budget at most 80 and deduplicate their full labelled coefficient vectors within each starting query. The 1,710 accepted records have 3–8 variables and use the designated received set.
- **Reference distances.** The distance checker visits restriction sets in increasing cardinality and stops at the first cardinality permitting rigidity. The boundary checker visits every restriction set. Both test every surviving nonempty coefficient against its rigid product value. The boundary classifier reconstructs the complete candidate two-block polynomial and compares all coefficients.
- **Radii.** Local and global bound checks use `2 <= r <= n+1` for restriction distance at least two, including infinite distance. Equality-query counts count a record/received-set pair once across its tested radii; equality-instance counts count query–radius pairs.

### Outcomes

The distance checker compares the algorithm with the full-coefficient reference on 28,247 query records from 3,109 input records: 2,795 bounded records and 314 accepted samples from 600 attempts (seed 20261010, 4–6 variables). There are zero distance mismatches and zero invalid returned restriction sets. Of these queries, 24,706 have distance at least two, including 17,463 infinite distances; 22,182 also have b≥6. Per-family counts are saved in `results/check_restriction_distance.json`.

The boundary checker records 91,937 input records, 1,339,095 queries and 5,603,567 query-radius comparisons. Its outcome summary is:

| Quantity | Count |
|---|---:|
| Queries with distance at least two, including infinity | 1,272,838 |
| Infinite-distance queries | 883,959 |
| Queries with b≥6 and distance at least two | 1,182,913 |
| Query-radius comparisons in that general-budget scope | 5,236,800 |
| Queries attaining local equality at some tested radius | 804 |
| Local equality query-radius instances | 3,984 |
| Queries attaining global equality at some tested radius | 297 |
| Global equality query-radius instances | 1,011 |
| Local/global bound violations and classification mismatches | 0 / 0 / 0 / 0 |

A query is one accepted input record with one retained set, counted once independently of radius. Equality-query counts include each such query once if equality holds at one or more tested radii. Equality-instance counts include the radius. These are not globally deduplicated mathematical objects: different families and sampled or targeted records can repeat a polynomial. Exact per-family counters and type-specific equality counts are saved in `results/check_second_layer_boundary.json`. The boundary checker does not run the tree algorithm; its counts are separate from algorithm-versus-reference comparisons.

The exact-kernel checker retains its earlier scopes: 2,074 integer pairs with 4≤t≤64 and 2≤r≤t+1; 405 extremum pairs with 2≤r≤10 and 6≤b≤50; and 3,645 attaining constructions obtained using a∈{1,2,5} and all three block types for each extremum pair. Each extremum pair uses one maximizing t (ties choose the larger t) and one maximizing retained partition. It does not enumerate every maximizing partition or every tied t. The finite certificate separately checks all 455 pairs with 2≤r≤14 and 4≤b≤4r+6.

The full-polynomial comparisons use labeled coefficients. Equality in a count does not imply a unique graph or formula tree. See supplementary Sections S1 and S2 for the scalar comparisons and polynomial classifications.
