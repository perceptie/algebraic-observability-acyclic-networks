# Computational verification of the path-response bounds

This archive matches the revised manuscript on exact path-response extrema, restriction distance and equality classifications. Python 3.9+ and its standard library suffice; no network, GPU or external data is required.

## Run

From the release root run `python3 code/run_all.py`. From this code directory run `python3 run_all.py`. The runner executes seven checkers and compares their JSON mathematical fields against the saved outputs. Only the top-level Python version field may differ; ordinary runs never overwrite results. Expected last line:

`PASS: seven checks; saved mathematical fields agree`

The six other checkers, their saved results and the Algorithm 1 implementation in `restriction_distance.py` are byte-identical to the 18 November 2026 release. The finite certificate now retains every row. Its original summary fields are preserved.

| Checker | Role |
|---|---|
| `check_analytic_gap.py` | Complete rational coefficient identities for the first uniform threshold |
| `check_vandermonde_independently.py` | Separate binomial-basis reconstruction |
| `check_support_boundary.py` | Full expansion of the equal-budget arithmetic example |
| `check_second_layer_ratio_certificate.py` | 455-row scalar proof certificate, with partition-product DP comparison |
| `check_restriction_distance.py` | Full-coefficient brute-force comparison with the tree algorithm, bounded local inequalities |
| `check_second_layer_exact.py` | Kernel identities and attaining constructions |
| `check_second_layer_boundary.py` | Entire-polynomial reconstruction for local and global second-layer equality |

## Proposition 7.8: all 455 integer comparisons

The complete table is in [results/check_second_layer_ratio_certificate.json](results/check_second_layer_ratio_certificate.json), under `certificate_rows`, ordered by radius and budget. Each row stores `r`, `b`, the unrestricted maximum `M`, the auxiliary envelope `T`, the exact ratio `ratio`, the integer `margin = 10*M - 11*T`, and all maximizing unretained budgets in `M_t` and `T_t`. The domain is `2 <= r <= 14`, `4 <= b <= 4*r+6`. The fields `rows` and `equality_examples` give the count and equality witnesses. In the analytic proof the finite comparison concerns the auxiliary envelope, while the exact second-layer extremum uses a different kernel.

Run these commands from the extracted release root:

```sh
python3 code/verify_saved_certificate.py
python3 code/run_all.py
```

The row producer [check_second_layer_ratio_certificate.py](check_second_layer_ratio_certificate.py) uses the closed form for the maximum partition product, checks it against a first-part dynamic program through 62, and obtains the auxiliary kernel by inclusion–exclusion on binomial sums. The seven-check run compares its entire JSON output with the saved certificate. It fails if a row is changed, omitted or duplicated, if a maximizing tie is missing, or if the summary equality witnesses differ.

The stand-alone [verify_saved_certificate.py](verify_saved_certificate.py) independently builds partition products by dynamic programming and truncated subset counts by Pascal recursion. For `T` it counts choices on the three labels supporting two forbidden pairs with a common endpoint. They admit one empty choice, three singleton choices and one pair. The other `t−3` labels are free. This gives the local generating function `(1+3z+z²)(1+z)^(t−3)`. The verifier compares each saved row and all maximizing budgets, requires nonnegative integer margins, and checks that zero occurs exactly at `(2,9)` and `(2,12)`. It also checks all five cells in each of the 13 rows of the manuscript’s Appendix A table. Both programs use Python integers and reduced rational numbers. The checks were run with CPython 3.9.6 on macOS.

Expected stand-alone output:

```text
PASS: 455 rows and all maximizing budgets; zero margins at (2,9), (2,12); 13 appendix rows
```

## Input families and outcome counts

The following protocol consolidates the generation and reference-search details summarized in Section 9. Input-generation enumeration and reference enumeration of restriction sets are distinct operations.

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

The exact-kernel checker retains its earlier scopes: 2,074 integer pairs with 4≤t≤64 and 2≤r≤t+1; 405 extremum pairs with 2≤r≤10 and 6≤b≤50; and 3,645 attaining constructions obtained using a∈{1,2,5} and all three block types for each extremum pair. Each extremum pair uses one maximizing t (ties choose the larger t) and one maximizing retained partition. It does not enumerate every maximizing partition or every tied t. The proof certificate separately checks all 455 pairs with 2≤r≤14 and 4≤b≤4r+6.

## Evidence and provenance

Only the 455-row scalar certificate is the finite component of the uniform-threshold proof. Distance, propagation, second-layer exactness and equality classification have analytic proofs. Finite screening assists falsification and regression checking; it does not prove exhaustiveness.

The classification covers fixed a≥1, b≥6 and r≥2. The manuscript gives exact extrema but does not classify every equality query at b=4,5. It makes no graph-topology uniqueness claim.

This directory preserves the seven standalone mathematical checkers referenced by study E4. For portable cross-platform verification of the 455-row certificate without the legacy LaTeX table path, run `python3 code/verify_saved_certificate.py` from the repository root.
