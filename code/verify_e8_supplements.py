"""Standalone cross-platform verifier for the 28 supplemental E8 cross-checks:
1. Reverse-scan exact integer maximization of M_r(4r+4) across r = 2^3 .. 2^14 (12 checks)
2. Direct 80-digit Decimal power normalization R_sad(r) vs frozen CSV (< 1e-73, 12 checks)
3. Direct full-polynomial enumeration (no frontier recurrence) of all nonconstant integer TTSP
   coefficient vectors at b = 2..5 and all (poly, S) queries including S = empty, verifying
   exact fixed-budget state counts (8, 27, 84, 235; 4 checks). Also compare every key and
   minimum constant with a separate Python implementation of the compressed recurrence.

Runs read-only against ../experiments/results/ on any host with Python 3.9+ stdlib only.
"""

from __future__ import annotations

import csv
import decimal
import functools
import itertools
import sys
from pathlib import Path

if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(0)

ROOT = Path(__file__).resolve().parent
RESULTS = ROOT.parent / "experiments" / "results"


def g_part(n: int) -> int:
    if n <= 1:
        return 1
    q, rem = divmod(n, 3)
    if rem == 0:
        return 3**q
    if rem == 1:
        return 4 * (3 ** (q - 1))
    return 2 * (3**q)


def verify_saddle_reverse_and_direct_powers() -> tuple[int, decimal.Decimal]:
    csv_path = RESULTS / "exp8_asymptotic_convergence.csv"
    with csv_path.open("r", encoding="utf-8") as f:
        saddle_rows = [r for r in csv.DictReader(f) if r["study"] == "saddle"]
    assert len(saddle_rows) == 12, f"Expected 12 saddle rows, got {len(saddle_rows)}"

    # Exact 80-digit Decimal arithmetic matching the manuscript specification
    decimal.getcontext().prec = 80
    D = decimal.Decimal
    pi_dec = D(
        "3.1415926535897932384626433832795028841971693993751058209749445923078164062862089986280348"
    )
    rho = D(3) ** (D(1) / D(3))
    q = D(1) / rho
    p = D(1) - q
    kappa = q / p
    A = q.sqrt() / ((D(2) * q - D(1)) * (D(2) * pi_dec).sqrt())

    max_diff = D(0)
    for row in saddle_rows:
        r = int(row["r"])
        b = int(row["b"])
        M_saved = int(row["M"])
        t_saved = int(row["maximizing_t"])
        R_saved = D(row["R"])

        # Independent reverse scan from t = b-1 down to 0 using H_r(t-1) = (H_r(t) + binom(t-1, r)) // 2
        n0 = b - 1
        c_term = 1
        H = 1
        for j in range(1, r + 1):
            c_term = (c_term * (n0 - j + 1)) // j
            H += c_term
        C_prev = (c_term * (n0 - r)) // n0 if n0 > r else 0
        best_val = -1
        best_t = -1
        for t in range(b - 1, -1, -1):
            val = g_part(b - t) * H
            if val > best_val:
                best_val = val
                best_t = t
            if t > 0:
                H = (H + C_prev) // 2
                if t - 1 > r:
                    C_prev = (C_prev * (t - 1 - r)) // (t - 1)
                else:
                    C_prev = 0
        assert best_val == M_saved and best_t == t_saved, f"Saddle mismatch at r={r}"

        # Direct 80-digit Decimal power normalization (no log/exp intermediary)
        R_direct = (D(M_saved) * D(r).sqrt()) / (A * (rho**b) * (kappa**r))
        diff = abs(R_direct - R_saved)
        if diff > max_diff:
            max_diff = diff
        assert diff < D("1e-73"), f"Direct-power diff too large at r={r}: {diff}"

    return len(saddle_rows), max_diff


def _poly_budget(p: tuple[int, ...]) -> int:
    n = (len(p) - 1).bit_length()
    return sum(p[1 << i] for i in range(n))


def _poly_join(p1: tuple[int, ...], p2: tuple[int, ...], is_series: bool) -> tuple[int, ...]:
    n1 = (len(p1) - 1).bit_length()
    n2 = (len(p2) - 1).bit_length()
    out = [0] * (1 << (n1 + n2))
    if not is_series:
        out[0] = p1[0] + p2[0]
        for m1 in range(1, len(p1)):
            out[m1] += p1[m1]
        for m2 in range(1, len(p2)):
            out[m2 << n1] += p2[m2]
    else:
        for m1, v1 in enumerate(p1):
            if not v1:
                continue
            for m2, v2 in enumerate(p2):
                if v2:
                    out[m1 | (m2 << n1)] += v1 * v2
    return tuple(out)


def compressed_states(limit):
    """Rebuild the gate recurrence independently of the full polynomial oracle.

    Each entry is indexed by (protected, unprotected, coefficients, best kept).
    A score of -1 means that no protected clique exists. The value is the
    minimum constant before adding any external padding.
    """
    tables = [{} for _ in range(limit+1)]
    for b in range(1,limit+1):
        out = tables[b]
        out[1,0,(b,),0] = 0
        out[0,1,(0,b),int(b==1)] = 0

        def emit(q,w,a):
            while len(q)>1 and q[-1]==0:
                q.pop()
            key = sl+sr, ul+ur, tuple(q), w
            out[key] = min(a,out.get(key,a))

        for bl in range(1,b):
            for br in range(1,b-bl+1):
                for (sl,ul,ql,wl),ml in tables[bl].items():
                    for (sr,ur,qr,wr),mr in tables[br].items():
                        if bl+br==b:
                            if sl and sr:
                                emit([0],-1,ml+mr)
                            elif sl or sr:
                                emit(list(ql if sl else qr),wl if sl else wr,ml+mr)
                            else:
                                emit([x+y for x,y in itertools.zip_longest(ql,qr,fillvalue=0)],
                                     max(wl,wr),ml+mr)
                        for al in range(max(ml,1),b//br+1):
                            ar,rem = divmod(b-al*br,bl)
                            if rem or ar<max(mr,1):
                                continue
                            l,r = list(ql),list(qr)
                            if not sl:
                                l[0] = al
                            if not sr:
                                r[0] = ar
                            q = [0]*(len(l)+len(r)-1)
                            for i,x in enumerate(l):
                                for j,y in enumerate(r):
                                    q[i+j] += x*y
                            if not sl+sr:
                                q[0] = 0
                            x = wl if ar==1 else (-1 if sl>=2 else 0)
                            y = wr if al==1 else (-1 if sr>=2 else 0)
                            if al*ar==1:
                                w = -1 if min(x,y)<0 else x+y
                            elif sl and sr:
                                w = -1
                            elif sl or sr:
                                w = x if sl else y
                            else:
                                w = max(x,y)
                            emit(q,w,al*ar)
    return tables


def verify_small_frontier_counts_full_poly() -> tuple[list[tuple[int, int]], list[tuple[int, int, int]]]:
    """Direct full-polynomial enumeration (zero frontier-recurrence reuse) for b = 2..5."""
    csv_path = RESULTS / "exp8_frontier_scaling.csv"
    with csv_path.open("r", encoding="utf-8") as f:
        saved = {int(r["b"]): int(r["states"]) for r in csv.DictReader(f)}

    MAX_B = 5

    @functools.lru_cache(maxsize=None)
    def all_nonconst_polys(n_vars: int) -> dict[tuple[int, ...], int]:
        out: dict[tuple[int, ...], int] = {}

        def register(p: tuple[int, ...]) -> None:
            b = _poly_budget(p)
            if not b or b > MAX_B:
                return
            for k in range(1, MAX_B // b + 1):
                nc = tuple(k * x for x in p[1:])
                a_val = k * p[0]
                if nc not in out or a_val < out[nc]:
                    out[nc] = a_val

        if n_vars == 1:
            register((0, 1))
            return out
        for nl in range(1, n_vars):
            for (l_nc, l_min), (r_nc, r_min) in itertools.product(
                all_nonconst_polys(nl).items(), all_nonconst_polys(n_vars - nl).items()
            ):
                # Parallel sum (constants add)
                register(_poly_join((l_min, *l_nc), (r_min, *r_nc), False))
                # Series product (requires positive factor constants a_l, a_r >= 1)
                bl = _poly_budget((0, *l_nc))
                br = _poly_budget((0, *r_nc))
                for al in range(max(1, l_min), MAX_B + 1):
                    for ar in range(max(1, r_min), MAX_B + 1):
                        if ar * bl + al * br <= MAX_B:
                            register(_poly_join((al, *l_nc), (ar, *r_nc), True))
        return out

    # Collect distinct reachable states (s, u, Q_tuple, w) directly from full coefficient tuples
    states_by_b = {b: {} for b in range(2, MAX_B + 1)}
    poly_counts = {b: 0 for b in range(2, MAX_B + 1)}
    pair_counts = {b: 0 for b in range(2, MAX_B + 1)}

    for n_vars in range(1, MAX_B + 1):
        for nc,minimum in all_nonconst_polys(n_vars).items():
            p = (0, *nc)
            b = _poly_budget(p)
            if b < 2 or b > MAX_B:
                continue
            poly_counts[b] += 1
            beta = [p[1 << i] for i in range(n_vars)]
            full_len = 1 << n_vars

            # Precompute exact rigidity on every nonempty subset directly from monomial definition
            prod_beta = [1] * full_len
            rigid = [False] * full_len
            rigid[0] = True
            for mask in range(1, full_len):
                lsb = mask & -mask
                prod_beta[mask] = prod_beta[mask ^ lsb] * beta[lsb.bit_length() - 1]
                sub = mask
                ok = True
                while sub:
                    if p[sub] != prod_beta[sub]:
                        ok = False
                        break
                    sub = (sub - 1) & mask
                rigid[mask] = ok

            # Enumerate EVERY retained subset S (including empty S = 0)
            for sm in range(0, full_len):
                pair_counts[b] += 1
                s = bin(sm).count("1")
                u = n_vars - s
                q_vec = [0] * (u + 1)
                best_w = -1
                for keep in range(full_len):
                    if (keep & sm) != sm:
                        continue
                    v = keep ^ sm
                    if sm != 0 or keep != 0:
                        q_vec[bin(v).count("1")] += p[keep]
                    if rigid[keep]:
                        # Every surviving unreported label in v must have unit singleton count
                        unit_ok = True
                        tmp = v
                        while tmp:
                            bit = tmp & -tmp
                            if beta[bit.bit_length() - 1] != 1:
                                unit_ok = False
                                break
                            tmp ^= bit
                        if unit_ok:
                            wv = bin(v).count("1")
                            if wv > best_w:
                                best_w = wv
                while len(q_vec) > 1 and q_vec[-1] == 0:
                    q_vec.pop()
                key = s, u, tuple(q_vec), best_w
                states_by_b[b][key] = min(minimum,states_by_b[b].get(key,minimum))

    compressed = compressed_states(MAX_B)
    out_states = []
    out_summary = []
    for b in range(2, MAX_B + 1):
        assert compressed[b] == states_by_b[b], f"State or minimum-constant mismatch at b={b}"
        cnt = len(states_by_b[b])
        assert cnt == saved[b], f"Full-poly frontier count mismatch at b={b}: got {cnt}, saved {saved[b]}"
        out_states.append((b, cnt))
        out_summary.append((b, poly_counts[b], pair_counts[b]))
    print("PASS state keys and minimum constants, full polynomials vs Python gate recurrence")
    return out_states, out_summary


def main() -> None:
    if not __debug__:
        raise RuntimeError("Use Python without -O.")
    n_saddle, max_diff = verify_saddle_reverse_and_direct_powers()
    frontier_counts, poly_summary = verify_small_frontier_counts_full_poly()
    print(
        f"PASS: {n_saddle} reverse-scan saddle maxima, {n_saddle} direct 80-digit power checks "
        f"(max diff {max_diff:.3e} < 1e-73), and {len(frontier_counts)} direct full-polynomial "
        f"frontier counts {frontier_counts} (b, polys, pairs: {poly_summary}) all match frozen E8 results."
    )


if __name__ == "__main__":
    main()
