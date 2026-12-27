"""JCAM numerical experiments. Run on Linux with the Python standard library and g++."""
import csv
import io
import json
import math
import os
import subprocess
import sys
import tempfile
from collections import deque
from concurrent.futures import ProcessPoolExecutor
from decimal import Decimal as D, getcontext, ROUND_CEILING, ROUND_FLOOR
from fractions import Fraction
from pathlib import Path

from common import ROOT, OUT, begin, finish, g, parts
from exp3_phase_and_hierarchy import envelope, hrow, gs, krow, arith_candidates, theoretical_crossing
from exp6_identifiability_and_weights import join, measure
from trees import Tree, VAR, CONST, ADD, MUL, repair, response_tree

getcontext().prec = 80
PI = D("3.141592653589793238462643383279502884197169399375105820974944592307816406286208998628")
RHO = (D(3).ln()/3).exp()
Q = 1/RHO
P = 1-Q
CENTER = 1/P
KAPPA = Q/P
A = Q.sqrt()/((2*Q-1)*(2*PI).sqrt())
LOG_A, LOG_RHO, LOG_KAPPA = A.ln(), RHO.ln(), KAPPA.ln()
LN2 = D(2).ln()
RADII = tuple(2**i for i in range(3, 15))
WINDOW_RADII = tuple(2**i for i in range(5, 14))
WINDOW_BUDGETS = tuple(2**i for i in range(6, 15))
BUDGETS = (120, 240, 480, 960, 1920, 3840)
WIDTH = D("3.5")


def write_table(name, rows):
    keys = list(dict.fromkeys(key for row in rows for key in row))
    with (OUT/name).open("w", newline="") as out:
        writer = csv.DictWriter(out, keys)
        writer.writeheader()
        writer.writerows(rows)


def envelopes(r, stop):
    """All budget maxima in one pass. Carry winners with retained cost >=2 by residue."""
    h, choose = 1, 0
    recent = deque(maxlen=4)
    carried = [(0, 0)]*3
    for b in range(1, stop+1):
        t = b-1
        recent.appendleft(h)
        # g(n+3)=3g(n) for n>=2. Compare the three initial costs 2,3,4.
        prev, arg = carried[b % 3]
        best = (3*prev, arg)
        for n in range(2, len(recent)+1):
            best = max(best, (n*recent[n-1], b-n))
        carried[b % 3] = best
        m, arg = max(best, (h, t))
        yield b, m, arg
        if t == r:
            choose = 1
        h = 2*h-choose
        if t >= r:
            choose = choose*(t+1)//(t+1-r)


def ratio(m, b, r):
    return (D(m).ln() + D(r).ln()/2 - LOG_A - b*LOG_RHO - r*LOG_KAPPA).exp()


def integer_interval(lo, hi):
    return int(lo.to_integral_value(rounding=ROUND_CEILING)), int(hi.to_integral_value(rounding=ROUND_FLOOR))


def saddle_window(r):
    bmax = 4*r+4
    window = r in WINDOW_RADII
    root = D(r).sqrt()
    lo, hi = integer_interval(CENTER*r-WIDTH*root, CENTER*r+WIDTH*root)
    worst = None
    for b, m, t in envelopes(r, max(bmax, hi) if window else bmax):
        if b == bmax:
            value = ratio(m, b, r)
            saddle = dict(study="saddle", r=r, b=b, M=str(m), maximizing_t=t,
                          t_minus_cr=D(t)-CENTER*r, R=value, error=abs(1-value))
        if window and lo <= b <= hi:
            z = (b-CENTER*r)/root
            target = (-(P*min(z, D(0)))**2/(2*Q)).exp()
            value = ratio(m, b, r)
            error = abs(value-target)
            if worst is None or error > worst["error"]:
                worst = dict(study="window_saddle", r=r, b=b, M=str(m), maximizing_t=t,
                             grid_lo=lo, grid_hi=hi, grid_points=hi-lo+1, z=z, R=value,
                             prediction=target, error=error)
    return saddle, worst


def normal_cdf(z):
    # Integrate the Taylor series for exp(-x*x/2) term by term on |z|<=3.5.
    term = total = z
    for j in range(1, 300):
        term *= -z*z/(2*j)
        add = term/(2*j+1)
        total += add
        if abs(add) < D("1e-74"):
            return D(".5") + total/(2*PI).sqrt()
    raise ArithmeticError("Normal CDF series did not converge")


def central_window(b):
    scale = D(b-2).sqrt()
    lo, hi = integer_interval((b-2-WIDTH*scale)/2, (b-2+WIDTH*scale)/2)
    winners = [(0, 0)]*(hi-lo+1)
    streak = 0
    for n in range(1, b+1):
        t = b-n
        factor = g(n)
        # The untruncated upper bound dominates the entire radius interval.
        # At cost n+3 it falls by 3/8 once n>=2, separately on each residue.
        if n>=2 and (factor << t) < winners[0][0]:
            streak += 1
            if streak == 3:
                break
            continue
        streak = 0
        c = h = 1
        for j in range(1, min(lo,t)+1):
            c = c*(t-j+1)//j
            h += c
        for i, r in enumerate(range(lo, hi+1)):
            if r > lo and r <= t:
                c = c*(t-r+1)//r
                h += c
            winners[i] = max(winners[i], (factor*h, t))
    worst = None
    for r, (m,t) in zip(range(lo, hi+1), winners):
        z = (2*r-b+2)/scale
        value = D(m)/D(1 << (b-1))
        target = normal_cdf(z)
        error = abs(value-target)
        if worst is None or error > worst["error"]:
            worst = dict(study="window_central", r=r, b=b, M=str(m), maximizing_t=t,
                         grid_lo=lo, grid_hi=hi, grid_points=hi-lo+1, z=z, R=value,
                         prediction=target, error=error)
    return worst


def lattice_coefficient(d):
    """First relative Stirling and geometric-tail term at t = c*r+d, 3|(b-t)."""
    u = P/Q
    return (-(P**2)*(d*d+d)/(2*Q) + (P-1-u)/12
            - u*u*((1+u)/(1-u)**2+(d+1)/(1-u)))


def gamma_star(k):
    if k <= 5:
        return (1-(-LN2/k).exp()).sqrt()
    lo, hi = D(307)/1000, D(1)/3
    for _ in range(245):
        x = (lo+hi)/2
        if 3*(1-x)*(1-x*x)**k > 1:
            lo = x
        else:
            hi = x
    return (lo+hi)/2


def crossover(job):
    b, k = job
    gamma = gamma_star(k)
    assert abs(gamma-D(str(theoretical_crossing(k)[0]))) < D("1e-14")
    G = gs(b)
    def difference(r):
        hs = [hrow(r-2*j, b) for j in range(k+1)]
        z = krow(b, r, k, hs)
        tv = max(G[b-t]*z[t] for t in range(k, b))
        av = max(arith_candidates(b-t,t,hs[0][t],k) for t in range(k, b-1))
        return tv-av
    # Locate the adjacent sign change nearest the predicted transition.
    r = int(b*gamma)
    delta = difference(r)
    if delta > 0:
        while delta > 0 and r < b:
            left, r = delta, r+1
            delta = difference(r)
        lo, hi, right = r-1, r, delta
    else:
        while delta <= 0 and r > 0:
            right, r = delta, r-1
            delta = difference(r)
        lo, hi, left = r, r+1, delta
    assert left > 0 >= right and hi == lo+1
    midpoint = D(lo+hi)/(2*b)
    return dict(study="crossover", b=b, k=k, r_lo=lo, r_hi=hi,
                turan_minus_arithmetic_lo=left, turan_minus_arithmetic_hi=right,
                gamma_star=gamma, midpoint_fraction=midpoint, error=abs(midpoint-gamma),
                half_bracket_width=D(1)/(2*b))


def slope(rows, scale, key):
    xs = [D(row[scale]).ln() for row in rows]
    ys = [D(row[key]).ln() for row in rows]
    xm, ym = sum(xs)/len(xs), sum(ys)/len(ys)
    return sum((x-xm)*(y-ym) for x,y in zip(xs,ys))/sum((x-xm)**2 for x in xs)


def convergence(workers):
    with ProcessPoolExecutor(max_workers=workers) as pool:
        sw = list(pool.map(saddle_window, RADII))
        central = list(pool.map(central_window, WINDOW_BUDGETS))
        crosses = list(pool.map(crossover, [(b,k) for b in BUDGETS for k in range(3,8)]))
    saddle = [s for s,_ in sw]
    first = [w for _,w in sw if w is not None]
    fits = {}
    for group, scale in ((saddle,"r"), (first,"r"), (central,"b")):
        for i,row in enumerate(group):
            n = row[scale]
            if i:
                old = group[i-1]
                row["observed_order"] = (old["error"]/row["error"]).ln()/LN2
            if group is saddle:
                row["scaled_first_error"] = n*row["error"]
                if (row["b"]-row["maximizing_t"]) % 3 == 0:
                    coeff = lattice_coefficient(row["t_minus_cr"])
                    corrected = row["R"] - coeff/n
                    row.update(lattice_first_coefficient=coeff, lattice_corrected_R=corrected,
                               lattice_corrected_error=abs(1-corrected),
                               scaled_lattice_corrected_error=n*n*abs(1-corrected))
                if i:
                    rich = 2*row["R"]-old["R"]
                    row.update(R_rich=rich, rich_error=abs(1-rich), scaled_rich_error=n*n*abs(1-rich))
                if i >= 2:
                    row["rich_order"] = (old["rich_error"]/row["rich_error"]).ln()/LN2
        fits[group[0]["study"]] = dict(all=slope(group,scale,"error"), last5=slope(group[-5:],scale,"error"))
    fits["richardson"] = dict(all=slope(saddle[1:],"r","rich_error"), last5=slope(saddle[-5:],"r","rich_error"))
    lattice = [row for row in saddle if "lattice_corrected_error" in row]
    fits["lattice_corrected"] = dict(all=slope(lattice,"r","lattice_corrected_error"),
                                     last5=slope(lattice[-5:],"r","lattice_corrected_error"))
    return saddle + first + central + crosses, fits

def factor_tree(n, t, forbidden_pairs):
    """Partition-product witness with disjoint incompatible pairs among t unit variables."""
    tree = Tree()
    root = tree.node(CONST,1)
    S = set()
    for weight in parts(n):
        S.add(tree.n)
        v = tree.node(VAR,tree.n)
        v = tree.node(MUL,tree.node(CONST,weight),v)
        root = tree.node(MUL, root, tree.affine(v))
    for i in range(t-forbidden_pairs):
        v = tree.node(VAR,tree.n)
        if i < forbidden_pairs:
            v = tree.node(ADD,v,tree.node(VAR,tree.n))
        root = tree.node(MUL,root,tree.affine(v))
    return tree, S


def check_structure(b, r, t, pairs, target):
    tree,S = factor_tree(b-t, t, pairs)
    # For unrestricted overflow t is large. Every extension is admissible, so
    # the full-slice product below equals its radius sum exactly.
    if r >= t:
        measured = g(b-t)*3**pairs*2**(t-2*pairs)
    else:
        measured = response_tree(tree,S,r,set())
    removed = repair(tree,S,[1]*tree.n)
    assert measured == target and removed is not None and len(removed) == pairs


def binary64(x):
    try:
        return float(x)
    except OverflowError:
        return math.inf


def gamma_approximation(n, t, r):
    return float(g(n))*sum(math.exp(math.lgamma(t+1)-math.lgamma(j+1)-math.lgamma(t-j+1))
                           for j in range(min(r,t)+1))


def arithmetic_audit():
    rows, walls = [], {}
    limit = int(sys.float_info.max)
    audit_trees = 0
    for radius in (2,4,8,16,64,"unrestricted"):
        prev = 0
        if radius == "unrestricted":
            seq = ((b, 1 << (b-1), b-2) for b in range(2,2201))
        else:
            seq = envelopes(radius, 2200)
        for b,m,t in seq:
            if m > limit:
                r = b-2 if radius=="unrestricted" else radius
                assert prev <= limit < m and math.isfinite(float(prev))
                assert math.isinf(binary64(m))
                try:
                    conversion = repr(float(m))
                except OverflowError:
                    conversion = "OverflowError"
                c = 21*m//22
                # Binary64 arrays usually saturate to infinity. Preserve Python's
                # actual conversion exception and distinguish inf/inf from finite/inf.
                naive = binary64(c)/binary64(m)
                check_structure(b,r,t,0,m)
                audit_trees += 1
                assert 22*c <= 21*m
                rows.append(dict(test="overflow",radius=radius,r=r,b=b,M=str(m),C=str(c),
                                 previous_M=str(prev),float_max=str(limit),conversion=conversion,
                                 ieee_ratio=repr(naive),ieee_self_ratio=repr(binary64(m)/binary64(m)),
                                 maximizing_t=t,capped_dp_distance=0))
                walls[str(radius)] = b
                break
            prev = m
        else:
            raise AssertionError("Overflow boundary was not reached")
    first = {}
    first_realized = {}
    first_wide_integer = {}
    events = {}
    exact_checks = 0
    for regime in (2, "unrestricted"):
        for b,m2,t2 in envelopes(2, 300):
            if b < 9:
                continue
            r,m,t = (2,m2,t2) if regime==2 else (b-2, 1<<(b-1), b-2)
            if m >= 2**53:
                first_wide_integer.setdefault(str(regime),b)
            approx = gamma_approximation(b-t,t,r)
            for num,den,pairs in ((21,22,1),(10,11,2)):
                c, rem = divmod(num*m, den)
                exact = den*c > num*m
                assert exact == (Fraction(c,m) > Fraction(num,den)) == False
                exact_checks += 1
                threshold = num/den
                quotient = float(c)/float(m)
                multiplication = float(c) > threshold*float(m)
                approx_rule = float(c)/approx > threshold
                below_tie = rem != 0 and quotient == threshold
                attainable = (regime==2 and b%3==0)
                if attainable:
                    assert rem == 0
                    check_structure(b,r,6,pairs,c)
                    audit_trees += 1
                failures = dict(strict_below_tie=below_tie,division_fp=quotient>threshold,
                                multiplication_fp=multiplication,lgamma_fp=approx_rule)
                key = str(regime)+"/"+str(num)+"/"+str(den)
                for event,hit in failures.items():
                    name = key+"/"+event
                    first.setdefault(name,None)
                    events.setdefault(name,0)
                    if attainable:
                        first_realized.setdefault(name,None)
                        if hit and first_realized[name] is None:
                            first_realized[name] = b
                    if hit:
                        events[name] += 1
                        if first[name] is None:
                            first[name] = b
                rows.append(dict(test="rounding",radius=regime,b=b,r=r,M=str(m),C=str(c),
                                 maximizing_t=t,threshold=f"{num}/{den}",integer_margin=num*m-den*c,
                                 equality=int(rem==0),exact_certified=int(exact),
                                 witness="disjoint_pairs_t6" if attainable else "integer_input",
                                 capped_dp_distance=pairs if attainable else None,
                                 float_ratio_hex=quotient.hex(),threshold_hex=threshold.hex(),
                                 product_cutoff_hex=(threshold*float(m)).hex(),lgamma_M_hex=approx.hex(),
                                 **{k:int(v) for k,v in failures.items()}))
    return rows, dict(overflow_first_budget=walls,first_event_on_integer_budgets_9_to_300=first,
                      first_on_realized_equality_trees=first_realized,first_M_at_least_2pow53=first_wide_integer,
                      event_counts=events,exact_comparisons=exact_checks+len(walls),
                      exact_fp=0,exact_overflows=0,capped_tree_distance_checks=audit_trees,
                      capped_tree_mismatches=0)


def frontier_witnesses(file, limit):
    """Independent expanded polynomials with known singleton budget; enumerate all records."""
    with file.open("w") as out:
        for b in range(1,limit+1):
            polynomials = set()
            for n in range(1,min(b,4)+1):
                # Nonuniform and balanced singleton weights. Try both gates at each
                # step: add zero-constant leaf or multiply by affine leaf.
                for weights in ([b-n+1]+[1]*(n-1),
                                [b//n+int(i<b%n) for i in range(n)]):
                    for mask in range(1 << (n-1)):
                        p = (1,weights[0])
                        for i,w in enumerate(weights[1:]):
                            product = (mask >> i) & 1
                            p = join(p,(product,w),product)
                        polynomials.update((p, (p[0]+1,*p[1:])))
            for p in sorted(polynomials):
                for a,actual,s,u,d,*q in measure(p):
                    assert actual == b
                    w = -1 if d < 0 else u-d
                    print(b,s,u,a,w,*q,file=out)


def frontier():
    import time
    from exp1_algorithm_benchmark import idle_cores
    compiler = subprocess.check_output(["g++","--version"], text=True).splitlines()[0]
    with tempfile.TemporaryDirectory(prefix="tmp_e8_",dir=ROOT) as scratch:
        work = Path(scratch)
        env = {**os.environ, "TMPDIR":scratch}
        binary = work/"frontier"
        subprocess.run(["g++","-O3","-std=c++20",str(ROOT/"exp8_frontier_benchmark.cpp"),
                        "-o",str(binary)],check=True,env=env)
        oracle = work/"oracle.tsv"
        frontier_witnesses(oracle,30)
        cpus,_ = idle_cores(sorted(os.sched_getaffinity(0)),1)
        command = ["taskset","-c",str(cpus[0]),str(binary),"30",str(oracle)]
        start = time.monotonic()
        try:
            result = subprocess.run(command, capture_output=True, env=env, timeout=60, check=True)
            raw = result.stdout
            reason = "completed coefficient domain"
        except subprocess.TimeoutExpired as exc:
            raw = exc.stdout or b""
            reason = "60 s wall budget; next budget incomplete and excluded"
        elapsed = time.monotonic()-start
        lines = raw[:raw.rfind(b"\n")+1].decode().splitlines()
        rows = list(csv.DictReader(lines))
        assert len(rows) >= 9 and [int(r["b"]) for r in rows]==list(range(1,len(rows)+1))
        for i,row in enumerate(rows):
            assert int(row["certificate_checks"])>0 and int(row["false_positives"])==0
            assert int(row["cumulative_budget_entries"]) == sum(int(v["states"]) for v in rows[:i+1])
            row["peak_rss_mib"] = D(row["peak_rss_kib"])/1024
            if i:
                row["state_growth_factor_exact"] = str(Fraction(int(row["states"]),int(rows[i-1]["states"])))
                row["state_growth_factor"] = D(row["states"])/D(rows[i-1]["states"])
        return rows[1:], dict(max_completed_b=len(rows),stop_reason=reason,benchmark_wall_s=elapsed,
                              compiler=compiler,flags=["-O3","-std=c++20"],cpu=cpus[0],
                              b1_states=rows[0]["states"],
                              certificate_checks=sum(int(row["certificate_checks"]) for row in rows[1:]),
                              false_positives=sum(int(row["false_positives"]) for row in rows[1:]))


def verify_reference():
    checks = 0
    for r in (0,1,2,5,9,16,32):
        for b,m,t in envelopes(r,70):
            direct = max(g(b-x)*sum(math.comb(x,j) for j in range(min(x,r)+1)) for x in range(b))
            assert direct == m == g(b-t)*sum(math.comb(t,j) for j in range(min(t,r)+1))
            checks += 1
    for b in (64,128,256):
        row = central_window(b)
        err = max(abs(D(envelope(b,r)[0])/D(1<<(b-1))-normal_cdf((2*r-b+2)/D(b-2).sqrt()))
                  for r in range(row["grid_lo"],row["grid_hi"]+1))
        assert err == row["error"]
        checks += row["grid_points"]
    assert abs(normal_cdf(D(1))-D("0.84134474606854294858523254563203792247791296672660")) < D("1e-49")
    return checks


def main():
    started = begin()
    workers = int(os.getenv("BENCH_WORKERS","32"))
    reference = verify_reference()
    conv, fits = convergence(workers)
    audit, failures = arithmetic_audit()
    scaling, bench = frontier()
    files = ["exp8_asymptotic_convergence.csv","exp8_float64_failure.csv","exp8_frontier_scaling.csv"]
    for name, rows in zip(files, (conv,audit,scaling)):
        write_table(name, rows)
    data = dict(precision_digits=getcontext().prec, log_fits=fits, arithmetic=failures, frontier=bench,
                constants=dict(A=A,p=P,q=Q,c=CENTER,rho=RHO,kappa=KAPPA),
                conventions=dict(fits="OLS of ln(error) on ln(scale), including a separate last-five fit.",
                   window="Every integer lattice point with |actual z| <= 3.5; maximizing point reported.",
                   crossover="Adjacent signed Turan-minus-arithmetic bracket near gamma*, midpoint is r*/b estimate.",
                   trials="Admitted gate-merge candidates (including duplicate keys); leaves and separately implicit zero states excluded.",
                   frontier="Includes unprotected subproblems s=0; implicit protected zero slice included. Per-budget incremental DP time excludes oracle and cross-budget distinct scan; peak RSS is process high-water mark.",
                   witnesses="Both equality families at r=2 and b=3m have explicit disjoint-pair trees; other floor inputs test integer classification only.",
                   lgamma="Naive positive truncated sum via exp(lgamma) at the exact winning split; no continuity correction.",
                   overflow="Checks the exact integer IEEE max, the last finite predecessor, native Python conversion and an infinity-saturating quotient."))
    data = json.loads(json.dumps(data,default=str))
    finish(Path(__file__).name,started,dict(reference_checks=reference,convergence_rows=len(conv),
           float_rows=len(audit),frontier_rows=len(scaling)),data,
           ["exp8_frontier_benchmark.cpp","exp6_frontiers.cpp","exp3_phase_and_hierarchy.py",
            "exp1_algorithm_benchmark.py","exp6_identifiability_and_weights.py","trees.py",
            *["results/"+name for name in files]])


if __name__ == "__main__":
    main()
