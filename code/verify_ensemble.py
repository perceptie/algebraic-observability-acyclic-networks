"""Replay E2 from its saved seeds and count distinct numbered query objects."""
import csv
import gzip
import hashlib
import random
import sys
from collections import Counter
from itertools import groupby
from functools import lru_cache
from math import comb, isqrt
from pathlib import Path

EXPERIMENTS = Path(__file__).resolve().parents[1] / "experiments"
sys.path.insert(0, str(EXPERIMENTS))
from trees import coefficients, generate
from common import thresholds


@lru_cache(maxsize=None)
def minimum_sum(c, slots):
    if slots == 1:
        return c
    divisors = [d for k in range(1,isqrt(c)+1) if c%k == 0 for d in (k,c//k)]
    return min(d + minimum_sum(c//d,slots-1) for d in divisors)


def check_record_bound(b, s, c, r, count):
    if not c:
        return False
    t = b - minimum_sum(c,s)
    assert t >= 0
    bound = c * sum(comb(t,k) for k in range(min(r,t)+1))
    assert count <= bound
    return count == bound


def main():
    if not __debug__:
        raise RuntimeError("Run without -O.")
    tree_records, polynomial_records, seeds = set(), set(), set()
    counts, hits = Counter(), Counter()
    groups = {}
    impossible = 0
    with gzip.open(EXPERIMENTS / "results/exp2_landscape_full.csv.gz", "rt") as stream:
        for seed, group in groupby(csv.DictReader(stream), key=lambda row: int(row["seed"])):
            assert seed not in seeds
            seeds.add(seed)
            rows = list(group)
            head = rows[0]
            n = int(head["n"])
            rng = random.Random(seed)
            tree = generate(n, float(head["p_par"]), .35 if int(head["padded"]) else 0, rng)
            poly = coefficients(tree)
            # Preserve child order and labels. Hash canonical decimal tuples
            # instead of relying on native byte order or the Python hash seed.
            t = tuple(zip(tree.tag, tree.left, tree.right))
            tree_id = hashlib.sha256(repr(t).encode("ascii")).digest()
            poly_id = hashlib.sha256(repr(sorted(poly.items())).encode("ascii")).digest()
            records = rng.sample(range(1, 1 << n), 6)
            assert len(rows) == 24
            for j, mask in enumerate(records):
                tree_records.add((tree_id, mask))
                polynomial_records.add((poly_id, mask))
                c = poly.get(mask,0)
                impossible += int(c==0)
                b = sum(poly[1 << k] for k in range(n))
                s = bin(mask).count("1")
                d = int(rows[4*j]["d"])
                groups.setdefault((b,s,n-s),Counter())[d] += 1
                for i, radius in enumerate((2, 3, 4, 6)):
                    r = rows[4*j+i]
                    assert (mask, radius, poly[0]) == tuple(int(r[k]) for k in ("S","r","a"))
                    assert sum(poly[1 << k] for k in range(n)) == int(r["b"])
                    assert sum(value for key,value in poly.items()
                               if (key & mask) == mask and bin(key ^ mask).count("1") <= radius) == int(r["C"])
                    assert thresholds(radius,b,poly[0]==1) == tuple(int(r[k]) for k in ("M","N","T_tilde"))
                    certified = check_record_bound(b,s,c,radius,int(r["C"]))
                    assert certified == (d==0), (seed,mask,radius)
                    hits[radius] += int(certified)
                    counts[radius] += 1
    active = {k:v for k,v in groups.items() if any(d in (0,1) or (d>=0 and k[1]>1) for d in v)}
    assert (len(groups),len(active),sum(sum(v.values()) for v in active.values())) == (1922,319,85866)
    assert max(k[0] for k in active) == 27 and impossible == 73750
    rest = sum((v for k,v in groups.items() if k not in active),Counter())
    assert rest[-1] == 20500 and sum(n for d,n in rest.items() if d>=2) == 1634
    assert hits == Counter({r:2586 for r in (2,3,4,6)})
    print("PASS equality certificate using record size alone with b, C0, Cr:",dict(hits))
    print("PASS thresholds on all rows, 73750 unsupported records and 319 active groups")
    print("Trees, tree-record pairs, polynomial-record pairs, radius rows:",
          len(seeds), len(tree_records), len(polynomial_records), sum(counts.values()))
    assert (len(tree_records), len(polynomial_records)) == (106593, 102055)
    assert len(seeds) == 18000 and all(counts[r] == 108000 for r in (2,3,4,6))


if __name__ == "__main__":
    main()
