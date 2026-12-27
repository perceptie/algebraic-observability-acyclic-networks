"""Distinguish run-time source fingerprints from hashes of the portable release."""
import argparse
import csv
import gzip
import hashlib
import json
from collections import Counter
from pathlib import Path


def sha(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def verify(base, run=None):
    manifest={}
    for line in (base/"SHA256SUMS").read_text().splitlines():
        ref,name=line.split(maxsplit=1)
        assert name not in manifest and sha(base/name)==ref, name
        manifest[name]=ref
    assert len(manifest)==68
    print("Manifest: 68/68 files verified")
    portable={}
    if run is not None:
        with (Path(__file__).parent/"source_fingerprints.csv").open() as stream:
            for row in csv.DictReader(stream):
                portable[row["file"]]=(row["run_sha256"],row["release_sha256"])
        assert len(portable)==12
    stats=Counter()
    differing=set()
    for path in sorted((base/"results").glob("*.json*")):
        with (gzip.open(path,"rt") if path.suffix==".gz" else path.open()) as stream:
            obj=json.load(stream)
        meta=obj.get("metadata",{})
        for table in [obj.get("sha256",{}),meta.get("sha256",{}),meta.get("frozen_input_sha256",{})]:
            for name,ref in table.items():
                if manifest[name]==ref:
                    stats["direct"]+=1
                else:
                    assert (ref,manifest[name])==portable[name],name
                    differing.add(name)
                    stats["run source"]+=1
                    if run:
                        assert sha(run/name)==ref
    print("Receipt references:",dict(stats))
    if run is None:
        assert stats==Counter(direct=91)
    else:
        assert stats==Counter({"direct":59,"run source":32}) and differing==set(portable)
        print("All 32 historical source references accounted for in 12 files.")


if __name__=="__main__":
    if not __debug__:
        raise RuntimeError("Run without -O.")
    parser=argparse.ArgumentParser()
    parser.add_argument("--original",type=Path,help="Optional original run archive for byte-level checks")
    original=parser.parse_args().original
    public=Path(__file__).resolve().parents[1]/"experiments"
    verify(public,original or False)
    if original:
        verify(original)
        tables=[p for p in (public/"results").iterdir() if p.name.endswith((".csv",".csv.gz",".tsv.gz"))]
        assert len(tables)==21 and all(sha(p)==sha(original/"results"/p.name) for p in tables)
        def timings(folder):
            with gzip.open(folder/"results/exp5_timing_samples.json.gz","rt") as stream:
                data=json.load(stream)
            data["metadata"].pop("host")
            return data
        assert timings(original)==timings(public)
        print("21 tables byte-identical. E5 timing JSON matches after host anonymization.")
