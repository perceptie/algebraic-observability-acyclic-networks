"""Shared reproducibility, timing, and scalar routines for computational studies E1--E8."""
import csv
import gzip
import hashlib
import json
import math
import os
import platform
import socket
import subprocess
import sys
import time
from datetime import datetime, timezone
from functools import lru_cache
from pathlib import Path

ROOT = Path(__file__).resolve().parent
OUT = ROOT / 'results'
SEED = 20261130
if hasattr(sys, "set_int_max_str_digits"):
    sys.set_int_max_str_digits(0)


def begin():
    if not __debug__:
        raise RuntimeError('Run with Python assertions enabled (do not pass -O)')
    for key in ('OMP_NUM_THREADS', 'OPENBLAS_NUM_THREADS'):
        os.environ[key] = '1'
    OUT.mkdir(exist_ok=True)
    return time.perf_counter(), datetime.now(timezone.utc).isoformat(), os.getloadavg()


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def finish(script, started, counts, data, inputs=()):
    cpu_info = Path('/proc/cpuinfo').read_text().splitlines()
    model = next(x.split(':', 1)[1].strip() for x in cpu_info if x.startswith('model name'))
    topology = subprocess.check_output(['lscpu', '-p=CPU,CORE,SOCKET'], text=True)
    physical = {tuple(x.split(',')[1:]) for x in topology.splitlines() if not x.startswith('#')}
    git = subprocess.run(['git', 'rev-parse', 'HEAD'], cwd=ROOT, capture_output=True, text=True)
    files = [ROOT / script, ROOT / 'common.py', *map(lambda p: ROOT / p, inputs)]
    meta = dict(hostname=os.environ.get('BENCH_HOST_LABEL', socket.gethostname()), cpu_model=model, logical_cpus=os.cpu_count(),
                physical_cores=len(physical), affinity=sorted(os.sched_getaffinity(0)),
                python=platform.python_version(), platform=platform.platform(),
                git_commit=git.stdout.strip() if git.returncode == 0 else None,
                sha256={str(p.relative_to(ROOT)): digest(p) for p in files},
                random_seed=SEED, sample_counts=counts, started_utc=started[1],
                finished_utc=datetime.now(timezone.utc).isoformat(),
                wall_seconds=time.perf_counter()-started[0], load_before=started[2],
                load_after=os.getloadavg(), workers=int(os.environ.get('BENCH_WORKERS', '8')),
                threads={k:os.environ[k] for k in ('OMP_NUM_THREADS','OPENBLAS_NUM_THREADS')},
                nice=os.getpriority(os.PRIO_PROCESS,0))
    path = OUT / (Path(script).stem + '.json')
    tmp = path.with_suffix('.tmp')
    tmp.write_text(json.dumps(dict(metadata=meta, **data), allow_nan=False,
                              ensure_ascii=False, separators=(',', ':'))+'\n')
    tmp.replace(path)


def csv_rows(path, rows):
    opener = gzip.open if str(path).endswith('.gz') else open
    with opener(path, 'wt', newline='') as f:
        writer = csv.DictWriter(f, fieldnames=rows[0])
        writer.writeheader()
        writer.writerows(rows)


def g(n):
    if n <= 4:
        return n
    q, rem = divmod(n, 3)
    return 3**q if rem == 0 else 4*3**(q-1) if rem == 1 else 2*3**q


@lru_cache(maxsize=16384)
def H(r, t):
    return 0 if min(r,t)<0 else sum(math.comb(t,j) for j in range(min(r,t)+1))


@lru_cache(maxsize=8192)
def thresholds(r, b, pure):
    """Return M and the two strict upper cutoffs for integer TTSP queries.

    pure means that the constant coefficient equals one. A zero cutoff
    suffices for an empty bad class because responses are nonnegative.
    """
    if r < 2 or b < 1:
        raise ValueError("thresholds requires radius >= 2 and budget >= 1")
    # For t >= 4r+6, all kernels with up to two disjoint blocked pairs
    # decrease on stepping t forward by 3 after the factor g(b-t).
    # Directly scan the entire budget here for small radii instead, using
    # g(n+3)=3g(n) only for repeated evaluation of g.
    gs = [g(i) for i in range(b+1)]
    m = max(gs[b-t]*H(r,t) for t in range(b))
    n = max((gs[b-t]*(H(r,t)-H(r-2,t-2)) for t in range(2,b)),default=int(b == 2))
    if b <= 5:
        tt = {3:1, 4:4 if pure else 5, 5:9}.get(b,0)
    else:
        tt = max(gs[b-t]*(H(r,t)-2*H(r-2,t-2)+H(r-4,t-4)) for t in range(4,b))
    return m,n,tt


def qtile(a, q):
    x = (len(a)-1)*q
    i = int(x)
    return a[i]+(a[min(i+1,len(a)-1)]-a[i])*(x-i)


def parts(n):
    if n <= 4:
        return [n]
    q, mod = divmod(n,3)
    return [3]*q if mod == 0 else [3]*(q-1)+[2,2] if mod == 1 else [3]*q+[2]
