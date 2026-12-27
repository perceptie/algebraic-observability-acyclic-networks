"""Run the seven archived checks and compare with saved mathematical fields."""
import argparse
import json
from pathlib import Path
import subprocess
import sys

CHECKS = [
    'check_analytic_gap.py',
    'check_vandermonde_independently.py',
    'check_support_boundary.py',
    'check_second_layer_ratio_certificate.py',
    'check_restriction_distance.py',
    'check_second_layer_exact.py',
    'check_second_layer_boundary.py',
]


def mathematical_fields(result):
    return {k: v for k, v in result.items() if k != 'python'}


def main():
    if not __debug__:
        raise RuntimeError("Use Python without -O.")
    parser = argparse.ArgumentParser()
    parser.add_argument('--record', action='store_true',
                        help='create initially absent baselines; never overwrite a baseline')
    args = parser.parse_args()
    root = Path(__file__).resolve().parent
    results = root / 'results'
    results.mkdir(exist_ok=True)
    for checker in CHECKS:
        run = subprocess.run([sys.executable, str(root / checker)], cwd=root,
                             capture_output=True, text=True)
        if run.returncode:
            raise RuntimeError(checker + '\n' + run.stdout + run.stderr)
        actual = json.loads(run.stdout)
        assert actual.get('status', 'PASS') == 'PASS', actual
        baseline = results / (Path(checker).stem + '.json')
        if args.record:
            with baseline.open('x') as stream:
                json.dump(actual, stream, ensure_ascii=False, indent=2)
                stream.write('\n')
        else:
            expected = json.loads(baseline.read_text())
            assert mathematical_fields(actual) == mathematical_fields(expected), checker
        print('PASS ' + checker, flush=True)
    print('PASS: seven checks; saved mathematical fields agree' if not args.record
          else 'PASS: seven initial result files recorded')


if __name__ == '__main__':
    main()
