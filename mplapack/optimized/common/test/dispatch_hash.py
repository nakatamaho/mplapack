"""Compare opt and opt_cuda public outputs; do not count silent fallback as a pass."""
import os
import re
import subprocess
import sys

backend, cpu, gpu, threads = sys.argv[1:]
env = {k: v for k, v in os.environ.items() if not k.startswith('MPLAPACK_')}
env.update(OMP_NUM_THREADS=threads, OMP_DYNAMIC='FALSE', MPFRXX_DEFAULT_PRECISION_BITS='512')
for family in ('', 'STEQR_', 'BDSQR_', 'QR_', 'SYTRD_', 'GEBRD_'):
    env[f'MPLAPACK_{backend.upper()}_{family}CUDA_VERBOSE'] = '1'


def collect(exe, check_trace):
    proc = subprocess.run([exe], env=env, stdout=subprocess.PIPE, stderr=subprocess.PIPE, text=True)
    if proc.returncode:
        print(proc.stderr, file=sys.stderr)
        sys.exit(proc.returncode)
    cases = re.split(r'^CASE ', proc.stderr, flags=re.M)[1:]
    hashes = proc.stdout.splitlines()
    if not cases or len(hashes) != len(cases):
        sys.exit(f'{exe}: unexpected output: {proc.stdout} {proc.stderr}')
    results = []
    for case, digest in zip(cases, hashes):
        label, _, trace = case.partition('\n')
        if check_trace:
            expected = label.split()[-1]
            # Only successful completions, not preflight messages or declines.
            hits = re.findall(r'^([RC][a-z]{4,5})(?: MPLAPACK_\w+ CUDA |_[^ ]*resident |_[^ ]+ n=\d+ sweeps=)', trace, re.M)
            hits = [x.upper() for x in hits if x[1:] in (
                'getrf', 'potrf', 'gesv', 'posv', 'getrs', 'potrs', 'getri', 'potri',
                'lauum', 'trtri', 'steqr', 'bdsqr', 'sytrd', 'hetrd', 'gebrd', 'geqrf', 'ungqr', 'orgqr')]
            if hits != ([] if expected == '-' else [expected]):
                sys.exit(f'{label}: unexpected resident path {hits}\n{trace}')
        results.append((label, digest))
    return results


actual = collect(gpu, True)
reference = collect(cpu, False)
if actual != reference:
    for a, b in zip(actual, reference):
        if a != b:
            print('CUDA:', a, 'CPU:', b)
    sys.exit('dispatch output mismatch')
print(f'{backend}: {len(actual)} bitwise comparisons passed')
