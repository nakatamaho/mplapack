"""CPU search/CLI tests, or --gpu DIR to exercise the DD CUDA worker."""
import contextlib
import io
import os
from pathlib import Path
import runpy
import subprocess
import sys
import tempfile
from types import SimpleNamespace
import unittest
from unittest.mock import patch

script = Path(__file__).with_name('mplapack_cuda_calibrate')
api = runpy.run_path(str(script))
search, classify, options = (api[k] for k in ('search', 'classify', 'options'))


class Search(unittest.TestCase):
    def test_crossing(self):
        result = search(1024, lambda n: classify([n/175]*3))
        self.assertTrue(181 <= int(result) <= 200)

    def test_noise(self):
        self.assertEqual(classify([1.12, .1, 1.11]), 'win')
        self.assertEqual(classify([.8, 1.1, 1.3]*2+[1.1]), 'uncertain')
        self.assertEqual(classify([1.03]*3), 'win')

    def test_logged_spread(self):
        # Synthetic pairs using logged RGETRF medians (logs omit raw pairs).
        self.assertEqual(classify([110.8, 122, 128.3, 104.5, 89.77, 112.9, 102.4]), 'win')
        self.assertEqual(classify([116, 126.9, 132.5]), 'win')
        self.assertEqual(classify([.1, .4, .8]), 'loss')
        self.assertEqual(classify([.99]*7), 'uncertain')

    def test_quick(self):
        seen = []
        self.assertEqual(search(512, lambda n: seen.append(n) or 'loss', True), '1024')
        self.assertEqual(seen, [32, 64, 128, 256, 512, 48, 96, 192, 384])

    def test_plateau(self):
        self.assertIsNone(search(1024, lambda n: classify([1.02]*7)))
        self.assertIsNone(search(1024, lambda n: 'win' if n == 1024 else 'loss'))

    def test_reversal(self):
        def curve(n, repeat=False):
            return 'win' if 64 <= n <= 128 or n >= 512 else 'loss'
        self.assertIsNone(search(512, curve))
        self.assertEqual(search(1024, curve), '512')

    def test_hidden(self):
        for limit, win in [(1024, lambda n: 192 <= n <= 208 or n >= 256),
                           (512, lambda n: 300 <= n <= 475),
                           (513, lambda n: n >= 512),
                           (512, lambda n: n == 320)]:
            self.assertIsNone(search(limit, lambda n, repeat=False: 'win' if win(n) else 'loss'))

    def test_no_win(self):
        self.assertIsNone(search(256, lambda n: 'loss'))
        self.assertIsNone(search(2048, lambda n: 'skip'))
        self.assertEqual(search(1024, lambda n: 'loss'), '2048')

    def test_budget(self):
        args = options(['--budget', '.01', '--device', '0'])
        with patch('subprocess.run', side_effect=subprocess.TimeoutExpired('test', .01)):
            self.assertIsNone(api['calibrate']('test', {}, 'RGETRF', args, lambda line: None, lambda: False, lambda: None))

    def test_probe_timeout(self):
        with patch('subprocess.run', side_effect=subprocess.TimeoutExpired('test', 20)):
            with self.assertRaisesRegex(api['Invalid'], 'probe timed out'):
                api['inspect'](Path('test'), {}, 1, lambda line: None)

    def test_trace(self):
        def check(record):
            p = subprocess.CompletedProcess([], 0, 'PAIR 2 1\n', 'WARM 0\nWARM 1\n'+record+'\nTIMED\nPOST 0\nPOST 1\n'+record+'\n')
            return api['ratios'](p, 'RGETRF', 1)
        self.assertEqual(check('Rgetrf MPLAPACK_DD CUDA m=64'), [2])
        self.assertFalse(check('Rgetrf declined'))
        self.assertFalse(check('Rpotrf MPLAPACK_DD CUDA n=64'))

    def test_cli(self):
        a = options(['--quick', '--routines', 'Cungqr,getrf', '--types', 'dd,qd'])
        self.assertEqual(a.targets, [('getrf', 'RGETRF'), ('getrf', 'CGETRF'), ('orgqr', 'CUNGQR')])
        self.assertEqual((a.budget, a.max_n), (30, 512))
        for bad in ['--threads 0', '--budget nan', '--types foo', '--routines foo', '--device 0,1']:
            with self.assertRaises(SystemExit), contextlib.redirect_stderr(io.StringIO()):
                options(bad.split())


    def test_host_memory(self):
        with patch.object(sys, 'platform', 'linux'), patch('os.sysconf', return_value=4):
            with patch('builtins.open', return_value=io.BytesIO(b'MemFree: 1 kB\nMemAvailable: 123 kB\n')):
                self.assertEqual(api['available_host_bytes'](), 123 * 1024)
            with patch('builtins.open', return_value=io.BytesIO(b'MemAvailable: garbage\n')):
                self.assertEqual(api['available_host_bytes'](), 16)
            with patch('builtins.open', side_effect=OSError), patch('os.sysconf', return_value=-1):
                self.assertIsNone(api['available_host_bytes']())

    def test_cpu_accounting(self):
        stat = 'cpu0 10 2 3 900 100\ncpu1 900 0 0\ncpu2 5 0 10\n'
        usage = SimpleNamespace(ru_utime=.02, ru_stime=.01)
        with patch('builtins.open', return_value=io.StringIO(stat)), \
             patch('resource.getrusage', return_value=usage), patch('os.sysconf', return_value=100):
            self.assertAlmostEqual(api['cpu_snapshot']({'cpu0', 'cpu2'})[1], .24)

    def test_foreign_cpu(self):
        args = options(['--quick'])
        notes = []
        trace = 'WARM 0\nWARM 1\nRgetrf MPLAPACK_DD CUDA m=32\nTIMED\nPOST 0\nPOST 1\nRgetrf MPLAPACK_DD CUDA m=32\n'
        for ratio in ('110.8', '0.5'):
            proc = subprocess.CompletedProcess([], 0, f'PAIR {ratio} 1\n'*3, trace)
            with patch.object(sys, 'platform', 'linux'), patch('time.sleep'), \
                 patch('subprocess.run', return_value=proc) as run, \
                 patch.dict(api['cpu_guard'].__globals__, cpu_snapshot=lambda cpus: next(samples)):
                samples = iter([(0, 0), (1, .98)]*3)
                cpu = api['cpu_guard']('0,', False, notes.append)
                self.assertIsNone(api['calibrate']('worker', {}, 'RGETRF', args, notes.append, lambda: False, cpu))
                self.assertEqual(run.call_count, 3)
        self.assertIn('WARNING: foreign CPU load', str(notes))
        self.assertNotIn('verified', str(notes))

    def test_own_gpu(self):
        def query(cmd, **kwargs):
            return '' if cmd[-1] == '--query-compute-apps=pid' else '100'
        with patch('subprocess.check_output', side_effect=query):
            busy = api['load']('0', lambda line: None)
            self.assertFalse(busy())
            self.assertFalse(busy())


class MockWorker(unittest.TestCase):
    def setUp(self):
        tmp = tempfile.TemporaryDirectory()
        self.addCleanup(tmp.cleanup)
        self.root = Path(tmp.name)
        self.path = self.root/'profile'
        self.bin = self.root/'bin'
        self.bin.mkdir()
        worker = self.root/'calibrate_dd'
        worker.write_text('''#!/bin/sh
if [ "$1" = --info ]; then
  test -z "$MPLAPACK_DD_LAPACK_CUDA_MIN$MPLAPACK_DD_RGETRF_CUDA_MIN$MPLAPACK_DD_CUDA_VERBOSE" || exit 2
  test -z "$MPLAPACK_DD_QR_CUDA_MIN$MPLAPACK_DD_CGETRS_CUDA_MIN_RHS" || exit 2
  test "$MPLAPACK_DD_BLAS_CUDA_MIN:$MPLAPACK_DD_CUDA_MIN_MNK" = 4:8 || exit 2
  echo "fake OpenMP=201511 max=$OMP_NUM_THREADS team=${TEAM:-1} limit=8 affinity=0,"
  exit
fi
if [ "$1" = RPOTRF ]; then kill -INT "$PPID"; exit; fi
case "$MODE" in
  busy) echo run >>runs ;;
  crash) kill -KILL $$ ;;
  numeric) echo 'factor residual failed' >&2; exit 1 ;;
esac
hit='Rgetrf MPLAPACK_DD CUDA m=32'
{
  echo 'WARM 0'
  if [ "$MODE" = off ]; then echo "$hit"; fi
  echo 'WARM 1'; echo "$hit"; echo TIMED
  echo 'POST 0'; echo 'POST 1'
  if [ "$MODE" != post ]; then echo "$hit"; fi
} >&2
for i in 1 2 3; do echo PAIR 1 2; done
''')
        worker.chmod(0o700)

    def cli(self, *args, **settings):
        # PATH contains neither the worker nor a real nvidia-smi.
        env = dict(PATH=str(self.bin), MPLAPACK_DD_RGETRF_CUDA_MIN='never',
                   MPLAPACK_DD_QR_CUDA_MIN='5', MPLAPACK_DD_CGETRS_CUDA_MIN_RHS='2',
                   MPLAPACK_DD_BLAS_CUDA_MIN='4', MPLAPACK_DD_CUDA_MIN_MNK='8',
                   MPLAPACK_DD_LAPACK_CUDA_MIN='1', MPLAPACK_DD_CUDA_VERBOSE='1',
                   MPLAPACK_BLAS_OMP='0\nexit 1', **settings)
        return subprocess.run([sys.executable, str(script.resolve()), '--worker-dir', '.',
                               '--allow-cpu-load', '--output', 'profile', '--max-n', '512', '--routines', 'rgetrf', *args],
                              cwd=self.root, env=env, text=True, capture_output=True, timeout=10)

    def test_startup_guard(self):
        samples = iter([(0, 0), (.25, .24)]*3)
        stderr = io.StringIO()
        with patch.object(sys, 'platform', 'linux'), patch('time.sleep'), \
             patch.dict(api['main'].__globals__, inspect=lambda *args: ('0,', lambda: False),
                        cpu_snapshot=lambda cpus: next(samples)), \
             patch('platform.processor', return_value='mock'), patch('subprocess.run') as run, \
             contextlib.redirect_stderr(stderr):
            status = api['main'](['--worker-dir', str(self.root), '--output', str(self.path)])
        self.assertEqual(status, 0)
        run.assert_not_called()
        self.assertEqual(stderr.getvalue().count('waiting for idle CPUs'), 2)
        self.assertIn('persistent foreign CPU load', self.path.read_text())
        self.assertNotIn('export MPLAPACK_', self.path.read_text())

    def test_shell(self):
        self.cli().check_returncode()
        profile = self.path.read_text()
        self.assertIn('NOT checked: --allow-cpu-load', profile)
        self.assertIn('worker MPLAPACK_BLAS_OMP=0 exit 1', profile)
        self.assertIn('worker MPLAPACK_DD_BLAS_CUDA_MIN=4', profile)
        self.assertIn('worker MPLAPACK_DD_CUDA_MIN_MNK=8', profile)
        subprocess.check_call(['sh', '-ec', '. "$1"; test "$MPLAPACK_DD_RGETRF_CUDA_MIN" = 1024', 'sh', str(self.path)])

    def test_failures(self):
        for mode in ['crash', 'numeric', 'post', 'off']:
            p = self.cli(MODE=mode)
            self.assertEqual(p.returncode, 1)
            self.assertIn('FAILED:', p.stderr)
        self.assertIn('disable switch', self.cli(MPLAPACK_DD_LAPACK_CUDA='0').stderr)
        if hasattr(os, 'sched_getaffinity') and len(os.sched_getaffinity(0)) == 1:
            self.assertIn('exceeds available', self.cli('--threads', '2').stderr)
        else:
            self.assertIn('OpenMP team', self.cli('--threads', '2').stderr)
            self.assertIn('affinity narrower', self.cli('--threads', '2', TEAM='2').stderr)
        self.assertFalse(self.path.exists())

    def test_publication(self):
        self.path.symlink_to('missing')
        self.assertNotEqual(self.cli().returncode, 0)
        self.path.unlink()
        self.path.write_text('unrelated')
        self.assertNotEqual(self.cli().returncode, 0)
        self.assertNotEqual(self.cli('--force', '--max-n', '64').returncode, 0)
        p = self.cli('--force', '--routines', 'rgetrf,rpotrf')
        self.assertEqual(p.returncode, 130, p.stderr)
        self.assertNotIn('Traceback', p.stderr)
        self.assertIn('export MPLAPACK_DD_RGETRF_CUDA_MIN=1024', p.stdout)
        self.assertEqual(self.path.read_text(), 'unrelated')
        self.cli('--force').check_returncode()
        self.assertIn('=1024', self.path.read_text())

    def test_busy(self):
        smi = self.bin/'nvidia-smi'
        smi.write_text('''#!/bin/sh
case "$4" in
  --query-compute-apps=pid) if [ -f runs ]; then echo 123; fi ;;
  *) echo 0 ;;
esac
''')
        smi.chmod(0o700)
        p = self.cli(MODE='busy')
        p.check_returncode()
        self.assertEqual((self.root/'runs').read_text(), 'run\n')
        self.assertIn('retrying', p.stderr)
        self.assertNotIn('pre/post verified', p.stderr)
        self.assertNotIn('export MPLAPACK_', self.path.read_text())


def smoke(directory):
    if os.getenv('CUDA_VISIBLE_DEVICES') in ('', '-1'):
        sys.exit(77)
    with tempfile.TemporaryDirectory() as tmp:
        profile = Path(tmp)/'profile.sh'
        proc = subprocess.run([sys.executable, str(script), '--worker-dir', directory, '--types', 'dd',
                               '--allow-cpu-load', '--quick', '--max-n', '128',  # dispatch, not timing
                               '--routines', 'rgetrf,rpotrf', '--output', str(profile)],
                              stderr=subprocess.PIPE, text=True)
        print(proc.stderr)
        if 'no single usable CUDA device' in proc.stderr:
            sys.exit(77)
        proc.check_returncode()
        for name in ['RGETRF', 'RPOTRF']:
            if name+' n=128 GPU pre/post verified' not in proc.stderr or 'worker failed' in proc.stderr:
                sys.exit('missing verified pair: '+name)
            # Without an export the deliberately higher common gate must hold.
            env = dict(os.environ, OMP_NUM_THREADS='1', OMP_DYNAMIC='FALSE',
                       MPLAPACK_DD_CUDA_NGPUS='1', MPLAPACK_DD_CUDA_VERBOSE='1',
                       CALIB_VERBOSE_KEY='MPLAPACK_DD_CUDA_VERBOSE', MPLAPACK_DD_LAPACK_CUDA_MIN='129',
                       CUDA_VISIBLE_DEVICES=os.getenv('CUDA_VISIBLE_DEVICES', '0').split(',')[0])
            key = 'MPLAPACK_DD_'+name+'_CUDA_MIN'
            env.pop(key, None)
            forced = Path(tmp)/'forced.sh'
            for value in [None, '128', 'never']:
                expected = 'export '+key+'=' in profile.read_text()
                if value:
                    forced.write_text(f'export {key}={value}\n')
                    expected = value == '128'
                    env['MPLAPACK_DD_LAPACK_CUDA_MIN'] = '0' if not expected else '129'
                call = subprocess.run(['sh', '-ec', '. "$1"; exec "$2" "$3" 128 0 0', 'sh',
                                       str(forced if value else profile), str(Path(directory).resolve()/'calibrate_dd'), name],
                                      env=env, check=True, text=True, stderr=subprocess.PIPE)
                if (name+' MPLAPACK_DD CUDA ' in call.stderr.upper()) != expected:
                    sys.exit('unexpected dispatch after sourcing: '+call.stderr)


if __name__ == '__main__':
    if sys.argv[1:2] == ['--gpu']:
        smoke(sys.argv[2])
    else:
        with patch.dict(os.environ, {'CUDA_VISIBLE_DEVICES': '0'}):
            unittest.main()
