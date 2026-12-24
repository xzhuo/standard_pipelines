"""Run inside the legacy SQuIRE environment. Pass only arguments following Count."""
from __future__ import print_function
import hashlib
import os
import shutil
import subprocess
import sys
import tempfile

EXPECTED = '53a7356b8e5065cfcc96b5549b7fc9d76d54fd0a75f155eda19f70895e7fcbb0'


def check(condition, message):
    if not condition:
        raise RuntimeError(message)


def run():
    check(sys.version_info[:2] == (2, 7), 'Use the Python in the activated SQuIRE environment')
    prefix = os.path.realpath(sys.prefix)
    bindir = os.path.join(prefix, 'bin')
    os.environ.pop('PYTHONPATH', None)
    os.environ.pop('PYTHONHOME', None)
    os.environ.update(LC_ALL='C', PYTHONNOUSERSITE='1', PYTHONDONTWRITEBYTECODE='1',
                      OPENBLAS_NUM_THREADS='1', OMP_NUM_THREADS='1')
    os.environ['PATH'] = bindir + os.pathsep + os.environ['PATH']
    import pkg_resources
    for dep in ('SQuIRE==0.9.9.92', 'six', 'pyfaidx', 'urllib3[secure]', 'urllib3-secure-extra==0.1.0'):
        pkg_resources.require(dep)
    from squire import Count
    module = os.path.realpath(Count.__file__)
    if module.endswith(('.pyc', '.pyo')):
        module = module[:-1]
    check(module.startswith(prefix + os.sep), 'Unexpected SQuIRE import path')
    with open(module, 'rb') as f:
        check(hashlib.sha256(f.read()).hexdigest() == EXPECTED, 'Count.py SHA256 mismatch')
    for name, expected in [('squire', '0.9.9.92'), ('samtools', 'samtools 1.1'),
                           ('bedtools', 'bedtools v2.25.0'), ('stringtie', '1.3.3')]:
        cmd = os.path.join(bindir, name)
        v = subprocess.check_output([cmd, '--version'], stderr=subprocess.STDOUT)
        check(expected in [line.strip() for line in v.splitlines()], 'Wrong version: ' + name)
    join = subprocess.check_output(['/bin/sh', '-c', 'command -v join']).strip()
    check(os.path.isabs(join) and os.access(join, os.X_OK), 'Missing GNU join')
    sep = subprocess.check_output(['/bin/sh', '-c', r"printf '%s' $'\t'"])
    old = os.getcwd()
    tmp = tempfile.mkdtemp(prefix='sq_check_')
    try:
        # Only repair the known /bin/sh delimiter issue in subprocesses.
        if sep != '\t':
            check(sep in ('$\\t', '$\t', '\\t'), 'Unexpected shell delimiter')
            os.environ['SQ_REAL_JOIN'] = join
            os.environ['SQ_LITERAL_TAB'] = sep
            shim = os.path.join(tmp, 'join')
            with open(shim, 'w') as f:
                f.write("""#!/bin/sh
if [ "$1" = -j ] && [ "$2" = 12 ] && [ "$3" = -t ] && [ "$4" = "$SQ_LITERAL_TAB" ]; then
    shift 4
    exec "$SQ_REAL_JOIN" -j 12 -t "$(printf '\\t')" "$@"
fi
exec "$SQ_REAL_JOIN" "$@"
""")
            os.chmod(shim, 0o700)
            os.environ['PATH'] = tmp + os.pathsep + os.environ['PATH']
        os.chdir(tmp)
        for mate, start in [(1,101), (2,201)]:
            with open('mate'+str(mate), 'w') as f:
                f.write('1\t%d\t%d\tpairtest\t255\t+\t1|100|400|Alu:Alu:SINE|10|+\tproper\tR%d\tuniq\n' %
                        (start, start+99, mate))
        Count.match_reads('mate1', 'mate2', 0, 'matched', 'left', 'right', False)
        with open('matched') as f:
            lines = f.read().splitlines()
        check(len(lines)==1 and len(lines[0].split('\t'))==20 and
              lines[0].split('\t')[3::10]==['pairtest','pairtest'] and
              not os.path.getsize('left') and not os.path.getsize('right'), 'Pair matching failed')
        print('PASS: tool versions, Count.py, dependencies and synthetic pair matching. join adapter:', sep!='\t',
              file=sys.stderr)
        os.chdir(old)
        if sys.argv[1:] == ['--check']:
            return 0
        check(len(sys.argv)>1 and sys.argv[1]!='Count', 'Pass --check or arguments following Count')
        return subprocess.call([os.path.join(bindir,'squire'), 'Count'] + sys.argv[1:])
    finally:
        os.chdir(old)
        shutil.rmtree(tmp)


if __name__ == '__main__':
    sys.exit(run())
