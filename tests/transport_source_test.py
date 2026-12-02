"""Development-source integrity checks; application runtime never needs Git or Python."""
import hashlib
import io
import pathlib
import subprocess
import sys
import tarfile
import tempfile

root = pathlib.Path(__file__).resolve().parents[1]
relative = 'data/transport-trans.inp'
expected = '379c514a7f7638371d8d9254a1d653cd078084a9371061aa0b45c5a5c3334d41'

def run(*args):
    return subprocess.check_output(args, cwd=root)

def check(data, label):
    actual = hashlib.sha256(data).hexdigest()
    if actual != expected:
        raise AssertionError(f'{label}: {actual} != {expected}')

check((root / relative).read_bytes(), 'working tree')
assert run('git', 'check-attr', 'text', '--', relative).decode().strip().endswith(': unset')
check(run('git', 'show', 'HEAD:' + relative), 'Git blob')
archive = run('git', 'archive', 'HEAD', relative)
with tarfile.open(fileobj=io.BytesIO(archive)) as tar:
    check(tar.extractfile(relative).read(), 'Git archive')
with tempfile.TemporaryDirectory() as temp:
    target = pathlib.Path(temp)
    subprocess.check_call(['git', 'checkout-index', '--prefix', str(target) + '/', '--', relative], cwd=root)
    check((target / relative).read_bytes(), 'checkout-index')
    subprocess.check_call([sys.executable, str(root / 'data/transport-extract.py'), '--output-root', temp], cwd=root)
    for path in ('data/transport-subset.inp', 'src/transport_data.inc'):
        assert (root / path).read_bytes() == (target / path).read_bytes(), path
    damaged = target / 'damaged.inp'
    damaged.write_bytes((root / relative).read_bytes() + b'!')
    result = subprocess.run([sys.executable, str(root / 'data/transport-extract.py'), '--source', str(damaged), '--output-root', temp], cwd=root, capture_output=True)
    assert result.returncode != 0 and b'wrong upstream SHA-256' in result.stderr
print('transport source bytes, Git preservation and offline extraction: PASS')
