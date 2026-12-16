#!/usr/bin/env python3
"""Integration check against the real Windows engine and local reader.
Run from the repository root. New test directory; no existing data changed.
"""
from pathlib import Path
import argparse
import csv
import json
import math
import struct
import subprocess
import tempfile

root = Path.cwd()
bin_dir = root / 'build'
parser = argparse.ArgumentParser(description=__doc__)
parser.add_argument('--package', type=Path, help='Test the portable package instead of build/')
args = parser.parse_args()
if args.package:
    runtime = args.package.resolve()
    helper = runtime / 'SpinSpecIsotopeMix.exe'
    engine = runtime / 'spinspec.exe'
    reader = runtime / 'ssp_read_window.exe'
else:
    helper = bin_dir / 'desktop-gui' / 'SpinSpecIsotopeMix.exe'
    engine = bin_dir / 'spinspec.exe'
    reader = bin_dir / 'ssp_read_window.exe'
bin_dir.mkdir(parents=True, exist_ok=True)
for exe in (helper, engine, reader):
    if not exe.is_file():
        raise SystemExit(f'Missing executable: {exe}')

job = Path(tempfile.mkdtemp(prefix='isotope-mix-test-', dir=bin_dir))
p = 0.0107
r = 10.708 / 42.57747892
model = '''# Proton-carbon test
42.57747892 10.708
0 0
0.5
0 1 140

Graph 0 1
0 0
0.5 0
'''
(job / 'model.set').write_text(model, encoding='ascii')
subprocess.run([str(helper), 'calculate', str(engine)], cwd=job, check=True)
metadata = json.loads((job / 'isotope-mixture.json').read_text())
assert metadata['site'] == 1
assert metadata['probability_present'] == p
assert metadata['nspins_present'] == 2 and metadata['nspins_absent'] == 1

def sum_ssp(path, expected_n):
    with path.open('rb') as f:
        h = f.read(64)
        magic, version, header_size, n, reserved, levels, pairs, *_ = struct.unpack('<8sIIIIQQddd', h)
        assert (magic, version, header_size, n, reserved) == (b'SSSPBIN\0',1,64,expected_n,0)
        assert len(f.read(16*levels)) == 16*levels
        values = []
        for _ in range(pairs):
            a,b,s = struct.unpack('<IId', f.read(16))
            assert a != b, 'Expected no DC at this field'
            values.append(s)
        assert not f.read(1)
        return math.fsum(values)

s_plus = sum_ssp(job/'spectrum.ssp', 2)
s_minus = sum_ssp(job/'absent.ssp', 1)
assert math.isclose(s_plus, 0.5*(1+r*r), rel_tol=1e-10)
assert math.isclose(s_minus, 0.25, rel_tol=1e-10)
assert math.isclose(p*s_plus+2*(1-p)*s_minus,
                    0.5*(1+p*r*r), rel_tol=1e-10)

center = 0.5*1000*42.57747892
subprocess.run([str(helper), 'window', str(reader), str(job),
                str(center-100), str(center+100), '0.01', '0.5', 'spectrum.csv'],
               cwd=job, check=True)

def read(path):
    with path.open(newline='') as f:
        rows = csv.DictReader(f)
        assert rows.fieldnames == ['frequency_hz', 'intensity']
        return [(float(row['frequency_hz']),float(row['intensity'])) for row in rows]

a=read(job/'isotope-present.csv')
b=read(job/'isotope-absent.csv')
c=read(job/'spectrum.csv')
assert len(a)==len(b)==len(c) and len(c)>=2
for (x,y),(xb,z),(xc,v) in zip(a,b,c):
    assert x==xb==xc
    assert math.isclose(v,p*y+2*(1-p)*z,rel_tol=1e-12,abs_tol=1e-15)
# At the H reference the 12C component is a singlet. The natural
# spectrum's main peak must agree with its predicted height on the
# existing full-dimension display scale. Satellites are checked against
# the enriched component rather than assumed to be in the exact weak-
# coupling limit.
height=lambda rows: max(y for _,y in rows)*math.pi*0.5/2
assert math.isclose(height(b), 0.25, rel_tol=0.002)
assert math.isclose(height(c), 0.5*(1-p), rel_tol=0.002)
print('MIXTURE TEST PASSED')
print('Total raw mixture strength:',p*s_plus+2*(1-p)*s_minus)
print('Main H peak (constant-height display):',height(c))
print('Results:',job)
