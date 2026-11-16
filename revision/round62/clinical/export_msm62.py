"""Export only data frames from the pinned public CRAN msm 1.8.2 data object.

The local pure-Python reader wheels were inspected before use. They are loaded
only for this process; no environment-wide installation is performed.
"""
from pathlib import Path
import hashlib
import sys

ROOT = Path(__file__).resolve().parent
for wheel in sorted((ROOT / 'vendor').glob('*.whl')):
    sys.path.insert(0, str(wheel))
import rdata

source = ROOT / 'data/msmdata_1.8.2.rda'
b = source.read_bytes()
assert hashlib.sha256(b).hexdigest() == 'ab0f594bd8f9c12482ed9a45e4dda9440a63474e738e7abaae224eba4a3eb21c'
assert hashlib.sha1(b'blob ' + str(len(b)).encode() + b'\0' + b).hexdigest() == '9693c619b5381077b028325dd76c6a3c08635e70'
objects = rdata.read_rda(source)
for name, shape in [('cav', (2846, 10)), ('psor', (806, 5))]:
    frame = objects[name]
    assert frame.shape == shape
    frame.to_csv(ROOT / f'data/{name}_msm_1.8.2.csv', index=False)
    print(name, frame.shape)
