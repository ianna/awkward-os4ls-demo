"""Download the public Squidpy IMC file and verify its published SHA-256."""
from urllib.request import urlopen
import hashlib
from real_data import DATA_PATH, SHA256

URL = 'https://exampledata.scverse.org/squidpy/imc.h5ad'
if __name__ == '__main__':
    DATA_PATH.parent.mkdir(exist_ok=True)
    if DATA_PATH.exists():
        content = DATA_PATH.read_bytes()
    else:
        with urlopen(URL, timeout=120) as response:
            content = response.read()
    if hashlib.sha256(content).hexdigest() != SHA256:
        raise ValueError('Checksum mismatch; file not saved')
    if not DATA_PATH.exists():
        DATA_PATH.write_bytes(content)
    print(f'Verified: {DATA_PATH} ({len(content):,} bytes)')
