import base64, hashlib, json, pathlib, zlib

def save_seed(m, b, digest, payload):
    raw = zlib.decompress(base64.b64decode(payload))
    assert hashlib.sha256(raw).hexdigest() == digest
    data = json.loads(raw)
    assert data['m'] == m
    w = min(i+j+k+(c & -c).bit_length()-1 for i,j,k,c in data['psi'] if c)
    assert w >= m+2-b
    pathlib.Path(f'one_tail_weighted_{m}_{b}.json').write_bytes(raw)
