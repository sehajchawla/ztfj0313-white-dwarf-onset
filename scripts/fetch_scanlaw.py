"""Download the Gaia DR4 commanded scan law (bulk parquet, Auxiliary/CommandedScanLaw) and keep only the columns
needed to get per-transit scan angles: bjd_fov{1,2}, ra/dec/scan_angle_fov{1,2}. Writes data/scanlaw/<rev>.parquet."""
import os, re, requests, fsspec, pyarrow.parquet as pq
B = 'https://gaia-dr4.eu-1.cdn77-storage.com'
P = 'Gaia/gdr4/Auxiliary/CommandedScanLaw/data/'
keys = re.findall(r'<Key>([^<]*\.parquet)</Key>', requests.get(f'{B}/?prefix={P}', timeout=60).text)
cols = [f'{c}_fov{i}' for i in (1, 2) for c in ('bjd', 'ra', 'dec', 'scan_angle')]
for k in keys:
    out = 'data/scanlaw/' + k.split('/')[-1]
    if os.path.exists(out): continue
    with fsspec.open(f'{B}/{k}', client_kwargs={'trust_env': True}, block_size=2**24).open() as f:
        t = pq.read_table(f, columns=cols)
    pq.write_table(t, out + '.tmp', compression='zstd'); os.rename(out + '.tmp', out)
    print(out, t.num_rows, flush=True)
