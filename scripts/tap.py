"""Tiny Gaia TAP helper: run ADQL async, save to parquet."""
import sys, time, io, requests, pandas as pd
from astropy.table import Table
TAP = "https://gea.esac.esa.int/tap-server/tap"
def run(adql, out=None, poll=5, timeout=3600):
    r = requests.post(f"{TAP}/async", data={"REQUEST":"doQuery","LANG":"ADQL","FORMAT":"votable","QUERY":adql,"PHASE":"RUN"}, allow_redirects=False, timeout=120)
    job = r.headers.get("Location") or r.url
    t0=time.time()
    while True:
        ph = requests.get(f"{job}/phase", timeout=60).text.strip()
        if ph in ("COMPLETED","ERROR","ABORTED"): break
        if time.time()-t0>timeout: raise TimeoutError(job)
        time.sleep(poll)
    if ph!="COMPLETED":
        print(requests.get(f"{job}/error", timeout=60).text[:3000]); raise RuntimeError(ph)
    res = requests.get(f"{job}/results/result", timeout=600)
    df = Table.read(io.BytesIO(res.content), format="votable").to_pandas()
    if out: df.to_parquet(out)
    print(f"{len(df)} rows in {time.time()-t0:.0f}s"); return df
if __name__=="__main__":
    df=run(open(sys.argv[1]).read(), sys.argv[2] if len(sys.argv)>2 else None); print(df.head(20).to_string())
