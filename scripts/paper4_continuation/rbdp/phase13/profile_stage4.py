"""Profile one Stage 4 task variant by variant (timings to stdout)."""
import os
for _v in ("OMP_NUM_THREADS", "OPENBLAS_NUM_THREADS", "MKL_NUM_THREADS", "VECLIB_MAXIMUM_THREADS"):
    os.environ[_v] = "1"
import json, resource, sys, time
from pathlib import Path
sys.path.insert(0, str(Path(__file__).resolve().parent))
import stage4 as S
T, B, alpha = int(sys.argv[1]), int(sys.argv[2]), float(sys.argv[3])
ids = {json.loads(l)["id"] for l in open(S.p8.REPLAY)}
recs = sorted([r for r in S.p11.census_ok() if r["id"] in ids], key=lambda r: len(S.windows(r["id"], T)) or 10**9)
rec = recs[0]
print("dataset", rec["id"], "windows", len(S.windows(rec["id"], T)), flush=True)
t0 = time.time(); st = S.Setup4(rec["solver_params"], T, B, alpha); print("RB-DP sparse solve %.1fs" % (time.time() - t0), flush=True)
t0 = time.time()
for nm, vrec, pol, a in S.R.variants_iter(st.ch, st.post, alpha):
    print("%-18s %7.1fs  cost %.4f risk/a %.3f  rss %.0f MB" % (nm, vrec["secs"], vrec["cost"], vrec["risk_causal"] / alpha,
          resource.getrusage(resource.RUSAGE_SELF).ru_maxrss / 2**20), flush=True)
print("total comparators %.0fs" % (time.time() - t0), flush=True)
