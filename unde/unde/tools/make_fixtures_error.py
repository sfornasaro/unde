"""
Reference fixtures for the error-estimation part of unde (BS, DISP), from the original
ESAT code. Run after make_fixtures.py (uses its V, U, W0, H0).

    PYTHONPATH=/path/to/esat python tools/make_fixtures_error.py <fixture_dir>
"""
import sys
import os
import json
import numpy as np

from esat.model.sa import SA
from esat.error.bootstrap import Bootstrap
from esat.error.displacement import Displacement
from esat.metrics import q_loss
from recombinator.optimal_block_length import optimal_block_length

fx = sys.argv[1]
rd = lambda f: np.loadtxt(os.path.join(fx, f), delimiter=",")
save = lambda f, a: np.savetxt(os.path.join(fx, f), np.asarray(a, dtype=np.float64), delimiter=",", fmt="%.17g")
V, U = np.asfortranarray(rd("baltimore_V.csv")), np.asfortranarray(rd("baltimore_U.csv"))
# NOTE: ESAT's Rust engine needs column-major (Fortran-ordered) V and U, see README
W0, H0 = rd("init_W0.csv"), rd("init_H0.csv")
labels = [f"F{i}" for i in range(V.shape[1])]
meta = {}

# ------------------------------------------------ optimal block length (recombinator)
obl = optimal_block_length(V)
save("obl_b_star.csv", np.array([[o.b_star_sb, o.b_star_cb] for o in obl]))
meta["obl_esat"] = int(np.floor(np.mean([o.b_star_cb for o in obl])))

# ------------------------------------------------ base model (short run, float64 attributes)
sa = SA(V=np.asfortranarray(V.astype(np.float32)), U=np.asfortranarray(U.astype(np.float32)), factors=6, method="ls-nmf", seed=42)
sa.initialize(H=H0.astype(np.float32), W=W0.astype(np.float32))
sa.train(max_iter=300, converge_delta=0.1, converge_n=100)
sa.V, sa.U = V, U
sa.W, sa.H = sa.W.astype(np.float64), sa.H.astype(np.float64)
sa.Qtrue = q_loss(V=V, U=U, W=sa.W, H=sa.H)
save("err_base_W.csv", sa.W)
save("err_base_H.csv", sa.H)
meta["err_base_Qtrue"] = float(sa.Qtrue)
meta["err_base_Qrobust"] = float(sa.Qrobust)

# ------------------------------------------------ Bootstrap (sequential), compile results
bs = Bootstrap(sa=sa, feature_labels=labels, bootstrap_n=4, block_size=40, threshold=0.6,
               parallel=False, seed=7)
bs.base_Q = sa.Qrobust
bs.run()
runs = []
for key in sorted(bs.bs_results):
    r = bs.bs_results[key]
    m = r["model"]
    save(f"bs_run{key}_W.csv", m.W)
    save(f"bs_run{key}_H.csv", m.H)      # already rounded/zeroed in place by ESAT's statistics
    runs.append({"key": key, "Qrobust": float(m.Qrobust), "index": [int(i) for i in r["index"]],
                 "mapping": [{"match": int(v["match"]), "r2": float(v["r2"]), "mapped": bool(v["mapped"])}
                             for _, v in sorted(r["mapping"].items())]})
meta["bs_runs"] = runs
meta["bs_mapping_table"] = bs.mapping_df.iloc[:, 1:].values.tolist()
q = bs.q_results["Q(robust)"]
meta["bs_q"] = [float(q.min()), float(q.quantile(0.25)), float(q.median()), float(q.quantile(0.75)), float(q.max())]
# factor statistics as in Bootstrap.show_factor_results (without plotting)
import pandas as pd
stats = {}
for f in range(6):
    fdf = pd.DataFrame(bs.factor_tables[f], columns=labels)
    fdf[fdf < 1e-5] = 0.0
    base = bs.base_H[f].copy()
    base[base < 1e-5] = 0.0
    q1, q3 = fdf.quantile(0.25), fdf.quantile(0.75)
    stats[f] = {"mean": fdf.mean().tolist(), "sd": fdf.std().tolist(),
                "p05": fdf.quantile(0.05).tolist(), "p25": q1.tolist(), "median": fdf.median().tolist(),
                "p75": q3.tolist(), "p95": fdf.quantile(0.95).tolist(),
                "within": pd.Series(base, index=labels).between(q1, q3).tolist()}
meta["bs_stats"] = stats

# ------------------------------------------------ Displacement, sequential, 2 features
disp = Displacement(sa=sa, feature_labels=labels, features=[0, 20], parallel=False)
disp.run()
rows = []
for direction, res in (("up", disp.increase_results), ("down", disp.decrease_results)):
    for fk, fv in res.items():
        for feat_k, feat_v in fv.items():
            for dq, r in feat_v.items():
                rows.append({"direction": direction, "factor": int(fk.split("-")[1]),
                             "species": int(feat_k.split("-")[1]) + 1, "dQmax": float(dq),
                             "dQ": float(r["dQ"]), "value": float(r["value"]),
                             "percent": float(r["percent"]), "conc": float(r["conc"]),
                             "steps": int(r["search steps"])})
meta["disp_rows"] = rows

with open(os.path.join(fx, "meta_error.json"), "w") as f:
    json.dump(meta, f)
print("done", meta["obl_esat"], len(rows))
