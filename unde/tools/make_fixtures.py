"""
Generate reference fixtures from the original ESAT code (Python + compiled Rust module)
for the equivalence tests of the unde R package.

Usage (from a venv with ESAT installed and the ESAT repo on PYTHONPATH):
    PYTHONPATH=/path/to/esat python tools/make_fixtures.py <esat_data_dir> <out_dir>
"""
import sys
import os
import json
import numpy as np
from collections import deque

from esat.data.datahandler import DataHandler
from esat.model.sa import SA
from esat.model.ls_nmf import LSNMF
from esat.model.ws_nmf import WSNMF
from esat.metrics import q_loss, qr_loss, q_factor
import esat_rust

data_dir, out_dir = sys.argv[1], sys.argv[2]
os.makedirs(out_dir, exist_ok=True)


def save(name, arr):
    np.savetxt(os.path.join(out_dir, name), np.asarray(arr, dtype=np.float64), delimiter=",", fmt="%.17g")


# ---------------------------------------------------------------- data handling
dh = DataHandler(
    input_path=os.path.join(data_dir, "Dataset-Baltimore_con.txt"),
    uncertainty_path=os.path.join(data_dir, "Dataset-Baltimore_unc.txt"),
    index_col="Date",
)
dh.metrics.to_csv(os.path.join(out_dir, "baltimore_metrics.csv"))
# categories used by the ESAT example notebook-style workflow
dh.set_category("Sodium Ion", "weak")
dh.set_category("Selenium", "bad")
V32, U32 = dh.get_data()
save("baltimore_V.csv", V32)
save("baltimore_U.csv", U32)
with open(os.path.join(out_dir, "baltimore_features.json"), "w") as f:
    json.dump(dh.features, f)

V = V32.astype(np.float64)
U = U32.astype(np.float64)
U[U < 1e-12] = 1e-12
We = 1.0 / U ** 2

# ---------------------------------------------------------------- initial matrices
K = 6
sa = SA(V=V32, U=U32, factors=K, method="ls-nmf", seed=42)
sa.initialize()
W0 = sa.W.astype(np.float64)
H0 = sa.H.astype(np.float64)
save("init_W0.csv", W0)
save("init_H0.csv", H0)

# ---------------------------------------------------------------- single update steps (float64)
W1, H1 = LSNMF.update(V=V, We=We, W=W0.copy(), H=H0.copy())
save("ls_step_W.csv", W1)
save("ls_step_H.csv", H1)
W1h, H1h = LSNMF.update(V=V, We=We, W=W0.copy(), H=H0.copy(), hold_h=True)
save("ls_step_holdh_W.csv", W1h)
W2, H2 = WSNMF.update(V=V, We=We, W=W0.copy(), H=H0.copy())
save("ws_step_W.csv", W2)
save("ws_step_H.csv", H2)


# ---------------------------------------------------------------- float64 trajectories with Rust convergence logic
def trajectory(update, max_iter, delta, n):
    W, H = W0.copy(), H0.copy()
    ql, qfull = deque(), []
    converged, ci = False, 0
    for i in range(max_iter):
        W, H = update(V=V, We=We, W=W, H=H)
        q = q_loss(V=V, U=U, W=W, H=H)
        ql.append(q)
        qfull.append(q)
        ci = i
        if len(ql) >= n:
            if ql[0] - ql[-1] < delta:
                converged = True
            ql.popleft()
        if converged:
            break
    return W, H, np.array(qfull), converged, ci


Wt, Ht, qt, conv, ci = trajectory(LSNMF.update, 3000, 0.1, 100)
save("ls_traj_W.csv", Wt)
save("ls_traj_H.csv", Ht)
save("ls_traj_q.csv", qt)
meta = {"ls_traj": {"converged": conv, "converge_i": ci, "max_iter": 3000, "delta": 0.1, "n": 100}}

Wt, Ht, qt, conv, ci = trajectory(WSNMF.update, 150, 0.1, 100)
save("ws_traj_W.csv", Wt)
save("ws_traj_H.csv", Ht)
save("ws_traj_q.csv", qt)
meta["ws_traj"] = {"converged": conv, "converge_i": ci, "max_iter": 150, "delta": 0.1, "n": 100}

# ---------------------------------------------------------------- loss functions
# losses evaluated on the LS-NMF solution (non-negative W, physically meaningful q_factor)
Wt = np.loadtxt(os.path.join(out_dir, "ls_traj_W.csv"), delimiter=",")
Ht = np.loadtxt(os.path.join(out_dir, "ls_traj_H.csv"), delimiter=",")
qt_ref = q_loss(V=V, U=U, W=Wt, H=Ht)
qr_ref, Ur_ref = qr_loss(V=V, U=U, W=Wt, H=Ht, alpha=4.0)
qf_ref = q_factor(V=V, U=U, W=Wt, H=Ht)
save("loss_Ur.csv", Ur_ref)
meta["loss"] = {"q_true": float(qt_ref), "q_robust": float(qr_ref), "q_factor": [float(x) for x in qf_ref]}

# ---------------------------------------------------------------- compiled Rust engine (float32, production path)
for method, fn, iters in (("ls", esat_rust.ls_nmf, 3000), ("ws", esat_rust.ws_nmf, 150)):
    r = fn(V32, U32, (1.0 / U32 ** 2).astype(np.float32), W0.astype(np.float32), H0.astype(np.float32),
           iters, 0.1, 100, 4.0, 1, False, -1, None, False)
    save(f"rust_{method}_W.csv", r["w"])
    save(f"rust_{method}_H.csv", r["h"])
    save(f"rust_{method}_q.csv", r["q_list"])
    meta[f"rust_{method}"] = {"q": float(r["q"]), "converged": bool(r["converged"]),
                              "converge_i": int(r["converge_i"]),
                              "q_true_recomputed": float(q_loss(V=V, U=U, W=r["w"].astype(np.float64),
                                                                H=r["h"].astype(np.float64)))}

with open(os.path.join(out_dir, "meta.json"), "w") as f:
    json.dump(meta, f, indent=2)
print(json.dumps(meta, indent=2))
