"""Solve the problems written by validate_solvers.R with CVXPY and compare
objective values with the R solvers. A relative gap below 1e-4 is a pass.
Usage: python3 validate_solvers_cvxpy.py ../outputs/solver_validation
"""
import sys
import numpy as np
import pandas as pd
import cvxpy as cp

d = sys.argv[1]
X = pd.read_csv(f"{d}/X.csv").values
y = pd.read_csv(f"{d}/y.csv")["y"].values
w = pd.read_csv(f"{d}/w.csv")["w"].values
n, p = X.shape
D1 = np.diff(np.eye(p), 1, axis=0)
D2 = np.diff(np.eye(p), 2, axis=0)
res = pd.read_csv(f"{d}/r_objectives.csv")
out = []
for _, r in res.iterrows():
    b = cp.Variable(p)
    loss = cp.sum_squares(y - X @ b) / (2 * n)
    if r.problem == "EEN-D2":
        obj = loss + r.l1 * cp.sum(cp.multiply(w, cp.abs(b))) + \
            r.l2 / 2 * cp.sum_squares(D2 @ b)
    elif r.problem == "Fused LASSO":
        obj = loss + r.l2 * cp.norm1(D1 @ b)
    elif r.problem == "Trend Filtering":
        obj = loss + r.l2 * cp.norm1(D2 @ b)
    else:
        obj = loss + r.l1 * cp.norm1(b) + r.l2 * cp.norm1(D1 @ b)
    pr = cp.Problem(cp.Minimize(obj))
    pr.solve(solver=cp.CLARABEL, tol_gap_abs=1e-12, tol_gap_rel=1e-12,
             tol_feas=1e-12, max_iter=500)
    rel = (r.obj_R - pr.value) / abs(pr.value)
    out.append(dict(problem=r.problem, l1=r.l1, l2=r.l2, obj_R=r.obj_R,
                    obj_cvxpy=pr.value, rel_gap=rel, R_kkt_or_admm_converged=r.kkt_converged,
                    pass_=bool(rel < 1e-4)))
out = pd.DataFrame(out)
out.to_csv(f"{d}/solver_validation.csv", index=False)
print(out.to_string())
