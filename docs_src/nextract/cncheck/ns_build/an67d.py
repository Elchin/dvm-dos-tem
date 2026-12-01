import json, os, numpy as np
T = os.path.expanduser("~/tem-dev/hg_t2/"); Z = json.load(open(T + "dataN2/an67c.json"))
for arm in ["B5","B6","B7","B8"]:
    z = Z[arm]; nl = np.array(z["nl"]); D = np.array(z["DEEPC"]); S = np.array(z["SHLWC"])
    ev = z["events"]; print(f"== {arm}: n events {len(ev)}; last events {ev[-6:]}; final nl {nl[-1]}; nl=15 years after y100: {int((nl[100:]==15).sum())}/{900}")
    for y in [e for e in ev if e > 100][:12] + [999]:
        print(f"   y{y:4d} nl {nl[y-1] if y>0 else '-'}->{nl[y]}  DEEPC {D[y-1]:7.1f}->{D[y]:7.1f}  SHLWC {S[y-1]:7.1f}->{S[y]:7.1f}  ratio D/S {D[y]/S[y]:.4f}")
# discriminant: nl==15 vs 14 for y>100 all arms
X = []; Y = []
for arm in ["B5","B6","B7","B8"]:
    z = Z[arm]; nl = np.array(z["nl"]); D = np.array(z["DEEPC"]); S = np.array(z["SHLWC"])
    for y in range(100, 1000): X.append([D[y], S[y], 1.0]); Y.append(1 if nl[y] == 15 else 0)
X = np.array(X); Y = np.array(Y); print("n", len(Y), "frac 15:", Y.mean())
# D/S as a single feature: report the range for each class
r = X[:, 0] / X[:, 1]
print("D/S ratio class14: min %.4f med %.4f max %.4f | class15: min %.4f med %.4f max %.4f" % (r[Y==0].min(), np.median(r[Y==0]), r[Y==0].max(), r[Y==1].min(), np.median(r[Y==1]), r[Y==1].max()))
# best single threshold on D/S
best = max(((np.mean((r > t) == (Y == 1)), t) for t in np.linspace(r.min(), r.max(), 2000))); print("best D/S threshold accuracy %.4f at %.5f" % best)
# per arm best threshold
for arm in ["B5","B6","B7","B8"]:
    z = Z[arm]; nl = np.array(z["nl"]); D = np.array(z["DEEPC"]); S = np.array(z["SHLWC"]); rr = (D/S)[100:]; yy = (nl[100:] == 15)
    b = max(((np.mean((rr > t) == yy), t) for t in np.linspace(rr.min(), rr.max(), 2000))); print(arm, "acc %.4f thr %.5f" % b)
