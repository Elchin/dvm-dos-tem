import numpy as np, sys
T="/home/ejafarov/tem-dev/hg_t2/dataN2/an67b_series.npz"; Z=np.load(T)
arm=sys.argv[1]; a=int(sys.argv[2]); b=int(sys.argv[3]); st=int(sys.argv[4]) if len(sys.argv)>4 else 1
g=lambda k: Z[f"{arm}_{k}"]
print("yr   GPP  NPP  LAI  VEGC AVLN  NET  NIMM RHSOM SHLWC  DEEPC  MINEC | upDec upSed upGra upFor upSph")
for y in range(a,b,st):
    u=g("UP")[y]
    print(f"{y:4d} {g('GPP')[y]:5.0f} {g('NPP')[y]:5.0f} {g('LAI')[y]:5.2f} {g('VEGC')[y]:5.0f} {g('AVLN')[y]:5.2f} {g('NETNMIN')[y]:5.3f} {g('NIMMOB')[y]:5.3f} {g('RHSOM')[y]:5.0f} {g('SHLWC')[y]:6.0f} {g('DEEPC')[y]:6.0f} {g('MINEC')[y]:7.0f} | {u[0]:.3f} {u[1]:.3f} {u[2]:.3f} {u[3]:.3f} {u[6]:.3f}")
