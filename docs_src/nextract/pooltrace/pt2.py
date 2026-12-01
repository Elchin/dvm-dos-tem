import json, sys
exec(open("src/pooltrace/pt1.py").read().split("np.set_printoptions")[0])
np.set_printoptions(linewidth=220,precision=4,suppress=True)
R={}
def poolidx(nl): return {13:8,14:9,15:10}.get(int(nl),None)   # first 0.2 m mineral layer below ~0.7 m: idx 9 (14 layers, humic unsplit) / 10 (15 layers)
for s,lab in (("INITA_P1","A"),("GRID_B6","B6"),("RBLD_F1","F1"),("INIT_P1","P1")):
    A,NM,O,C=arm(s); nl=(O>0.01).sum(1); ch=[(int(y),int(nl[y-1]),int(nl[y])) for y in np.flatnonzero(np.diff(nl)!=0)+1]
    pi=np.array([poolidx(n) if poolidx(n) is not None else 10 for n in nl]); pa=np.array([A[y,pi[y]] for y in range(len(nl))]); pn=np.array([NM[y,pi[y]] for y in range(len(nl))]); po=np.array([O[y,pi[y]] for y in range(len(nl))])
    top=np.where(nl>=15,8,7); un=np.array([np.nansum(A[y,top[y]+1:nl[y]]) for y in range(len(nl))])
    R[lab]=dict(nl_changes=ch, pool_avln={int(y):float(pa[y]) for y in (0,10,20,30,50,100,150,200,234,250,300,400,500,600,700,800,900,999)}, unrooted_total={int(y):float(un[y]) for y in (0,10,20,50,100,200,234,300,500,700,999)}, pool_share_y999=float(pa[999]/un[999]) if un[999]>0 else None, pool_netnmin_sum=float(np.nansum(pn)))
    # closure windows: stable nl, same idx: dAVLN vs sum(netnmin), dORGN
    wins=[]; seg=[0]+[c[0] for c in ch]+[len(nl)]
    for a,b in zip(seg[:-1],seg[1:]):
        if b-a<20: continue
        i=pi[a+1]; a0=a+1; dA=A[b-1,i]-A[a0,i]; sN=np.nansum(NM[a0+1:b,i]); dO=O[b-1,i]-O[a0,i]; wins.append(dict(y0=a0,y1=b-1,nl=int(nl[a0]),idx=int(i),dAVLN=float(dA),sum_netnmin=float(sN),dORGN=float(dO),resid=float(dA-sN)))
    R[lab]["closure_windows"]=wins
    print("==",lab,"nl changes",ch); print(" pool-layer AVLN",{k:round(v,3) for k,v in R[lab]["pool_avln"].items()}); print(" unrooted total",{k:round(v,3) for k,v in R[lab]["unrooted_total"].items()})
    for w in wins: print("  window",w)
json.dump(R,open("dataN2/pooltrace_pt2.json","w"),indent=1)
