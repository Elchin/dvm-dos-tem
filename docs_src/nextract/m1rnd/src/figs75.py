# fig142 (M1RND) and fig143 (moss targets). Reads m75_pull.txt (accumulator text + json).
import re, json, numpy as np, matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
T=open('/workspace/hg/nloss/m75_pull.txt').read()
Y=[l.split() for l in T.splitlines() if l.startswith('ROUNDDIAG Y ')]
yr=np.array([int(l[2]) for l in Y]); v=np.array([[float(x) for x in l[3:9]] for l in Y])
cum=v[:,0]+v[:,3]+v[:,1]+v[:,4]
J=json.loads(T[T.index('\n{')+1:])
obs=J['observed']['resid']; mse=J['minus_sum_err']
fig,ax=plt.subplots(1,2,figsize=(12,4.4))
a=ax[0]
a.plot(yr,cum,'k-',lw=1.5,label='cumulative sum(err) (START+END, ORGN+AVLN)')
a.plot(yr,v[:,3],'C3-',lw=1,label='END ORGN only')
a.plot(yr,v[:,0],'C0-',lw=1,label='START ORGN only')
a.axhline(-obs,color='C2',ls='--',label='-(observed residual) = %.3e'%(-obs))
a.axhline(0,color='gray',lw=.5)
a.set_xlabel('eq year'); a.set_ylabel('g N m-2'); a.set_title('M1RND: INITM eq 1000 yr, rounding accumulator')
a.legend(fontsize=7,loc='lower left')
b=ax[1]
names=['observed residual\n(store change - flux)','-sum(err)\n(accumulator)','END ORGN','START ORGN','AVLN\n(START+END)']
vals=[obs,mse,-J['accumulator']['end_orgn']['sum'] if isinstance(J['accumulator']['end_orgn'],dict) else 0,0,0]
acc=J['accumulator']
def s(k): 
    x=acc[k]; return x['sum'] if isinstance(x,dict) else x
vals=[obs,mse,-s('end_orgn'),-s('start_orgn'),-(s('end_avln')+s('start_avln'))]
b.bar(range(5),vals,color=['C2','k','C3','C0','C1'])
for i,x in enumerate(vals): b.text(i,x,'%.2e'%x,ha='center',va='bottom' if x>=0 else 'top',fontsize=8)
b.set_xticks(range(5)); b.set_xticklabels(names,fontsize=7); b.axhline(0,color='gray',lw=.5)
b.set_ylabel('g N m-2 over 1000 yr (sign: as -sum(err))')
b.set_title('explained %.2f %%, leftover %.1e g'%(100*J['explained_fraction'],J['difference']))
plt.tight_layout(); plt.savefig('figs/hg_t2_fig142_m1rnd_rounding.png',dpi=130); plt.close()

# fig143: moss targets in gC m-2 (0.45 gC/g DM) and implied cm at 112.5 gC/cm
cf=0.45
rows=[ # label, lo, hi (g DM m-2), group
 ('Wet sedge Toolik Inlet 1994 ctl\n(Shaver 1998; snippet)',12.09-6.20,12.09+6.20,'ws'),
 ('Wet sedge Toolik Outlet 1994 ctl\n(Shaver 1998; snippet)',0,0,'ws'),
 ('Wet sedge Sag River 1994 ctl\n(Shaver 1998; snippet)',140.17-64.95,140.17+64.95,'ws'),
 ('MAT Ivotuk 6 dates (Riedel 2005)',111.2,229.1,'mat'),
 ('MNT Toolik (Riedel 2005)',115,115,'mnt'),
 ('MNT Ivotuk (Riedel 2005)',465,465,'mnt'),
 ('MAT Toolik 30% of 444-789 (Riedel 2005)',0.30*444,0.30*789,'mat'),
 ('MAT Bret-Harte 2004 638 (UNVERIFIED)',638-56.1,638+56.1,'un'),
]
col={'ws':'C0','mat':'C1','mnt':'C2','un':'0.6'}
fig,ax=plt.subplots(1,2,figsize=(13,5))
a=ax[0]
for i,(n,lo,hi,g) in enumerate(rows):
    m=(lo+hi)/2*cf; a.barh(i,(hi-lo)*cf if hi>lo else 0.6,left=lo*cf if hi>lo else m-0.3,color=col[g],alpha=.85)
a.axvspan(17.0,21.0,color='k',alpha=.25,label='model moss PFT C, CMT06 eq end (17-21 gC m-2)')
a.set_yticks(range(len(rows))); a.set_yticklabels([r[0] for r in rows],fontsize=7); a.invert_yaxis()
a.set_xlabel('live moss C, gC m-2 (g DM x 0.45)'); a.set_title('live green moss biomass harvests (open sources)'); a.legend(fontsize=7,loc='lower right')
b=ax[1]
dens=[(14,'feather live 14 kg/m3\n(Wilmore 2001)'),(18,'Sphagnum 18\n(McCarter&Price 2014)'),(25,'model default 25'),(30,'Sphagnum 30')]
for th,c in ((2.0,'C0'),(2.5,'C1')):
    ys=[th*d*0.45*10 for d,_ in dens]  # gC m-2 = cm*10^-2 m * d kg/m3 *1000 g * .45 -> th*d*4.5
    b.plot(range(4),ys,'o-',color=c,label='%.1f cm live moss (Imnavait %s)'%(th,'WET U11B' if th==2.0 else 'MAT U11C'))
b.axhspan(17,21,color='k',alpha=.25,label='model 17-21 gC m-2')
b.set_xticks(range(4)); b.set_xticklabels([d[1] for d in dens],fontsize=7)
b.set_ylabel('moss C implied by thickness, gC m-2'); b.set_title('thickness -> C needed at literature bulk densities (mode 2, cfrac 0.45)'); b.legend(fontsize=7)
plt.tight_layout(); plt.savefig('figs/hg_t2_fig143_moss_targets.png',dpi=130); plt.close()
print(cum[-1],obs,mse,vals)
