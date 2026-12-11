"""Time-sector maps of penumbra growth from penumbra_sectors.py output.

    python plot_penumbra_sectors.py DIR     (DIR holds the *_sectors npz files;
                                             figures are written into DIR)
"""
import sys, os
import numpy as np, glob, matplotlib; matplotlib.use("Agg"); import matplotlib.pyplot as plt
D = os.path.join(sys.argv[1] if len(sys.argv) > 1 else ".", "")
def metrics(z):
    r=z["r"]; n,ns,nr=z["dark"].shape; dr=r[1]-r[0]
    out={k:np.full((n,ns),np.nan) for k in ("ru","w","inc","bh","bv","v","B")}
    for i in range(n):
        for s in range(ns):
            dk=np.nan_to_num(z["dark"][i,s]); dm=np.nan_to_num(z["dim"][i,s])
            # umbra edge: outermost bin of the contiguous dark core (allow 1-bin gaps)
            a=dk>=0.5; ru_i=0; gap=0
            for j in range(nr):
                if a[j]: ru_i=j+1; gap=0
                else:
                    gap+=1
                    if gap>2: break
            if ru_i==0: continue
            b=dm>=0.5; rp_i=ru_i; gap=0
            for j in range(ru_i,nr):
                if b[j]: rp_i=j+1; gap=0
                else:
                    gap+=1
                    if gap>2: break
            out["ru"][i,s]=ru_i*dr; out["w"][i,s]=(rp_i-ru_i)*dr
            zone=slice(ru_i+4,min(ru_i+16,nr))   # 1-4 arcsec outside the umbra edge
            for k,q in (("inc","inc_loc"),("bh","Bhor"),("v","vlos"),("B","B")): out[k][i,s]=np.nanmedian(z[q][i,s,zone])
            out["bv"][i,s]=np.nanmedian(z["Bvert"][i,s,max(ru_i-2,0):ru_i+2])
    return out
res={}
for day in ("17","25"):
    fs=sorted(glob.glob(D+f"*06-{day}T*.npz")); fs=sorted(fs,key=lambda f:str(np.load(f)["t"][0]))
    M={}; T=[]; C=[]; UA=[]; bounds=[0]; AL=[]
    for f in fs:
        z=np.load(f); m=metrics(z)
        for k in m: M.setdefault(k,[]).append(m[k])
        T+=list(z["t"]); C+=list(z["contrast"]); UA+=list(z["umbra_area"]); AL+=list(z["azalign"]); bounds.append(len(T))
    M={k:np.concatenate(v) for k,v in M.items()}; T=np.array(T); C=np.array(C); UA=np.array(UA)
    res[day]=(M,T,C,UA)
    n=len(T); x=np.arange(n+1); y=np.arange(13)-0.5
    fig,ax=plt.subplots(7,1,figsize=(15,19),sharex=True)
    ax[0].plot(np.arange(n)+.5,C,"k",lw=.8); ax[0].set_ylabel("granulation\ncontrast"); a2=ax[0].twinx(); a2.plot(np.arange(n)+.5,UA,"r",lw=.8); a2.set_ylabel("umbra area [arcsec$^2$]",color="r")
    spec=[("w","penumbra width (intensity) [arcsec]","viridis",0,10),("ru","umbra radius [arcsec]","magma",0,8),("inc","local inclination 1-4\" outside umbra [deg]","RdYlBu_r",20,90),
          ("bh","B horizontal 1-4\" outside umbra [G]","viridis",0,1400),("bv","B vertical at umbra edge [G]","plasma",600,2000),("v","v_los 1-4\" outside umbra [km/s] (+ = red)","RdBu_r",-1.5,1.5)]
    for a,(k,l,cm,v0,v1) in zip(ax[1:],spec):
        im=a.pcolormesh(x,y,M[k].T,cmap=cm,vmin=v0,vmax=v1); plt.colorbar(im,ax=a,pad=0.01); a.set_ylabel("sector"); a.set_title(l,fontsize=10,loc="left")
        a.set_yticks([0,3,6,9]); a.set_yticklabels(["0 centre","3","6 limb","9"])
    for a in ax:
        for b in bounds[1:-1]: a.axvline(b,color="w" if a is not ax[0] else "gray",lw=1.2)
    ax[0].set_xlim(0,n); plt.colorbar(matplotlib.cm.ScalarMappable(),ax=ax[0],pad=0.01).remove() if False else None
    tk=sorted(set(bounds[:-1]+list(range(0,n,max(n//14,1))))); ax[-1].set_xticks(tk); ax[-1].set_xticklabels([T[i][11:16] for i in tk],rotation=60); ax[-1].set_xlabel(f"2025-06-{day} UT (scan index; white lines: cube boundaries, gaps in time)")
    fig.suptitle(f"2025-06-{day}: sectors around the spot, counted counter-clockwise from the disc-centre direction",y=0.995)
    plt.tight_layout(); plt.savefig(D+f"sectors_06-{day}.png",dpi=75); plt.close()
    # summary: early vs late
    good=C>np.nanpercentile(C,40)
    for lab,sel in (("first 30 good",np.where(good)[0][:30]),("last 30 good",np.where(good)[0][-30:])):
        print(f"06-{day} {lab}: {T[sel[0]][11:16]}-{T[sel[-1]][11:16]}")
        for k in ("w","ru","inc","bh","bv","v"): print(f"  {k:4s}", np.round(np.nanmedian(M[k][sel],axis=0),1 if k in("w","ru","v") else 0))
    print("  azalign median",np.round(np.median(AL),2),"contrast range",np.round(np.nanpercentile(C,[5,50,95]),3))
print("\nper cube medians (sectors 0..11)")
for f in sorted(glob.glob(D+"*.npz"),key=lambda f:str(np.load(f)["t"][0])):
    z=np.load(f); m=metrics(z); t=z["t"]
    print(t[0][5:16],"-",t[-1][11:16],"n",len(t),"contrast %.3f"%np.median(z["contrast"]))
    for k in ("w","inc","bh","v"): print(f"  {k:4s}", np.round(np.nanmedian(m[k],axis=0),1 if k in("w","v") else 0))
