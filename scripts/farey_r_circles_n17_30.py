"""On-circle roots on unit circle; off-circle roots with their r-circles, N=17..30."""
from fractions import Fraction
import math, csv
import numpy as np
import matplotlib; matplotlib.use("Agg")
import matplotlib.pyplot as plt
from matplotlib.lines import Line2D

def gaps(n):
    f=sorted({Fraction(a,b) for b in range(1,n+1) for a in range(b+1) if math.gcd(a,b)==1})
    return [f[i+1]-f[i] for i in range(len(f)-1)]

Ns=list(range(17,31)); data={}; rows=[]
for N in Ns:
    g=gaps(N); roots=np.roots([float(x) for x in reversed(g)])
    off=np.array([z for z in roots if abs(abs(z)-1)>1e-3])
    on=np.array([z for z in roots if abs(abs(z)-1)<=1e-3])
    data[N]=(len(g)-1,on,off)
    # upper-half, r>1 representatives (one per reciprocal quartet)
    reps=sorted([z for z in off if z.imag>0 and abs(z)>1], key=lambda z: np.angle(z))
    for z in reps:
        rows.append(dict(N=N,deg=len(g)-1,on=len(on),off=len(off),
            angle_deg=round(float(np.degrees(np.angle(z))),4),
            r=round(float(abs(z)),6), r_inv=round(float(1/abs(z)),6),
            dev=round(float(abs(z)-1),6)))
    print(N,"deg",len(g)-1,"on",len(on),"off",len(off),
          "r>1:",[round(float(abs(z)),6) for z in reps],
          "ang:",[round(float(np.degrees(np.angle(z))),2) for z in reps])

with open("/home/hatch/workspace/proactivity/farey_r_circles_n17_30.csv","w",newline="") as fh:
    w=csv.DictWriter(fh,fieldnames=list(rows[0])); w.writeheader(); w.writerows(rows)

colors=plt.cm.viridis(np.linspace(0.05,0.92,len(Ns)))
cmap=dict(zip(Ns,colors))
fig,axes=plt.subplots(1,2,figsize=(15.5,7.4),gridspec_kw={"width_ratios":[1.12,1]})
ax=axes[0]; th=np.linspace(0,2*np.pi,800)
# r-circles for every distinct off radius (both r and 1/r), faint, coloured by N
for N in Ns:
    deg,on,off=data[N]
    for r in sorted({round(float(abs(z)),6) for z in off}):
        ax.plot(r*np.cos(th),r*np.sin(th),color=cmap[N],lw=0.9,ls=(0,(4,3)),alpha=0.55)
ax.plot(np.cos(th),np.sin(th),color="black",lw=2.2,label="unit circle r = 1 (on-circle roots)")
# on-circle roots: show N=30 (densest) + N=17 highlighted, others faint grey for density
for N in Ns:
    deg,on,off=data[N]
    if N==30:
        ax.scatter(on.real,on.imag,s=16,color="#444444",alpha=0.75,linewidths=0,zorder=3,
                   label=f"on-circle roots, N=30 ({len(on)} of {deg})")
    elif N==17:
        ax.scatter(on.real,on.imag,s=26,color="tab:blue",alpha=0.85,linewidths=0,zorder=4,
                   label=f"on-circle roots, N=17 ({len(on)} of {deg})")
for N in Ns:
    deg,on,off=data[N]
    if len(off):
        ax.scatter(off.real,off.imag,s=120,marker="D",facecolors=cmap[N],
                   edgecolors="red",linewidths=1.4,zorder=6)
ax.scatter([],[],s=120,marker="D",facecolors="white",edgecolors="red",linewidths=1.4,
           label="off-circle roots (dashed = their r and 1/r circles)")
ax.set_aspect("equal"); ax.set_xlim(-1.09,1.09); ax.set_ylim(-1.09,1.09)
ax.set_xlabel("Re z"); ax.set_ylabel("Im z"); ax.grid(alpha=0.25)
ax.set_title("On-circle roots on r = 1; off-circle roots on their own r-circles\n"
             "N = 17–30 (colour = N; every off root comes with reciprocal 1/r)")
ax.legend(fontsize=8.2,loc="center",bbox_to_anchor=(0.5,0.42),framealpha=0.94)
# colourbar-like N legend
handles=[Line2D([0],[0],marker="D",color="w",markerfacecolor=cmap[N],
                markeredgecolor="red",markersize=8,label=f"N={N}: {len(data[N][2])} off")
         for N in Ns]
leg2=ax.legend(handles=handles,fontsize=7.6,loc="upper left",ncol=2,framealpha=0.94,
               title="off-circle count")
ax.add_artist(leg2)

ax2=axes[1]
ax2.axhline(1,color="black",lw=1.6)
for row in rows:
    N=row["N"]
    ax2.scatter([N,N],[row["r"],row["r_inv"]],s=85,marker="D",color=cmap[N],
                edgecolors="red",linewidths=1.1,zorder=5)
    ax2.plot([N,N],[row["r_inv"],row["r"]],color=cmap[N],lw=1.6,alpha=0.8)
for N in Ns:
    if len(data[N][2])==0:
        ax2.annotate("none",(N,1.0),fontsize=8.5,ha="center",va="bottom",
                     xytext=(0,5),textcoords="offset points",color="green",fontweight="bold")
ax2.set_xlabel("N"); ax2.set_ylabel("r = |z| of off-circle roots")
ax2.set_xticks(Ns); ax2.grid(alpha=0.25)
ax2.set_title("Pattern: r and 1/r pairs straddle 1, always close to 1\n"
              "no off roots at N = 22, 25, 26; count grows irregularly, not monotone")
# annotate extremes
mx=max(rows,key=lambda r:r["r"]); mn=min(rows,key=lambda r:r["r"])
ax2.annotate(f"max r={mx['r']:.4f} (N={mx['N']})",(mx["N"],mx["r"]),fontsize=9,
             xytext=(6,6),textcoords="offset points")
ax2.annotate(f"closest r={mn['r']:.4f} (N={mn['N']})",(mn["N"],mn["r"]),fontsize=9,
             xytext=(-118,-14),textcoords="offset points")

fig.suptitle("Farey gap polynomial roots: unit circle vs r-circles, N = 17 to 30",
             fontsize=15,fontweight="bold")
fig.tight_layout(rect=[0,0,1,0.95])
out="/home/hatch/workspace/proactivity/farey_r_circles_n17_30.png"
fig.savefig(out,dpi=200); print(out)
print("pairs total",len(rows),"r range",mn["r"],mx["r"],
      "angle range",min(r["angle_deg"] for r in rows),max(r["angle_deg"] for r in rows))
