import math
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
from fractions import Fraction
import mpmath as mp
mp.mp.dps=30

# Farey gaps N=17
N=17
fr=sorted({Fraction(a,b) for b in range(1,N+1) for a in range(0,b+1)})
gaps=[float(fr[i+1]-fr[i]) for i in range(len(fr)-1)]
d=len(gaps)-1
print('fractions',len(fr),'gaps',len(gaps),'degree',d,'sum gaps',sum(gaps))
def R(theta):
    return sum(2*gaps[j]*math.cos((d/2-j)*theta) for j in range((d-1)//2+1))
ths=np.linspace(0.01,math.pi-0.01,4001)
vals=np.array([R(t) for t in ths])
# local minima >0
mins=[]
for i in range(1,len(ths)-1):
    if vals[i]<vals[i-1] and vals[i]<vals[i+1] and vals[i]>0:
        mins.append((math.degrees(ths[i]),vals[i]))
print('failed minima deg,val',mins)
cross=sum(1 for i in range(len(vals)-1) if vals[i]==0 or vals[i]*vals[i+1]<0)
print('sign crossings in (0,pi)',cross)

# Zeta side
def a_of_gamma(g): return (4/(3*math.pi))*math.atan(2*g)
def gamma_of_a(a): return 0.5*math.tan(3*math.pi*a/4)
gam=np.linspace(0.5,55,1200)
aa=np.array([a_of_gamma(g) for g in gam])
zz=np.array([float(-mp.siegelz(g)) for g in gam])
zeros=[]
for n in range(1,16):
    g=float(mp.im(mp.zetazero(n))); zeros.append((n,g,a_of_gamma(g), (4/(3*math.pi))*math.log(2*math.cos(3*math.pi*a_of_gamma(g)/4))))
    print(n, round(g,6), round(a_of_gamma(g),9), round(zeros[-1][3],9), 'Z=', float(mp.siegelz(g)))

plt.rcParams['font.family']='DejaVu Sans'
fig,axes=plt.subplots(1,2,figsize=(13,5.2), gridspec_kw={'width_ratios':[1,1.15]})
fig.patch.set_facecolor('#fff8ec')
for ax in axes: ax.set_facecolor('white'); ax.grid(alpha=.18); ax.axhline(0,color='#333',lw=1.2)
# left zoom around failed min 45-85 deg for readability, but show crossings
deg=np.degrees(ths)
mask=(deg>=40)&(deg<=90)
axes[0].plot(deg[mask],vals[mask],color='#7b2d8b',lw=2.4)
for x,y in mins:
    axes[0].plot([x],[y],'o',color='#e63946',ms=9,zorder=5)
    axes[0].annotate(f'failed minimum\n{x:.1f}°, R={y:.4f}\n→ root pair off circle',xy=(x,y),xytext=(x+7,y+0.055),
      arrowprops=dict(arrowstyle='->',color='#e63946'),color='#b3001b',fontsize=10,weight='bold')
axes[0].set_xlabel(r'$\theta$ (degrees)'); axes[0].set_ylabel(r'$R_{17}(\theta)$')
axes[0].set_title('Farey: rotation makes $P_{17}$ real\ncrossing = on-circle root',fontsize=13,weight='bold')
axes[0].set_ylim(-0.16,0.16)
# right
axes[1].plot(aa,zz,color='#0077b6',lw=2.2,label=r'$-Z(\gamma(a))$  (same zeros/sign as $G(a)$)')
for n,g,a,b in zeros:
    axes[1].plot([a],[0],'o',color='#e63946',ms=5)
axes[1].annotate(r'$a_1=0.651660$'+'\n'+r'$\gamma_1=14.134725$',xy=(zeros[0][2],0),xytext=(0.6425,1.25),
  arrowprops=dict(arrowstyle='->',color='#e63946'),color='#b3001b',fontsize=10,weight='bold')
axes[1].axvline(2/3,color='#f4a261',ls='--',lw=2)
axes[1].text(0.6668, -1.7, r'$a\to 2/3$',rotation=90,color='#c05621',weight='bold')
axes[1].set_xlabel(r'$a$  on the locking curve'); axes[1].set_ylabel(r'$-Z(\gamma(a))$')
axes[1].set_title('Zeta: theta disappears, $G(a)$ is real\nsign change = on-line zero',fontsize=13,weight='bold')
axes[1].set_xlim(0.64,0.67); axes[1].set_ylim(-2.2,2.2); axes[1].legend(frameon=False,fontsize=9,loc='upper left')
fig.suptitle('Theta disappears twice — same mechanism, different completeness',fontsize=16,weight='bold',y=1.02)
fig.tight_layout()
fig.savefig('workspace/proactivity/theta-disappears-twice.png',dpi=220,bbox_inches='tight',facecolor=fig.get_facecolor())
print('saved')
