"""Comparison of pole positions and inverse spacing asymptotics."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from edge import samples
ink='#16304a';gray='#617284';green='#007669';blue='#205b8e';red='#ab402a'
plt.rcParams.update({'font.size':11,'text.color':ink,'axes.labelcolor':ink,
                     'axes.edgecolor':gray,'xtick.color':gray,'ytick.color':gray})
fig,(a,b)=plt.subplots(1,2,figsize=(10,3.35))
fig.subplots_adjust(left=.08,right=.98,bottom=.23,top=.81,wspace=.32)
for ax in (a,b):
    ax.spines[['top','right']].set_visible(False)
    ax.grid(axis='y',alpha=.2)
a.set_title('Two channels, four modes',loc='left',fontweight='bold',pad=12,color=ink)
for j in range(4):
    x=j-1.5;y=-.5 if j%2==0 else .5
    a.plot([x,y],[0,-1],color=blue,lw=1.2,alpha=.45)
    a.plot([x,0],[0,-np.sqrt(5)/2],color=green,lw=1.1,alpha=.55)
    a.scatter(x,0,s=38,edgecolors=ink,color='white',zorder=4)
a.scatter([-.5,.5],[-1,-1],s=72,marker='s',color=blue,zorder=5)
a.scatter(0,-np.sqrt(5)/2,s=96,color=green,zorder=6)
a.text(-1.7,-1.045,'Split  ×2',color=blue,fontweight='bold')
a.text(.1,-1.27,'Mixed  ×4',color=green,fontweight='bold')
a.text(-1.76,-.48,'Bare',fontsize=10.3)
a.set(xlim=(-1.8,1.8),ylim=(-1.37,.09),xlabel='Real frequency',ylabel='Imaginary frequency',xticks=[-1.5,-.5,.5,1.5],yticks=[0,-.5,-1.])
k=np.array([np.pi*5e8/(h+.5) for _,h,_ in samples])
y=k-np.log([n for n,_,_ in samples]);x=1/k**2
b.set_title('One channel, increasing array size',loc='left',fontweight='bold',pad=12,color=ink)
xx=np.linspace(0,.09)
b.plot(xx,1.419497446272+2.758887882122*xx,color=green,lw=2.15)
b.scatter(x,y,s=42,color=blue,zorder=5)
for (n,_,_),xx,yy in zip(samples,x,y):
    b.annotate(str(n),(xx,yy),xytext=(-4,7),textcoords='offset points',fontsize=9)
b.text(.003,1.64,'Labels give mode count',color=blue,fontsize=10)
b.text(.043,1.48,'Asymptotic line',color=green,fontsize=10)
b.set(xlim=(0,.095),ylim=(1.39,1.72),xticks=[0,.03,.06,.09],
      xlabel=r'$1/\kappa^2,\quad \kappa=\pi/(2\alpha_{n,1})$',ylabel=r'$\kappa-\log n$')
fig.savefig('widths.png',dpi=240,bbox_inches='tight',pad_inches=.1)
