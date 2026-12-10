"""Publication figures from saved numerical data; no solver or smoothing."""
from pathlib import Path
import sys
import numpy as np
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt

ROOT = Path(__file__).resolve().parents[1]
BASE = ROOT/'exports/flowpanel/weber'
OUT = ROOT/'reports/publication_curves'
OUT.mkdir(exist_ok=True)
plt.rcParams.update({'font.family':'serif', 'font.serif':['Times New Roman'],
    'font.size':11, 'axes.titlesize':11, 'axes.labelsize':11,
    'legend.fontsize':11, 'xtick.labelsize':11, 'ytick.labelsize':11,
    'mathtext.fontset':'stix', 'axes.spines.top':False,
    'axes.spines.right':False, 'axes.linewidth':.7, 'lines.linewidth':1.1,
    'savefig.facecolor':'white'})
COLORS=['#187496','#be681c','#558459','#825a90','#555555']
def finish(fig,name):
    for ax in fig.axes:
        ax.grid(True,color='#dddddd',linewidth=.5)
        ax.set_axisbelow(True)
        ax.tick_params(width=.6)
    fig.savefig(OUT/(name+'.png'),dpi=350)
    fig.savefig(OUT/(name+'.pdf'))
    plt.close(fig)

native=BASE/'native_plot_check_20261110'
for filename,stations,shape,label in [
    ('native_pressure',[.041,.163,.245,.51],(2,2),r'$C_p$'),
    ('native_delta_pressure',[0,.04,.08,.16,.24,.51,.65,.9,.95],(3,3),r'$\Delta C_p$')]:
    data=np.loadtxt(native/(filename+'.csv'),delimiter=',')
    fig,axes=plt.subplots(*shape,figsize=(6.4,4.8 if shape[0]==2 else 7),layout='constrained')
    for i,(ax,eta) in enumerate(zip(axes.flat,stations)):
        p=data[np.isclose(data[:,0],eta)]
        ax.plot(p[:,1],p[:,2],color=COLORS[0],marker='o',markersize=2.6,
                markerfacecolor='white',markevery=max(1,len(p)//16))
        ax.set(title=f'({chr(97+i)})  $2y/b={eta:g}$',xlabel='$x/c$',ylabel=label)
        ax.invert_yaxis()
    finish(fig,filename)

data=np.loadtxt(native/'native_loading.csv',delimiter=',')
fig,axes=plt.subplots(1,2,figsize=(6.4,3),layout='constrained')
for ax,col,label in zip(axes,[1,2],['$c_l$','$c_d$']):
    for sign in (-1,1):
        p=data[data[:,0]*sign>0];p=p[np.argsort(p[:,0])]
        ax.plot(p[:,0],p[:,col],color=COLORS[0],marker='o',markersize=3,markerfacecolor='white')
    ax.set(xlabel='$2y/b$',ylabel=label)
finish(fig,'native_loading')

data=np.loadtxt(BASE/'continuous_contour_20261110/contours.csv',delimiter=',')
fig,axes=plt.subplots(2,1,figsize=(6.4,4.8),layout='constrained')
for col,label,color,style in [(1,'CAD upper',COLORS[0],'-'),(2,'CAD lower',COLORS[0],'--'),(3,'Tutorial upper',COLORS[1],'-'),(4,'Tutorial lower',COLORS[1],'--')]:
    axes[0].plot(data[:,0],data[:,col],label=label,color=color,linestyle=style)
axes[0].set(ylabel='$z$ (mm)',title='(a) Airfoil contours')
axes[0].legend(ncol=2,frameon=False)
for a,b,label,color in [(1,3,'Upper',COLORS[0]),(2,4,'Lower',COLORS[1])]:
    axes[1].plot(data[:,0],data[:,a]-data[:,b],label=label,color=color)
axes[1].set(xlabel='$x/c$',ylabel='Difference (mm)',title='(b) CAD − tutorial')
axes[1].legend(frameon=False)
finish(fig,'contours')

# Reuse audited readers only; do not execute the report writer or simulation.
script=ROOT/'analysis/flowpanel/sweptwing/report_refinement_profile.py'
sys.path.insert(0,str(script.parent))
scope={'__file__':str(script)}
exec(compile(script.read_text(encoding='utf-8').split('rows=[];curves={}')[0],str(script),'exec'),scope)
cases=[('Tutorial 18 × 36','native','official_refinement/fine'),
       ('Tutorial 10 × 60','native','tutorial_n10_s60_20261110'),
       ('Tutorial 18 × 60','native','tutorial_n18_s60_20261111'),
       ('WingCAD grouped','grouped','tip_cosine_solved_20261110/c122_s36'),
       ('Grouped; tutorial profile','grouped','continuous_contour_solved_20261111')]
fig,ax=plt.subplots(figsize=(6.4,4.3),layout='constrained')
for i,(label,reader,path) in enumerate(cases):
    _,d=scope[reader](BASE/path)
    ax.stairs(d['gamma'],2*d['y']/2.4892,label=label,color=COLORS[i],linestyle=['-','--',':','-','--'][i])
ax.set(xlabel='$2y/b$',ylabel=r'$\Gamma$ (m$^2$/s)')
ax.legend(ncol=2,loc='lower center',bbox_to_anchor=(.5,1.01),frameon=False)
finish(fig,'circulation')
print('Created six curve figures, PNG and PDF; saved values retained.')
