"""Draw publication-size diagnostic figures from the actual archived P values."""
import matplotlib
matplotlib.use('Agg')
import matplotlib.pyplot as plt
import numpy as np
from scipy.stats import beta
from PIL import Image
ink='#182F42'
navy='#235483'
teal='#00796F'
rust='#BE421B'
light='#DCE6ED'
plt.rcParams.update({'font.family':'DejaVu Sans','font.size':8.4,'axes.labelsize':9.1,
                     'text.color':ink,'axes.labelcolor':ink,'xtick.color':ink,'ytick.color':ink,
                     'axes.edgecolor':ink,'axes.spines.top':False,'axes.spines.right':False,
                     'axes.linewidth':.65,'xtick.major.width':.65,'ytick.major.width':.65,
                     'xtick.major.size':2.7,'ytick.major.size':2.7,'axes.axisbelow':True})
def export(fig,stem,folder):
    path=folder/(stem+'.png')
    fig.savefig(path,dpi=300,facecolor='white')
    with Image.open(path) as im:
        im.convert('RGB').save(folder/(stem+'.tif'),dpi=(300,300),compression='tiff_lzw')
    plt.close(fig)
def title(ax,letter,label):
    ax.set_title(letter+'   '+label,loc='left',fontweight='bold',fontsize=10.1,pad=8)
def make_figures(w,restricted,inflation,folder):
    panels=[(w,'A','Archived tests'),(restricted,'B','Restricted tests')]
    fig,axes=plt.subplots(1,2,figsize=(7.2,3.65))
    fig.subplots_adjust(left=.087,right=.978,top=.887,bottom=.162,wspace=.255)
    for ax,(r,letter,label),limit in zip(axes,panels,[8,5.5]):
        q=r.sort_values('P')
        m=len(q)
        rank=np.arange(1,m+1)
        x=-np.log10((rank-.5)/m)
        y=-np.log10(q.P.to_numpy())
        # Plot the beta order-statistic envelope on a log-spaced rank grid.
        ii=np.unique(np.geomspace(1,m,2000).round().astype(int))
        band=-np.log10(beta.ppf(np.array([.975,.025])[:,None],ii,m-ii+1))
        ax.fill_between(x[ii-1],band[0],band[1],color='#CFDFEA',linewidth=0)
        ax.plot([0,limit],[0,limit],color='#647786',lw=1,ls=(0,(4,3)))
        ax.scatter(x,y,s=7,c=navy if letter=='A' else teal,linewidths=0,zorder=2)
        hi=(q.n==3)&(q.P<.05/m)
        if hi.any():
            ax.scatter(x[hi],y[hi],s=14,facecolors=rust,edgecolors='white',linewidths=.32,zorder=3)
            other=(q.n>3)&(q.P<.05/m)
            ax.scatter(x[other],y[other],s=17,marker='D',c=ink,edgecolors='white',linewidths=.46,zorder=4)
        ax.set(xlim=(0,limit),ylim=(0,limit),xlabel=r'Expected $-\log_{10}(P)$',ylabel=r'Observed $-\log_{10}(P)$')
        ax.set_aspect('equal',adjustable='box')
        ticks=np.arange(0,limit+.01,2 if limit==8 else 1)
        ax.set_xticks(ticks)
        ax.set_yticks(ticks)
        title(ax,letter,label)
        ax.text(.047,.943,f'{m:,} tests\n'+r'$\lambda_{\mathrm{GC}}$ = '+f'{inflation(q.P):.3f}',transform=ax.transAxes,
                va='top',fontsize=8.5,linespacing=1.4)
    export(fig,'Figure_R1_QQ',folder)
    # Offsets come from the GRCh38 autosomal contig lengths in the PVAR header.
    lengths=np.array([248956422,242193529,198295559,190214555,181538259,170805979,159345973,145138636,
        138394717,133797422,135086622,133275309,114364328,107043718,101991189,90338345,83257441,80373285,
        58617616,64444167,46709983,50818468])
    offsets=np.r_[0,np.cumsum(lengths[:-1]+42000000)]
    fig,axes=plt.subplots(2,1,figsize=(7.2,4.55))
    fig.subplots_adjust(left=.091,right=.985,top=.91,bottom=.115,hspace=.53)
    for ax,(r,letter,label) in zip(axes,panels):
        m=len(r)
        x=offsets[r.chr.to_numpy()-1]+r.pos.to_numpy()
        y=-np.log10(r.P.to_numpy())
        for odd,col in [(1,navy),(0,teal)]:
            ix=(r.chr%2==odd).to_numpy()
            ax.scatter(x[ix],y[ix],s=2.25 if letter=='A' else 4.2,c=col,linewidths=0,alpha=.77)
        threshold=-np.log10(.05/m)
        ax.axhline(threshold,ls=(0,(4,2)),color='#3D4850',lw=.95)
        hi=(r.n==3)&(r.P<.05/m)
        if hi.any():
            ax.scatter(x[hi],y[hi],s=15,c=rust,edgecolors='white',linewidths=.3,zorder=4)
            other=(r.n>3)&(r.P<.05/m)
            ax.scatter(x[other],y[other],s=17,marker='D',c=ink,edgecolors='white',linewidths=.46,zorder=4)
        ax.set_xlim(-5000000,offsets[-1]+lengths[-1]+6000000)
        ax.set_ylim(0,8.1)
        ax.set_yticks(np.arange(0,9,2))
        ax.grid(axis='y',color=light,lw=.45)
        ax.set_ylabel(r'$-\log_{10}(P)$')
        ax.set_xticks(offsets+lengths*.5,range(1,23))
        ax.tick_params(axis='x',length=0,labelsize=7.3)
        title(ax,letter,label+f'  ({m:,})')
        cut=.05/m
        power=int(np.floor(np.log10(cut)))
        ax.text(1,1.073,'Bonferroni  '+r'$P=$ '+f'{cut/10**power:.2f}'+r'$\times 10^{'+str(power)+'}$',
                ha='right',va='bottom',transform=ax.transAxes,fontsize=8.4)
    axes[1].set_xlabel('Chromosome',labelpad=4)
    export(fig,'Figure_R2_Manhattan',folder)
