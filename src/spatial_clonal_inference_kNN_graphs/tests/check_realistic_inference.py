"""Independent end-to-end candidate inference check using the synthetic data.
Requires numpy, scipy, numba (optional validation only). MATLAB not invoked.
"""
from pathlib import Path
import csv
import numpy as np
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
from numba import njit
DATA=Path(__file__).resolve().parents[3]/'example_data'/'spatial_clonal_inference_kNN_graphs'
@njit
def scan(c,nn,nb):
    n,K=nn.shape; parent=np.arange(n); sizes=np.ones(n,np.int64); maxima=np.ones(nb,np.int64); out=np.empty((K,nb),np.int64); ev=np.empty((n-1,4),np.int64); ne=0
    for k in range(K):
        for i in range(n):
            j=nn[i,k]
            if c[i]!=c[j]:continue
            a=i;b=j
            while parent[a]!=a:a=parent[a]
            while parent[b]!=b:b=parent[b]
            if a==b:continue
            if sizes[a]<sizes[b]:a,b=b,a
            parent[b]=a;sizes[a]+=sizes[b];sizes[b]=0
            maxima[c[i]]=max(maxima[c[i]],sizes[a]);ev[ne,0]=k;ev[ne,1]=c[i];ev[ne,2]=sizes[a];ev[ne,3]=i;ne+=1
        out[k]=maxima
    return out,ev[:ne]
def bh(p):
    if len(p)==0:return p
    order=np.argsort(p);q=np.empty_like(p);q[order]=np.minimum.accumulate((p[order]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1].clip(0,1);return q
def main():
    rows=list(csv.DictReader((DATA/'example_cells.csv').open()));xy=np.array([(float(r['X']),float(r['Y'])) for r in rows]);_,g=np.unique([r['Region'] for r in rows],return_inverse=True);_,t=np.unique([r['Compartment'] for r in rows],return_inverse=True);barcodes,c=np.unique([r['Barcode'] for r in rows],return_inverse=True);truth=np.array([r['TrueClone'] for r in rows]);n=len(c);nn=np.empty((n,100),np.int64)
    for gr in np.unique(g):
        ix=np.flatnonzero(g==gr);_,j=cKDTree(xy[ix]).query(xy[ix],k=101);nn[ix]=ix[j[:,1:]]
    rng=np.random.default_rng(1); strata=[np.flatnonzero(g*2+t==s) for s in np.unique(g*2+t)]
    def shuffle():
        d=c.copy()
        for ix in strata:d[ix]=rng.permutation(c[ix])
        return d
    shells=[(0,5),(5,10),(10,20),(20,30),(30,50),(50,75),(75,100)]
    def stats(d):
        a=d[:,None]==d[nn];return np.array([a[:,lo:hi].mean() for lo,hi in shells])
    obs=stats(c);null=np.array([stats(shuffle()) for _ in range(1000)]);p=(1+(null>=obs).sum(0))/1001;q=bh(p);supported=0
    for ok,(_,hi) in zip((q<=.05)&(obs>null.mean(0)),shells):
        if not ok:break
        supported=hi
    K=min(supported or 5,80);nn=nn[:,:K].copy(); observed,events=scan(c,nn,len(barcodes));gn=np.empty((1000,K,len(barcodes)),np.uint32)
    for j in range(len(gn)):gn[j]=scan(shuffle(),nn,len(barcodes))[0]
    # Check every observed barcode maximum at every rank against sparse graph.
    comps={}
    for k in range(K):
        a,r=np.where(c[:,None]==c[nn[:,:k+1]]);b=nn[a,r];_,lab=connected_components(coo_matrix((np.ones(len(a)),(a,b)),shape=(n,n)).tocsr(),directed=False);sizes=np.bincount(lab);mx=np.ones(len(barcodes),int);np.maximum.at(mx,c,sizes[lab]);assert np.array_equal(mx,observed[k]);comps[k]=lab
    k,b,s,seed=events.T;ps=(1+(gn[:,k,b]>=s).sum(0))/1001;psc=(1+(gn[:,-1,b]>=s).sum(0))/1001;order=np.lexsort((k,-s,psc,ps));kept=[];meta=[]
    for j in order[:1000]:
        idx=np.flatnonzero(comps[k[j]]==comps[k[j]][seed[j]]);barcode=b[j]
        if len(idx)<2:continue
        if any(bc==barcode and len(np.intersect1d(idx,old))/min(len(idx),len(old))>=.90 for bc,old in kept):continue
        kept.append((barcode,idx));meta.append((int(k[j]+1),len(idx),(1+(gn[:,-1,barcode]>=len(idx)).sum())/1001))
        if len(kept)==250:break
    q=bh(np.array([r[2] for r in meta])); selected=np.flatnonzero(q<=.05); best=[]
    for cl in sorted(set(truth)-{'background'}):
        true=np.flatnonzero(truth==cl);best.append(max([len(np.intersect1d(kept[i][1],true))/len(true) for i in selected] or [0]))
    print('Independent final run: supported rank',supported,'graph cutoff',K,'candidates',len(kept),'q<=0.05',len(selected),'planted clones >=80% recovered by one selected component',sum(v>=.8 for v in best),'/',len(best))
    print('Median planted clone recall',np.median(best));assert len(selected)>0 and sum(v>=.8 for v in best)>=7
    # Render the independently inferred networks at their actual discovery ranks.
    import matplotlib.pyplot as plt
    fig,axes=plt.subplots(1,4,figsize=(14,5),gridspec_kw={'width_ratios':[1.45,1,1,1]}); colors=plt.get_cmap('tab20').colors
    for ax in axes:
        ax.set_aspect('equal'); ax.invert_yaxis(); ax.set_xticks([]);ax.set_yticks([])
        for sp in ax.spines.values():sp.set_visible(False)
    axes[0].scatter(*xy.T,s=2,c='#d2d3d5',linewidths=0)
    def draw(ax,i,color):
        idx=kept[i][1]; rank=meta[i][0];mask=np.zeros(n,bool);mask[idx]=True
        a,r=np.where((c[:,None]==c[nn[:,:rank]]) & mask[:,None] & mask[nn[:,:rank]])
        b=nn[a,r];edges=np.unique(np.sort(np.column_stack((a,b)),axis=1),axis=0)
        for u,v in edges:ax.plot(*xy[[u,v]].T,color=color,lw=.8,alpha=.8)
        ax.scatter(*xy[idx].T,s=12,color=color,edgecolor='#252525',linewidth=.25,zorder=3)
    for j,i in enumerate(selected):
        draw(axes[0],i,colors[j%20]);idx=kept[i][1];m=xy[idx].mean(0);axes[0].text(*m,f' #{i+1}',color='#333333',fontsize=7,zorder=4)
    axes[0].set_title('Independent inference | q ≤ 0.05',fontsize=10)
    # Select one network for each planted morphology, by largest overlap.
    shapes=np.array([r['TrueShape'] for r in rows])
    for ax,kind in zip(axes[1:],['compact','branch','chain']):
        choices=[i for i in selected if np.sum(shapes[kept[i][1]]==kind)>0]
        if not choices:continue
        i=max(choices,key=lambda j:np.sum(shapes[kept[j][1]]==kind));idx=kept[i][1];mn=xy[idx].min(0)-35;mx=xy[idx].max(0)+35;bg=((xy>=mn)&(xy<=mx)).all(1)&(g==g[idx[0]])
        ax.scatter(*xy[bg].T,s=6,c='#d8d8d8',linewidths=0);draw(ax,i,colors[list(selected).index(i)%20]);ax.set_xlim(mn[0],mx[0]);ax.set_ylim(mx[1],mn[1]);ax.set_title(f'#{i+1} | {len(idx)} cells | k={meta[i][0]}\nq={q[i]:.3g}',fontsize=10)
    fig.tight_layout();fig.savefig(DATA/'inferred_networks_preview.png',dpi=180,bbox_inches='tight');plt.close(fig)
    # The candidate set and p-values depend on random draws; no MATLAB equality asserted.
if __name__=='__main__':main()
