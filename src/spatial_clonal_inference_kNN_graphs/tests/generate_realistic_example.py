"""Generate synthetic tissue, not a reconstruction of actual biological data.
Requires numpy, scipy; matplotlib only for preview. Fixed seed, micrometre coordinates.
"""
from pathlib import Path
import csv,itertools
import numpy as np
from scipy.spatial import cKDTree
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
DATA=Path(__file__).resolve().parents[3]/'example_data'/'spatial_clonal_inference_kNN_graphs'
SHELLS=[(1,5),(6,10),(11,20),(21,30),(31,50),(51,75),(76,100)]
def write(name,header,rows):
    with (DATA/name).open('w',newline='') as f:
        w=csv.writer(f);w.writerow(header);w.writerows(rows)
def generate():
    rng=np.random.default_rng(18026)
    allxy=[];groups=[];comp=[]
    # Two irregular, spatially separated, differently oriented tissue sections.
    for g,(cx,cy,a,b,angle) in enumerate([(600,430,515,340,-.28),(920,1240,350,480,.31)]):
        x,y=np.meshgrid(np.arange(-a*1.25,a*1.25,12.),np.arange(-b*1.25,b*1.25,12.))
        x=x.ravel();y=y.ravel();theta=np.arctan2(y/b,x/a);r=np.hypot(x/a,y/b)
        outline=1+.09*np.sin(3*theta+.6*g)+.055*np.cos(5*theta-1)+.04*np.sin(7*theta)
        med=((x/a+.12)**2/.42**2+(y/b-.08)**2/.5**2)<1+.12*np.sin(4*theta)
        # Cortex is denser; smoothly varying retention and small tissue voids.
        prob=np.where(med,.57,.87)*(.91+.09*np.sin(x/110)*np.cos(y/95))
        keep=(r<outline)&(rng.random(len(x))<prob)
        for hx,hy,hr in [(-.33*a,-.23*b,30),(.28*a,.36*b,24),(.08*a,-.43*b,20)]:
            keep&=(x-hx)**2+(y-hy)**2>hr**2
        local=np.column_stack((x[keep],y[keep]))+rng.uniform(-4.4,4.4,(keep.sum(),2))
        rot=np.array([[np.cos(angle),-np.sin(angle)],[np.sin(angle),np.cos(angle)]])
        xy=local@rot.T+[cx,cy];allxy.extend(xy);groups.extend([g]*len(xy));comp.extend(np.where(med[keep],1,0))
    xy=np.asarray(allxy);group=np.array(groups);comp=np.array(comp);n=len(xy)
    nn=np.empty((n,100),int)
    for g in range(2):
        ix=np.flatnonzero(group==g); _,j=cKDTree(xy[ix]).query(xy[ix],k=101);nn[ix]=ix[j[:,1:]]
    # 120 informative 8-tag barcodes; no fully retained/fully excised barcode.
    tags='12345789'; pool=[''.join(c) for k in range(1,8) for c in itertools.combinations(tags,k)]
    bcs=np.array(rng.choice(pool,120,replace=False)); weights=np.exp(-np.arange(120)/35);weights/=weights.sum()
    code=np.empty(n,int)
    for g in range(2):
        for t in range(2):
            ix=np.flatnonzero((group==g)&(comp==t));w=weights*np.exp(rng.normal(0,.35,120));w/=w.sum();code[ix]=rng.choice(120,len(ix),p=w)
    truth=np.array(['']*n,dtype='U16');shape=np.array(['background']*n,dtype='U12'); used=np.zeros(n,bool);centers=[]
    # Plant sparse compact, chain-like, and branched groups. Every path step
    # uses actual tissue neighbours; no artificial cells or rectangular clone patches.
    specs=[(0,'compact',52),(0,'chain',39),(0,'branch',30),(0,'chain',22),(0,'compact',16),(0,'branch',25),(0,'chain',12),
           (1,'branch',48),(1,'chain',34),(1,'compact',27),(1,'chain',19),(1,'branch',22),(1,'compact',13),(1,'chain',10)]
    for ci,(g,kind,size) in enumerate(specs,1):
        candidates=np.flatnonzero((group==g)&(~used));rng.shuffle(candidates)
        for seed in candidates:
            if any(np.linalg.norm(xy[seed]-p)<140 for p in centers):continue
            if np.linalg.norm(xy[seed]-xy[group==g].mean(0))<85:continue
            selected=[int(seed)];chosen={int(seed)};heading=rng.normal(size=2);heading/=np.linalg.norm(heading)
            if kind=='compact':
                local=nn[seed,:size-1]; selected += [int(v) for v in local if not used[v]];chosen=set(selected)
            else:
                for j in range(1,size):
                    if kind=='branch' and j in [size//3,2*size//3]:
                        current=selected[max(0,j//3)];heading=rng.normal(size=2);heading/=np.linalg.norm(heading)
                    elif j==1: current=selected[0]
                    opts=[v for v in nn[current,:8] if v not in chosen and not used[v]]
                    if not opts:break
                    delta=xy[opts]-xy[current];u=delta/np.linalg.norm(delta,axis=1)[:,None]
                    score=u@heading+rng.normal(0,.24,len(opts));nxt=int(opts[np.argmax(score)])
                    direction=(xy[nxt]-xy[current]);direction/=np.linalg.norm(direction)
                    heading=.70*heading+.30*direction+rng.normal(0,.18,2);heading/=np.linalg.norm(heading)
                    selected.append(nxt);chosen.add(nxt);current=nxt
            if len(selected)==size and not np.any(used[selected]):break
        else: raise RuntimeError('Could not place clone')
        used[selected]=True;centers.append(xy[selected].mean(0));truth[selected]=f'clone_{ci:02d}';shape[selected]=kind
        # Rare barcode assignments, including one repeated between lobes.
        code[selected]=105+(ci-1)%7
    # Ground truth only records planted clones; background labels may collide.
    rows=[(f'cell_{i+1:05d}',format(x,'.9f'),format(y,'.9f'),bcs[code[i]],f'R{group[i]+1}',('cortex','medulla')[comp[i]],truth[i] or 'background',shape[i]) for i,(x,y) in enumerate(xy)]
    write('example_cells.csv',['CellID','X','Y','Barcode','Region','Compartment','TrueClone','TrueShape'],rows)
    return xy,group,comp,code,truth,shape,nn,bcs

def main():
    xy,g,t,c,truth,shape,nn,bcs=generate(); n=len(c);same=c[:,None]==c[nn]
    obs=np.array([same[:,lo-1:hi].mean() for lo,hi in SHELLS]);rng=np.random.default_rng(717);null=[]
    for _ in range(250):
        cp=c.copy()
        for s in np.unique(g*2+t):
            ii=np.flatnonzero(g*2+t==s);cp[ii]=rng.permutation(c[ii]);assert np.array_equal(np.sort(cp[ii]),np.sort(c[ii]))
        eq=cp[:,None]==cp[nn];null.append([eq[:,lo-1:hi].mean() for lo,hi in SHELLS])
    null=np.array(null);p=(1+(null>=obs).sum(0))/251;order=np.argsort(p);q=np.empty_like(p);q[order]=np.minimum.accumulate((p[order]*len(p)/np.arange(1,len(p)+1))[::-1])[::-1].clip(0,1)
    flags=(q<=.05)&(obs>null.mean(0)); supported=0
    for flag,(_,hi) in zip(flags,SHELLS):
        if not flag:break
        supported=hi
    write('expected_shells.csv',['FirstRank','LastRank','Observed'],[(lo,hi,v) for (lo,hi),v in zip(SHELLS,obs)])
    write('expected_ranks.csv',['Rank','ObservedExact'],[(i,v) for i,v in enumerate(same.mean(0),1)])
    # Minimum directed neighbour rank for every undirected same-barcode edge.
    def edges(k):
        a,r=np.where(same[:,:k]);b=nn[a,r];pair=np.sort(np.column_stack((a,b)),axis=1);u,inv=np.unique(pair,axis=0,return_inverse=True);first=np.full(len(u),k+1);np.minimum.at(first,inv,r+1);return u,first
    e,first=edges(100);assert np.all(g[e[:,0]]==g[e[:,1]]) and np.all(c[e[:,0]]==c[e[:,1]])
    write('expected_edges.csv',['SourceNode','TargetNode','FirstRank'],[(a+1,b+1,r) for (a,b),r in zip(e,first)])
    stats=[]
    for k in range(1,101):
        a,r=np.where(same[:,:k]);b=nn[a,r];_,lab=connected_components(coo_matrix((np.ones(len(a)),(a,b)),shape=(n,n)).tocsr(),directed=False);sizes=np.bincount(lab);u=e[first<=k];_,l2=connected_components(coo_matrix((np.ones(len(u)),(u[:,0],u[:,1])),shape=(n,n)).tocsr(),directed=False);assert np.array_equal(lab,l2)
        stats.append((k,sizes.max(),(sizes>=2).sum(),sizes[sizes>=2].sum()/n))
    write('expected_graph.csv',['Rank','LargestComponent','NComponents2','FractionCellsInComponents2'],stats)
    print('Cells',n,'barcodes',len(set(c)),'planted',sum(truth!=''),'clones',len(set(truth))-1,'supportedK (Python exploratory)',supported,'edges k100',len(e));print('first shell',obs[0],null.mean(0)[0],p[0],q[0]);print('shells',obs,p,q)
    # Actual ground-truth preview, not inferred networks. Draw exact edges at k=5.
    import matplotlib.pyplot as plt
    fig,ax=plt.subplots(1,3,figsize=(12,5),gridspec_kw={'width_ratios':[1.25,1,1]});colors=plt.get_cmap('tab20').colors
    for a0 in ax: a0.set_aspect('equal');a0.invert_yaxis();a0.set_xticks([]);a0.set_yticks([]);[s.set_visible(False) for s in a0.spines.values()]
    ax[0].scatter(*xy.T,s=2,c='#d2d3d5',linewidths=0)
    for i,cl in enumerate(sorted(set(truth)-{''})):
        ix=truth==cl;ax[0].scatter(*xy[ix].T,s=7,color=colors[i],linewidths=0)
        for j,a0 in [(2,ax[1]),(8,ax[2])]:
            if i!=j:continue
            ids=np.flatnonzero(ix);mn=xy[ids].min(0)-45;mx=xy[ids].max(0)+45;bg=((xy>=mn)&(xy<=mx)).all(1);a0.scatter(*xy[bg].T,s=7,c='#d8d8d8',linewidths=0)
            for u,v in e[(first<=5)&ix[e[:,0]]&ix[e[:,1]]]:a0.plot(*xy[[u,v]].T,color=colors[i],lw=1)
            a0.scatter(*xy[ix].T,s=19,color=colors[i],edgecolor='#252525',linewidth=.3);a0.set_xlim(mn[0],mx[0]);a0.set_ylim(mx[1],mn[1]);a0.set_title(f'{shape[ids[0]].title()} planted clone | {len(ids)} cells',fontsize=10)
    ax[0].set_title('Synthetic tissue | planted ground truth',fontsize=10);fig.tight_layout();fig.savefig(DATA/'synthetic_tissue_preview.png',dpi=180,bbox_inches='tight');plt.close(fig)
if __name__=='__main__':main()
