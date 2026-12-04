"""Independent reference calculations (Python 3, numpy, scipy). No MATLAB required."""
from pathlib import Path
import csv
import itertools
import numpy as np
from scipy.spatial.distance import cdist
from scipy.sparse import coo_matrix
from scipy.sparse.csgraph import connected_components
DATA=Path(__file__).resolve().parents[3]/'example_data'/'spatial_clonal_inference_kNN_graphs'/'validation_fixture'
K=100
SHELLS=[(1,5),(6,10),(11,20),(21,30),(31,50),(51,75),(76,100)]
def write(name,header,rows):
    with (DATA/name).open('w',newline='') as f:
        w=csv.writer(f);w.writerow(header);w.writerows(rows)
def neighbors(xy,groups,k):
    nn=np.empty((len(xy),k),int)
    for g in np.unique(groups):
        rows=np.flatnonzero(groups==g); d=cdist(xy[rows],xy[rows]); np.fill_diagonal(d,np.inf)
        nn[rows]=rows[np.argsort(d,axis=1)[:,:k]]
    return nn
def graph_stats(code,nn,k):
    same=code[:,None]==code[nn[:,:k]]; a,b=np.where(same); j=nn[a,b]
    _,comp=connected_components(coo_matrix((np.ones(len(a)),(a,j)),shape=(len(code),len(code))).tocsr(),directed=False)
    sizes=np.bincount(comp); maxbc=np.ones(int(code.max())+1,int)
    np.maximum.at(maxbc,code,sizes[comp]); return sizes.max(),(sizes>=2).sum(),sizes[sizes>=2].sum()/len(code),maxbc

def union_scan(code,nn):
    n=len(code); par=np.arange(n); sizes=np.ones(n,int); largest=np.ones(int(code.max())+1,int)
    def root(i):
        while par[i]!=i: i=par[i]
        return i
    out=[]
    for col in nn.T:
        for i in np.flatnonzero(code==code[col]):
            a,b=root(i),root(col[i])
            if a==b: continue
            if sizes[a]<sizes[b]:a,b=b,a
            par[b]=a;sizes[a]+=sizes[b];sizes[b]=0
            largest[code[i]]=max(largest[code[i]],sizes[a])
        out.append((sizes.max(),(sizes>=2).sum(),sizes[sizes>=2].sum()/n,largest.copy()))
    return out

def main():
    DATA.mkdir(parents=True,exist_ok=True)
    rng=np.random.default_rng(2026)
    # 16 separate 4x4 blocks per region; all 16 labels reused in the second region.
    # Each region/compartment has multiple barcodes and exact-frequency permutations.
    bcs=[''.join(map(str,c)) for c in itertools.combinations(range(1,10),2)][:16]
    rows=[]
    for region in range(2):
        for y in range(16):
            for x in range(16):
                b=(y//4)*4+x//4; j=rng.uniform(-.12,.12,2)
                rows.append((f'cell_{len(rows)+1:04d}',x+j[0]+25*region,y+j[1],bcs[b],f'R{region+1}',f'C{y//8+1}',f'clone_{region*16+b+1:02d}'))
    write('example_cells.csv',['CellID','X','Y','Barcode','Region','Compartment','TrueClone'],rows)
    xy=np.array([(r[1],r[2]) for r in rows]); group=np.array([r[4] for r in rows]); strata=np.array([r[4]+r[5] for r in rows]); code=np.array([bcs.index(r[3]) for r in rows]); nn=neighbors(xy,group,K)
    same=code[:,None]==code[nn]; shell=[same[:,lo-1:hi].mean() for lo,hi in SHELLS]
    write('expected_shells.csv',['FirstRank','LastRank','Observed'],[(lo,hi,v) for (lo,hi),v in zip(SHELLS,shell)])
    scan=union_scan(code,nn)
    for k in range(1,K+1):
        a=scan[k-1];b=graph_stats(code,nn,k);assert a[:3]==b[:3] and np.array_equal(a[3],b[3])
    write('expected_graph.csv',['Rank','LargestComponent','NComponents2','FractionCellsInComponents2'],[(k,*scan[k-1][:3]) for k in range(1,K+1)])
    write('expected_ranks.csv',['Rank','ObservedExact'],[(k,v) for k,v in enumerate(same.mean(0),1)])
    # Compare union-find with independent sparse connected components on random graphs.
    for _ in range(100):
        xy0=rng.random((60,2)); nn0=neighbors(xy0,np.repeat([0,1],30),10); c=rng.integers(0,5,60)
        for k,a in enumerate(union_scan(c,nn0),1):
            b=graph_stats(c,nn0,k);assert a[:3]==b[:3] and np.array_equal(a[3],b[3])
    null=[]
    for _ in range(250):
        c=code.copy()
        for g in np.unique(strata):
            i=np.flatnonzero(strata==g);c[i]=rng.permutation(code[i]);assert np.array_equal(np.sort(c[i]),np.sort(code[i]))
        s=c[:,None]==c[nn];null.append([s[:,lo-1:hi].mean() for lo,hi in SHELLS])
    null=np.array(null);p=(1+(null>=shell).sum(0))/251
    print('Synthetic cells:',len(rows),'true clones:',len(set(r[6] for r in rows)))
    print('First shell observed:',shell[0],'null mean:',null[:,0].mean(),'p:',p[0])
    print('PASS: observed graph at all 100 ranks; 1000 randomized graph comparisons; 250 stratum-preserving permutations.')
    assert p[0]<=.01 and shell[0]>null[:,0].mean()
if __name__=='__main__':main()
