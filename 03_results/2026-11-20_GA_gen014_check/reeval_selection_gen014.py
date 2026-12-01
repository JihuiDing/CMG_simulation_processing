# Run from 01_data/geothermal_Vienna (Anaconda python): which earlier layouts gen014 re-evaluates (fronts on the 40-set means) and closest wells of the new layouts. Output: reeval_selection_gen014.log
import pandas as pd, numpy as np, glob, os
S='processed/pre_sim_dat_files'
rows=[]
for d in sorted(glob.glob(f'{S}/GA_run01_stage*_gen*_dat_files')):
    P=os.path.basename(d)[:-len('_dat_files')]
    f=f'{d}/0_{P}_sim_results.csv'
    if not os.path.exists(f): print('no sim_results',P); continue
    sr=pd.read_csv(f); cl=pd.read_csv(f'{d}/0_{P}_case_list.csv')[['case_id','layout_id','param_set_id']]
    m=sr.merge(cl,on='case_id'); assert len(m)==len(sr); m['gen']=P[-6:]; rows.append(m)
A=pd.concat(rows); print(len(A))
ga=pd.read_csv('raw/to_simulate/to_simulate_run01_stage3_gen014.csv')
n=ga.groupby('layout_id').size(); old=sorted(n[n==60].index); new=sorted(n[n==100].index)
print('new',new[0],new[-1],len(new)); print('old',old)
s40=set(pd.read_csv('raw/to_simulate/to_simulate_run01_stage2_gen013.csv').param_set_id)
print('old layouts get exactly the 60 non-stage2 sets:', all(set(ga.param_set_id[ga.layout_id==k])==set(ga.param_set_id)-s40 for k in old))
print('old layouts in A with 40 sets:', all(set(A.param_set_id[A.layout_id==k])==s40 for k in old))
B=A[A.param_set_id.isin(s40)]
g=B.groupby('layout_id').agg(npv=('npv_MMusd','mean'),dfst=('dFST_area_sum_km2','mean'),k=('param_set_id','nunique'),gen=('gen','first'))
g=g[g.k==40].copy(); print('layouts with 40 sets',len(g))
# non-dominated sorting
rem=g.copy(); front={}; f=1
while len(rem):
    nd=[i for i in rem.index if not ((rem.npv>=rem.npv[i])&(rem.dfst<=rem.dfst[i])&((rem.npv>rem.npv[i])|(rem.dfst<rem.dfst[i]))).any()]
    for i in nd: front[i]=f
    rem=rem.drop(nd); f+=1
g['front']=pd.Series(front); g['sel']=g.index.isin(old)
g['rank_npv']=g.npv.rank(ascending=False).astype(int)
print('selected/front size:', {fr:(int(x.sel.sum()),len(x)) for fr,x in g.groupby('front') if fr<=8})
print(g[g.sel].sort_values(['front','npv'],ascending=[True,False]).round(4).to_string())
print('front1 not selected:'); print(g[(g.front==1)&~g.sel].round(4).to_string())
print('top10 by npv:'); print(g.sort_values('npv',ascending=False).head(10).round(4).to_string())
# closest wells for new layouts
X=np.load('processed/post_coor_fault/JD_geothermal_coor_faultid_dip_area.npy',mmap_mode='r')
xy=np.asarray(X[...,:2]).mean(axis=2)
W=['INJ1','INJ2','INJ3','PRO1','PRO2','PRO3']; L=ga.drop_duplicates('layout_id').set_index('layout_id')
res=[]
for k,r in L.loc[new].iterrows():
    p=np.array([xy[int(r[f'{w}_I'])-1,int(r[f'{w}_J'])-1] for w in W])
    D=np.linalg.norm(p[:,None]-p[None],axis=2); np.fill_diagonal(D,np.inf); i,j=np.unravel_index(D.argmin(),D.shape)
    res.append((D.min(),k,W[i],W[j]))
print('closest wells new layouts:',sorted(res)[:3])
