from kernel import *
def main():
 old=old_engine();rows=[];start=time.time()
 # Timing-only synthetic RHS batches. No P values or error rates are computed.
 for idx,name in enumerate(old.PLAN['scenarios']):
  s=old.scenario(name,idx,12)
  for t in 'AB':
   d=s['ds'][t];ts=time.perf_counter();geoms=[];idslist=[]
   for k in range(12):
    ids=np.flatnonzero(d['mask'][k]);idslist.append(ids);geoms.append(Geometry(d['X'][k,ids]))
   prep=time.perf_counter()-ts;ts=time.perf_counter();B=199;case=np.arange(s['N']);Y=np.array([np.sin(case*.37+k)+np.cos(case*.13-k*.2) for k in range(12)]);W=np.where(np.sin(np.arange(B)[:,None]*1.7+case[None,:]*.91)>0,1.,-1.);checksum=0
   for k,g in enumerate(geoms):
    yy=Y[k,idslist[k]];_,f,e=g.project(yy);ystar=f[None,:]+e[None,:]/np.sqrt(1-g.h)[None,:]*W[:,idslist[k]];checksum+=float(np.sum(g.project(ystar)[0]))
   seconds=time.perf_counter()-ts;rows.append(dict(scope='13_SCENARIO_TIMING_ONLY',scenario=name,representation=t,n_genes=12,n_cases=s['N'],RHS_batches=B,geometry_seconds=prep,all_RHS_projection_seconds=seconds,seconds_per_outer_with_B199=seconds,checksum=checksum))
 # One bounded3116-gene benchmark, only after that predictor-only checkpoint exists.
 p=O/'results/BRCA_PREDICTORS_ONLY.npz'
 if not p.exists():raise RuntimeError('Wait for BRCA predictor-only audit; no real protein fallback')
 z=np.load(p);mats=z['A'];mask=z['A_mask'];case=np.arange(mats.shape[1]);B=11;ts=time.perf_counter();geoms=[validate_raw(mats[k,mask[k]]) for k in range(3116)];prep=time.perf_counter()-ts;ts=time.perf_counter();checksum=0
 for k,g in enumerate(geoms):
  yy=np.sin(case[mask[k]]*.37+k)+np.cos(case[mask[k]]*.13-k*.2);W=np.where(np.sin(np.arange(B)[:,None]*1.7+case[None,mask[k]]*.91)>0,1.,-1.);_,f,e=g.project(yy);ystar=f[None,:]+e[None,:]/np.sqrt(1-g.h)[None,:]*W;checksum+=float(np.sum(g.project(ystar)[0]))
 seconds=time.perf_counter()-ts;rows.append(dict(scope='3116_GENE_TIMING_ONLY',scenario='BRCA_PREDICTOR_GEOMETRY_SYNTHETIC_RHS',representation='A',n_genes=3116,n_cases=len(case),RHS_batches=B,geometry_seconds=prep,all_RHS_projection_seconds=seconds,seconds_per_draw=seconds/B,checksum=checksum))
 write(O/'results/KERNEL_COST_BENCHMARK.tsv',rows);(O/'logs/benchmark_runtime.json').write_text(json.dumps(dict(seconds=time.time()-start,peak_rss_bytes=resource.getrusage(resource.RUSAGE_SELF).ru_maxrss),indent=2));print('TIMING_ONLY_BENCHMARK_DONE',flush=True)
if __name__=='__main__':main()
