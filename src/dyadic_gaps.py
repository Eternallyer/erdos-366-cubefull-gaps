"""Reduced gaps 1 and 2^j, 1 <= j <= 38. Run without -O."""
import json, platform
from time import perf_counter, process_time
from pathlib import Path
import numpy as np
import numba as nb
from ordered_full import full_numbers
from atg_scan import bases,value

@nb.njit
def odds(rows,count):
    nums=np.empty(count,dtype=np.uint64)
    pos=0
    for i in range(len(rows)):
        if rows[i,0]&np.uint64(1):
            for a in range(1,np.int64(rows[i,1])+1,2):
                t=np.uint64(a)
                nums[pos]=rows[i,0]*t*t*t
                pos+=1
    assert pos==count
    return nums

@nb.njit
def match(keys,cap):
    out=[]
    for j in range(1,cap+1):
        d=np.uint64(1)<<np.uint64(j)
        i=0
        for k in range(1,len(keys)):
            while keys[k]-keys[i]>d:
                i+=1
            if keys[k]-keys[i]==d:
                out.append((keys[i],keys[k],j))
        i=0
        for k in range(len(keys)):
            if keys[k]>=d:
                break
            while i<len(keys) and keys[k]-keys[i]>d or i<=k:
                i+=1
            if i<len(keys) and keys[k]-keys[i]==d:
                out.append((keys[i],keys[k],j))
    return out

@nb.njit
def preimages(rows,key):
    out=[]
    for i in range(len(rows)):
        if rows[i,0]&np.uint64(1):
            for a in range(1,np.int64(rows[i,1])+1,2):
                t=np.uint64(a)
                if rows[i,0]*t*t*t==key:
                    out.append((i,a))
    return out

def run(bits,cap):
    rows=bases(2**bits)
    n=int(((rows[:,1]+1)//2*(rows[:,0]&1)).sum())
    keys=odds(rows,n)
    keys.sort()
    assert keys[0]==1
    raw=sorted(set(match(keys,cap)))
    lifts={z:[value(rows,p) for p in preimages(rows,np.uint64(z))]
           for z in set(z for u,v,j in raw for z in [u,v])}
    assert all(lifts.values())
    result=sorted((a,b,j) for u,v,j in raw for a in lifts[u] for b in lifts[v] if b-a==2**j)
    if bits<=41:
        f={x for x in full_numbers(2**bits) if x%2}
        assert len(f)==n and all(int(x) in f for x in keys)
        assert result==sorted((x,x+2**j,j) for x in f for j in range(1,cap+1) if x+2**j in f)
    return dict(bits=bits,cap=cap,odd_count=n,main_bytes=keys.nbytes+rows.nbytes,
                raw=raw,lifts=lifts,hits=result)

def consecutive():
    f={x for x in full_numbers(2**41) if x%2}
    ans=[]
    for x in f:
        for y in (x-1,x+1):
            if 0<y<=2**41 and y//(y&-y) in f:
                ans.append(sorted([x,y]))
    return dict(odd_count=len(f),pairs=sorted(ans))

if __name__=='__main__':
    assert __debug__
    assert set(match(np.array([1,3,7,2**64-1],dtype=np.uint64),3))=={
        (1,3,1),(3,7,2),(2**64-1,1,1),(2**64-1,3,2),(2**64-1,7,3)}
    t,cpu=perf_counter(),process_time()
    logs=dict(platform=platform.platform(),python=platform.python_version(),
              numba=nb.__version__,numpy=np.__version__,adjacent=consecutive(),
              test=run(41,38),main=run(80,38))
    assert logs['adjacent']['pairs']==[[1,2]] and not logs['main']['hits']
    logs.update(wall_s=perf_counter()-t,cpu_s=process_time()-cpu)
    data=json.dumps(logs,indent=2)
    Path('results/dyadic_gaps.json').write_text(data)
    print(data)
