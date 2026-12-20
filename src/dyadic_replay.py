"""Second check by circular windows and integer testing of odd parts."""
import json,platform
from time import perf_counter,process_time
import numpy as np
import numba as nb
from ordered_full import full_numbers,trial_full
from gap_referee import make

@nb.njit(boundscheck=True)
def generate(rows,count):
    buf=np.empty(count,dtype=np.uint64)
    i=0
    for j in range(len(rows)):
        b=rows[j,0]
        for k in range(1,int(rows[j,1])+1):
            a=np.uint64(k)
            n=a*a*a*b
            if n%np.uint64(2):
                buf[i]=n
                i+=1
    assert i==count
    return buf

@nb.njit
def windows(z):
    count=0
    out=[]
    for i in range(len(z)):
        for j in range(i+1,len(z)+i):
            k=j if j<len(z) else j-len(z)
            d=z[k]-z[i]
            if d>np.uint64(2**38):
                break
            count+=1
            if d and (d & (d-np.uint64(1)))==0:
                out.append((z[i],z[k]))
    return count,out

if __name__=='__main__':
    assert __debug__
    t,cpu=perf_counter(),process_time()
    ns=0
    hits=[]
    for a in full_numbers(2**41):
        if a%2:
            ns+=1
            for b in (a-1,a+1):
                if 0<b<=2**41 and trial_full(b//(b&-b)):
                    hits.append(sorted([a,b]))
    assert hits==[[1,2]]
    assert set(windows(np.array([1,3,2**64-1],dtype=np.uint64))[1])=={
        (1,3),(2**64-1,1),(2**64-1,3)}
    rows,nt,no,ne=make(80)
    z=generate(rows,nt-ne)
    z.sort()
    n,pairs=windows(z)
    assert not pairs
    print(json.dumps(dict(python=platform.python_version(),numpy=np.__version__,numba=nb.__version__,
        platform=platform.platform(),small=ns,adjacent=hits,odd=nt-ne,window_pairs=n,
        hits=pairs,main_bytes=rows.nbytes+z.nbytes,cpu=process_time()-cpu,wall=perf_counter()-t),indent=2))
