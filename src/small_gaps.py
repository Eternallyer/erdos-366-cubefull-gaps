"""Certified modular joins for cube-full numbers. Run from project root, no -O."""
from pathlib import Path
import json
import platform
from time import perf_counter, process_time
import numpy as np
import numba as nb
from atg_scan import bases, slot, value
from ordered_full import full_numbers


@nb.njit
def collect(rows, count):
    ans=np.empty(count,dtype=np.uint64)
    j=0
    for i in range(len(rows)):
        for x in range(1,np.int64(rows[i,1])+1):
            a=np.uint64(x)
            ans[j]=rows[i,0]*a*a*a
            j+=1
    assert j==count
    return ans


@nb.njit
def neighbours(keys):
    out=[]
    for j in range(1,len(keys)):
        if keys[j]-keys[j-1] <= np.uint64(10):
            k=j-1
            while k>=0 and keys[j]-keys[k] <= np.uint64(10):
                if keys[k]!=keys[j]:
                    out.append((keys[k],keys[j]))
                k-=1
    # explicit wraparound, since all keys are residues
    for j in range(len(keys)):
        if keys[j]>=np.uint64(10):
            break
        k=len(keys)-1
        while k>j and keys[j]-keys[k]<=np.uint64(10):
            out.append((keys[k],keys[j]))
            k-=1
    return out


@nb.njit
def sevens(rows, table):
    inserted,seen=0,0
    hits=[]
    for i in range(len(rows)):
        if (rows[i,0]&np.uint64(1))==0:
            continue
        for x in range(1,np.int64(rows[i,1])+1,2):
            a=np.uint64(x)
            v=rows[i,0]*a*a*a
            r=v & np.uint64(7)
            if r==1 or r==7:
                j=slot(table,v)
                if not table[j]:
                    inserted+=1
                    assert 10*inserted < 8*len(table)
                    table[j]=v
                seen+=1
    checked=0
    for i in range(len(rows)):
        scale=1+np.int64(rows[i,0]&np.uint64(1))
        for x in range(scale,np.int64(rows[i,1])+1,scale):
            a=np.uint64(x)
            v=rows[i,0]*a*a*a
            assert v & np.uint64(7)==0
            checked+=1
            u=v+np.uint64(7)
            if table[slot(table,u)]==u:
                hits.append((v,u))
            u=v-np.uint64(7)
            if table[slot(table,u)]==u:
                hits.append((u,v))
    return seen,inserted,checked,hits


@nb.njit
def recover(rows,table):
    out=[]
    for i in range(len(rows)):
        for x in range(1,np.int64(rows[i,1])+1):
            a=np.uint64(x)
            v=rows[i,0]*a*a*a
            if not v or table[slot(table,v)]==v:
                out.append((i,x))
    return out


def check(bits, seven, table_bits=0):
    wall,cpu=perf_counter(),process_time()
    rows=bases(1<<bits)
    cnt=int(rows[:,1].sum())
    data=dict(bits=bits,bases=len(rows),total=cnt,seven=seven,python=platform.python_version(),
              numpy=np.__version__,numba=nb.__version__,platform=platform.platform())
    print('start',bits,seven,cnt,flush=True)
    if seven:
        table=np.zeros(1<<table_bits,dtype=np.uint64)
        seen,distinct,evens,hits=sevens(rows,table)
        assert evens==int(np.sum(rows[:,1]//(1+(rows[:,0]&1))))
        data.update(odd_keys=seen,distinct=distinct,even=evens,table_bits=table_bits,
                    main_bytes=rows.nbytes+table.nbytes)
        del table
    else:
        keys=collect(rows,cnt)
        keys.sort()
        hits=neighbours(keys)
        data.update(main_bytes=rows.nbytes+keys.nbytes)
        del keys
    hits=sorted(set(hits))
    print('residue pairs',len(hits),flush=True)
    target={int(z) for pair in hits for z in pair}
    table=np.zeros(1<<(len(target).bit_length()+2),dtype=np.uint64)
    for x in target:
        if x:
            table[slot(table,np.uint64(x))]=np.uint64(x)
    by_key={u:[] for u in target}
    for i,x in recover(rows,table):
        n=value(rows,(i,x))
        assert 1<=n<=1<<bits
        k=n%(1<<64)
        if k in target:
            by_key[k].append(n)
    pairs=[]
    collisions=[]
    for u,v in hits:
        assert by_key[u] and by_key[v]
        for a in by_key[u]:
            for b in by_key[v]:
                gap=(b-a)%(1<<64)
                assert 1<=gap<=10 and (not seven or gap==7)
                if b-a==gap:
                    pairs.append([a,b])
                else:
                    collisions.append([a,b])
    pairs.sort()
    if bits<=45:
        f=set(full_numbers(1<<bits))
        expect=sorted([x,x+d] for x in f for d in ([7] if seven else range(1,11)) if x+d in f)
        assert len(f)==cnt and pairs==expect
    data.update(pairs=pairs,residue_pairs=len(hits),collisions=collisions,
                seconds=perf_counter()-wall,cpu_s=process_time()-cpu)
    name='seven' if seven else 'ten'
    Path(f'results/gap_{name}_{bits}.json').write_text(json.dumps(data,indent=2))
    print(pairs,len(collisions),data['seconds'],flush=True)


if __name__=='__main__':
    assert set(neighbours(np.array([0,7,8,2**64-3],dtype=np.uint64)))=={
        (0,7),(0,8),(7,8),(2**64-3,0),(2**64-3,7)}
    check(40,False)
    check(40,True,15)
    check(80,False)
    check(87,True,29)
