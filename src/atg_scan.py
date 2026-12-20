"""Check the (3,3) part of the proposed 2^90 cutoff. Run from the project root."""
import json
import math
import platform
import time
from pathlib import Path
from array import array

import numpy as np
import numba as nb


def bases(limit):
    # Each row is (b^4*c^5 modulo 2^64, maximum a, b, c).
    length = math.isqrt(math.isqrt(limit))
    sf = bytearray([1]) * (length+1)
    for p in range(2, math.isqrt(length)+1):
        if sf[p]:
            sf[p*p::p*p] = bytes(length//(p*p))
    rows = array('Q')
    c = 1
    while (c5 := c**5) <= limit:
        if sf[c]:
            for b in range(1, math.isqrt(math.isqrt(limit//c5))+1):
                if not sf[b] or math.gcd(c,b) != 1:
                    continue
                base = b**4*c5
                k = limit//base
                a = int(k**(1/3))
                while a**3 > k:
                    a -= 1
                while (a+1)**3 <= k:
                    a += 1
                assert a**3*base <= limit < (a+1)**3*base
                rows.extend((base % 2**64, a, b, c))
        c += 1
    return np.frombuffer(rows, dtype=np.uint64).reshape((-1,4))


@nb.njit
def slot(table, key):
    h = (key ^ (key >> np.uint64(29))) * np.uint64(0x9e3779b97f4a7c15)
    j = np.int64(h >> np.uint64(32)) & (len(table)-1)
    while table[j] != 0 and table[j] != key:
        j = (j+1) & (len(table)-1)
    return j


@nb.njit
def odds(rows, r, table, target):
    count, unique = 0, 0
    matches = []
    for i in range(len(rows)):
        base = rows[i,0]
        if not (base & np.uint64(1)):
            continue
        # Units modulo 16 have exponent 4. a^3*base = r iff a = base*r^3.
        start = np.int64(base & np.uint64(15))*r**3 % 16
        for a in range(start, np.int64(rows[i,1])+1, 16):
            if i == 0 and a == 1:  # 2 is not 3-full
                continue
            key = base*np.uint64(a)*np.uint64(a)*np.uint64(a)
            assert np.int64(key & np.uint64(15)) == r
            count += 1
            if target != 0:
                if key == target:
                    matches.append((i,a))
            else:
                j = slot(table,key)
                if table[j] == 0:
                    table[j] = key
                    unique += 1
                    assert unique*10 < 8*len(table)
    return count,unique,matches


@nb.njit
def evens(rows, r, table):
    step = np.uint64(1) if r % 8 == 1 else np.uint64(0xffffffffffffffff)
    count = 0
    matches = []
    for i in range(len(rows)):
        base = rows[i,0]
        # If base is odd, a has to be even. Extract a factor 2 from a.
        scale = 1 + np.int64(base & np.uint64(1))
        v = base*np.uint64(scale**3)
        assert v & np.uint64(7) == 0
        if v & np.uint64(8):
            start, stride = (1 if r in (7,9) else 2), 2
        elif r in (7,9):
            continue
        else:
            start, stride = 1, 1
        for a in range(start, np.int64(rows[i,1])//scale+1, stride):
            key = v*np.uint64(a)*np.uint64(a)*np.uint64(a)+step
            assert np.int64(key & np.uint64(15)) == r
            count += 1
            if table[slot(table,key)] == key:
                matches.append((i,a*scale))
    return count,matches


def value(rows, pair):
    i,a = pair
    return a**3*int(rows[i,2])**4*int(rows[i,3])**5


def run(bits, table_bits):
    wall,cpu = time.perf_counter(),time.process_time()
    path = Path('results')/f'atg_scan_{bits}.json'
    data = dict(bits=bits, table_bits=table_bits, python=platform.python_version(),
                platform=platform.platform(), numba=nb.__version__,numpy=np.__version__,blocks=[])
    if path.exists():
        old = json.loads(path.read_text())
        assert all(old[k]==v for k,v in data.items() if k!='blocks')
        data = old
    previous = data.get('seconds',0),data.get('cpu_s',0)
    rows = bases(1<<bits)
    total = int(rows[:,1].sum())-1
    print('bases, total excluding 1',len(rows),total,flush=True)
    data.update(bases=len(rows), total_excluding_one=total, array_bytes=rows.nbytes+8*(1<<table_bits))
    table = np.zeros(1<<table_bits,dtype=np.uint64)
    for r in (1,7,9,15):
        if any(b['r']==r for b in data['blocks']):
            continue
        table.fill(0)
        count,unique,_ = odds(rows,r,table,np.uint64(0))
        even,hits = evens(rows,r,table)
        block = dict(r=r,odd=count,unique=unique,even=even,collisions=[],pairs=[])
        for hit in hits:
            x = value(rows,hit)
            target = x+(1 if r%8==1 else -1)
            assert target%16==r
            _,_,matches = odds(rows,r,table,np.uint64(target%2**64))
            assert matches
            for pair in matches:
                y = value(rows,pair)
                assert (y-target)%2**64==0
                block['pairs' if y==target else 'collisions'].append([x,y])
        print(block,flush=True)
        data['blocks'].append(block)
        data.update(seconds=previous[0]+time.perf_counter()-wall,cpu_s=previous[1]+time.process_time()-cpu)
        tmp = path.with_suffix('.tmp')
        tmp.write_text(json.dumps(data,indent=2))
        tmp.replace(path)
    a,b,c,d = data['blocks']
    assert a['even']==d['even'] and b['even']==c['even']
    assert sum((int(x[1])//(2 if int(x[0])%2 else 1)) for x in rows)==a['even']+b['even']
    assert not any(k['pairs'] for k in data['blocks'])
    print('checked',bits,flush=True)


if __name__=='__main__':
    run(40,15)
    run(90,29)
