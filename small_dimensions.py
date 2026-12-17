#!/usr/bin/env python3
"""Derive the cutoff profile in dimensions 1 through 7 from theorems and runs."""
import sys
from verify import start_batch, PRIMES, inspect, export, LOG

LIMITS={3:[(7,32)],4:[(7,82)],5:[(11,302)],6:[(11,760),(13,1238)],
        7:[(11,1600),(13,2350),(17,3450),(19,4500),(23,6000),(29,7792)]}
FULL=[2,8,32,82,302,1238,7792]

def proven(d,p):
    if p==2:
        return tuple(2<<j for j in range(d))
    if p==3:
        return (2,)+tuple(6<<j for j in range(d-1))
    if p==5:
        return (6,10,12)+tuple(30<<j for j in range(d-3))
    if p==7 and d>=5:
        return (6,20,30,42,90)+tuple(210<<j for j in range(d-5))
    return None

def build(write):
    values=[]
    for d in range(1,8):
        runs={}
        for q,D in LIMITS.get(d,[]):
            name=LOG/'lower'/f'k{d}-q{q}-d{D}'
            rows,counts,labels=start_batch(name,d,D,q)
            assert rows
            for old,(bound,old_rows) in runs.items():
                assert D>=bound and q>old
                assert {a for a in old_rows if not old_rows[a] or old_rows[a]>q}=={a for a in rows if sum(a)<=bound}
            runs[q]=D,rows
        prev=0
        change=[]
        for p in PRIMES:
            if p>1<<d:
                break
            a=proven(d,p)
            if a:
                opt=[a]
                how='formula'
            else:
                q=max(t for t in runs if t<=p)
                D,rows=runs[q]
                valid=[a for a,v in rows.items() if v is None or v>p]
                best=min(map(sum,valid))
                opt=sorted(a for a in valid if sum(a)==best)
                how=f'k{d}-q{q}-d{D}'
            assert len(opt)>0 and all(inspect(a) is None or inspect(a)>p for a in opt)
            best=sum(opt[0])
            if best!=prev:
                change.append((p,best,len(opt)))
            assert best>=prev
            prev=best
            for a in opt:
                values.append((d,p,best,len(opt),' '.join(map(str,a)),how))
        assert prev==FULL[d-1] and len(opt)==1 and inspect(opt[0]) is None
        print('d',d,'changes (p,D,multiplicity)',*change,flush=True)
    for d,q in enumerate([3,7,7,17,31,59],2):
        name=LOG/'lower'/f'base{d}.txt'
        lines=name.read_text().splitlines()
        assert lines[0]==f'# d {d} span {FULL[d-1]-2} last_prime_bound {q}'
        assert [int(s.split()[0]) for s in lines[2:-1]]==[p for p in PRIMES if 2<p<=q]
        assert all(s.split()[-1]=='0' for s in lines[2:])
        assert min(row[1] for row in values if row[0]==d and row[2]==FULL[d-1])==q
    export('dimensions_1_to_7.csv' ,['dimension','cutoff','diameter','multiplicity','axes','source'],values,write)

if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Run with assertions enabled.')
    build('--write-data' in sys.argv)
