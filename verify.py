#!/usr/bin/env python3
"""Check recorded outputs, independently recount the start of each tree,
and reconstruct the human-readable data. This is not a replay of the DFS.
Run python3 verify.py from any directory. Assertions must be enabled.
"""
import argparse
import csv
import io
from collections import Counter
from functools import lru_cache
from itertools import combinations
from pathlib import Path
from math import isqrt

BASE=Path(__file__).resolve().parent
LOG=BASE/'logs'
OUT=BASE/'data'
PRIMES=[p for p in range(2,257) if all(p%k for k in range(2,isqrt(p)+1))]
PROFILE=[(5,958),(7,1658),(11,3100),(13,4600),(17,6800),(19,9400),(23,13500),(29,22096)]
UPPER=(2250,2442,4550,11220,18354,21840,23310,32340)
SEVEN=(190,330,462,1020,1092,1890,2808)
AXES=['axis_'+str(i) for i in range(1,9)]

def inspect(a):
    assert len(a)==len(set(a)) and a==tuple(sorted(a)) and a[0]>0
    sums=[sum(t) for k in range(len(a)+1) for t in combinations(a,k)]
    assert len(set(sums))==len(sums)==1<<len(a)
    obstruction=next((p for p in PRIMES if p<=len(sums) and len({x%p for x in sums})==p),None)
    return obstruction

@lru_cache(None)
def period(a,b,q7):
    prefix=[0]
    for c in range(35):
        h=(0,a,b,c,a+b,a+c,b+c,a+b+c)
        ok=all(len({x%p for x in h})!=p for p in ((5,7) if q7 else (5,)))
        prefix.append(prefix[-1]+int(ok))
    return prefix

def expected_starts(d,D,q,shards):
    # Recompute the first two counters using ordinary eight-element
    # subset sums modulo 5 and 7 with period 35, not the C++ tables.
    data=[[[0,0] for _ in range(32)] for _ in range(shards)]
    capacity=(D-2)//6
    serial=0
    for a in range(1,capacity//(d-1)+1):
        for b in range(a+1,capacity):
            if a+(d-2)*b+sum(range(d-2))>capacity:
                break
            cell=data[serial%shards][a%32]
            serial+=1
            cell[0]+=1
            if d>3:
                top=(capacity-a-b-sum(range(d-3)))//(d-3)
                t=period(a%35,b%35,q>=7)
                u,v=divmod(top+1,35)
                l,w=divmod(b+1,35)
                cell[1]+=(u-l)*t[35]+t[v]-t[w]
    return data

def core(a):
    e=next((x for x in a if x%6),a[-1])
    return tuple(x//6 for x in a if x!=e)

def batch(stem,d,D,q,j,n,starts):
    path=Path(stem)
    lines=path.with_suffix('.counts').read_text().splitlines()
    assert len(lines)==35 and lines[0]==f'# dim {d} limit {D} prime {q} shard {j} / {n}'
    labels=lines[1].split()[2:]
    assert labels==['n'+str(k) for k in range(2,d)]+['proper','insertions','locally_valid','solutions']
    groups=[list(map(int,line.split())) for line in lines[2:-1]]
    assert all(row[0]==i and len(row)==len(labels)+1 and min(row)>=0 for i,row in enumerate(groups))
    checked=min(2,d-2)
    assert all(row[1:1+checked]==starts[i][:checked] for i,row in enumerate(groups))
    total=[sum(col) for col in zip(*groups)][1:]
    assert lines[-1].split()==['ALL',*map(str,total)]
    assert total[-1]<=total[-2]<=total[-3] and total[-4]<=total[-5]
    records=[tuple(map(int,line.split())) for line in path.with_suffix('.axes').read_text().splitlines()]
    assert records==sorted(set(records)) and len(records)==total[-1]
    hist=Counter()
    table={}
    for a in records:
        assert len(a)==d and sum(a)<=D
        stop=inspect(a)
        assert stop is None or stop>q
        c=core(a)
        assert len(c)==d-1
        assert all(x>0 for x in c) and sum(c)<=(D-2)//6
        # Determine the global lexicographic pair index directly from
        # the sizes of all earlier first-entry intervals.
        if n>1:
            m=(D-2)//6
            prior=sum((m-x-(d-2)*(d-3)//2)//(d-2)-x for x in range(1,c[0]))
            idx=prior+c[1]-c[0]-1
            assert idx%n==j
        hist[c[0]%32]+=1
        table[a]=stop
    assert [hist[k] for k in range(32)]==[row[-1] for row in groups]
    return table,total,labels

def start_batch(stem,d,D,q):
    return batch(stem,d,D,q,0,1,expected_starts(d,D,q,1)[0])

def export(name,header,rows,write):
    f=io.StringIO()
    writer=csv.writer(f,lineterminator='\n')
    writer.writerow(header)
    writer.writerows(rows)
    if write:
        OUT.mkdir(exist_ok=True)
        (OUT/name).write_bytes(f.getvalue().encode())
    else:
        assert (OUT/name).read_text()==f.getvalue(),name

def standard_checks():
    assert sum(UPPER)==116306 and inspect(UPPER) is None
    seven,_,_=start_batch(LOG/'check7',7,7792,43)
    assert len(seven)==13 and [a for a in seven if seven[a] is None]==[SEVEN]
    assert sum(SEVEN)==7792
    print('Dimension 7, all first obstructions through 7792:',Counter(seven.values()))
    print('Admissible example of diameter 116306 checked through 251.')
    overlap=[tuple(map(int,s.split(':')[1].split())) for s in (LOG/'overlap.axes').read_text().splitlines()]
    assert len(overlap)==70 and all(tuple(sorted(a))==UPPER for a in overlap)
    assert {a[:4] for a in overlap}==set(combinations(UPPER,4))
    print('All 70 fixed subsets of four recover exactly the same example.')
    rows=(LOG/'prime_starts.txt').read_text().splitlines()
    assert rows[0]=='# d 8 span 32000 last_prime_bound 67'
    count=[list(map(int,s.split())) for s in rows[2:-1]]
    assert [row[0] for row in count]==[p for p in PRIMES if 3<=p<=67]
    totals=[sum(c) for c in zip(*count)][1:]
    assert rows[-1].split()==['ALL',*map(str,totals)] and totals[-3:]==[0,0,0]
    graph=(LOG/'starts_graph.txt').read_text().splitlines()
    assert graph[0].split()==rows[1].split()[:9]
    assert [s.split() for s in graph[1:]]==[s.split()[:8] for s in rows[2:]]
    print('Graph and sieve, small prime starts through 67:',*totals)
    assert (LOG/'mod385.txt').read_text().splitlines()[-12:]==(LOG/'cross385.txt').read_text().splitlines()[-12:]
    assert (LOG/'mod385.txt').read_text().splitlines()[-1]=='# total 1701840 survivors 0'
    print('Both five-prime finite checks agree at each length.')
    peaks=(LOG/'peaks.txt').read_text().splitlines()[1:]
    signed=(LOG/'signed_peaks.txt').read_text().splitlines()
    assert [line.split()[:4] for line in peaks]==[line.split() for line in signed]
    assert [int(line.split()[0]) for line in signed]==[p for p in PRIMES if p<=31]
    assert signed[-2:]==['29 173958 11/256 56','31 304406 43/1024 60']
    print('Both concentration checks agree through 31.')
    j=(LOG/'joint.txt').read_text().splitlines()
    z=(LOG/'projections.txt').read_text().splitlines()
    t=(LOG/'join_projections.txt').read_text().splitlines()
    def pair_rows(lines):
        return {tuple(sorted(row.split()[1:3])):row.split()[3:] for row in lines if row.startswith('pair ')}
    assert sorted(j[:3])==sorted(z[:3])
    assert pair_rows(j)=={i:x for i,x in pair_rows(z).items() if '13' in i}
    assert j[-1]=='shared 1143296 glued 45304120 third_projection 19292026 survivors 0'
    assert t==['triples 28640162 assembled 7296443 survivors 0']
    joint=(14,51,78,105,106,161,196,351)
    sums=[sum(x) for k in range(9) for x in combinations(joint,k)]
    assert [len({x%p for x in sums}) for p in (7,13,91,637)]==[6,12,62,256]
    assert max(Counter(x%91 for x in sums).values())==7
    print('Joint construction and both projection transcripts checked.')
    assert (LOG/'base_case.txt').read_text().splitlines()[0]=='proper cores 69 solutions 1'
    assert '8: 0/10073220' in (BASE/'original/search.txt').read_text()
    assert '1268444 276904838 17743720937' in (BASE/'original/prefix_checks.txt').read_text()

def minimum(q,table):
    value=min(map(sum,table))
    opt=sorted(a for a in table if sum(a)==value)
    print('cutoff',q,'minimum',value,'minimizers',len(opt),'example',*opt[0])
    return [(q,value,len(opt),*a) for a in opt]

def check_main(write=False):
    standard_checks()
    short=[
        (2,510,1,2,4,8,16,32,64,128,256),
        (3,764,1,2,6,12,24,48,96,192,384)]
    for q,D,_,*a in short:
        assert sum(a)==D and inspect(tuple(a))>q
    minima=list(short)
    scans=[]
    prev=None
    for q,D in PROFILE:
        if q==29:
            starts29=expected_starts(8,D,q,17)
            data={}
            records=[]
            for j in range(17):
                block,counts29,labels=batch(LOG/'q29'/f't{j:02}',8,D,q,j,17,starts29[j])
                assert not set(data).intersection(block)
                data.update(block)
                records.append((j,*counts29))
            total=[sum(col) for col in zip(*records)][1:]
            assert total[0]==159559 and total[-1]==len(data)
            export('shards_29.csv',['shard',*labels],records,write)
        else:
            data,total,labels=start_batch(LOG/'profile'/f'k8-q{q}-d{D}',8,D,q)
        assert len(data)>0
        if prev:
            bound,old=prev
            assert {a for a in old if not old[a] or old[a]>q}=={a for a in data if sum(a)<=bound}
        minima+=minimum(q,data)
        scans.append((q,D,*total))
        prev=D,data
    starts=expected_starts(8,32000,31,37)
    whole={}
    shards=[]
    for j in range(37):
        data,tally,labels=batch(LOG/'v32'/f's{j:02}',8,32000,31,j,37,starts[j])
        assert not set(whole).intersection(data)
        whole.update(data)
        shards.append((j,*tally))
    total=[sum(c) for c in zip(*shards)][1:]
    assert total[0]==335921 and total[-1]==len(whole)
    assert {a for a,v in prev[1].items() if not v or v>31}=={a for a in whole if sum(a)<=prev[0]}
    scans.append((31,32000,*total))
    print('All 37 pieces at 32000:',*total)
    print('First complete residues:',Counter(whole.values()))
    assert None not in whole
    cutoff=max(whole.values())
    assert cutoff<=67
    for q in PRIMES:
        if 31<=q<cutoff:
            minima+=minimum(q,{a for a in whole if whole[a]>q})
    print('First empty cutoff',cutoff)
    witness=tuple(minima[-1][3:])
    assert inspect(witness)==cutoff
    assert len(whole)==1081 and Counter(whole.values())=={37:1048,41:32,43:1}
    assert cutoff==43 and sum(witness)==30572
    raw=[(k,sum(x for i,x in enumerate(witness) if k>>i&1)) for k in range(256)]
    holes=[sorted(set(range(p))-{h%p for _,h in raw}) for p in PRIMES if p<cutoff]
    assert [r[0] for r in holes]==[1,1,1,5,7,1,11,5,14,8,3,5,34]
    assert holes[-1]==[34]
    certificate=[]
    for residue in range(cutoff):
        pairs=[(j,h) for j,h in raw if h%cutoff==residue]
        certificate.append((residue,len(pairs),*min(pairs)))
    export('last_witness.csv',['residue','multiplicity','one_subset_mask','its_sum'],certificate,write)
    export('minima.csv',['cutoff','diameter','number_of_minimizers',*AXES],minima,write)
    export('shards.csv',['shard',*labels],shards,write)
    export('runs.csv',['cutoff','limit',*labels],scans,write)
    export('survivors.csv',['diameter','first_covering_prime',*AXES],
           sorted((sum(a),q,*a) for a,q in whole.items()),write)
    print('Verified recorded outputs and data tables. A full replay requires the enumeration programs.')

if __name__=='__main__':
    if not __debug__:
        raise SystemExit('Do not run with Python optimization enabled.')
    parser=argparse.ArgumentParser(description=__doc__)
    parser.add_argument('--write-data',action='store_true',help='regenerate dimension-eight CSV tables')
    check_main(parser.parse_args().write_data)
