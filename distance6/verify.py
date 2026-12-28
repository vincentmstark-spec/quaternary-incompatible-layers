"""Regenerate the length-nine, distance-six layer calculation.
Needs Python 3.10+, C++20 with unsigned 128-bit integers and Linux.
No archived lists, third party libraries or network required.
"""
from pathlib import Path
from itertools import combinations
from concurrent.futures import ThreadPoolExecutor
from tempfile import TemporaryDirectory
from hashlib import sha256
import argparse, json, os, re, subprocess, sys, time

ROOT=Path(__file__).resolve().parent
def require(ok,msg):
    if not ok:raise ValueError(msg)
def run(*cmd,status=0):
    p=subprocess.run([str(z)for z in cmd],stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
    require(p.returncode==status,str(cmd[:4])+'\n'+p.stdout[-650:])
    return p.stdout
def digest(path):
    return sha256(path.read_bytes()).hexdigest()
MASKS=[sum(3<<2*i for i in c)for c in combinations(range(8),3)]
def independent(data,n):
    count=0
    rows=data.decode('ascii').splitlines()
    for line in rows:
        copies,*book=line.split()
        require(copies.isdecimal()and int(copies)>0 and len(book)==n,'case structure')
        count+=int(copies)
        require(all(len(w)==8 and set(w).issubset('0123')for w in book),'case words')
        packed=[int(w,4)for w in book]
        for m in MASKS:
            require(len({x&m for x in packed})==n,'projection collision')
    return count,len(rows)
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--jobs',type=int,default=1,choices=range(1,7))
    p.add_argument('--bound',type=int,choices=[82,84,88],default=84)
    p.add_argument('--portable',action='store_true')
    p.add_argument('--chunk',type=int,default=120)
    a=p.parse_args()
    require(__debug__ and a.chunk>0,'enable assertions and use a positive chunk size')
    mark=time.monotonic()
    def say(*x):print('seconds',round(time.monotonic()-mark,1),*x,flush=True)
    cases=[(n,(a.bound+3-min(32,n+2))//3)for n in range(a.bound//4+1,33,3)]
    if a.bound==82:cases=[(22,20),(25,19),(28,18),(31,17)]
    for n in range(cases[0][0],33):
        require(any(n>=b and (a.bound+3-n)//3>=t for b,t in cases),'layer coverage')
    say('bound',a.bound,'cases',cases,'jobs',a.jobs)
    meta=ROOT/f'cases{a.bound}.json'
    seen={}
    with TemporaryDirectory(prefix='layers6-')as d,ThreadPoolExecutor(max_workers=a.jobs)as pool:
        tmp=Path(d)
        for name in ['layer','companion']+(['narrow','scarce']if a.bound==82 else []):
            flags=['-O3','-std=c++20','-Wall','-Wextra']+([]if a.portable else ['-march=native'])
            run(os.environ.get('CXX','g++'),*flags,ROOT/(name+'.cpp'),'-o',tmp/name)
        seed=tmp/'seeds.txt'
        out=run(sys.executable,'-I','-B',ROOT/'seed.py',seed)
        require(digest(seed)=='246c1d3fb1eec9b2bfd424549916af98205e9e6a235c58f42fef403db53d3e3f','seed digest')
        print(out.strip(),flush=True)
        h=[6]*32+[7]*7+[8]*6
        def generate(item):
            n,i,kind=item
            part=tmp/f'part{kind}{n}_{i}'
            lines=run(tmp/kind,seed,part,n,i,1,i+1).splitlines()
            require(len(lines)==2 and lines[0].startswith(f'{i} m {h[i]} '),'missing seed '+str(item))
            match=re.fullmatch(r'emitted (\d+) stored (\d+) cpu .*',lines[1])
            require(match is not None,'batch format')
            counts=tuple(map(int,match.groups()))
            require(independent(part.read_bytes(),n)==counts,'case count')
            return i,counts
        def companion(item):
            path,n,m=item
            row=run(tmp/('scarce' if n==21 else 'companion'),path,n,m).splitlines()[-1]
            first='no required heavy section in a companion of size' if n==21 else 'no companion size'
            z=re.fullmatch(fr'{first} {m} alongside {n} records (\d+) represented (\d+) visits (\d+) CPU .*',row)
            require(z is not None,'invalid companion result')
            return tuple(map(int,z.groups()))
        jobs=[(n,m,'layer')for n,m in reversed(cases)]
        if a.bound==82:jobs=[(21,20,'narrow'),(21,20,'layer')]+jobs
        for n,m,kind in jobs:
            idx=[i for i in range(32 if kind=='narrow' else 45)if 4*h[i]>=n]
            say('starting',kind,'first layer',n,'companion target',m)
            saved={}
            for j,(i,v)in enumerate(pool.map(generate,[(n,i,kind)for i in idx]),1):
                saved[i]=v
                if j%4==0 or j==len(idx):say('size',n,'sections',j,'of',len(idx))
            require(sorted(saved)==idx,'section coverage')
            total=sum(x for x,y in saved.values())
            lines=sum(y for x,y in saved.values())
            require(lines>0,'no lists')
            block=b''.join((tmp/f'part{kind}{n}_{i}').read_bytes()for i in idx)
            digest0=sha256(block).hexdigest()
            say('size',n,'represented',total,'rows',lines,'sha256',digest0)
            rows=block.splitlines(keepends=True)
            require(len(rows)==lines and b''.join(rows)==block,'line count')
            if n==cases[0][0] or (n==21 and kind=='layer'):
                path=tmp/'control'
                path.write_bytes(rows[0])
                txt=run(tmp/('scarce' if n==21 else 'companion'),path,n,10 if n==21 else 6,status=1)
                require('COMPANION FOUND at 0'in txt,'positive control')
                say('positive control passed',n,10 if n==21 else 6)
            tasks=[]
            for k in range(0,len(rows),a.chunk):
                pth=tmp/f'partcheck{n}_{k}'
                pth.write_bytes(b''.join(rows[k:k+a.chunk]))
                tasks.append((pth,n,m))
            actual=[0,0,0]
            for t,res in enumerate(pool.map(companion,tasks),1):
                for i,y in enumerate(res):actual[i]+=y
                if t%25==0 or t==len(tasks):say('size',n,'companion batches',t,'of',len(tasks))
            require(actual[:2]==[lines,total],'companion coverage')
            say('excluded pair',n,m,'visits',actual[2])
            seen[str(n) if n!=21 else '21-'+kind]=dict(companion=m,represented=total,rows=lines,visits=actual[2],sha256=digest0)
    # Traversal counts and digests are additional regression checks. The
    # exhaustive searches above use no supplied answers.
    if meta.is_file():
        require(seen==json.loads(meta.read_text(encoding='ascii')),'manifest disagreement')
        say('manifest matched')
    print('SUMMARY',json.dumps(seen,sort_keys=True),flush=True)
    say('FULL REGENERATION PASSED. A_4(9,6) <=',a.bound)
if __name__=='__main__':main()
