"""Regenerate and check the proposed bound A_4(8,5) <= 96.
All verification uses integer arithmetic and local files. Linux, Python 3.10+,
g++ with C++20 and 128-bit integers. Without --quick all layers are rebuilt.
"""
from pathlib import Path
from hashlib import sha256
from itertools import combinations
from tempfile import TemporaryDirectory
from concurrent.futures import ThreadPoolExecutor
import argparse, os, subprocess, sys, time

HERE=Path(__file__).resolve().parent
SEEDS='9ac2b06380ccdc25a322b4b3f0ab6a037c1c07a9a2e259c806f5e30f2dce8c98'
def require(p,why):
    if not p:raise RuntimeError(why)
def digest(p,expected):
    require(sha256(p.read_bytes()).hexdigest()==expected,p.name+' digest mismatch')
def run(args,expected=0):
    p=subprocess.run(list(map(str,args)),stdout=subprocess.PIPE,stderr=subprocess.STDOUT,text=True)
    require(p.returncode==expected,str(args[:2])+' failed\n'+p.stdout[-500:])
    return p.stdout
def independent(file,n,raw,stored):
    rows=file.read_text(encoding='ascii').splitlines()
    require(len(rows)==stored,'stored count')
    count=0
    for line in rows:
        m,*w=line.split()
        require(m.isdecimal() and int(m)>0 and len(w)==n,'multiplicity or size')
        require(all(len(a)==7 and set(a)<=set('0123')for a in w),'alphabet or length')
        # Distance five exactly means that no three-position projection
        # repeats, including when a word is repeated in the list.
        packed=[int(a,4)for a in w]
        for triple in combinations(range(7),3):
            mask=sum(3<<2*i for i in triple)
            require(len({x&mask for x in packed})==n,'repeated projection')
        count+=int(m)
    require(count==raw,'represented count')

import re, json
from collections import defaultdict
from shutil import copyfile
def main():
    p=argparse.ArgumentParser(description=__doc__)
    p.add_argument('--quick',action='store_true',help='use supplied size-25 lists without establishing completeness')
    p.add_argument('--portable',action='store_true',help='omit native architecture flags')
    p.add_argument('--jobs',type=int,default=1,choices=range(1,7))
    p.add_argument('--chunk',type=int,default=40)
    args=p.parse_args()
    require(__debug__,'python optimization must be off')
    require(args.chunk>=1,'chunk size')
    start=time.monotonic()
    meta=json.loads((HERE/'cases'/'manifest.json').read_text(encoding='ascii'))
    batches=[
        ('large25all','large25',list(range(164,199))),
        ('multi25all','large25',list(range(4))+list(range(4,164,2))+list(range(5,164,2)))]
    batches.extend(('regular25_'+str(i),'balanced',list(range(i,164,4)))for i in range(4))
    require(sorted(batches[1][2])==list(range(164)),'multiple-seven coverage')
    require(sorted(i for _,_,a in batches[2:]for i in a)==list(range(164)),'regular coverage')
    print('Mode', 'archived lists' if args.quick else 'full regeneration','jobs',args.jobs,flush=True)
    def announce(*msg):print('seconds',round(time.monotonic()-start,1),*msg,flush=True)
    with TemporaryDirectory(prefix='proof96-')as d,ThreadPoolExecutor(max_workers=args.jobs)as pool:
        tmp=Path(d)
        flags=['-O3','-std=c++20']+([]if args.portable else ['-march=native'])
        for cpp in ['large25','balanced','grow25','companion']:
            run([os.environ.get('CXX','g++'),*flags,HERE/(cpp+'.cpp'),'-o',tmp/cpp])
        seeds=tmp/'seeds.txt'
        out=run([sys.executable,'-I','-B',HERE/'seed.py',seeds])
        print(out.strip(),flush=True)
        digest(seeds,SEEDS)
        def verifyfile(tag,n):
            a=tmp/(tag+'.dat')
            record=meta[tag]
            digest(a,record['sha256'])
            independent(a,n,record['represented'],record['rows'])
            announce(tag,'represented',record['represented'],'rows',record['rows'],'checked')
        if not args.quick:
            # A whole seed is independent of every other seed, even for output
            # normalization. Concatenation order in each file is fixed above.
            tasks=[(tag,cpp,i)for tag,cpp,A in batches for i in A]
            tasks.sort(key=lambda r:(r[2],r[0]))
            done=defaultdict(int)
            def generate(task):
                tag,cpp,i=task
                path=tmp/(tag+'-'+str(i)+'.dat')
                lines=run([tmp/cpp,seeds,path,25,i,1,i+1]).splitlines()
                require(len(lines)==2 and ' m ' in lines[0] and
                        lines[0].split(' m ')[0].split()[-1]==str(i),'missing seed '+str(i))
                match=re.match(r'emitted (\d+) stored (\d+) cpu ',lines[-1])
                require(match is not None,'batch format')
                raw,n=map(int,match.groups())
                independent(path,25,raw,n)
                return tag,i
            for u,(tag,i) in enumerate(pool.map(generate,tasks),1):
                done[tag]+=1
                if u%10==0 or u==len(tasks):announce('completed seeds',u,'of',len(tasks))
        for tag,_,A in batches:
            path=tmp/(tag+'.dat')
            if args.quick:copyfile(HERE/'cases'/path.name,path)
            else:
                require(done[tag]==len(A),'coverage '+tag)
                path.write_bytes(b''.join((tmp/(tag+'-'+str(i)+'.dat')).read_bytes()for i in A))
            verifyfile(tag,25)
        growth=run([tmp/'grow25',tmp/'large25all.dat',tmp/'multi25all.dat',tmp/'grown28.dat',tmp/'grown29.dat'])
        print(growth.strip(),flush=True)
        require(growth.splitlines()==meta['growth'],'growth traversal')
        for i in (28,29):verifyfile('grown'+str(i),i)
        # Two controls exercise both an easy nonempty case and a case
        # at the next threshold that must not be excluded.
        for tag,n,m in [('large25all',25,6),('grown29',29,21)]:
            probe=run([tmp/'companion',tmp/(tag+'.dat'),n,m],expected=1)
            require('COMPANION FOUND' in probe,'positive control failed')
            announce('positive control',n,m,probe.splitlines()[-1])
        tasks=[]
        for tag,n,m in [(q[0],25,24)for q in batches]+[('grown28',28,23),('grown29',29,22)]:
            rows=(tmp/(tag+'.dat')).read_bytes().splitlines(keepends=True)
            for i in range(0,len(rows),args.chunk):
                path=tmp/(tag+'-test-'+str(i)+'.dat')
                path.write_bytes(b''.join(rows[i:i+args.chunk]))
                tasks.append((path,tag,n,m))
        # Work on the most expensive section sizes first.
        tasks.sort(key=lambda t:(t[2],t[1]!='multi25all',t[0].name))
        total=defaultdict(lambda:[0,0,0])
        def checkmate(task):
            path,tag,n,m=task
            line=run([tmp/'companion',path,n,m]).splitlines()[-1]
            z=re.match(fr'no companion size {m} alongside {n} records (\d+) represented (\d+) visits (\d+) CPU ',line)
            require(z is not None,'invalid companion output')
            return tag,list(map(int,z.groups()))
        for t,(tag,v)in enumerate(pool.map(checkmate,tasks),1):
            for i in range(3):total[tag][i]+=v[i]
            if t%25==0 or t==len(tasks):announce('companion batches',t,'of',len(tasks))
        for tag in sorted(k for k in meta if k!='growth'):
            found=total[tag]
            target=meta[tag]
            require(found[:2]==[target['rows'],target['represented']],'incomplete companion test '+tag)
            print(tag,'rows',found[0],'represented',found[1],'visits',found[2],flush=True)
            if 'visits'in target:require(found[2]==target['visits'],'traversal count '+tag)
    if args.quick:announce('ARCHIVED LIST CHECKS PASSED. A full run is required for completeness.')
    else:announce('FULL REGENERATION PASSED. The three exclusions give A_4(8,5) <= 96.')
if __name__=='__main__':main()
