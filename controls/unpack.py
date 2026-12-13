"""Use only the matching, previously checked Stage 8 certificates. Never rerun HC."""
import hashlib, csv, io, zipfile, sys
from pathlib import Path
from fractions import Fraction as Q

archives = {
  "gl25": [
    16643806693,
    "51ff49a8baf9899a7819de20fe7ae84a4c56bd5a44f576a39a920ef66c1dd70e"
  ],
  "lines": [
    16643373192,
    "772874bc4f7a1a5bf87932ec6d26d15dba996b938a5fe8cd2163648220266602"
  ],
  "ed": [
    16640595045,
    "6ac91376f8c92683c3ed52e075acd8168c7751006e45ec43ce9cd752dda6b086"
  ],
  "d44": [
    16639971749,
    "1308a3ec9ac4fca64dbe06e2b273876d865d96ca40fb12514bfdd3d1bb9d6488"
  ],
  "d54d": [
    16639576303,
    "f4a4bbcdf155cfcd8cceefbd7767c0a791c9f97b638a27630e172488fe22fa25"
  ],
  "d54a": [
    16639255624,
    "8e4013a97fc0fc87377570eefe653347bb64c7eecbc4088ca992dabb35f68a93"
  ],
  "d54b": [
    16639178463,
    "b22f0e356cff340c08c56e2a90f26d97408bc543f92e010758e64e5b62942728"
  ],
  "d54c": [
    16639112308,
    "32a44f32716e28aa5c8ca714d8b6408c295471183e99b1a69aa6e1f05b880969"
  ]
}
groups = {
    'ed': ['seed1-m3','seed1-m5','seed1-m7','seed4-m3'],
    'lines': ['lines27-green-1','lines27-green-2','gl37','gl24'],
    'gl25':['gl25'], 'd44':['dense4d4'],
}
already={('gl24',50),('dense5d4',541),('dense5d4',688),('dense5d4',894)}

def extract(group, dest, source):
    num,digest=archives[group]
    payload=(source/f"{num}.zip").read_bytes()
    assert hashlib.sha256(payload).hexdigest()==digest
    dest.mkdir(exist_ok=True,parents=True)
    with zipfile.ZipFile(io.BytesIO(payload)) as z:
        files=set(z.namelist())
        for tag in groups.get(group,['dense5d4']):
            roots=Path('stage8/snapshot/inputs',tag,'roots.txt').read_text().splitlines()
            ids=[]
            seen={}
            for i,root in enumerate(roots,1):
                stem=f"{tag}-{i}"
                path=stem+'.tsv'
                if path not in files: continue
                rows=[r for r in csv.DictReader(io.StringIO(z.read(path).decode()),delimiter='\t') if r['policy']=='eager']
                r,s=rows
                assert all(r[k]==s[k] for k in ['N','D','sha256','B','R','W'])
                digest=r['sha256']
                data=z.read(stem+"-eager-"+digest+".wit")
                assert hashlib.sha256(data).hexdigest()==digest
                if (digest,root) in seen: continue
                seen[digest,root]=i
                if (tag,i) in already: continue
                nodes=[l.split() for l in data.decode().splitlines() if l.startswith('N ')]
                times=[Q(int(n[1]),int(n[2])) for n in nodes]
                assert sorted(set(times))==times and times[0]==0 and times[-1]==1
                grid=list(range(len(times)))
                while True:
                    j=next((k for k,(a,b,c) in enumerate(zip(grid,grid[1:],grid[2:])) if 2*times[b]==times[a]+times[c]),None)
                    if j is None: break
                    del grid[j+1]
                assert len(grid)==int(r['N'])+1 and len(times)-len(grid)==int(r['D'])
                assert all(Q(float(1-times[k]))==1-times[k] for k in grid)
                (dest/(stem+'.wit')).write_bytes(data)
                (dest/(stem+'.idx')).write_text(' '.join(str(x+1) for x in grid))
                ids.append(i)
            assert ids,tag
            print(tag,len(ids),len(seen))
            (dest/(tag+'.ids')).write_text(' '.join(map(str,ids)))
if __name__=='__main__':
    extract(sys.argv[1],Path(sys.argv[2]),Path(sys.argv[3]))
