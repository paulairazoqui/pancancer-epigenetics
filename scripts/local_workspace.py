"""Prepare an exclusive NTFS workspace. No links to the original checkout."""
import csv, hashlib, json, os, sys, shutil, stat
from pathlib import Path


def local(path):
    p=Path(path)
    if (not p.is_absolute() or p.resolve()!=p or '..' in p.parts or str(p).startswith('\\\\')
            or any(v.casefold().startswith('onedrive') for v in p.parts)):
        raise ValueError(f"Nonlocal or aliased path {path}")
    return p


def member(root,relative):
    path=root/relative
    if path.resolve()!=path or not path.is_relative_to(root) or '..' in path.parts or ':' in str(relative):
        raise ValueError("Path outside workspace")
    return path


def sha(path):
    with path.open('rb') as stream:
        return hashlib.file_digest(stream,'sha256').hexdigest()


def copy_one(src,dst,pin,md5=None):
    if src.resolve(strict=True)!=src or dst.resolve()!=dst or not src.is_file():
        raise ValueError("Invalid copy source or destination")
    dst.parent.mkdir(parents=True,exist_ok=True)
    h=hashlib.sha256()
    m=hashlib.md5() if md5 else None
    with src.open('rb') as f, dst.open('xb') as g:
        while block:=f.read(2**20):
            g.write(block)
            h.update(block)
            if m:m.update(block)
    if (pin and h.hexdigest()!=pin) or (m and m.hexdigest()!=md5.lower()) or sha(dst)!=h.hexdigest():
        raise ValueError(f"Copy identity mismatch {src}")
    return h.hexdigest()


def check_shared(home,shared,lease,stack):
    for name in shared:
        p=member(home/"archive",name)
        if p.stat().st_nlink!=1:
            raise ValueError("Unexpected link")
        stack.enter_context(lease(p))


def payloads(base,manifest,info):
    with member(base,manifest).open(encoding="utf-8-sig") as stream:
        rows=list(csv.DictReader(stream,delimiter='\t'))
    if len(rows)!=info['count'] or sum(int(r['size']) for r in rows)!=info['bytes']:
        raise ValueError("Changed manifest")
    for r in rows:
        if any(Path(v).name!=v or v in ('','.','..') for v in (r['id'],r['filename'])):
            raise ValueError("Untrusted payload name")
        name='/'.join([info['folder'],r['id'],r['filename']])
        yield name,r['md5']


def prepare(package,source,home,create):
    local(package)
    local(home)
    if (home.exists() or source.resolve(strict=True)!=source or home.is_relative_to(source)
            or home.is_relative_to(package) or not home.parent.is_dir()):
        raise ValueError("Use a fresh disjoint local directory with an existing parent")
    data=json.loads((package/'resources.json').read_bytes())
    delta=json.loads((package/'evidence/replay.json').read_bytes())['files']
    changes={k:v['candidate'] for k,v in delta.items()}
    for n,h in (data['base']|data['history']).items():
        if sha(member(source,n))!=h:raise ValueError(f"Original bytes changed {n}")
    for n,h in changes.items():
        if sha(member(package/'candidate',n))!=h:raise ValueError(f"Wrong candidate {n}")
    for n in data['common']:
        if not member(source,n).is_file():raise ValueError(f"Missing {n}")
    for n,x in data['payloads'].items():
        for name,_ in payloads(source,n,x):
            if not member(source,name).is_file():raise ValueError(f"Missing {name}")
    size=data['bytes']
    needed=(2*size['shared_files']+size['inherited_payloads']+size['history']+
            3*size['private_source']+2*(size['later_payloads']+size['successor_runtime']+size['prior_suffix']))
    free=shutil.disk_usage(home.parent).free
    print(json.dumps(dict(estimated_floor=needed,free=free,large_payload_content_verified=False)))
    if free<needed:raise OSError("Insufficient storage")
    if not create:return
    home.mkdir()
    archive=home/'archive'
    roots=[home/'primary',home/'strict']
    for n,h in (data['base']|data['history']).items():
        copy_one(member(source,n),member(archive,n),h)
    for root in roots:
        for n,h in (data['base']|changes).items():
            src=package/'candidate' if n in changes else archive
            copy_one(member(src,n),member(root,n),h)
        (root/'data/interim/definitive_runs').mkdir(exist_ok=True,parents=True)
    shared={}
    for n,h in data['common'].items():
        a,b=[member(root,n) for root in roots]
        copy_one(member(source,n),a,h)
        copy_one(a,b,h)
    for n,x in data['payloads'].items():
        for name,md5 in payloads(archive,n,x):
            src=member(source,name)
            if x['n'] in data['prefix']:
                dst=member(archive,name)
                shared[name]=copy_one(src,dst,None,md5)
                # Suffix notebooks never consume these raw members directly.
            else:
                a,b=[member(root,name) for root in roots]
                pin=copy_one(src,a,None,md5)
                copy_one(a,b,pin)
    for n,h in data["history"].items():
        if sha(member(source,n))!=h:raise ValueError("Changed predecessor")
    with (home/'layout.json').open('x') as stream:
        json.dump(dict(source=str(source),shared=shared,common=data["common"],annotations=data["annotations"],
                       history=data["history"],candidate=data['base']|changes),stream,sort_keys=True)


if __name__=="__main__":
    action,package,source,home=sys.argv[1:]
    if action not in ('Preflight','Prepare'):raise ValueError(action)
    prepare(Path(package),Path(source),Path(home),action=='Prepare')

