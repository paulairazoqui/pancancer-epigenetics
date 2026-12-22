"""Local Windows linked controller. No default owner, timestamps or trust values."""
from pathlib import Path
from contextlib import ExitStack
from datetime import datetime, timezone
import os,sys,re,json,nbformat
from . import execution_runner as e, runtime_identity as rt, r_launcher as rl
from . import continuation as ep, prefix_review as pr, run_policy as rp, branch_evidence as be
from .current_evidence import identity
from .utils.file_checks import read_guard,lease

RUN="definitive-02"
DIR=Path("data/interim/definitive_runs")
PLAN="config/definitive_execution.json"
APPROVAL="config/runtime_approval.json"


def require(ok,reason):
    if not ok: raise ValueError(reason)


def runner(root,cls=ep.Epoch):
    return cls(root,e.read_json(root/PLAN),root/DIR,RUN)


class Archive(e.Runner):
    """Immutable evidence. No legacy start, publication or grants."""
    def save(self):
        raise PermissionError("Historical record is read only")

    def run(self,**kwargs):
        raise PermissionError("Historical record is read only")

    def fingerprint(self,relative):
        name=Path(relative).as_posix()
        if name not in self.common:
            return super().fingerprint(relative)
        from scripts.local_workspace import member
        path=member(self.root.parent/"primary",name)
        require(path.stat().st_nlink==1 and name.startswith("data/"),"Unexpected input alias")
        if self.leases is not None:self.leases.enter_context(lease(path))
        digest=e.calculate_sha256(path)
        require(digest==self.common[name],"Changed shared resource")
        return dict(size_bytes=path.stat().st_size,sha256=digest)

    def check_controller(self, expected):
        rt.authenticate(pr.relocated(expected,self.src,False),rt.observe())


def check_archive(root,layout,src):
    old=runner(root,Archive)
    old.src=str(src)
    old.common=layout["common"]
    old.policy_pin=layout["history"][(DIR/RUN).with_suffix(".policy.json").as_posix()]
    old.open()
    require(old.order[:13]==list(map(str,[*range(100,107),*range(200,206)])) and len(old.order)==52,
            "Unexpected predecessor sequence")
    return old


def observe(r,layout,folder=None):
    folder=folder or r.root/"observations"
    folder.mkdir()
    ctrl=rt.observe()
    path=folder/"metadata.ipynb"
    kernel=folder/"kernel.json"
    code=("from pancancer_epigenetics import execution_runner as e, runtime_identity as rt\n"
          "from pathlib import Path\n"
          f"if e.PROJECT_ROOT!=Path({str(r.root)!r}): raise ValueError('Kernel source')\n"
          f"e.write_json(Path({str(kernel)!r}),rt.observe(kernel=True))")
    if r.plan.get("fresh_execution"):
        code="from pancancer_epigenetics import method205, fresh_resources\n"+code
    nbformat.write(nbformat.v4.new_notebook(cells=[nbformat.v4.new_code_cell(code)]),path)
    e.supervised_execution(path,r.root,dict(os.environ))
    observations=dict(controller=ctrl,kernel=e.read_json(kernel))
    for n in rl.SCRIPTS:
        target=folder/(n+'.json')
        rl.invoke(r.root,n,probe=target)
        observations[n]=e.read_json(target)
    ep.append(folder/"complete.json",dict(observations=observations,inventory=identity(ep.inventory(r)),
                  sources=rp.scope(r)["sources"],layout=identity(layout)))


def freeze(r,layout,folder=None):
    observed=e.read_json((folder or r.root/"observations")/"complete.json")
    inv=ep.inventory(r)
    sources=rp.scope(r)["sources"]
    require(observed["inventory"]==identity(inv) and observed["sources"]==sources
            and observed["layout"]==identity(layout),"Probe context changed")
    data=observed["observations"]
    rt.authenticate(data["controller"],rt.observe())
    manifest=dict(schema_version=1,implementation_sha256=rt.digest(inv["implementation"]),
                  method_sha256=rt.digest(inv["method"]),stages={})
    stages=manifest["stages"]
    for n in r.order:
        cells=e.read_notebook(r.root/r.paths[n]).cells
        lines='\n'.join(c.source for c in cells if c.cell_type=="code").splitlines()
        refs=sorted(set(line.strip() for line in lines if len(line)<200 and
                 re.match(r'^\s*[\w.]*?(?:seed|random_state|bit_generator|rng_algorithm)\w*\s*=(?!=)',line,re.I)))
        stages[n]=dict(controller=data['controller'],kernel=data['kernel'],
              annotations=layout["annotations"].get(n,{}),
              rng=dict(source=sources[n],declarations=refs,implementation=manifest["implementation_sha256"],
                       policy="Preserve the exact notebook and imported implementation RNG, seeds and numerical settings. No override."))
    stages['205-hg19']=dict(annotations=layout['annotations']['205-hg19'],rng=dict(role="R annotation exporter only"))
    for n,relative in rl.SCRIPTS.items():
        s=data[n]['snapshot']
        exe,env=rl.resolve(n,r.root)
        require(s['stage']==n and Path(s['launcher'])==exe and
                s['locations_sha256']==env['PANCANCER_R_LOCATIONS_SHA256'],"R context changed")
        files=dict(s['native'])
        for pkg in s['installed'].values():files.update(pkg['files'])
        for item in (s["resources"] or {}).values():require(e.calculate_sha256(Path(item['path']))==item["sha256"],"Changed R resource")
        for p,h in files.items():require(e.calculate_sha256(Path(p))==h,"Changed R file")
        scripts={Path(p).name:inv["implementation"][p] for p in ('scripts/'+relative,'scripts/r/runtime_identity.R')}
        stages[n]['r']=dict({k:s[k] for k in ('launcher','launcher_sha256','locations_sha256','software')},
                           files=files,scripts=scripts,sha256=data[n]['sha256'])
        stages[n]['rng']['R']=s['rng']
    if folder is not None:
        return manifest
    target=r.root/APPROVAL
    require(not r.plan.get("runtime_approval_sha256"),"Already frozen")
    ep.append(target,manifest)
    plan=dict(r.plan,runtime_approval_sha256=e.calculate_sha256(target),branch=r.root.name)
    e.write_json(r.root/PLAN,plan)
    print("Inactive runtime",plan["runtime_approval_sha256"])


def primary_source(home,old,review,stack):
    primary=runner(home/"primary")
    path=home/"primary.review.json"
    require(e.calculate_sha256(path)==review,"Primary review not pinned")
    packet=e.read_json(path)
    link=packet["link"]
    require(link["root"]==str(primary.root),"Wrong primary path")
    stack.enter_context(ep.exclusive(primary.directory.with_suffix(".writer")))
    primary.old=old
    primary.link_path=primary.directory.with_suffix(".transition.json")
    primary.link_pin=identity(link)
    primary.link=link
    primary.witness=ep.isolated(link["witness"])
    primary.new_policy=rp.bind(primary,identity(packet["policy"]))
    primary.open()
    primary.authority()
    require(primary.new_policy["layout"]==identity(e.read_json(home/"layout.json"))
            and primary.new_policy["predecessor_directory"]==str(old.directory)
            and primary.new_policy["predecessor"]==old.policy_pin,"Primary layout differs")
    primary.inherited=tuple(old.order[:12])
    primary.verify_inheritance()
    require(primary.plan["branch"]=="primary" and primary.order==old.order and
            link["new_inventory"]==identity(ep.inventory(primary)) and
            link["state"]==e.calculate_sha256(old.record),"Primary parent changed")
    # Source is read-only. Check its controller in the strict process with only the
    # exact local first-party path changed, preserving all remaining fields.
    def controller(expected):
        from copy import deepcopy
        observed=deepcopy(expected)
        src=str(primary.root/"src")
        require(observed["environment"]["PYTHONPATH"]==src and observed["import_path"][1]==src,"Wrong primary source")
        observed["environment"]["PYTHONPATH"]=old.src
        observed["import_path"][1]=old.src
        rt.authenticate(observed,rt.observe())
    primary.check_controller=controller
    matched=be.export(primary)
    return dict(directory=str(primary.directory),pin=primary.policy_pin,packet=identity(matched)),matched


def propose(r,old,layout,owner,issued,expires,witness,primary=None):
    prior=rp.read_policy(old.directory,old.policy_pin)
    source=Path(layout["source"])/DIR/RUN
    require(rp.read_policy(source,old.policy_pin)==prior,"Original policy changed")
    require(owner==prior["owner"] and owner.strip() and
        datetime.fromisoformat(issued)<datetime.fromisoformat(expires)<=datetime.fromisoformat(prior["expires"]),
        "Invalid owner or dates")
    require(r.order==old.order and r.plan["branch"]==r.root.name and
            e.calculate_sha256(r.root/APPROVAL)==r.plan["runtime_approval_sha256"],"Wrong plan or runtime")
    state=layout["history"][(DIR/RUN/"state.json").as_posix()]
    origin=pr.inspect(old,"205",state)
    scope=rp.scope(r)
    policy=dict(schema=1,run=RUN,owner=owner,issued=issued,expires=expires,scope=scope,
                current_methods=r.plan["current_methods"],predecessor=old.policy_pin,
                predecessor_directory=str(old.directory),authority_source=str(source),layout=identity(layout))
    if primary:policy["primary_authority"]=primary
    require((r.plan["branch"]=="strict")==bool(primary),"Missing or foreign primary")
    from .method205 import authorize
    authorize(policy,r.plan)
    target=dict(run=RUN,order=r.order,policy=identity(policy),scope=dict(raw=scope["raw"],policy_parent=old.policy_pin))
    a,b=ep.inventory(old),ep.inventory(r)
    r.policy_pin=identity(policy)
    r.state=dict(notebooks={n:old.state["notebooks"][n] for n in origin["prefix"]})
    artifacts,raw=r.registries()
    graph=r.graph(artifacts)
    original=old.graph(old.registries()[0])
    prep={}
    for n,row in r.state["notebooks"].items():
        attempt,=row["attempts"]
        require(r.paths[n]==old.paths[n] and r.spec(n)==old.spec(n) and original[n]==graph[n]
                and (int(n) in r.plan["reviews"])==(int(n) in old.plan["reviews"])
                and r.outputs(n,graph,attempt)==attempt["result"],"Changed inherited graph "+n)
        prep[n]=attempt["accepted"],r.prepare(n,graph,artifacts,raw)[1]
    left,right=[p["settings"]["runtime"] for p in prep["100"]]
    changes={k:[left[k],right[k]] for k in ("implementation","method","approval") if left[k]!=right[k]}
    link=dict(state=state,root=str(r.root),directory=str(r.directory),witness=str(witness),
              predecessor=old.policy_pin,successor=identity(policy),old_inventory=identity(a),
              new_inventory=identity(b),diff=ep.changes(a,b),changes=changes,relocated_src=old.src,
              authority_source=str(source),**{'from':identity(origin),'to':identity(target)})
    pr.plan(origin,target,link,identity(link),prep)
    return dict(link=link,policy=policy)



def bind_inputs(roots,layout):
    # A single physical archive, deny-write leased by check_shared, one controller session.
    archive=roots[0].root
    from hashlib import md5,sha256
    import csv,io
    pins={}
    shared=layout["shared"]
    def protect(r):
        original=r.payload_identity
        def payload(manifest,directory,*,staged=False):
            if staged or directory not in ("data/raw/tcga/star_counts","data/raw/tcga/methylation"):
                return original(manifest,directory,staged=staged)
            with read_guard(r.root/manifest) as stream:
                raw=stream.read()
            fp=dict(size_bytes=len(raw),sha256=sha256(raw).hexdigest())
            require(r.fingerprint(manifest)==fp,"Changed manifest")
            members=[]
            for row in csv.DictReader(io.StringIO(raw.decode("utf-8-sig")),delimiter="\t"):
                name='/'.join((directory,row['id'],row['filename']))
                p=archive/name
                require(name in shared and p.resolve()==p and p.is_relative_to(archive/directory),"Unprotected member")
                st=p.stat()
                if name not in pins:
                    h,m=sha256(),md5(usedforsecurity=False)
                    with read_guard(p) as f:
                        while block:=f.read(2**20):
                            h.update(block)
                            m.update(block)
                    pins[name]=(st,h.hexdigest(),m.hexdigest())
                original_stat,digest,provider=pins[name]
                require(os.path.samestat(st,original_stat) and st.st_size==int(row["size"])
                        and provider==row["md5"].lower() and digest==shared[name],"Invalid payload")
                members.append([row['id'],row['filename'],row['md5'],st.st_size,digest])
            require(members and len({v[0] for v in members})==len(members),"Incomplete inventory")
            return dict(manifest=fp,count=len(members),inventory=e.digest(members))
        r.payload_identity=payload
    for r in roots:protect(r)


def activate(r,review,matched):
    # Interrupted activation may finish only the exact reviewed set. No overwrite.
    names=[(".transition.json",review["link"])]
    if matched is not None:names.append((".matched.json",matched))
    names.append((".policy.json",review["policy"]))
    for suffix,body in names:
        path=r.directory.with_suffix(suffix)
        if path.exists():
            require(e.calculate_sha256(path)==identity(body),"Conflicting activation")
        else:ep.append(path,body)
    rp.bind(r,identity(review["policy"]))


def main():
    from scripts.local_workspace import local,check_shared
    action,workspace,branch,witness_dir,owner,issued,expires,pin,primary_pin=sys.argv[1:]
    home=local(workspace)
    root=local(home/branch)
    require(branch in ("primary","strict") and e.PROJECT_ROOT==root==Path.cwd()
            and rp.PIN not in os.environ,"Unexpected controller context")
    with ExitStack() as stack:
        stack.enter_context(ep.exclusive(home/"controller.lock"))
        stack.enter_context(read_guard(home/"layout.json"))
        layout=e.read_json(home/"layout.json")
        r=runner(root)
        old=check_archive(local(home/"archive"),layout,root/"src")
        require(e.calculate_sha256(old.record)==layout['history'][(DIR/RUN/'state.json').as_posix()],
                "Predecessor changed")
        for name,h in layout["history"].items():
            require(e.calculate_sha256(old.root/name)==h,"Changed archive "+name)
        if action in ("Observe","Freeze","Render","Verify","Activate","Start"):
            for name,h in layout["candidate"].items():
                if name==PLAN and action not in ("Observe","Freeze"):continue
                require(e.calculate_sha256(root/name)==h,"Changed candidate "+name)
        if action=="Observe":return observe(r,layout)
        if action=="Freeze":return freeze(r,layout)
        witness_base=local(witness_dir)
        require(witness_base.is_dir() and not home.is_relative_to(witness_base)
                and not witness_base.is_relative_to(home),"Independent witness directory required")
        witness=local(witness_base/(RUN+"-"+branch))
        check_shared(home,layout["shared"],lease,stack)
        bind_inputs((old,r),layout)
        stack.enter_context(e._lock_artifact_registry(r.directory.parent/"runner"))
        require(not next(r.directory.parent.glob(f"*/{e.runner_recovery.JOURNAL}"),None),"Pending recovery")
        path=home/(branch+".review.json")
        if action!="Render":
            stack.enter_context(read_guard(path))
            require(e.calculate_sha256(path)==pin,"Missing independent owner review digest")
            review=e.read_json(path)
            policy=review["policy"]
            require(identity(review)==pin and policy["layout"]==identity(layout)
                    and review["link"]["witness"]==str(witness),"Foreign review or workspace")
            owner,issued,expires=(policy[k] for k in ("owner","issued","expires"))
        primary,matched=(primary_source(home,old,primary_pin,stack) if branch=="strict" else (None,None))
        if action in ("Render","Verify","Activate"):
            require(not r.directory.exists() and not witness.exists(),"Epoch already exists")
            proposal=propose(r,old,layout,owner,issued,expires,witness,primary)
            if action=="Render":
                ep.append(path,proposal)
                print("Inactive proposal",path)
                return
            require(proposal==review,"Review no longer matches")
            if action=="Activate":
                require(datetime.fromisoformat(issued)<=datetime.now(timezone.utc)<datetime.fromisoformat(expires),
                        "Inactive time window")
                activate(r,review,matched)
            print(action,"verified")
            return
        require(action in ("Start","Resume") and policy.get("primary_authority")==primary,
                "Wrong primary authority")
        if matched is not None:
            require(e.calculate_sha256(r.directory.with_suffix(".matched.json"))==identity(matched),
                    "Changed matched packet")
        r.progress=lambda message:print(message,flush=True)
        with ep.linked(old,r,r.directory.with_suffix(".transition.json"),identity(review["link"]),
                       witness,identity(policy),create=action=="Start"):
            r.run()

