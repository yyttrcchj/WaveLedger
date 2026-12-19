"""Physical-field replay and explicit atom-pair tracking for trusted local manifests."""
import argparse
import json
import math
from pathlib import Path
from .provenance import verify_manifest

CHARGES = {"adch", "hirshfeld", "cm5"}
BCP = {"rho":1e-7, "laplacian":1e-6, "G_au":1e-7, "V_au":1e-7,
       "H_au":1e-7, "ELF":1e-6, "LOL":1e-6, "signed_rho_au":1e-7}


def read(path):
    check = verify_manifest(path)
    if not check["ok"]:
        raise ValueError("manifest verification failed: " + str(check["errors"])[:400])
    m = json.loads(Path(path).read_text(encoding="utf8"))
    if m["result"]["status"] != "success" or m["result"]["summary"].get("complete") is False:
        raise ValueError("previous task failed")
    return m


def pair_row(summary, pair):
    pair = sorted(pair)
    if len(pair)!=2 or pair[0]<1 or pair[0]==pair[1]:
        raise ValueError("two distinct 1-based indices required")
    rows = [r for r in summary["critical_points"] if r["type"]=="(3,-1)"
            and sorted(r.get("atom_pair") or []) == pair]
    if len(rows) <= 1 and any(r['type']=='(3,-1)' and len(r.get('atom_pair') or []) != 2
                              for r in summary['critical_points']):
        return {"status":"unknown_connectivity"}
    if len(rows)!=1:
        return {"status":"absent" if not rows else "ambiguous","matches":len(rows)}
    r = rows[0]
    data = {k:r.get(k) for k in BCP}
    if not all(v is not None and math.isfinite(v) for v in data.values()):
        return {"status":"incomplete","values":data}
    return {"status":"matched","cp_index":r["index"],"pair":pair,"values":data,
            "xyz_bohr":r.get("coordinates_bohr"),"hessian_au":r.get("hessian_eigenvalues_au"),
            "H_minus_GV_au":data["H_au"]-(data["G_au"]+data["V_au"])}


def evidence_hashes(manifest):
    return {key: record["sha256"] for key, record in manifest.get("upstream_files", {}).items()}


def charge_panel(manifests, indices):
    """Compare a labelled subset of atoms using one final charge table per method."""
    if not indices or min(indices) < 1 or len(set(indices)) != len(indices):
        raise ValueError("provide unique positive atom indices")
    methods = [item["task"]["analysis"] for item in manifests]
    if len(methods) != len(CHARGES) or set(methods) != CHARGES:
        raise ValueError("one ADCH, one Hirshfeld and one CM5 manifest required")
    reference = manifests[0]
    elements = reference["input"]["metadata"]["elements"]
    if max(indices) > len(elements):
        raise ValueError("index outside input")
    totals = {}
    for method, item in zip(methods, manifests):
        if (item["input"]["sha256"] != reference["input"]["sha256"]
                or item["settings_sha256"] != reference["settings_sha256"]
                or item["software"]["binary_sha256"] != reference["software"]["binary_sha256"]
                or evidence_hashes(item) != evidence_hashes(reference)
                or any(item["task"][key] != reference["task"][key] for key in ("threads", "parameters"))):
            raise ValueError("different inputs, evidence or execution settings")
        atoms = item["result"]["summary"]["atoms"]
        if ([atom["element"] for atom in atoms] != elements
                or any(atom["index"] != index or not math.isfinite(atom["charge"])
                       for index, atom in enumerate(atoms, 1))):
            raise ValueError("inconsistent atom labels or charges")
        totals[method] = math.fsum(atoms[index - 1]["charge"] for index in indices)
    lower, upper = min(totals.values()), max(totals.values())
    return {"ok": True, "input_sha256": reference["input"]["sha256"], "indices": indices,
            "charge_e": totals, "range_e": upper - lower, "opposite_signs": lower < 0 < upper}


def track(manifests, pair):
    points = []
    previous = None
    for path in manifests:
        manifest = read(path)
        if manifest["task"]["analysis"] != "aim":
            raise ValueError("AIM manifests required")
        elements = manifest["input"]["metadata"]["elements"]
        if not elements or max(pair) > len(elements) or (previous is not None and elements != previous):
            raise ValueError("check pair indices and ordered element sequence")
        previous = elements
        points.append(dict(path=str(path), input_sha256=manifest["input"]["sha256"],
                           **pair_row(manifest["result"]["summary"], pair)))
    return {"points": points, "ok": bool(points) and all(point["status"] == "matched" for point in points)}


def compare(a,b):
    """Same input and settings. Compare scientific records, independently of file order."""
    for k in ("analysis","parameters","threads"):
        if a["task"][k]!=b["task"][k]:
            raise ValueError("different task "+k)
    if a["input"]["sha256"]!=b["input"]["sha256"]:
        raise ValueError("different wavefunctions")
    if evidence_hashes(a) != evidence_hashes(b):
        raise ValueError("different upstream evidence")
    if not a.get("settings_sha256") or a["settings_sha256"]!=b.get("settings_sha256"):
        raise ValueError("different or missing settings")
    method=a["task"]["analysis"]
    s,t=[m["result"]["summary"] for m in (a,b)]
    rows=[]
    def field(label,x,y,tol):
        if not all(isinstance(v,(float,int)) and math.isfinite(v) for v in (x,y)):
            raise ValueError("missing or invalid "+label)
        rows.append(dict(field=label,old=x,new=y,delta=abs(x-y),tolerance=tol,ok=abs(x-y)<=tol))
    def match_points(left,right,kind,keys):
        if len(left)!=len(right) or not left:
            raise ValueError("missing or different point count")
        used=set()
        for i,p in enumerate(left):
            candidates=[(j,q) for j,q in enumerate(right) if kind(p)==kind(q)
                        and math.dist(p["coordinates_bohr"],q["coordinates_bohr"])<=1e-4]
            if len(candidates)!=1 or candidates[0][0] in used:
                raise ValueError(f"absent or ambiguous point {i+1}")
            j,q=candidates[0]
            used.add(j)
            label=f"{kind(p)}@{i+1}"
            for k,(x,y) in enumerate(zip(p["coordinates_bohr"],q["coordinates_bohr"])):
                field(f"{label}.bohr{k}",x,y,1e-4)
            for key,tol in keys.items():
                field(label+"."+key,p.get(key),q.get(key),tol)
    if method in CHARGES:
        if not s["atoms"] or len(s["atoms"])!=len(t["atoms"]):
            raise ValueError("different atom count")
        for i,(p,q) in enumerate(zip(s["atoms"],t["atoms"]),1):
            if p["index"]!=i or q["index"]!=i or p["element"]!=q["element"]:
                raise ValueError("different atom identity")
            field(str(i)+".charge_e",p["charge"],q["charge"],1e-7)
    elif method=="aim":
        match_points(s["critical_points"],t["critical_points"],
                     lambda r:(r["type"],tuple(sorted(r.get("atom_pair") or []))),BCP)
    elif method=="esp":
        match_points(s["extrema"],t["extrema"],lambda r:r["kind"],{"value_kcal_mol":1e-4})
        field("surface_area_angstrom2",s.get("surface_area_angstrom2"),t.get("surface_area_angstrom2"),1e-4)
    else:
        raise ValueError("unsupported analysis")
    return {"ok":bool(rows) and all(x["ok"] for x in rows),"analysis":method,"checks":rows,
            "same_binary":a["software"]["binary_sha256"]==b["software"]["binary_sha256"]}


def main():
    ap=argparse.ArgumentParser(description=__doc__)
    sub=ap.add_subparsers(dest="action",required=True)
    c=sub.add_parser("compare")
    c.add_argument("old")
    c.add_argument("new")
    r=sub.add_parser("replay")
    r.add_argument("manifest")
    r.add_argument("--output-dir",required=True)
    t=sub.add_parser("track")
    t.add_argument("pair",nargs=2,type=int)
    t.add_argument("manifests",nargs="+")
    panel = sub.add_parser("charges")
    panel.add_argument("manifests", nargs=3)
    panel.add_argument("--atoms", nargs="+", type=int, required=True)
    series = sub.add_parser("series", help="verify angular scan against a separate plan")
    series.add_argument("plan")
    series.add_argument("records")
    args=ap.parse_args()
    try:
        if args.action=="series":
            from .series import from_files
            d=from_files(args.plan, args.records)
        elif args.action=="track":
            d=track(args.manifests, args.pair)
        elif args.action=="charges":
            d=charge_panel([read(path) for path in args.manifests], args.atoms)
        elif args.action=="compare":
            d=compare(read(args.old),read(args.new))
        else:
            from .cli import _replay
            old=read(args.manifest)
            result,code=_replay(args)
            if code:
                raise ValueError(str(result)[:400])
            d=compare(old,read(result["manifest_path"]))
            d["manifest"]=result["manifest_path"]
            d["ok"]=d["ok"] and d["same_binary"]
    except (OSError,ValueError,TypeError,KeyError,IndexError,AttributeError,OverflowError) as e:
        d={"ok":False,"error":str(e)}
    print(json.dumps(d,allow_nan=False))
    return 0 if d["ok"] else 1


if __name__=="__main__":
    raise SystemExit(main())
