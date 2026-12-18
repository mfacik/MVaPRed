import csv
import gzip
import json
import sys
import hashlib
import shutil
import zipfile
from pathlib import Path

import numpy as np
from scipy.special import expit

ROOT = Path.cwd()
SRC = ROOT / "scripts/master_benchmark_region_report_v1"
sys.path.insert(0, str(SRC))

from models import binary_metrics, beta_apply, clip, rank_parts

OUT = Path(sys.argv[1])
OUT.mkdir(parents=True, exist_ok=True)

BASE = ROOT / (
    "data/derived/master_benchmark_primary_split_v1/"
    "20261217T094019812714Z/datasets"
)

VUS = ROOT / (
    "output/audits/vus_reclassification_v1/"
    "20261218T200521Z/VUS_RECLASSIFIED_FULL.tsv.gz"
)

MASTER = BASE / "groups/D_ALL_MISSENSE.tsv.gz"
MEMBERS = BASE / "group_membership.tsv.gz"

def read(p):
    with gzip.open(p, "rt") as f:
        yield from csv.DictReader(f, delimiter="\t")

def key(r):
    return tuple(r[k] for k in ("chr","pos","ref","alt"))

def require(ok, msg):
    if not ok:
        raise RuntimeError(msg)

def sha(p):
    h = hashlib.sha256()
    with open(p,"rb") as f:
        for b in iter(lambda:f.read(1048576),b""):
            h.update(b)
    return h.hexdigest()

def numeric(v):
    try:
        x = float(v)
        return x if np.isfinite(x) else np.nan
    except (ValueError,TypeError):
        return np.nan

vus = {key(r):r for r in read(VUS)}
require(len(vus)==15509,"VUS denominator mismatch")

master = {}
for r in read(MASTER):
    k = key(r)
    if k in vus:
        require(k not in master,"Duplicate MASTER allele")
        require(r["label"]==vus[k]["current_label"],"Label drift")
        require(r["group_id"]==vus[k]["group_id"],"Group drift")
        master[k]=r

require(len(master)==len(vus),"MASTER join incomplete")

bkeys=set()
bgroups=set()

for r in read(MEMBERS):
    if r["dataset"].startswith("B_DEVELOPMENT"):
        bkeys.add(key(r))
        bgroups.add(r["group_id"])

require(len(bkeys)>=35807,"B membership incomplete")
require(len(bgroups)>=5957,"B groups incomplete")

keys=sorted(vus)
rows=[master[k] for k in keys]

y=np.array([int(r["label"] in ("LP","P")) for r in rows])

disjoint=np.array([
    k not in bkeys
    and bool(r["group_id"])
    and r["group_id"] not in bgroups
    for k,r in zip(keys,rows)
])

screened=disjoint & np.array([
    r["prior_exposure_assessed_exact_context"]=="1"
    and json.loads(r["variant_exposure_reasons"])==[]
    and all(r[f]=="0" for f in (
        "protein_risk",
        "connected_group_exposure_risk",
        "prior_model_or_inspected_group",
        "prior_development_allele",
        "prior_external_allele",
        "prior_evaluated_allele",
        "prior_exact_or_protein_variant_used",
        "prior_test_or_reserved_variant",
        "preexisting_protein_substitution"
    ))
    for r in rows
])

high=screened & np.array([
    int(r["review_stars"] or 0)>=2 for r in rows
])

cohorts={
    "FULL":np.ones(len(keys),bool),
    "B_GROUP_DISJOINT":disjoint,
    "EXPOSURE_SCREENED":screened,
    "HIGH_CONFIDENCE":high
}

predictions={}
metrics=[]
curves={}
sources=[VUS,MASTER,MEMBERS]

for mode,name in (
    ("ANY_SCORE","FSM"),
    ("ALL12","CSM")
):
    path=SRC/f"model_{mode}.json"
    sources.append(path)
    m=json.loads(path.read_text())

    require(m["mode"]==mode,"Model mode mismatch")
    require(m["assembly"]=="GRCh38","Assembly mismatch")
    require(m["training_group"]=="B_DEVELOPMENT","Training group mismatch")

    x=np.array([
        [numeric(r[f]) for f in m["features"]]
        for r in rows
    ])

    missing=~np.isfinite(x)

    require(
        np.array_equal(
            missing.sum(1),
            np.array([int(r["missing_count"]) for r in rows])
        ),
        "Missing score count mismatch"
    )

    cover=~missing.all(1) if mode=="ANY_SCORE" else ~missing.any(1)

    cover &= np.array([
        r["mane_state"]=="HAS_MANE_CONTEXT" for r in rows
    ])

    pp=m["preprocess"]
    observed=np.array(pp["observed"],bool)
    z=x[cover][:,observed]
    miss=~np.isfinite(z)

    z=np.where(miss,np.array(pp["median"]),z)

    if pp["indicators"]:
        z=np.column_stack((z,miss.astype(float)))

    z=(z-np.array(pp["mean"]))/np.array(pp["scale"])

    w=np.array(m["coefficients"])

    raw=clip(expit(w[0]+z@w[1:]))
    p=beta_apply(raw,np.array(m["beta"]))

    require(np.isfinite(p).all(),"Nonfinite prediction")

    prob=np.full(len(keys),np.nan)
    prob[cover]=p

    predictions[name]=(
        prob,cover,float(m["binary_threshold"])
    )

    print(name,"scored:",int(cover.sum()),flush=True)

def evaluate(cohort,name,base,matched=False):
    prob,cover,threshold=predictions[name]
    mask=base & cover

    if matched:
        mask &= predictions["CSM"][1]

    yy=y[mask]
    p=prob[mask]
    pred=(p>=threshold).astype(int)

    result=binary_metrics(yy,p,pred)
    result.update({
        "cohort":cohort,
        "model":name,
        "eligible":int(base.sum()),
        "coverage":float(mask.sum()/base.sum()) if base.any() else None,
        "threshold":threshold,
        "matched":matched
    })

    metrics.append(result)

    if len(np.unique(yy))==2:
        tp,fp,_=rank_parts(yy,p)
        recall=np.r_[0,tp/yy.sum()]
        fpr=np.r_[0,fp/(len(yy)-yy.sum())]
        precision=np.r_[1,tp/(tp+fp)]

        curves[(cohort,matched,name)]=(
            fpr,recall,precision
        )

    print(
        cohort,name,"matched",matched,
        "n",result["n"],
        "AUROC",result["auroc"],
        "AUPRC",result["auprc"],
        flush=True
    )

for cohort,base in cohorts.items():
    for name in predictions:
        evaluate(cohort,name,base)
        evaluate(cohort,name,base,matched=True)

with (OUT/"metrics.json").open("w") as f:
    json.dump(metrics,f,indent=2,allow_nan=False)

with (OUT/"metrics.tsv").open("w") as f:
    w=csv.DictWriter(f,fieldnames=list(metrics[0]),delimiter="\t")
    w.writeheader()
    w.writerows(metrics)

for cohort,mask in cohorts.items():
    with gzip.open(OUT/f"VUS_{cohort}.tsv.gz","wt") as f:
        fields=list(next(iter(vus.values())))+[
            "FSM_probability","FSM_prediction",
            "CSM_probability","CSM_prediction"
        ]
        w=csv.DictWriter(f,fieldnames=fields,delimiter="\t")
        w.writeheader()

        for i in np.flatnonzero(mask):
            r=dict(vus[keys[i]])

            for name,(prob,cover,threshold) in predictions.items():
                r[name+"_probability"]=repr(float(prob[i])) if cover[i] else ""
                r[name+"_prediction"]=(
                    "LP_P" if prob[i]>=threshold else "B_LB"
                ) if cover[i] else ""

            w.writerow(r)

# Vector graphics without additional plotting dependencies.
fig=OUT/"figures"
fig.mkdir(exist_ok=True)

def plot(cohort,matched,kind):
    W,H=800,700
    left,top,width,height=100,100,620,500

    def xy(x,y):
        return f"{left+x*width:.3f},{top+(1-y)*height:.3f}"

    a=[
        f'<svg xmlns="http://www.w3.org/2000/svg" width="{W}" height="{H}" viewBox="0 0 {W} {H}">',
        '<rect width="100%" height="100%" fill="white"/>',
        '<g font-family="Arial,sans-serif" fill="#202020">',
        f'<text x="400" y="34" text-anchor="middle" font-size="22">VUS reclassification - {kind}</text>',
        f'<text x="400" y="62" text-anchor="middle" font-size="15">{cohort} | {"Matched" if matched else "Available scores"}</text>'
    ]

    for t in np.linspace(0,1,6):
        x=left+t*width
        yy=top+(1-t)*height

        a.extend([
            f'<line x1="{x}" y1="{top}" x2="{x}" y2="{top+height}" stroke="#e5e5e5"/>',
            f'<line x1="{left}" y1="{yy}" x2="{left+width}" y2="{yy}" stroke="#e5e5e5"/>',
            f'<text x="{x}" y="624" text-anchor="middle" font-size="13">{t:.1f}</text>',
            f'<text x="87" y="{yy+5}" text-anchor="end" font-size="13">{t:.1f}</text>'
        ])

    a.append(f'<rect x="{left}" y="{top}" width="{width}" height="{height}" fill="none" stroke="#444"/>')

    if kind=="ROC":
        a.append(f'<polyline points="{xy(0,0)} {xy(1,1)}" fill="none" stroke="#999" stroke-dasharray="6 6"/>')

    for j,(name,color) in enumerate((
        ("FSM","#0072B2"),("CSM","#D55E00")
    )):
        c=curves.get((cohort,matched,name))
        if c is None:
            continue

        fpr,recall,precision=c
        xx,yy=(fpr,recall) if kind=="ROC" else (recall,precision)
        points=" ".join(xy(x,y) for x,y in zip(xx,yy))
        dash=' stroke-dasharray="8 5"' if name=="CSM" else ""

        a.append(f'<polyline points="{points}" fill="none" stroke="{color}" stroke-width="2.5"{dash}/>')

        r=next(r for r in metrics if (
            r["cohort"]==cohort
            and r["model"]==name
            and r["matched"]==matched
        ))

        val=r["auroc" if kind=="ROC" else "auprc"]
        ly=658+j*22

        a.append(f'<line x1="150" y1="{ly-5}" x2="190" y2="{ly-5}" stroke="{color}" stroke-width="3"{dash}/>')
        a.append(f'<text x="200" y="{ly}" font-size="14">{name}: {val:.4f} (n={r["n"]:,})</text>')

    xlabel="False positive rate" if kind=="ROC" else "Recall"
    ylabel="True positive rate" if kind=="ROC" else "Precision"

    a.extend([
        f'<text x="410" y="645" text-anchor="middle" font-size="15">{xlabel}</text>',
        f'<text transform="translate(30 350) rotate(-90)" text-anchor="middle" font-size="15">{ylabel}</text>',
        '</g></svg>'
    ])

    suffix="MATCHED" if matched else "AVAILABLE"
    (fig/f"{cohort}_{suffix}_{kind}.svg").write_text("\n".join(a))

for cohort in cohorts:
    for matched in (False,True):
        for kind in ("ROC","PR"):
            if any((cohort,matched,n) in curves for n in predictions):
                plot(cohort,matched,kind)

summary={
    "status":"COMPLETE_REVIEW_REQUIRED",
    "total_vus":len(keys),
    "cohorts":{k:int(v.sum()) for k,v in cohorts.items()},
    "training_groups":len(bgroups),
    "training_alleles":len(bkeys),
    "models_retrained":False,
    "thresholds_changed":False,
    "prospective_validation":False,
    "universal_independence_certified":False,
    "sources":{str(p.relative_to(ROOT)):sha(p) for p in sources}
}

(OUT/"result.json").write_text(json.dumps(summary,indent=2))

shutil.copy2(__file__,OUT/"benchmark_script.py")

import xml.etree.ElementTree as ET
for p in fig.glob("*.svg"):
    ET.parse(p)

files=sorted(p for p in OUT.rglob("*") if p.is_file()
             and p.suffix not in (".out",".err",".zip")
             and p.name!="SHA256SUMS.txt")

(OUT/"SHA256SUMS.txt").write_text(
    "".join(f"{sha(p)}  {p.relative_to(OUT)}\n" for p in files)
)

with zipfile.ZipFile(
    OUT/"evidence_summary.zip","w",zipfile.ZIP_DEFLATED
) as z:
    for p in files+[OUT/"SHA256SUMS.txt"]:
        z.write(p,str(p.relative_to(OUT)))

with zipfile.ZipFile(OUT/"evidence_summary.zip") as z:
    require(z.testzip() is None,"ZIP CRC failure")

print(json.dumps(summary,indent=2))
print("ZIP CRC: PASS")
print("EVIDENCE:",OUT/"evidence_summary.zip")
