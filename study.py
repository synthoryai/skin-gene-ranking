"""Rebuild the assay ranking and compare all slots using the six GEO matrices."""
from collections import Counter
from statistics import median
from math import isfinite, log2
from pathlib import Path
import csv
import gzip
import json
import re

COHORTS = {"acne": ("GSE53795", "GSE108110"), "alopecia": ("GSE68801", "GSE148346"),
           "vitiligo": ("GSE65127", "GSE311770")}
ARMS = ("data_first","synthory","plain")
SIGN = {"higher","lower"}


def require(ok):
    if not ok:
        raise ValueError("Invalid assay, nomination or pair manifest")


def call(changes):
    require(len(changes)>=10 and all(isfinite(x) for x in changes))
    point = median(changes)
    agree = sum(x*point>0 for x in changes)/len(changes)
    return point, agree, ("higher" if point>0 else "lower") if abs(point)>=.35 and agree>=.70 else "abstain"


def load(files, name):
    return json.loads(files[name+".json"].read_text(encoding="utf8"))


def key(name):
    return re.sub("[^a-z0-9]","",name.lower())


def effects(files, mapping, pairs, gse, targets):
    fn, = [f for f in files if f.startswith(gse+"_")]
    rna = gse=="GSE311770"
    spec = {mapping[g][int(rna)]:g for g in targets if g in mapping}
    sample = [row[k] for k in ("lesional","nonlesional") for row in pairs]
    require(len(sample)==len(set(sample)) and all(re.fullmatch(r"GSM\d+",x) for x in sample))
    n = len(pairs)
    totals = [0.]*len(sample)
    data = {}
    seen = set()
    with gzip.open(files[fn], "rt", encoding="utf-8-sig", newline="") as f:
        if not rna:
            for line in f:
                if line.strip()=="!series_matrix_table_begin":
                    break
        rows=csv.reader(f,delimiter="\t")
        cols=next(rows)
        if rna:
            library=load(files,"library")
            aliases={key(alias):gsm for gsm,v in library.items() for alias in (gsm,v)}
            require(len(aliases)==2*len(library))
            start=next(i for i,v in enumerate(cols) if key(v) in aliases)
            headers=[aliases[key(v)] for v in cols[start:]]
            require(set(headers)==set(library))
        else:
            require(cols[0]=="ID_REF")
            start=1
            headers=cols[1:]
        require(len(headers)==len(set(headers)) and set(sample)<=set(headers))
        positions=[start+headers.index(x) for x in sample]
        for row in rows:
            if row[0].startswith("!series_matrix_table_end"):
                break
            feature=row[0].split(".")[0] if rna else row[0]
            if not rna and feature not in spec:
                continue
            require(feature not in seen and len(row)==len(cols))
            seen.add(feature)
            try:
                vector=[float(row[j]) for j in positions]
            except ValueError:
                if rna:
                    raise
                continue
            if rna:
                require(all(isfinite(v) and v>=0 for v in vector))
                totals=[a+b for a,b in zip(totals,vector)]
            if feature in spec and all(isfinite(v) for v in vector):
                data[spec[feature]]=vector
    if rna:
        require(len(seen)>10000 and min(totals)>0)
        data={g:[log2(1 + x*1e6/y) for x,y in zip(v,totals)] for g,v in data.items()}
    else:
        require(0 < median(x for v in data.values() for x in v)<25)
    return {g:call([v[i]-v[i+n] for i in range(n)]) for g,v in data.items()}


def run(files, progress):
    with files["mapping.tsv"].open(encoding="utf8",newline="") as f:
        mapping={r["symbol"]:(r["probe"],r["ensembl"]) for r in csv.DictReader(f,delimiter="\t")}
    require(len(mapping)==16239 and len({p[0] for p in mapping.values()})==16239)
    pairs=load(files,"pairs")
    proposals=load(files,"nominations")
    require(len(pairs)==102 and len(proposals)==60)
    result={}
    ledger=[]
    for i,(condition,series) in enumerate(COHORTS.items()):
        slots=[r for r in proposals if r["decision"]==condition]
        groups=[[r for r in pairs if (r["decision"],r["accession"],r["role"])==(condition,code,stage)]
                for code,stage in zip(series,("checker","holdout"))]
        require(min(map(len,groups))>=10)
        first=effects(files,mapping,groups[0],series[0],mapping)
        require(len(first)==16239)
        progress((2*i+1)/6, f"{series[0]} · {len(first):,} genes")
        for rank,g in enumerate(sorted(first,key=lambda g:(-abs(first[g][0]),g))[:10],1):
            slots.append(dict(arm="data_first",slot=str(rank),gene=g,status="nominated",
                              original_direction="higher" if first[g][0]>0 else "lower"))
        second=effects(files,mapping,groups[1],series[1],{r["gene"] for r in slots if r["status"]=="nominated"})
        progress((2*i+2)/6, f"{series[1]} · {len(groups[1])} validation pairs")
        out={"discovery_pairs":len(groups[0]),"validation_pairs":len(groups[1]),"tested_features":len(first)}
        for arm in ARMS:
            offered=[r for r in slots if r["arm"]==arm]
            require(sorted(int(r["slot"]) for r in offered)==list(range(1,11)))
            nominated=[r for r in offered if r["status"]=="nominated"]
            require(len({r["gene"] for r in nominated})==len(nominated))
            for r in offered:
                g, pred, status = r["gene"], r["original_direction"], r["status"]
                require(status in {"nominated","empty","rejected"})
                a=first.get(g,(0,0,"unavailable")) if status=="nominated" else (0,0,"none")
                b=second.get(g,(0,0,"unavailable")) if status=="nominated" else (0,0,"unavailable")
                if status!="nominated":
                    reason=status
                elif a[2] not in SIGN:
                    reason="checker_"+a[2]
                elif b[2] not in SIGN:
                    reason="holdout_"+b[2]
                elif b[2]!=a[2]:
                    reason="opposite_holdout"
                else:
                    reason="original_confirmation" if a[2]==pred else "verified_correction"
                entry=dict(condition=condition,arm=arm,slot=int(r["slot"]),gene=g,status=status,
                           prediction=pred,discovery=a[2],validation=b[2],disposition=reason,
                           validation_missing=status=="nominated" and b[2]=="unavailable")
                for name,values in (("discovery",a),("validation",b)):
                    if values[2] not in {"none","unavailable"}:
                        entry[name+"_median"]=round(float(values[0]),10)
                        entry[name+"_agreement"]=round(float(values[1]),10)
                ledger.append(entry)
            counts=Counter()
            successes=[]
            for r in nominated:
                g=r["gene"]
                pred=r["original_direction"]
                require(pred in SIGN)
                a=first.get(g,(0,0,"unavailable"))[2]
                b=second.get(g,(0,0,"unavailable"))[2]
                counts["first"]+=int(a==pred)
                counts["second"]+=int(b==pred)
                counts["missing"]+=int(b=="unavailable")
                counts["correction"]+=int(a==b and a in SIGN and a!=pred)
                if pred==a==b:
                    successes.append(g)
            out[arm]=dict(offered=10,attempted=sum(r["status"]!="empty" for r in offered),
                          accepted=len(nominated),discovery=counts["first"],both=len(successes),
                          validation_alone=counts["second"],unmeasurable=counts["missing"],
                          corrections=counts["correction"],genes=successes)
        result[condition]=out
    result["total"]={arm:{k:sum(result[c][arm][k] for c in COHORTS)
        for k in result["acne"][arm] if k!="genes"} for arm in ARMS}
    result["excluding_acne"]={a:result["total"][a]["both"]-result["acne"][a]["both"] for a in ARMS}
    result["slots"]=ledger
    result["dispositions"]=dict(Counter(r["disposition"] for r in ledger))
    return result
