"""Independent fictional secondary-analysis inputs; never reads source data.

Known-variance z statistics are simulated from log-intensity sample means.
They are NOT DESeq2, PLS-DA or OPLS-DA output.
"""
import csv, math, random
from pathlib import Path

ROOT = Path(__file__).resolve().parent / "data"
ROOT.mkdir(exist_ok=True)
rng = random.Random(20261217)
NGENE, NFEATURE, NCOMPOUND, NPATH = 3000, 1400, 850, 24
genes = [f"G{i:05d}" for i in range(1,NGENE+1)]
features = [f"M{i:05d}" for i in range(1,NFEATURE+1)]
compounds = [f"CMP{i:04d}" for i in range(1,NCOMPOUND+1)]
paths = [f"PATH{i:03d}" for i in range(1,NPATH+1)]
comparisons = ["T1_vs_C1","T2_vs_C2","T3_vs_C3","T4_vs_C4"]

def write(name, header, rows):
    with (ROOT/name).open("w", newline="", encoding="utf-8") as f:
        w=csv.writer(f,lineterminator="\n")
        w.writerow(header)
        w.writerows(rows)

def bh(p):
    order=sorted(range(len(p)),key=p.__getitem__)
    out=[1.]*len(p); q=1.
    for j in range(len(p)-1,-1,-1):
        i=order[j]; q=min(q,p[i]*len(p)/(j+1)); out[i]=q
    return out

def membership(ids, lo, hi):
    sets={p:set(rng.sample(ids,rng.randint(lo,hi))) for p in paths}
    reverse={i:[] for i in ids}
    for p in paths:
        for i in sorted(sets[p]): reverse[i].append(p)
    return sets,reverse

# Dummy mappings intentionally constructed without real pathway knowledge.
gsets,gmap=membership(genes,70,180)
csets,cmap=membership(compounds,18,65)
write("pathway_catalog.csv",["pathway_id","pathway_name","theme"],
      [(p,f"Simulated pathway {i+1:02d}",f"Theme_{i//4+1}") for i,p in enumerate(paths)])
write("gene_pathways.csv",["gene_id","pathway_id"],[(g,p) for g in genes for p in gmap[g]])
write("compound_pathways.csv",["compound_id","pathway_id"],[(c,p) for c in compounds for p in cmap[c]])
# Every compound starts with one annotated feature. Additional features can be
# multiply mapped, unmapped or repeated measurements of a single compound.
annotation=[]
for j,m in enumerate(features):
    if j < NCOMPOUND:
        ids=[compounds[j]]
    else:
        u=rng.random()
        ids=[] if u<.23 else (rng.sample(compounds,2) if u<.43 else [rng.choice(compounds)])
    quality=round(rng.uniform(.65,1),6)
    annotation.append((m,";".join(ids),quality,rng.choice(["POS","NEG"])))
write("feature_annotation.csv",["feature_id","compound_ids","annotation_quality","ion_mode"],annotation)
# A fictional reaction catalogue links entities within a common dummy pathway.
reaction=[]
for p in paths:
    for j in range(15):
        reaction.append((f"RXN{len(reaction)+1:04d}",p,rng.choice(sorted(gsets[p])),rng.choice(sorted(csets[p]))))
write("reaction_catalog.csv",["reaction_id","pathway_id","gene_id","compound_id"],reaction)
# Marker panel chosen before generating effects; no actual marker names.
marker_ids=rng.sample(genes,36)
marker_class={g:("composition_marker" if j<24 else "reference_marker") for j,g in enumerate(marker_ids)}
write("marker_panel.csv",["gene_id","marker_class"], sorted(marker_class.items()))

# Four independent contrasts, some shared directional signals and some
# contrast-specific signals; the simulation is fixed, not selected by results.
effects=[{"PATH001":1.4,"PATH002":-1.1,"PATH003":1.25,"PATH004":.65,"PATH009":.65},
         {"PATH004":.95,"PATH006":1.0,"PATH009":.65},
         {"PATH005":-1.15,"PATH010":.85,"PATH009":.65},
         {"PATH007":1.15,"PATH008":-.95,"PATH009":.65}]
def total_effect(members, comp, scale):
    return scale*sum(effects[comp].get(p,0.) for p in members)
def stats(t,c,sigma):
    lfc=sum(t)/len(t)-sum(c)/len(c)
    se=sigma*math.sqrt(1/len(t)+1/len(c))
    z=lfc/se
    return lfc,se,z,math.erfc(abs(z)/math.sqrt(2))

for k,cp in enumerate(comparisons):
    nt=3 if k==2 else 2; nc=3
    tnames=[f"RNA_T{k+1}_{j+1}" for j in range(nt)]
    cnames=[f"RNA_C{k+1}_{j+1}" for j in range(nc)]
    rows=[]
    for g in genes:
        mean=rng.uniform(3,10)
        true=total_effect(gmap[g],k,1.12)
        # A small preplanned sample-composition perturbation for descriptive
        # sensitivity, not a real contamination diagnosis.
        t=[mean+true+rng.gauss(0,.38)+(2.0 if k==0 and j==0 and marker_class.get(g)=="composition_marker" else 0.)
           for j in range(nt)]
        c=[mean+rng.gauss(0,.38) for j in range(nc)]
        lfc,se,z,p=stats(t,c,.38)
        rows.append([g,lfc,se,z,p,*t,*c])
    q=bh([r[4] for r in rows])
    write(f"rna_{k+1}.csv",["gene_id","log2fc","se","statistic","pvalue","padj",*tnames,*cnames],
          [r[:5]+[v]+r[5:] for r,v in zip(rows,q)])
    tnames=[f"MET_T{k+1}_{j+1}" for j in range(nt)]
    cnames=[f"MET_C{k+1}_{j+1}" for j in range(nc)]
    rows=[]
    for m,ids_str,quality,mode in annotation:
        ids=ids_str.split(";") if ids_str else []
        # Ambiguous features are excluded from compound-level analysis.
        true=total_effect(cmap[ids[0]],k,.45) if len(ids)==1 else 0.
        mean=rng.uniform(6,14)
        t=[mean+true+rng.gauss(0,.16) for _ in range(nt)]
        c=[mean+rng.gauss(0,.16) for _ in range(nc)]
        lfc,se,z,p=stats(t,c,.16)
        # Synthetic auxiliary ranking score, not an actual fitted VIP statistic.
        vip=max(.05,1.0+min(abs(true)*1.5,2.)+rng.gauss(0,.33))
        rows.append([m,lfc,se,z,p,vip,*t,*c])
    q=bh([r[4] for r in rows])
    write(f"metabolites_{k+1}.csv",["feature_id","log2fc","se","statistic","pvalue","padj","vip_proxy",*tnames,*cnames],
          [r[:5]+[v]+r[5:] for r,v in zip(rows,q)])
