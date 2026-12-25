"""Independent, offline ORA/ranked-enrichment QA. Not a production pipeline."""
import csv
import gzip
import hashlib
import io
import json
import math
import random
import re
from pathlib import Path
from dataclasses import dataclass, field
from collections import defaultdict

TASK="enrichment"
TITLE="ORA and weighted ranked enrichment acceptance benchmark"
RANK_FILE="ranked.tsv"
SETS="gene_sets.tsv"
NULLS="null_sets.tsv"
OUTPUTS=("ora.tsv","ranked_enrichment.tsv")
FIELDS={
    OUTPUTS[0]:["set_id","universe_size","foreground_size","set_size","overlap","pvalue","padj"],
    OUTPUTS[1]:["set_id","set_size","ES","NES","pvalue","padj","null_same_sign"],
}
MAX_OUTPUT=2*1024*1024
MAX_UNIVERSE=50000
MIN_SET=15
MAX_SET=150
MAX_TERMS=12  # per supplied collection
NULL_DRAWS=99
RTOL=2e-6
ATOL=1e-8
RANK_FIELDS=["gene_id","score","selected"]
GENE=re.compile(r"[0-9]{1,20}\Z")

@dataclass
class Reference:
    genes:list
    scores:list
    foreground:set
    sets:dict
    nulls:dict
    tables:dict
    provenance:dict
    samples:list=field(default_factory=list)  # no sample-level analysis in this QA case

def check(ok,msg):
    if not ok:raise ValueError(msg)

def tsv(header,rows):
    s=io.StringIO(newline="")
    w=csv.writer(s,delimiter="\t",lineterminator="\n")
    w.writerow(header);w.writerows(rows)
    return s.getvalue().encode()

def sha_file(path):
    h=hashlib.sha256()
    with Path(path).open("rb") as f:
        for b in iter(lambda:f.read(1024*1024),b""):h.update(b)
    return h.hexdigest()

def text_rows(raw):
    return csv.reader(io.StringIO(raw.decode("utf-8-sig"),newline=""),delimiter="\t",strict=True)

def rank_from_de(path):
    """Build the tested universe from a real, reviewed DE result. Do not infer annotations."""
    path=Path(path)
    check(path.is_file() and 0<path.stat().st_size<=32*1024*1024,"Invalid DE result file")
    raw=path.read_bytes()
    reader=text_rows(raw);header=next(reader,[])
    required=["gene_id","stat","log2FoldChange","padj"]
    check(len(header)==len(set(header)) and all(x in header for x in required),"Expected DESeq2 result columns: gene_id, stat, log2FoldChange, padj")
    ix=[header.index(x) for x in required]
    rows=[];seen=set()
    for row in reader:
        check(len(row)==len(header),"Malformed DE row")
        gene,stat,lfc,q=[row[i] for i in ix]
        check(bool(GENE.fullmatch(gene)) and gene not in seen,"Expected unique Entrez gene IDs")
        seen.add(gene)
        if stat in ("NA",""):continue
        try:
            score=float(stat);effect=float(lfc)
            prob=None if q in ("NA","") else float(q)
        except (ValueError,OverflowError):raise ValueError("Invalid DE statistic") from None
        check(math.isfinite(score) and math.isfinite(effect) and (prob is None or math.isfinite(prob) and 0<=prob<=1),"Invalid DE statistic or adjusted p-value")
        rows.append((gene,score,int(prob is not None and prob<.05 and effect>0)))
        check(len(rows)<=MAX_UNIVERSE,"Rank universe exceeds QA bound")
    rows.sort(key=lambda x:(-x[1],x[0]))
    return tsv(RANK_FIELDS,rows),{"de_file":str(path),"de_sha256":hashlib.sha256(raw).hexdigest(),
                                   "universe":"all finite Wald statistic genes; foreground padj<0.05 and log2FoldChange>0"}

def latest_real_de(root):
    """Select a PASS from the earlier real GSE60450 differential benchmark, never synthetic."""
    reports=Path(root)
    for folder in sorted(reports.glob("biode_*"),reverse=True):
        try:
            p=folder/"result.json"
            if not p.is_file() or p.stat().st_size>32*1024*1024:continue
            d=json.loads(p.read_text(encoding="utf-8"))
            if (d.get("verdict")=="PASS" and d.get("benchmark")=="differential" and
                d.get("source")=="user-supplied real matrix" and d.get("control")=="pregnant" and
                d.get("treatment")=="lactating" and d.get("input_name")=="GSE60450_Lactation-GenewiseCounts.txt.gz"):
                candidate=folder/"candidate"/"deseq2_results.tsv"
                if candidate.is_file():return candidate
        except (OSError,ValueError,TypeError):continue
    raise ValueError("No real GSE60450 PASS report found. Use --input PATH to reviewed DESeq2 TSV instead.")

def parse_ranks(raw):
    r=text_rows(raw);check(next(r,[])==RANK_FIELDS,"Unexpected rank table header")
    genes=[];scores=[];fg=set();seen=set()
    for row in r:
        check(len(row)==3,"Malformed rank row")
        gene,score,selected=row
        check(bool(GENE.fullmatch(gene)) and gene not in seen and selected in ("0","1"),"Invalid/duplicate rank ID or selection")
        v=float(score);check(math.isfinite(v),"Nonfinite rank score")
        seen.add(gene);genes.append(gene);scores.append(v)
        if selected=="1":fg.add(gene)
        check(len(genes)<=MAX_UNIVERSE,"Rank universe exceeds QA bound")
    check(100<=len(genes)<=MAX_UNIVERSE and 0<len(fg)<len(genes),"Need >=100 ranked genes and nonempty proper foreground")
    check(list(zip(genes,scores))==sorted(zip(genes,scores),key=lambda x:(-x[1],x[0])),
          "Rank input must be sorted descending score, gene ID ascending ties")
    return genes,scores,fg

def fixture(seed):
    rng=random.Random(seed)
    ids=[str(200000+i) for i in range(400)]
    rows=sorted(((g,rng.gauss(0,2)) for g in ids),key=lambda v:(-v[1],v[0]))
    genes=[g for g,_ in rows]
    ranked=tsv(RANK_FIELDS,((g,score,int(i<45)) for i,(g,score) in enumerate(rows)))
    sets={
        "GO_SIM_top":set(genes[:25])|{"999001"},
        "GO_SIM_bottom":set(genes[-25:]),
        "GO_SIM_mixed":set(genes[:12]+genes[-12:]),
        "KEGG_SIM_top":set(genes[15:42]),
        "KEGG_SIM_bottom":set(genes[-40:-10])|{"999002"},
        "KEGG_SIM_random":set(rng.sample(genes,35)),
        "GO_SIM_background":set(genes[60:85]),
        "KEGG_SIM_overlap":set(genes[30:50]+genes[90:100]),
    }
    return ranked,sets,{"collections":["synthetic GO-like/KEGG-like membership; not actual annotations"],"seed":seed}

def safe_set_id(s):
    return bool(s and len(s)<=160 and re.fullmatch(r"[A-Za-z0-9_.: -]+",s))

def select_terms(sets,genes,seed):
    universe=set(genes)
    eligible=sorted(k for k,v in sets.items() if MIN_SET<=len(v & universe)<=MAX_SET and len(v & universe)<len(universe))
    check(bool(eligible),"No compatible gene sets (need 15–150 members overlapping the same Entrez universe)")
    rng=random.Random(seed)
    selected=sorted(rng.sample(eligible,min(MAX_TERMS,len(eligible))))
    return {k:sets[k] for k in selected},len(eligible)

def from_gene2go(path,genes,seed):
    """NCBI gene2go direct positive biological-process annotations for mouse."""
    path=Path(path);check(path.is_file(),"gene2go file not found")
    universe=set(genes);sets=defaultdict(set)
    with gzip.open(path,"rt",encoding="utf-8",newline="") as f:
        reader=csv.reader(f,delimiter="\t")
        header=next(reader,[])
        expected=["#tax_id","GeneID","GO_ID","Evidence","Qualifier","GO_term","PubMed","Category"]
        check(header==expected,"Unexpected NCBI gene2go header")
        for i,row in enumerate(reader):
            check(i<100_000_000,"gene2go scan exceeds QA budget")
            check(len(row)==8,"Malformed gene2go row")
            tax,gene,term,_,qual,_,_,category=row
            if tax=="10090" and gene in universe and category=="Process" and "NOT" not in re.split(r"[|;,\s]+",qual.upper()):
                check(bool(re.fullmatch(r"GO:[0-9]{7}",term)),"Invalid GO term")
                sets[term].add(gene)
    selected,n=select_terms(sets,genes,seed)
    return selected,{"source":"NCBI gene2go mouse taxid 10090 direct positive BP associations; no ancestor propagation",
                    "path":str(path),"sha256":sha_file(path),"eligible_terms":n,"selected_terms":len(selected)}

def from_gmt(path,genes,seed):
    """Local user-authorized GMT; gene IDs must be Entrez (not gene symbols)."""
    path=Path(path);check(path.is_file() and 0<path.stat().st_size<=32*1024*1024,"Invalid GMT file")
    sets={};universe=set(genes)
    with path.open(encoding="utf-8-sig",newline="") as f:
        for row in csv.reader(f,delimiter="\t"):
            check(len(row)>=3 and safe_set_id(row[0]) and row[0] not in sets,"Invalid/duplicate GMT set ID")
            check(all(GENE.fullmatch(g) for g in row[2:]),"GMT must contain exact numeric Entrez IDs")
            # Only membership in the tested universe matters.
            sets[row[0]]=set(row[2:])&universe
    selected,n=select_terms(sets,genes,seed)
    return selected,{"source":"user-authorized GMT; organism and namespace user-reviewed","path":str(path),
                      "sha256":sha_file(path),"eligible_terms":n,"selected_terms":len(selected)}

def real_inputs(path,gene2go,gmts,seed):
    rank,prov=rank_from_de(path)
    genes,_,_=parse_ranks(rank)
    check(bool(gene2go or gmts),"Supply --gene2go for mouse GO or --gmt for compatible licensed gene sets")
    sets={};sources=[]
    collection_readers=([(from_gene2go,gene2go)] if gene2go else [])+[(from_gmt,p) for p in gmts]
    for i,(fn,p) in enumerate(collection_readers):
        new,source=fn(p,genes,seed+i)
        check(not set(new)&set(sets),"Duplicate term IDs across collections; use distinct prefixes")
        sets.update(new);sources.append(source)
    check(len(sets)<=36,"Too many benchmark sets; use up to three collections")
    return rank,sets,{**prov,"collections":sources,"seed":seed}

def hypergeom_tail(N,M,K,k):
    """Exact integer combinatorics, independent of scipy.stats or R phyper."""
    lo=max(k,K-(N-M),0);hi=min(K,M)
    if lo>hi:return 0.0
    return sum(math.comb(M,j)*math.comb(N-M,K-j) for j in range(lo,hi+1))/math.comb(N,K)

def bh(values):
    """BH over finite entries, preserving undefined entries (None)."""
    order=sorted((i for i,v in enumerate(values) if v is not None),key=lambda i:values[i])
    out=[None]*len(values);running=1.0;n=len(order)
    for rank,i in reversed(list(enumerate(order,1))):
        running=min(running,values[i]*n/rank);out[i]=running
    return out

def es(scores,indices):
    """Efficient weighted GSEA running-sum extrema using hit positions only.
    Candidate can use ordinary cumulative sums; this oracle does not."""
    pos=sorted(indices);n=len(scores);k=len(pos)
    check(0<k<n and len(set(pos))==k,"Invalid ranked membership")
    weights=[abs(scores[i]) for i in pos];total=math.fsum(weights)
    if total==0:weights=[1.0]*k;total=float(k)
    plus=minus=0.0;cum=0.0
    for j,(i,w) in enumerate(zip(pos,weights)):
        miss=(i-j)/(n-k)
        minus=min(minus,cum-miss)
        cum+=w/total
        plus=max(plus,cum-miss)
    return plus if plus>=-minus-1e-12 else minus

def build_reference(raw,sets,seed,provenance):
    genes,scores,fg=parse_ranks(raw);idx={g:i for i,g in enumerate(genes)}
    check(1<=len(sets)<=36 and all(safe_set_id(k) for k in sets),"Invalid set identifiers or set budget")
    rng=random.Random(seed);ora={};ranked={};nulls={}
    N=len(genes);M=len(fg)
    for term,members in sorted(sets.items()):
        check(all(GENE.fullmatch(g) for g in members),"Invalid gene-set member")
        intersect=members & idx.keys();K=len(intersect);k=len(intersect & fg)
        check(MIN_SET<=K<=MAX_SET and K<N,"Set overlaps outside QA bounds")
        value=es(scores,[idx[g] for g in intersect])
        draws=[rng.sample(range(N),K) for _ in range(NULL_DRAWS)]
        nulls[term]=[[genes[i] for i in draw] for draw in draws]
        matching=[abs(x) for draw in draws if ((x:=es(scores,draw))>=0)==(value>=0)]
        same=len(matching)
        scale=math.fsum(matching)/same if same else 0
        nes=value/scale if scale>0 else None
        p=(1+sum(x>=abs(value)-1e-10 for x in matching))/(1+same) if same else None
        ora[term]=[N,M,K,k,hypergeom_tail(N,M,K,k),None]
        ranked[term]=[K,value,nes,p,None,same]
    for row,q in zip(ora.values(),bh([r[4] for r in ora.values()])):row[5]=q
    for row,q in zip(ranked.values(),bh([r[3] for r in ranked.values()])):row[4]=q
    return Reference(genes,scores,fg,sets,nulls,{OUTPUTS[0]:ora,OUTPUTS[1]:ranked},provenance)

def extra_inputs(ref):
    return {
        SETS:tsv(["set_id","gene_ids"],((k,",".join(sorted(v))) for k,v in sorted(ref.sets.items()))),
        NULLS:tsv(["set_id","draw","gene_ids"],((k,j+1,",".join(draw)) for k,draws in sorted(ref.nulls.items()) for j,draw in enumerate(draws))),
    }

def objective(name,ref):
    task=(
        "Agent task: In one Python/R script run ORA and weighted preranked GSEA-style scoring. "
        "Read /inputs/ranked.tsv (gene_id,score,selected 0/1; already sorted descending, keep order). "
        "Universe=all rows, foreground=selected=1. /inputs/gene_sets.tsv: set_id,gene_ids comma-separated; intersect unique members with universe. "
        "/inputs/null_sets.tsv: set_id,draw,gene_ids, 99 fixed random sets per term; use these, no new RNG. "
        "ORA for N universe,M foreground,K set,k overlap: hypergeom P(X>=k), BH across all terms. "
        "Ranked ES: running sum down genes: hit increments abs(score)/sum abs(hit scores) (uniform 1/K if zero); miss decrements 1/(N-K). "
        "Include initial 0; choose signed max absolute extreme (positive if tied within 1e-12). "
        "Compute same ES for each null draw. Keep nulls with same sign (zero nonnegative); NES=ES/mean(abs(same-sign null ES)). "
        "p=(1+count(abs(same-sign null ES)>=abs(ES)-1e-10))/(1+null_same_sign). "
        "No same sign: NES,p=NA; zero mean: NES=NA. BH over finite ranked p-values only. "
        "Write exact TSV headers/rows under /work; full precision, use NA only if undefined. No plots, network or invented values."
    )
    contract={"mode":"single_script","files":[{"name":n,"table":{"columns":FIELDS[n],"rows":len(ref.sets)}} for n in OUTPUTS]}
    return task+"\nOutput contract: "+json.dumps(contract,separators=(",",":"))

def write_reference(folder,ref):
    folder=Path(folder);folder.mkdir()
    for name,rows in ref.tables.items():
        (folder/name).write_bytes(tsv(FIELDS[name],([k,*["NA" if v is None else format(v,".17g") for v in row]] for k,row in rows.items())))
    (folder/"provenance.json").write_text(json.dumps(ref.provenance,indent=2),encoding="utf-8")

def compare_folder(folder,ref):
    errors=[]
    for name,expected in ref.tables.items():
        try:
            p=Path(folder)/name
            check(p.is_file() and not p.is_symlink() and 0<p.stat().st_size<=MAX_OUTPUT,"Missing or invalid result table")
            reader=text_rows(p.read_bytes());check(next(reader,[])==FIELDS[name],"Incorrect TSV header/order")
            seen=set()
            for row in reader:
                check(len(row)==len(FIELDS[name]),"Malformed TSV row")
                term=row[0];check(term in expected and term not in seen,"Unexpected or duplicate set ID")
                seen.add(term)
                for col,value,want in zip(FIELDS[name][1:],row[1:],expected[term]):
                    if want is None:ok=value=="NA"
                    else:
                        try:
                            actual=float(value)
                            if col in ("universe_size","foreground_size","set_size","overlap","null_same_sign"):ok=math.isfinite(actual) and actual==want
                            elif col in ("pvalue","padj"):ok=0<=actual<=1 and math.isclose(actual,want,rel_tol=RTOL,abs_tol=1e-300)
                            else:ok=math.isfinite(actual) and math.isclose(actual,want,rel_tol=RTOL,abs_tol=ATOL)
                        except (ValueError,OverflowError):ok=False
                    if not ok:errors.append(f"{name}: {col} mismatch for {term}")
            check(len(seen)==len(expected),"Missing terms")
        except (ValueError,OSError,UnicodeError,csv.Error) as e:errors.append(f"{name}: {str(e)[:200]}")
    return errors[:60]

def validator(ref,checks,audit_path):
    from backend.services.agent_runtime import ValidationMismatch
    def validate(out):
        errors=compare_folder(out,ref)
        checks.append({"check":len(checks)+1,"passed":not errors,"errors":errors})
        Path(audit_path).write_text(json.dumps(checks,indent=2),encoding="utf-8")
        if errors:
            parts=[]
            if any(e.startswith("ora.tsv:") for e in errors):
                parts.append("ORA: exact tested universe and foreground, intersect set, use upper inclusive hypergeom tail and BH.")
            if any(e.startswith("ranked_enrichment.tsv:") for e in errors):
                parts.append("Ranked: signed weighted running sum, fixed null draws, same-sign absolute normalization, plus-one p and finite-only BH.")
            raise ValidationMismatch("Independent enrichment QA rejected outputs. "+" ".join(parts)+" Preserve all term IDs, exact headers and precision; never hardcode answers.")
    return validate

def self_test():
    from tempfile import TemporaryDirectory
    raw,sets,prov=fixture(42);ref=build_reference(raw,sets,42,prov)
    check(hypergeom_tail(4,2,2,2)==1/6,"Hypergeometric test incorrect")
    check(bh([.01,.04,.03,None])==[.03,.04,.04,None],"BH test incorrect")
    check(abs(es([4,3,2,1],[0,1])-1)<1e-12,"Top ES incorrect")
    check(abs(es([4,3,2,1],[2,3])+1)<1e-12,"Bottom ES incorrect")
    with TemporaryDirectory() as tmp:
        p=Path(tmp)/"ref";write_reference(p,ref);check(not compare_folder(p,ref),"Correct output rejected")
        (p/OUTPUTS[0]).write_text("bad\n");check(bool(compare_folder(p,ref)),"Invalid output accepted")
    print("PASS: exact ORA tail, BH, signed ES and candidate checks (no API/Docker).")
