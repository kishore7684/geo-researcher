"""QA-only independent ATAC/ChIP peak geometry + TSS annotation oracle."""
from bisect import bisect_left,bisect_right
from collections import defaultdict
from dataclasses import dataclass,field
from decimal import Decimal,InvalidOperation
from pathlib import Path
import csv
import gzip
import hashlib
import io
import json
import math
import random
import re

OUTPUTS=("peak_overlap.tsv","peak_annotation.tsv")
SUMMARY=["n_a","n_b","a_with_overlap","b_with_overlap","bp_a","bp_b","shared_bp","union_bp","jaccard"]
ANNOT=["peak_id","chrom","start","end","n_overlapping_b","nearest_gene_id","distance_bp","promoter"]
GENES="genes.gtf.txt"
MAX_SOURCE=128*1024*1024
MAX_OUTPUT=4*1024*1024
MAX_PEAKS=30000
# GRCh38 chr22 reference coordinate bound; other chromosomes in synthetic fixtures.
CHR22_LENGTH=50818468
GENE_ID=re.compile(r'(?:^|;)\s*gene_id\s+"([^"]+)"')
SAFE_ID=re.compile(r"[A-Za-z0-9_.:-]{1,200}")

def check(ok,message):
    if not ok:raise ValueError(message)

def tsv(header,rows):
    f=io.StringIO(newline="")
    w=csv.writer(f,delimiter="\t",lineterminator="\n",quoting=csv.QUOTE_NONE)
    if header:w.writerow(header)
    w.writerows(rows)
    return f.getvalue().encode("utf-8")

def digest(path):
    h=hashlib.sha256()
    with open(path,"rb") as f:
        for b in iter(lambda:f.read(1024*1024),b""):h.update(b)
    return h.hexdigest()

def lines(path,budget):
    p=Path(path)
    check(p.is_file() and 0<p.stat().st_size<=MAX_SOURCE,"Missing or oversized source: "+p.name)
    opener=gzip.open if p.name.endswith(".gz") else open
    total=0
    with opener(p,"rt",encoding="utf-8-sig",newline="") as f:
        while True:
            line=f.readline(2*1024*1024)
            if not line:break
            total+=len(line)
            check(len(line)<2*1024*1024 and total<=budget,"Source exceeds decompressed QA budget")
            yield line.rstrip("\r\n")

def bounds(chrom,start,end,one_based=False):
    check(SAFE_ID.fullmatch(chrom) is not None,"Invalid chromosome identifier")
    check(start.isascii() and start.isdigit() and end.isascii() and end.isdigit() and
          len(start)<=10 and len(end)<=10,"Invalid interval coordinates")
    a,b=int(start),int(end)
    check((1<=a<=b if one_based else 0<=a<b) and b<=1_000_000_000,"Invalid interval bounds")
    return a,b

def parse_peak(row,width):
    check(len(row)==width,"Expected exact %d-column BED peak format"%width)
    start,end=bounds(*row[:3])
    return row[0],start,end

def read_peaks(path,width,chrom="chr22"):
    selected=[];total=0
    for line in lines(path,256*1024*1024):
        if not line or line.startswith(("#","track ","browser ")):continue
        row=line.split("\t")
        c,s,e=parse_peak(row,width)
        total+=1
        check(total<=2_000_000,"Source peak row limit exceeded")
        if c==chrom:
            check(e<=CHR22_LENGTH,"Peak outside GRCh38 chr22")
            selected.append(row)
            check(len(selected)<=MAX_PEAKS,"Too many chr22 peaks for bounded QA")
    check(selected,"No chr22 peaks; check chromosome naming/assembly")
    return selected,total

def parse_gene(row):
    check(len(row)==9 and row[2]=="gene","Expected 9-column GTF gene feature")
    c=row[0];a,b=bounds(c,row[3],row[4],one_based=True)
    check(row[6] in ("+","-"),"Invalid gene strand")
    match=GENE_ID.search(row[8])
    check(match is not None and SAFE_ID.fullmatch(match.group(1)) is not None,"Invalid GTF gene_id")
    return c,a-1 if row[6]=="+" else b-1,match.group(1)

def read_gtf(path,chrom="chr22"):
    selected=[];seen=set()
    for line in lines(path,2*1024**3):
        if not line or line.startswith("#"):continue
        # Only gene features from the matching chromosome; keep all gene biotypes.
        row=line.split("\t",8)
        if row[0]!=chrom:continue
        check(len(row)==9,"Malformed chromosome GTF feature")
        if row[2]!="gene":continue
        c,t,g=parse_gene(row)
        check(int(row[4])<=CHR22_LENGTH and g not in seen,"Gene outside chr22 or duplicate gene ID")
        seen.add(g);selected.append(row)
        check(len(selected)<=MAX_PEAKS,"Too many GTF genes")
    check(selected,"No chr22 genes; use a matching GRCh38 GTF")
    return selected

@dataclass
class Reference:
    a:list
    b:list
    genes:list
    a_bytes:bytes
    b_bytes:bytes
    gtf_bytes:bytes
    provenance:dict
    samples:list=field(default_factory=lambda:["A","B"])
    expected:dict=field(default_factory=dict)

def build(a,b,gtf,width,provenance):
    check(a and b and gtf,"Empty peak set or annotation")
    aa=[parse_peak(r,width) for r in a]
    bb=[parse_peak(r,width) for r in b]
    gg=[parse_gene(r) for r in gtf]
    check(len({g for _,_,g in gg})==len(gg),"Duplicate gene_id")
    ref=Reference(aa,bb,gg,tsv(None,a),tsv(None,b),
                  ("\n".join("\t".join(r) for r in gtf)+"\n").encode("utf-8"),provenance)
    ref.expected=oracle(ref)
    return ref.a_bytes,ref

def coverage(a,b):
    """Sweep distinct boundary coordinates; integrate depth>0 per set."""
    ev=defaultdict(lambda:defaultdict(lambda:[0,0]))
    for i,peaks in enumerate((a,b)):
        for chrom,s,e in peaks:
            ev[chrom][s][i]+=1;ev[chrom][e][i]-=1
    bp_a=bp_b=shared=union=0
    for changes in ev.values():
        prev=0;da=db=0
        for x,(d1,d2) in sorted(changes.items()):
            length=x-prev
            bp_a+=length*(da>0);bp_b+=length*(db>0)
            shared+=length*(da>0 and db>0);union+=length*(da>0 or db>0)
            da+=d1;db+=d2;prev=x
        check(da==db==0,"Invalid interval sweep")
    return bp_a,bp_b,shared,union

def boundaries(peaks):
    starts=defaultdict(list);ends=defaultdict(list)
    for chrom,s,e in peaks:starts[chrom].append(s);ends[chrom].append(e)
    return {c:(sorted(starts[c]),sorted(ends[c])) for c in starts}

def hits(interval,idx):
    chrom,s,e=interval
    starts,ends=idx.get(chrom,([],[]))
    # All starts before end except rows already ended at/before start.
    return bisect_left(starts,e)-bisect_right(ends,s)

def gene_index(genes):
    by=defaultdict(dict)
    for chrom,t,g in genes:
        previous=by[chrom].get(t)
        if previous is None or g<previous:by[chrom][t]=g
    return {c:(sorted(d),d) for c,d in by.items()}

def nearest(interval,idx):
    c,s,e=interval
    if c not in idx:return "NA","NA",0
    positions,ids=idx[c]
    mid=(s+e)//2
    i=bisect_left(positions,mid)
    cand=[positions[k] for k in (i-1,i) if 0<=k<len(positions)]
    t=min(cand,key=lambda p:(abs(p-mid),ids[p]))
    d=abs(t-mid)
    return ids[t],d,int(d<=2000)

def oracle(ref):
    ia,ib=boundaries(ref.a),boundaries(ref.b)
    bp_a,bp_b,shared,union=coverage(ref.a,ref.b)
    a_hits=[hits(p,ib) for p in ref.a]
    summary=(len(ref.a),len(ref.b),sum(v>0 for v in a_hits),
             sum(hits(p,ia)>0 for p in ref.b),bp_a,bp_b,shared,union,shared/union)
    gi=gene_index(ref.genes)
    annotation=[(i,*p,n,*nearest(p,gi)) for i,(p,n) in enumerate(zip(ref.a,a_hits),1)]
    return {OUTPUTS[0]:[summary],OUTPUTS[1]:annotation}

def integer(v):
    try:d=Decimal(v)
    except InvalidOperation:raise ValueError("Invalid integer field") from None
    check(len(v)<=32 and d.is_finite() and d==d.to_integral_value() and 0<=d<=1_000_000_000_000,"Invalid integer field")
    return int(d)

def read_table(path,header,expected_count):
    path=Path(path)
    check(path.is_file() and not path.is_symlink() and 0<path.stat().st_size<=MAX_OUTPUT,"Missing, unsafe or oversized "+path.name)
    with path.open(encoding="utf-8-sig",newline="") as f:
        r=csv.reader(f,delimiter="\t",strict=True)
        check(next(r,[])==header,"Incorrect header in "+path.name)
        rows=[]
        for row in r:
            check(len(row)==len(header) and len(rows)<expected_count,"Unexpected rows/columns in "+path.name)
            rows.append(row)
        check(len(rows)==expected_count,"Missing rows in "+path.name)
        return rows

def compare_folder(folder,ref):
    try:
        summary=read_table(Path(folder)/OUTPUTS[0],SUMMARY,1)[0];exp=ref.expected[OUTPUTS[0]][0]
        for v,e,k in zip(summary[:8],exp[:8],SUMMARY[:8]):
            check(integer(v)==e,"Wrong summary metric: "+k)
        j=float(summary[8])
        check(math.isfinite(j) and 0<=j<=1 and math.isclose(j,exp[8],rel_tol=1e-7,abs_tol=1e-10),"Wrong Jaccard: use shared union base pairs / total union base pairs")
        rows=read_table(Path(folder)/OUTPUTS[1],ANNOT,len(ref.a))
        expected={r[0]:r for r in ref.expected[OUTPUTS[1]]}
        seen=set()
        for r in rows:
            i=integer(r[0]);check(i in expected and i not in seen,"Unexpected or duplicate peak_id");seen.add(i)
            e=expected[i]
            check(r[1]==e[1] and integer(r[2])==e[2] and integer(r[3])==e[3],"Peak coordinates/identity differ")
            check(integer(r[4])==e[4],"Wrong per-peak overlap count (half-open coordinates)")
            check(r[5]==e[5],"Wrong nearest gene (strand-aware TSS, lexical tie-break)")
            check((r[6]=="NA" if e[6]=="NA" else integer(r[6])==e[6]),"Wrong nearest TSS distance")
            check(integer(r[7])==e[7],"Wrong promoter indicator")
        return []
    except (ValueError,OSError,UnicodeError,csv.Error,OverflowError) as e:return [str(e)[:300]]

def fixture_rows(seed,width):
    rng=random.Random(seed)
    # Explicit touching, duplicate, nested, overlap and chromosome-specific examples.
    a=[("chr1",0,10),("chr1",10,20),("chr1",0,10),("chr1",30,50),
       ("chr1",2050,2051),("chr1",2051,2052),("chr2",0,10),("chr3",4,8)]
    b=[("chr1",10,20),("chr1",10,12),("chr1",35,40),("chr1",49,60),("chr2",10,20),("chr4",0,5)]
    for k in range(64):
        chrom=rng.choice(["chr1","chr2"]);s=rng.randrange(10000,60000)
        a.append((chrom,s,s+rng.randrange(1,1200)))
    for k in range(70):
        chrom=rng.choice(["chr1","chr2"]);s=rng.randrange(10000,60000)
        b.append((chrom,s,s+rng.randrange(1,1200)))
    # Distinct strand and TSS ties + exact 2000 bp promoter distance.
    genes=[("chr1",1,2,"+","gA"),("chr1",1,11,"-","gB"),
           ("chr1",51,100,"+","gC"),("chr1",45,51,"-","gD"),
           ("chr2",8,15,"-","gE")]
    for k in range(20):
        t=rng.randrange(10000,60000);genes.append((rng.choice(["chr1","chr2"]),t,t+100,rng.choice(["+","-"]),f"gene_{k:02d}"))
    def rows(pp):
        out=[]
        for i,(c,s,e) in enumerate(pp,1):
            fields=[c,str(s),str(e),f"peak_{i}",str(rng.randrange(1,1001)),".","5","3","2"]
            if width==10:fields.append(str((e-s)//2))
            out.append(fields)
        rng.shuffle(out)
        return out
    gtf=[[c,"QA","gene",str(a),str(b),".",strand,".",f'gene_id "{g}";'] for c,a,b,strand,g in genes]
    rng.shuffle(gtf)
    return rows(a),rows(b),gtf

class Case:
    OUTPUTS=OUTPUTS
    PROFILES=[]
    MAX_OUTPUT=MAX_OUTPUT
    def __init__(self,task):
        check(task in ("atac","chip"),"Invalid peak benchmark")
        self.TASK=task
        self.width=10 if task=="atac" else 9
        self.format="narrowPeak" if task=="atac" else "broadPeak"
        self.NAME="peaks_a."+self.format+".txt"
        self.B="peaks_b."+self.format+".txt"
        self.TITLE=("ATAC-seq" if task=="atac" else "ChIP-seq")+" processed peak geometry and TSS annotation QA"

    def fixture(self,seed):
        return build(*fixture_rows(seed,self.width),self.width,
                     {"source":"synthetic peak/annotation fixture","seed":seed,"format":self.format})

    def real_inputs(self,a,b,gtf,assembly):
        check(assembly=="GRCh38","Current real QA is restricted to reviewed GRCh38 chr22 inputs")
        check(a is not None and b is not None and gtf is not None,"Provide both peak files and GTF")
        paths=list(map(Path,(a,b,gtf)))
        check(len({p.resolve() for p in paths})==3,"Use distinct peak and annotation files")
        a_rows,na=read_peaks(paths[0],self.width);b_rows,nb=read_peaks(paths[1],self.width)
        g=read_gtf(paths[2])
        return build(a_rows,b_rows,g,self.width,{"source":"reviewed user-supplied processed peaks","format":self.format,
             "assembly":assembly,"chromosome":"chr22","original_peak_counts":[na,nb],
             "selected_peak_counts":[len(a_rows),len(b_rows)],"annotation_gene_features":len(g),
             "source_files":[{"name":p.name,"sha256":digest(p)} for p in paths],
             "limitations":"chr22 only; descriptive interval geometry; no peak calling, read-level QC or differential testing"})

    def extra_inputs(self,ref):return {self.B:ref.b_bytes,GENES:ref.gtf_bytes}

    def objective(self,name,ref):
        task=(
            f"Agent task: In ONE Python script analyze /inputs/{self.NAME} and /inputs/{self.B}, "
            f"headerless {self.width}-column {self.format} TSVs, only first 3 fields used (chrom,start,end), BED 0-based half-open. "
            "Keep duplicate intervals as separate peaks. Overlap requires same chrom and positive intersection; touching endpoints do not overlap. "
            "Save peak_overlap.tsv: n_a,n_b=peak row counts; a_with_overlap,b_with_overlap=counts of rows overlapping >=1 other-set peak; "
            "bp_a,bp_b=distinct bases covered in each set; shared_bp=distinct bases covered by BOTH; union_bp=distinct bases covered by EITHER; jaccard=shared_bp/union_bp. "
            "Merge intervals or sweep boundaries for coverage; do not sum pairwise overlaps. Read /inputs/genes.gtf.txt (9-column GTF gene rows, gene_id in attributes). "
            "TSS 0-based: start-1 on +, end-1 on -. For EVERY A row, peak_id=1-based input row, preserve chrom,start,end; n_overlapping_b=number of B rows overlapping it. "
            "Nearest same-chrom gene TSS to midpoint (start+end)//2 by absolute distance; ties smallest lexical gene_id. "
            "distance_bp absolute; promoter=1 if distance<=2000 else 0. No gene: nearest_gene_id=NA,distance_bp=NA,promoter=0. "
            "Save peak_annotation.tsv. Both exact TSV headers under /work, no index. No plots or other outputs."
        )
        contract={"mode":"single_script","files":[{"name":OUTPUTS[0],"table":{"columns":SUMMARY,"rows":1}},
                  {"name":OUTPUTS[1],"table":{"columns":ANNOT,"rows":len(ref.a)}}]}
        return task+"\nOutput contract: "+json.dumps(contract,separators=(",",":"))

    def write_reference(self,folder,ref):
        folder.mkdir()
        for out,header in zip(OUTPUTS,(SUMMARY,ANNOT)):(folder/out).write_bytes(tsv(header,ref.expected[out]))
        (folder/"provenance.json").write_text(json.dumps(ref.provenance,indent=2),encoding="utf-8")

    def compare_folder(self,folder,ref):return compare_folder(folder,ref)

    def validator(self,ref,checks,audit_path):
        from backend.services.agent_runtime import ValidationMismatch
        def validate(out):
            errors=compare_folder(out,ref)
            checks.append({"check":len(checks)+1,"passed":not errors,"errors":errors})
            Path(audit_path).write_text(json.dumps(checks,indent=2),encoding="utf-8")
            if errors:raise ValidationMismatch("Independent peak geometry QA rejected output. "+" ".join(errors)+
                ". Use actual BED half-open ranges; merge/sweep for base coverage; count input rows for overlaps. Convert strand-aware GTF TSS and resolve ties. Never hardcode answers.")
        return validate

    def self_test(self):
        _,r=self.fixture(42)
        # Third implementation, explicit sets, bounded synthetic inputs only.
        a={(c,i) for c,s,e in r.a for i in range(s,e)}
        b={(c,i) for c,s,e in r.b for i in range(s,e)}
        assert coverage(r.a,r.b)==(len(a),len(b),len(a&b),len(a|b))
        for row,p in zip(r.expected[OUTPUTS[1]],r.a):
            chrom,s,e=p
            assert row[4]==sum(c==chrom and max(s,x)<min(e,y) for c,x,y in r.b)
            candidates=[(abs(t-(s+e)//2),g) for c,t,g in r.genes if c==chrom]
            if candidates:
                d,g=min(candidates)
                assert row[-3:]==(g,d,int(d<=2000))
            else:assert row[-3:]==("NA","NA",0)
        print("PASS: independent peak coverage, per-row overlaps, strand-aware nearest TSS and promoter tests (no Docker/API)")
