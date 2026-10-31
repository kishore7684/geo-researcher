from pathlib import Path
from backend.engine.engine import StepSpec, Check

BIN = Path.home() / "micromamba/envs/bio/bin"

SCHEMA = {
    "bed":       {"type": "str", "required": True, "must_exist": True},
    "genome_fa": {"type": "str", "required": True, "must_exist": True},
    "strand":    {"type": "bool", "default": False},
}

def _build(p, wd):
    a = [BIN / "bedtools", "getfasta", "-fi", p["genome_fa"], "-bed", p["bed"], "-fo", "seqs.fa"]
    if p["strand"]: a.append("-s")
    return a

def _validate(res, wd):
    bed = [l for l in open(res["params"]["bed"]) if l.strip() and not l.startswith(("#", "track", "browser"))]
    seqs, cur = [], None
    for l in open(wd / "seqs.fa"):
        if l.startswith(">"): seqs.append([])
        else: seqs[-1].append(l.strip())
    seqs = ["".join(x).upper() for x in seqs]
    out = []
    if len(seqs) != len(bed):
        return [Check("FAIL", "region_count", f"{len(bed)} BED regions but {len(seqs)} sequences; "
                      "regions were silently dropped (unknown chromosome names?)")]
    tot = sum(len(x) for x in seqs)
    nfrac = sum(x.count("N") for x in seqs) / max(1, tot)
    if nfrac > 0.05: out.append(Check("WARN", "n_content", f"{nfrac:.1%} of bases are N"))
    L = [len(x) for x in seqs]
    out.append(Check("INFO", "sequences", f"{len(seqs)} sequences, length {min(L)}-{max(L)}"))
    return out

def getfasta_step():
    return StepSpec("getfasta", "bedtools", _build, why="Extract sequences for BED regions",
                    param_schema=SCHEMA, expected_outputs=["seqs.fa"], validators=[_validate],
                    version_cmd=[str(BIN / "bedtools"), "--version"])
