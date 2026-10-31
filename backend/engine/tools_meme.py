import xml.etree.ElementTree as ET
from pathlib import Path
import pandas as pd
from backend.engine.engine import StepSpec, Check

BIN = Path.home() / "micromamba/envs/bio/bin"

def _rc(s): return s[::-1].translate(str.maketrans("ACGT", "TGCA"))
def _ham(a, b): return sum(x != y for x, y in zip(a, b)) if len(a) == len(b) else 99
def _n_seqs(fa): return sum(1 for l in open(fa) if l.startswith(">"))

def parse_motifs(xml_path):
    out = []
    for m in ET.parse(xml_path).getroot().iter("motif"):
        if m.get("e_value") and m.get("width"):
            out.append(dict(id=m.get("id"), consensus=m.get("name") or m.get("alt"),
                            width=int(m.get("width")), sites=int(m.get("sites")),
                            e_value=float(m.get("e_value"))))
    return out

MEME_SCHEMA = {
    "fasta":   {"type": "str", "required": True, "must_exist": True},
    "nmotifs": {"type": "int", "default": 3, "min": 1, "max": 10},
    "minw":    {"type": "int", "default": 6, "min": 4, "max": 30},
    "maxw":    {"type": "int", "default": 12, "min": 4, "max": 30},
    "mod":     {"type": "str", "default": "zoops", "choices": ["oops", "zoops", "anr"]},
    "revcomp": {"type": "bool", "default": True},
    "evt":     {"type": "float", "default": 0.05, "min": 1e-10, "max": 10},
}

def _build_meme(p, wd):
    a = [BIN / "meme", p["fasta"], "-dna", "-oc", "meme_out", "-nmotifs", p["nmotifs"],
         "-minw", p["minw"], "-maxw", p["maxw"], "-mod", p["mod"], "-evt", p["evt"], "-nostatus"]
    if p["revcomp"]: a.append("-revcomp")
    return a

def _meme_validator(res, wd, max_e=0.05):
    try: motifs = parse_motifs(wd / "meme_out/meme.xml")
    except Exception as e: return [Check("FAIL", "parse", f"cannot parse meme.xml: {e}")]
    out, n = [], _n_seqs(res["params"]["fasta"])
    if n < 20: out.append(Check("WARN", "few_sequences", f"only {n} sequences; motif discovery is unreliable"))
    if not motifs: return out + [Check("WARN", "no_motifs", "MEME found no motifs")]
    if min(m["e_value"] for m in motifs) > max_e:
        out.append(Check("WARN", "weak_motifs", f"best motif E-value > {max_e}"))
    out.append(Check("INFO", "motifs", "; ".join(
        f"{m['consensus']} (E={m['e_value']:.1e}, {m['sites']} sites)" for m in motifs)))
    return out

def meme_step():
    return StepSpec("meme", "meme", _build_meme, why="De novo motif discovery",
                    param_schema=MEME_SCHEMA, expected_outputs=["meme_out/meme.xml", "meme_out/meme.txt"],
                    validators=[_meme_validator], version_cmd=[str(BIN / "meme"), "-version"])

FIMO_SCHEMA = {
    "motifs": {"type": "str", "required": True, "must_exist": True},
    "fasta":  {"type": "str", "required": True, "must_exist": True},
    "thresh": {"type": "float", "default": 1e-4, "min": 1e-10, "max": 1e-2},
}

def _build_fimo(p, wd):
    return [BIN / "fimo", "--thresh", p["thresh"], "--oc", "fimo_out", p["motifs"], p["fasta"]]

def _fimo_validator(res, wd):
    df = pd.read_csv(wd / "fimo_out/fimo.tsv", sep="\t", comment="#")
    if df.empty: return [Check("WARN", "no_hits", "FIMO found no motif matches at this threshold")]
    return [Check("INFO", "hits", f"{len(df)} matches in {df['sequence_name'].nunique()} sequences")]

def fimo_step():
    return StepSpec("fimo", "fimo", _build_fimo, why="Scan sequences for motif occurrences",
                    param_schema=FIMO_SCHEMA, expected_outputs=["fimo_out/fimo.tsv"],
                    validators=[_fimo_validator], version_cmd=[str(BIN / "fimo"), "-version"])

def planted_validator(planted):
    """Self-test only: does the top motif match the sequence we planted?"""
    def v(res, wd):
        ms = parse_motifs(wd / "meme_out/meme.xml")
        if not ms: return [Check("FAIL", "planted_motif", "no motif found")]
        top = ms[0]["consensus"]; d = min(_ham(top, planted), _ham(top, _rc(planted)))
        return [Check("INFO" if d <= 1 else "FAIL", "planted_motif",
                      f"top motif {top} vs planted {planted}: {d} mismatches")]
    return v
