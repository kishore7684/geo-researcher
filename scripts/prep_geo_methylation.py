import ftplib, gzip, os, shutil, sys, tarfile
import pandas as pd, requests

acc = sys.argv[1]; pre = acc[:-3] + "nnn"
d = os.path.expanduser(f"~/geo_data/{acc}"); os.makedirs(f"{d}/idat", exist_ok=True)
idat_files = lambda: [f for f in os.listdir(f"{d}/idat") if f.endswith(".idat")]

# 1. IDATs (skipped if already extracted)
if not idat_files():
    tar = f"{d}/{acc}_RAW.tar"
    if not os.path.exists(tar):
        ftp = ftplib.FTP("ftp.ncbi.nlm.nih.gov", timeout=300); ftp.login()
        ftp.cwd(f"/geo/series/{pre}/{acc}/suppl/")
        with open(tar, "wb") as f: ftp.retrbinary(f"RETR {acc}_RAW.tar", f.write)
        ftp.quit()
    tarfile.open(tar).extractall(f"{d}/idat")
    for f in os.listdir(f"{d}/idat"):
        if f.endswith(".idat.gz") and not os.path.exists(f"{d}/idat/{f[:-3]}"):
            with gzip.open(f"{d}/idat/{f}") as i, open(f"{d}/idat/{f[:-3]}", "wb") as o: shutil.copyfileobj(i, o)
idats = idat_files()

# 2. metadata via acc.cgi (works when the FTP matrix folder does not)
txt = f"{d}/samples_soft.txt"
if not os.path.exists(txt) or os.path.getsize(txt) < 1000:
    r = requests.get(f"https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc={acc}&targ=gsm&form=text&view=brief",
                     headers={"User-Agent": "geo-research-copilot/0.1"}, timeout=120)
    r.raise_for_status(); open(txt, "w").write(r.text)

rows = []
for block in open(txt).read().split("^SAMPLE = ")[1:]:
    lines = block.splitlines(); row = {"gsm": lines[0].strip()}; n = 0
    for l in lines[1:]:
        if not l.startswith("!Sample_"): continue
        k, _, val = l[len("!Sample_"):].partition(" = ")
        if k == "title": row["title"] = val.strip()
        elif k == "characteristics_ch1":
            key, sep, v = val.partition(": ")
            if sep: row[key.strip()] = v.strip()
            else: row[f"char{n}"] = val.strip()
            n += 1
    rows.append(row)
df = pd.DataFrame(rows)
base = {f.split("_")[0]: f.replace("_Grn.idat", "").replace("_Red.idat", "") for f in idats}
df["basename"] = df["gsm"].map(base)
df["chip"] = df["basename"].str.split("_").str[1]
df.to_csv(f"{d}/sample_sheet.csv", index=False)

print(f"IDAT files: {len(idats)} | samples: {len(df)} | unmapped: {df['basename'].isna().sum()}")
for c in df.columns:
    if c in ("gsm", "basename"): continue
    vc = df[c].value_counts()
    print(f"\n{c}:" + (f"\n{vc.to_string()}" if len(vc) <= 8 else f" {len(vc)} distinct, e.g. {list(vc.index[:4])}"))

# pairing hint: trailing number in the title, per title prefix
t = df["title"].str.extract(r"^(.*?)\s*(\d+)\s*$")
print("\ncase numbers per title prefix:")
for pfx, g in t.dropna().groupby(0): print(f"  {pfx!r}: {sorted(g[1], key=int)}")
print("\nsaved", f"{d}/sample_sheet.csv")
