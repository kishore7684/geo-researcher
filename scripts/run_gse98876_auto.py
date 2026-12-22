from pathlib import Path
from backend.engine.engine import Pipeline
from backend.engine.steps_methylation import dmp_step, adjust_step

D = str(Path.home() / "geo_data/GSE98876")
remediations = {"lambda": lambda r: (adjust_step(), {"dir": D})}   # lambda warning -> insert refit step
Pipeline(Path.home() / "runs/gse98876_auto", remediations=remediations).add(dmp_step(), {"dir": D}).run()
