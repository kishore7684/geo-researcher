"""Trusted QA reference, executed offline in the approved GRN Docker image."""
from pathlib import Path
import json
import importlib.metadata as md

import dask
dask.config.set({"dataframe.query-planning": False})
import pandas as pd
from distributed import Client, LocalCluster
from arboreto.algo import grnboost2

def main():
    x=pd.read_csv("/inputs/grn_expression.tsv.gz",sep="\t",index_col=0,
                  dtype={"cell_id":str},keep_default_na=False)
    tfs=Path("/inputs/tf_names.txt").read_text().splitlines()
    # In-process Dask scheduler/workers: no internet or external scheduler.
    # Use one worker/thread to ensure reproducibility and avoid process startup.
    with LocalCluster(n_workers=1,threads_per_worker=1,processes=False,
                      protocol="inproc",dashboard_address=None) as cluster:
        with Client(cluster) as client:
            edges=grnboost2(expression_data=x,tf_names=tfs,
                            client_or_address=client,seed=42,verbose=False)
    edges=edges.loc[edges.importance>0,["TF","target","importance"]]
    edges=edges.sort_values(["importance","TF","target"],ascending=[False,True,True])
    edges.to_csv("/work/grn_edges.tsv",sep="\t",index=False)
    packages=("arboreto","dask","distributed","numpy","pandas","scikit-learn","scipy")
    Path("/work/versions.json").write_text(json.dumps({k:md.version(k) for k in packages},indent=2))

if __name__=="__main__":main()
