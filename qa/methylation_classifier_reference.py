"""QA oracle only. The held-out outcomes are absent from every container."""
import json
from importlib.metadata import version
import pandas as pd
from sklearn.ensemble import RandomForestClassifier

x=pd.read_csv("/inputs/methylation_betas.tsv.gz",sep="\t",index_col=0,keep_default_na=False,
              na_values=["NA"],float_precision="round_trip").T
m=pd.read_csv("/inputs/train_labels.tsv",sep="\t",index_col="sample_id",dtype=str)
test=pd.read_csv("/inputs/holdout_samples.tsv",sep="\t",dtype=str)["sample_id"].tolist()
assert x.index.is_unique and x.columns.is_unique and m.index.is_unique
assert len(test)==len(set(test)) and set(test).isdisjoint(m.index) and set(x.index)==set(test)|set(m.index)
train=x.loc[m.index]
eligible=train.columns[train.notna().all() & (train.nunique()>1)]
score=(train.loc[m.condition=="case",eligible].mean()-train.loc[m.condition=="control",eligible].mean()).abs()
features=sorted(eligible,key=lambda g:(-score[g],g))[:50]
assert len(features)==50
a=train[features]
b=x.loc[test,features].fillna(a.median())
model=RandomForestClassifier(n_estimators=128,max_features="sqrt",random_state=42,n_jobs=1,class_weight="balanced")
model.fit(a.to_numpy(float),m.condition.to_numpy())
pd.DataFrame({"probe_id":features,"score":score.loc[features].to_numpy()}).to_csv(
    "/work/selected_probes.tsv",sep="\t",index=False)
pd.DataFrame({"sample_id":test,"predicted_group":model.predict(b.to_numpy(float)),
              "prob_case":model.predict_proba(b.to_numpy(float))[:,list(model.classes_).index("case")]}).to_csv(
    "/work/predictions.tsv",sep="\t",index=False)
with open("/work/versions.json","w") as f:
    json.dump({k:version(k) for k in ["pandas","numpy","scikit-learn"]},f)
