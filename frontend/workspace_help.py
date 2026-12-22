"""Concise, fixed explanatory hover text (no user HTML)."""
import html
import streamlit as st
HELP={
'Dataset Overview':'Metadata retrieved from GEO: organism, sample count, assay and study title. This is not a guarantee that usable raw data are available.',
'AI Understanding':'Model-generated interpretation of metadata. Check against the original study before relying on it.',
'Research Directions':'Candidate questions derived from study metadata. Confirm the actual files, controls, and replicates before choosing.',
'Computational Steps':'Advisory methods and inputs/outputs. The actual execution may differ based on observed files and feasibility.',
'Dynamic execution v2':'Inspect actual downloaded inputs, generate or select stage-specific Python/R scripts, and run in isolated Docker. Results remain scientifically unvalidated.',
'Research results dashboard':'Open completed analysis artifacts: tables, plots, QC and numerical checks. Numerical consistency does not prove biological validity.',
'Scientific report generator':'Create a printable HTML summary of recorded research methods, outputs, provenance and limitations.',
'Independent reference benchmark':'Compare against an independently supplied comparable reference using exact IDs and configured numerical tolerances.',
'Reproducible research package':'Download successful scripts, output files and hashes for review and manual reconstruction. No automatic replay.',
'DNA methylation analysis':'Compare processed beta matrices using reviewed groups and limma M-value testing. Raw IDAT preprocessing is not included.',
'ATAC / multiome analysis':'Analyze processed accessibility matrices and optional paired RNA using QC, LSI/PCA and joint embedding.',
'Projects':'Organize datasets and objectives within your own authenticated account. Jobs preserve snapshots even after project edits.',
'Job queue':'Persist submitted jobs and run one at a time. Cancellation stops managed analysis containers; other stages stop at checkpoints.',
'Resource usage':'View retained-job usage estimates and local storage. Allocation-hours and estimated cost are not measured CPU utilization or billing.',
'DESeq2':'Models raw integer RNA-seq counts using negative-binomial distributions; requires a reviewed experimental design and suitable replicates.',
'PCA':'Principal component analysis summarizes major variance patterns. Separation may reflect biology or unwanted technical effects.',
'UMAP':'Nonlinear visualization of local neighborhood structure; distances and isolated islands are not direct statistical evidence.',
'Leiden':'Graph community detection for cell clusters. Resolution changes granularity; clusters are not automatically verified cell types.',
'GRN':'Infer candidate regulatory interactions from expression. Predicted edges do not establish causal regulation.',
'Pathway enrichment':'Test overlap or ranking of genes against documented gene sets. Use the appropriate organism and background.',
'Trajectory':'Estimate relative progression along expression neighborhoods; pseudotime is not real elapsed time or proof of lineage.',
'Cell communication':'Screen expression of ligand–receptor pairs using a reference; this is not direct evidence of physical signaling.',
'Cell annotation':'Suggest or review cell identities based on marker evidence; retain uncertainty and check reference provenance.',
'Volcano plot':'Shows effect size versus statistical significance. Review adjusted p-values, filtering, contrast direction and study design.',
}
def hint(label,description=None):
    d=description or HELP.get(label)
    if d:
        st.markdown(f'<span tabindex="0" title="{html.escape(d,quote=True)}" style="font-size:0.9rem;color:#167a85;cursor:help;border-bottom:1px dotted currentColor;">ⓘ {html.escape(label)}</span>',unsafe_allow_html=True)
def glossary():
    for label,desc in HELP.items():hint(label,desc)
