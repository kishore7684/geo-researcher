"""Allowlisted workflow definitions.

Only workflows registered here can be executed by the backend.
"""

from dataclasses import dataclass
from pathlib import Path
from typing import Tuple


@dataclass(frozen=True)
class WorkflowStage:
    stage_id: str
    description: str
    script: str
    expected_outputs: Tuple[str, ...]
    execution_type: str = "python"


@dataclass(frozen=True)
class WorkflowDefinition:
    workflow_id: str
    accession: str
    analysis_type: str
    stages: Tuple[WorkflowStage, ...]


GSE99884_BULK_RNASEQ = WorkflowDefinition(
    workflow_id="bulk_rnaseq_deseq2",
    accession="GSE99884",
    analysis_type="bulk_rnaseq",
    stages=(
        WorkflowStage(
            stage_id="prepare_counts",
            description="Prepare raw count matrix and sample metadata",
            script="execution/scripts/prepare_geo_counts.py",
            expected_outputs=(
                "data/geo/GSE99884/processed/raw_counts.tsv",
                "data/geo/GSE99884/processed/sample_metadata.tsv",
            ),
        ),
        WorkflowStage(
            stage_id="download_annotations",
            description="Download Saccharomyces cerevisiae gene annotations",
            script="execution/scripts/download_yeast_annotations.py",
            expected_outputs=(
                "data/geo/GSE99884/processed/SGD_features.tab",
            ),
        ),
        WorkflowStage(
            stage_id="deseq2",
            description="Run differential expression analysis with DESeq2",
            script="execution/scripts/deseq2_analysis.R",
            expected_outputs=(
                "data/geo/GSE99884/results/Clioquinol_vs_DMSO.tsv",
                "data/geo/GSE99884/results/differential_expression.tsv",
            ),
            execution_type="docker",
        ),
        WorkflowStage(
            stage_id="map_gene_ids",
            description="Map yeast systematic identifiers to gene symbols",
            script="execution/scripts/map_yeast_gene_ids.py",
            expected_outputs=(
                "data/geo/GSE99884/processed/yeast_gene_mapping.tsv",
                "data/geo/GSE99884/results/Clioquinol_vs_DMSO_annotated.tsv",
                "data/geo/GSE99884/results/unmapped_yeast_genes.tsv",
                "data/geo/GSE99884/results/Clioquinol_vs_DMSO_ranked_symbols.tsv",
            ),
        ),
        WorkflowStage(
            stage_id="gsea",
            description="Run gene set enrichment analysis",
            script="execution/scripts/run_gsea.py",
            expected_outputs=(
                "data/geo/GSE99884/results/GSEA/GO_BP_GSEA.tsv",
                "data/geo/GSE99884/results/GSEA/KEGG_GSEA.tsv",
            ),
        ),
    ),
)


WORKFLOW_REGISTRY = {
    GSE99884_BULK_RNASEQ.workflow_id: GSE99884_BULK_RNASEQ,
}


def get_workflow(workflow_id: str) -> WorkflowDefinition:
    """Return a registered workflow or reject the request."""
    try:
        return WORKFLOW_REGISTRY[workflow_id]
    except KeyError:
        raise ValueError(f"Unregistered workflow: {workflow_id}")


def validate_workflow_files(project_root: Path, workflow: WorkflowDefinition):
    """Check that all registered workflow scripts exist."""
    project_root = project_root.resolve()
    missing = []

    for stage in workflow.stages:
        script_path = (project_root / stage.script).resolve()

        if not script_path.is_relative_to(project_root):
            raise ValueError(f"Invalid script path in registry: {stage.script}")

        if not script_path.is_file():
            missing.append(stage.script)

    if missing:
        raise FileNotFoundError(
            "Workflow scripts missing: " + ", ".join(missing)
        )
