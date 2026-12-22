import json
import re

from pydantic import ValidationError

from backend.services.llm_service import call_llm
from backend.models.research import ResearchOption




def extract_json_array(raw: str) -> list:
    """Extract and repair Qwen's research-option JSON output."""

    if not raw:
        raise ValueError("Qwen returned an empty response")

    # Remove reasoning before the final answer.
    if "</think>" in raw:
        raw = raw.rsplit("</think>", 1)[-1]

    raw = re.sub(
        r"<think>.*?</think>",
        "",
        raw,
        flags=re.DOTALL | re.IGNORECASE
    )

    raw = re.sub(
        r"```(?:json)?",
        "",
        raw,
        flags=re.IGNORECASE
    ).replace("```", "").strip()

    # Find the beginning of the first JSON object.
    start = raw.find("{")

    if start == -1:
        raise ValueError("No JSON objects found")

    raw = raw[start:].strip()

    # Repair missing opening braces between research options.
    raw = re.sub(
        r'},\s*(?="id"\s*:)',
        '},\n{',
        raw
    )

    # Convert the object sequence into a JSON array.
    if raw.startswith("{"):
        raw = "[" + raw

    if not raw.rstrip().endswith("]"):
        raw = raw.rstrip() + "]"

    try:
        parsed = json.loads(raw)
    except json.JSONDecodeError as exc:
        raise ValueError(
            f"Qwen JSON repair failed: {exc}"
        ) from exc

    if isinstance(parsed, dict):
        parsed = [parsed]

    if not isinstance(parsed, list) or not parsed:
        raise ValueError("No research options found")

    if not all(isinstance(item, dict) for item in parsed):
        raise ValueError("Some research options are not JSON objects")

    return parsed



def generate_research_options(metadata: dict) -> list:

    system_prompt = """
You are an expert bioinformatics researcher.

Analyze the supplied GEO dataset metadata and propose 5 to 7
scientifically meaningful research analyses.

Return ONLY a valid JSON array.

Every object MUST contain these fields:

{
    "id": "short_snake_case_id",
    "title": "Analysis title",
    "question": "Research question",
    "required_data": ["data requirement"],
    "expected_outputs": ["expected output"],
    "feasible": true,
    "feasibility_reason": "Explanation",
    "difficulty": "Beginner"
}

Rules:

1. Use only the actual experimental design and available data.
2. Never invent experimental groups or measurements.
3. Consider sample count and biological replicates.
4. Distinguish exploratory analyses from statistically
   well-powered analyses.
5. Mark unsupported analyses as infeasible and explain why.
6. For RNA-seq, consider differential expression, pathway analysis,
   gene set enrichment and exploratory clustering where appropriate.
7. Do not claim that a treatment was measured if it is only
   mentioned in the study title or background.
8. Do not include reasoning, Markdown or text outside the JSON array.
9. Use only these difficulty values:
   Beginner, Intermediate, Advanced.
10. Return valid JSON with no trailing commas.
"""

    user_message = f"""
Analyze this GEO dataset.

Dataset metadata:
{json.dumps(metadata, indent=2, default=str)}

Generate research options based on the actual experimental
design and data availability.
"""

    raw = call_llm(
        [
            {"role": "system", "content": system_prompt},
            {"role": "user", "content": user_message}
        ],
        temperature=0.2,
        enable_thinking=False,
        max_tokens=3500
    )

    try:
        parsed_options = extract_json_array(raw)

        if not parsed_options:
            raise ValueError("Qwen returned an empty research-options array")

        validated_options = []

        for index, item in enumerate(parsed_options):
            try:
                option = ResearchOption(**item)
                validated_options.append(option.model_dump())

            except ValidationError as exc:
                raise ValueError(
                    f"Option {index + 1} failed schema validation: {exc}"
                ) from exc

        return validated_options

    except Exception as exc:
        raise ValueError(
            f"Research option generation failed: {exc}"
        ) from exc
    parsed_options = extract_json_array(raw)
    if not 5 <= len(parsed_options) <= 7:
    	raise ValueError(
        	f"Expected 5-7 research options, but recovered "
        	f"{len(parsed_options)} complete options"
    )

def validate_options_against_metadata(
    options: list,
    metadata: dict
) -> list:

    technology = (
        metadata.get("technology") or ""
    ).lower()

    sample_count = metadata.get("sample_count") or 0

    is_rna = any(
        term in technology
        for term in ["rna", "expression", "transcriptome"]
    )

    is_methylation = any(
        term in technology
        for term in ["methylation", "bisulfite"]
    )

    is_atac = "atac" in technology

    for option in options:

        title = option.get("title", "").lower()
        question = option.get("question", "").lower()
        analysis_text = title + " " + question

        if any(term in analysis_text for term in [
            "differential expression",
            "gene expression"
        ]):
            if not is_rna:
                option["feasible"] = False
                option["feasibility_reason"] = (
                    "This dataset does not contain RNA expression data."
                )

            elif sample_count < 4:
                option["feasible"] = False
                option["feasibility_reason"] = (
                    "Too few samples for meaningful differential expression."
                )

        if any(term in analysis_text for term in [
            "methylation",
            "differential methylation"
        ]):
            if not is_methylation:
                option["feasible"] = False
                option["feasibility_reason"] = (
                    "The dataset does not contain DNA methylation data."
                )

        if any(term in analysis_text for term in [
            "atac",
            "chromatin accessibility",
            "peak analysis"
        ]):
            if not is_atac:
                option["feasible"] = False
                option["feasibility_reason"] = (
                    "The dataset does not contain ATAC-seq data."
                )

    return options
