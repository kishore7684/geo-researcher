
from pathlib import Path
import json
import os
import re
from typing import Optional

import requests
from dotenv import load_dotenv
from pydantic import BaseModel, ValidationError


PROJECT_ROOT = Path(__file__).resolve().parents[2]
load_dotenv(PROJECT_ROOT / ".env", override=False)
load_dotenv(PROJECT_ROOT / "backend" / ".env", override=True)


class StudySummary(BaseModel):
    research_question: str
    biological_context: str
    experimental_design: str
    data_type: str
    organism: str
    key_comparison: Optional[str] = None
    potential_value: str


def _with_spec(messages):
    path = os.path.expanduser(
        os.getenv("LLM_SYSTEM_PROMPT_FILE", "")
    )

    if not path or not os.path.exists(path):
        return messages

    spec = Path(path).read_text().strip()
    spec += (
        "\n\nFor this request, follow the output format "
        "defined by the task below, even if it differs "
        "from the usual report structure."
    )

    msgs = list(messages)

    if msgs and msgs[0]["role"] == "system":
        msgs[0] = {
            "role": "system",
            "content": spec + "\n\n" + msgs[0]["content"],
        }
    else:
        msgs.insert(0, {"role": "system", "content": spec})

    return msgs


def call_llm(
    messages: list,
    temperature: float = 0.2,
    *,
    enable_thinking: Optional[bool] = None,
    max_tokens: Optional[int] = None,
) -> str:

    base = os.getenv(
        "LLM_BASE_URL",
        "https://openrouter.ai/api/v1",
    ).rstrip("/")

    model = os.getenv(
        "LLM_MODEL",
        "meta-llama/llama-3.1-8b-instruct",
    )

    key = os.getenv("LLM_API_KEY") or (
        os.getenv("OPENROUTER_API_KEY")
        if "openrouter.ai" in base
        else None
    )

    if "openrouter.ai" in base and not key:
        raise RuntimeError(
            "OpenRouter requires LLM_API_KEY or OPENROUTER_API_KEY."
        )

    headers = {
        "Content-Type": "application/json",
    }

    if key:
        headers["Authorization"] = f"Bearer {key}"

    if enable_thinking is None:
        enable_thinking = (
            os.getenv("LLM_ENABLE_THINKING", "false").lower()
            in ("true", "1", "yes")
        )

    token_budget = (
        max_tokens
        if max_tokens is not None
        else int(os.getenv("LLM_MAX_TOKENS", "2000"))
    )

    body = {
        "model": model,
        "messages": _with_spec(messages),
        "temperature": temperature,
        "max_tokens": token_budget,
    }

    if enable_thinking is not None:
        body["chat_template_kwargs"] = {
            "enable_thinking": enable_thinking
        }

    response = requests.post(
        f"{base}/chat/completions",
        headers=headers,
        json=body,
        timeout=int(os.getenv("LLM_TIMEOUT", "300")),
    )

    if response.status_code != 200:
        raise RuntimeError(
            f"LLM error {response.status_code}: "
            f"{response.text[:1000]}"
        )

    result = response.json()
    choice = result["choices"][0]

    if choice.get("finish_reason") == "length":
        raise ValueError(
            "Qwen response was truncated because it reached "
            "max_tokens. Increase the token budget or reduce "
            "the requested output size."
        )

    content = choice.get("message", {}).get("content")

    if not isinstance(content, str) or not content.strip():
        raise ValueError(
            "Qwen returned empty or invalid message content."
        )

    return content.strip()


def extract_json_object(raw: str) -> dict:
    cleaned = raw.strip()

    cleaned = re.sub(
        r"<think>.*?</think>",
        "",
        cleaned,
        flags=re.DOTALL | re.IGNORECASE,
    )

    cleaned = re.sub(
        r"<think>.*$",
        "",
        cleaned,
        flags=re.DOTALL | re.IGNORECASE,
    )

    cleaned = re.sub(
        r"```(?:json)?",
        "",
        cleaned,
        flags=re.IGNORECASE,
    )

    cleaned = cleaned.replace("```", "").strip()

    decoder = json.JSONDecoder()

    for index, char in enumerate(cleaned):
        if char == "{":
            try:
                parsed, _ = decoder.raw_decode(cleaned[index:])

                if isinstance(parsed, dict):
                    return parsed

            except json.JSONDecodeError:
                continue

    raise ValueError("No valid JSON object found in LLM response.")


def summarize_dataset(metadata: dict) -> dict:
    system_prompt = """You are a bioinformatics expert.
Analyze GEO dataset metadata and return a JSON object.

Return ONLY valid JSON. No explanation. No markdown.
No backticks.

The JSON must contain:
- research_question
- biological_context
- experimental_design
- data_type
- organism
- key_comparison
- potential_value

Now analyze the dataset below and return a JSON object.
"""

    user_message = f"""Title: {metadata.get('title')}
Summary: {metadata.get('summary')}
Technology: {metadata.get('technology')}
Organism: {metadata.get('organism')}
Samples: {metadata.get('sample_count')}
Sample conditions: {', '.join(metadata.get('sample_conditions', [])[:10])}
"""

    raw = call_llm([
        {"role": "system", "content": system_prompt},
        {"role": "user", "content": user_message},
    ])

    try:
        parsed = extract_json_object(raw)
        validated = StudySummary(**parsed)
        return validated.model_dump()

    except (ValueError, ValidationError) as error:
        return {
            "error": (
                "LLM returned invalid structured output: "
                f"{error}"
            ),
            "raw": raw[:4000],
        }
