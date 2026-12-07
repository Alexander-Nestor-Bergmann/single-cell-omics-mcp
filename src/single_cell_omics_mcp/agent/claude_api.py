"""Tool-use agent on the Claude API, with tools served over MCP."""

from __future__ import annotations

import json
import os
import sys
import time
from dataclasses import dataclass, field
from typing import Any, Protocol

from mcp import Client, StdioServerParameters

DEFAULT_MODEL = "claude-opus-5-5"
MAX_TURNS = 20

SYSTEM_PROMPT = """\
You answer questions about one single-cell RNA-seq dataset of healthy human kidney cortex \
by calling analysis tools. The person asking will check your answer against the data.

- Every number or label in your answer must come from a tool result in this conversation. \
Do not answer from memory and do not estimate.
- Use each tool's default parameters unless the question asks for something else.
- Most tools need load_dataset, then run_qc, then cluster_cells to have been called first; \
each tool's description says what it needs. Call only the tools the question needs.
- If the tools cannot answer the question (for example it asks about information that is \
not in the dataset), say so: set answerable to false and value to null. A clear "this \
cannot be answered from this data" is a correct answer; a guess is not.
- When you are done, call final_answer exactly once. Put the single number or label asked \
for in `value`. Give proportions, accuracies and other scores as a number between 0 and 1. \
Give labels exactly as the tools spell them.
"""

FINAL_ANSWER_TOOL = {
    "name": "final_answer",
    "description": "Submit the answer. Call this once, after the tool calls that support it.",
    "strict": True,
    "input_schema": {
        "type": "object",
        "properties": {
            "answer": {
                "type": "string",
                "description": "The answer in one to three plain sentences, with the "
                "numbers that support it.",
            },
            "value": {
                "anyOf": [{"type": "number"}, {"type": "string"}, {"type": "null"}],
                "description": "The single number or label asked for; null if not answerable.",
            },
            "answerable": {
                "type": "boolean",
                "description": "False if the question cannot be answered with the tools.",
            },
        },
        "required": ["answer", "value", "answerable"],
        "additionalProperties": False,
    },
}


class MissingCredentials(RuntimeError):
    pass


class LLM(Protocol):
    """Model interface used by the agent loop."""

    model: str

    async def create(self, system: str, messages: list[dict], tools: list[dict]) -> Any: ...


class AnthropicLLM:
    """Claude via the Anthropic API. Credentials come from the environment."""

    def __init__(self, model: str | None = None, effort: str | None = None) -> None:
        import anthropic

        self.model = model or os.environ.get("SINGLE_CELL_OMICS_MODEL", DEFAULT_MODEL)
        self.effort = effort or os.environ.get("SINGLE_CELL_OMICS_EFFORT", "medium")
        self._client = anthropic.AsyncAnthropic()
        c = self._client
        if not (c.api_key or c.auth_token or getattr(c, "credentials", None)):
            raise MissingCredentials("No Anthropic credentials found in the environment.")

    async def create(self, system: str, messages: list[dict], tools: list[dict]) -> Any:
        return await self._client.messages.create(
            model=self.model,
            max_tokens=16000,
            system=system,
            messages=messages,
            tools=tools,
            thinking={"type": "adaptive"},
            output_config={"effort": self.effort},
        )


@dataclass
class ToolCall:
    tool: str
    arguments: dict
    is_error: bool
    seconds: float
    result: Any


@dataclass
class AgentRun:
    question: str
    model: str
    answer: str | None = None
    value: Any = None
    answerable: bool | None = None
    calls: list[ToolCall] = field(default_factory=list)
    provenance: dict | None = None
    turns: int = 0
    input_tokens: int = 0
    output_tokens: int = 0
    stopped: str = "final_answer"

    def to_dict(self) -> dict:
        return {
            "question": self.question,
            "model": self.model,
            "answer": self.answer,
            "value": self.value,
            "answerable": self.answerable,
            "turns": self.turns,
            "input_tokens": self.input_tokens,
            "output_tokens": self.output_tokens,
            "stopped": self.stopped,
            "calls": [vars(c) for c in self.calls],
            "provenance": self.provenance,
        }


class AgentError(RuntimeError):
    pass


def mcp_tools_as_anthropic(tools: list) -> list[dict]:
    """Convert MCP tool definitions to Anthropic tool definitions."""
    return [
        {"name": t.name, "description": t.description or "", "input_schema": t.input_schema}
        for t in tools
    ]


async def call_mcp_tool(client: Client, name: str, arguments: dict) -> ToolCall:
    start = time.time()
    try:
        result = await client.call_tool(name, arguments)
        text = "\n".join(c.text for c in result.content if getattr(c, "type", "") == "text")
        is_error = bool(result.is_error)
        payload: Any = result.structured_content if result.structured_content else text
        if is_error:
            payload = text
    except Exception as exc:  # noqa: BLE001 - any transport failure is reported to the model
        is_error, payload = True, f"{type(exc).__name__}: {exc}"
    return ToolCall(name, arguments, is_error, round(time.time() - start, 2), payload)


async def run_agent(
    question: str, client: Client, llm: LLM, max_turns: int = MAX_TURNS
) -> AgentRun:
    """Answer a question with the tools of a connected MCP client."""
    listed = await client.list_tools()
    # get_provenance is called by the harness, not offered to the model
    tools = mcp_tools_as_anthropic([t for t in listed.tools if t.name != "get_provenance"])
    tools.append(FINAL_ANSWER_TOOL)

    run = AgentRun(question=question, model=llm.model)
    messages: list[dict] = [{"role": "user", "content": question}]
    reminded = False

    while run.answer is None:
        if run.turns >= max_turns:
            run.stopped = "max_turns"
            break
        response = await llm.create(SYSTEM_PROMPT, messages, tools)
        run.turns += 1
        usage = getattr(response, "usage", None)
        run.input_tokens += getattr(usage, "input_tokens", 0) or 0
        run.output_tokens += getattr(usage, "output_tokens", 0) or 0

        if response.stop_reason in ("refusal", "max_tokens"):
            run.stopped = response.stop_reason
            break

        # keep the full assistant turn, including thinking blocks
        messages.append({"role": "assistant", "content": response.content})
        requests = [b for b in response.content if b.type == "tool_use"]

        if not requests:
            if reminded:
                run.stopped = "no_final_answer"
                break
            reminded = True
            messages.append(
                {"role": "user", "content": "Please submit your answer by calling final_answer."}
            )
            continue

        results = []
        for block in requests:
            if block.name == "final_answer":
                run.answer = str(block.input.get("answer", ""))
                run.value = block.input.get("value")
                run.answerable = bool(block.input.get("answerable", True))
                content, is_error = "Recorded.", False
            else:
                call = await call_mcp_tool(client, block.name, dict(block.input))
                run.calls.append(call)
                is_error = call.is_error
                content = call.result if isinstance(call.result, str) else json.dumps(call.result)
            results.append(
                {
                    "type": "tool_result",
                    "tool_use_id": block.id,
                    "content": content,
                    "is_error": is_error,
                }
            )
        # all tool results of a turn go in one user message
        messages.append({"role": "user", "content": results})

    provenance = await call_mcp_tool(client, "get_provenance", {})
    run.provenance = provenance.result if not provenance.is_error else None
    return run


def stdio_server() -> StdioServerParameters:
    """Parameters for starting the MCP server as a subprocess."""
    return StdioServerParameters(
        command=sys.executable,
        args=["-m", "single_cell_omics_mcp.server.mcp_server"],
        env=dict(os.environ),
    )


async def answer_question(question: str, llm: LLM | None = None) -> AgentRun:
    """Start a server, answer one question, shut the server down."""
    async with Client(stdio_server(), read_timeout_seconds=1800) as client:
        return await run_agent(question, client, llm or AnthropicLLM())
