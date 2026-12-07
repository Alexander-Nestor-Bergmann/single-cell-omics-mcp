"""Step log and software versions."""

from __future__ import annotations

import platform
import sys
import time
from datetime import UTC, datetime
from importlib import metadata
from typing import Any

from pydantic import BaseModel, Field

TRACKED_PACKAGES = [
    "single-cell-omics-mcp",
    "scanpy",
    "anndata",
    "numpy",
    "scipy",
    "pandas",
    "scikit-learn",
    "igraph",
    "leidenalg",
    "pydeseq2",
    "scikit-image",
    "torch",
    "transformers",
    "mcp",
    "anthropic",
]


class Step(BaseModel):
    index: int
    step: str
    parameters: dict[str, Any]
    result: dict[str, Any] = Field(description="Headline numbers of the step's result")
    started_utc: str
    seconds: float


class Environment(BaseModel):
    python: str
    platform: str
    packages: dict[str, str]


class Provenance(BaseModel):
    dataset: dict[str, Any] | None
    seed: int
    environment: Environment
    steps: list[Step]


def environment() -> Environment:
    packages = {}
    for name in TRACKED_PACKAGES:
        try:
            packages[name] = metadata.version(name)
        except metadata.PackageNotFoundError:
            packages[name] = "not installed"
    return Environment(
        python=sys.version.split()[0],
        platform=platform.platform(),
        packages=packages,
    )


class StepLog:
    def __init__(self) -> None:
        self.steps: list[Step] = []

    def record(self, step: str, parameters: dict, result: dict, started: float) -> None:
        self.steps.append(
            Step(
                index=len(self.steps) + 1,
                step=step,
                parameters=parameters,
                result=result,
                started_utc=datetime.fromtimestamp(started, tz=UTC).isoformat(timespec="seconds"),
                seconds=round(time.time() - started, 2),
            )
        )
