"""Dialog intent schemas.

The system does not embed an LLM. An external agent translates natural language
into an IntentPatch, which is validated here before touching a run.
"""
from __future__ import annotations

from enum import Enum
from typing import Any

from pydantic import BaseModel, Field, field_validator


class IntentType(str, Enum):
    SET_PURPOSE = "set_purpose"
    SET_PARAM = "set_param"
    RERUN_FROM = "rerun_from"
    ADD_FIGURE = "add_figure"
    SET_PANEL = "set_panel"
    EXCLUDE_FOVS = "exclude_fovs"
    EXPORT = "export"
    TOGGLE_SPATIAL = "toggle_spatial"
    SET_SAMPLES = "set_samples"
    TOGGLE_INTEGRATION = "toggle_integration"
    SET_INTEGRATION_METHOD = "set_integration_method"
    SET_SEGMENTATION_MODE = "set_segmentation_mode"
    SET_CONFIRM_MODE = "set_confirm_mode"


class IntentPatch(BaseModel):
    """A single validated change request from the dialog layer."""

    intent: IntentType
    path: str = ""
    value: Any = None
    reason: str = ""

    @field_validator("path")
    @classmethod
    def _path_safety(cls, v: str) -> str:
        if ".." in v or v.startswith("/"):
            raise ValueError("unsafe parameter path")
        return v


class PatchBatch(BaseModel):
    """A group of patches applied atomically to create one revision."""

    patches: list[IntentPatch] = Field(default_factory=list, min_length=1)
    note: str = ""


class DialogTurn(BaseModel):
    """One dialog exchange recorded for auditability."""

    run_id: str
    revision: int
    user_text: str
    patches: list[IntentPatch]
    applied: bool
    message: str
