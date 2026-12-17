"""Local, offline Streamlit bridge for EasyLab's editable paste grid."""

from __future__ import annotations

import hashlib
from html import escape
from pathlib import Path
from typing import Any

import streamlit.components.v1 as components


_frontend = Path(__file__).resolve().parent / "frontend"
_component = components.declare_component("easylab_paste_grid", path=str(_frontend))


def paste_grid(
    value: str,
    *,
    label: str,
    issues: list[dict[str, Any]] | None = None,
    placeholder: str = "",
    has_header: bool = True,
    min_columns: int = 1,
    key: str,
) -> str:
    """Render the shared grid and return its exact TSV/CSV source string."""

    result = _component(
        value=value,
        label=label,
        issues=issues or [],
        placeholder=placeholder,
        hasHeader=has_header,
        minColumns=min_columns,
        key=key,
        default=value,
    )
    return result if isinstance(result, str) else value


def draft_commit_receipt(paste_text: str, run_id: str, revision: int) -> str:
    """Hidden parent-DOM receipt for the exact UTF-8 text persisted to disk."""

    digest = hashlib.sha256(paste_text.encode("utf-8")).hexdigest()
    return (
        '<span hidden data-easylab-draft '
        'data-easylab-draft-protocol="1" '
        f'data-easylab-draft-sha256="{digest}" '
        f'data-easylab-draft-run-id="{escape(str(run_id), quote=True)}" '
        f'data-easylab-draft-revision="{int(revision)}"></span>'
    )


def draft_error_receipt(code: str) -> str:
    """Hidden failure marker; deliberately does not match the success selector."""

    return (
        '<span hidden data-easylab-draft-error '
        'data-easylab-draft-protocol="1" '
        f'data-easylab-draft-error-code="{escape(code, quote=True)}"></span>'
    )


def draft_offer_receipt(baseline_text: str) -> str:
    """Marker for an untouched recovery choice that is already safe on disk."""

    digest = hashlib.sha256(baseline_text.encode("utf-8")).hexdigest()
    return (
        '<span hidden data-easylab-draft-offer '
        'data-easylab-draft-protocol="1" '
        f'data-easylab-draft-offer-sha256="{digest}"></span>'
    )
