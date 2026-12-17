"""Local, offline Streamlit bridge for EasyLab's editable paste grid."""

from __future__ import annotations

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
