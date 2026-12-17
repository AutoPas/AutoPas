"""Sphinx configuration for the AutoPas documentation."""

from __future__ import annotations

import os
import re
from pathlib import Path

ROOT_DIR = Path(__file__).resolve().parent.parent


def _read_autopas_version() -> tuple[str, str]:
    """Read major.minor and major.minor.patch from version.cmake."""
    version_file = ROOT_DIR / "version.cmake"
    if not version_file.is_file():
        return "0.0", "0.0.0"

    content = version_file.read_text(encoding="utf-8")
    parts: dict[str, str] = {}
    for key in ("MAJOR", "MINOR", "PATCH"):
        match = re.search(rf"set\(AutoPas_VERSION_{key}\s+(\d+)\)", content)
        if match:
            parts[key] = match.group(1)

    if len(parts) == 3:
        short_ver = f"{parts['MAJOR']}.{parts['MINOR']}"
        full_ver = f"{short_ver}.{parts['PATCH']}"
        return short_ver, full_ver
    return "0.0", "0.0.0"


# -- Project information -----------------------------------------------------

project = "AutoPas"
author = "AutoPas Developers"
copyright = "AutoPas Developers"
version, release = _read_autopas_version()

# -- General configuration ---------------------------------------------------

extensions = [
    "myst_parser",
    "sphinx_copybutton",
    "breathe",
]

# -- Breathe (Doxygen XML -> Sphinx C++ API) ---------------------------------


def _resolve_doxygen_xml_dir() -> Path:
    """Resolve the Doxygen XML directory from env var or common CMake build paths."""
    env_dir = os.environ.get("AUTOPAS_DOXYGEN_XML_DIR")
    if env_dir:
        return Path(env_dir)
    for candidate in (
        ROOT_DIR / "build" / "doc_doxygen_xml" / "xml",
        ROOT_DIR / "build" / "doc_doxygen" / "xml",
    ):
        if candidate.is_dir():
            return candidate
    return ROOT_DIR / "build" / "doc_doxygen_xml" / "xml"


breathe_projects = {
    "AutoPas": str(_resolve_doxygen_xml_dir()),
}
breathe_default_project = "AutoPas"

source_suffix = {
    ".md": "markdown",
    ".rst": "restructuredtext",
}

root_doc = "index"

# Exclude non-Sphinx files living in docs/ (Doxygen templates, helper scripts,
# and the GitHub-only userdoc/README.md hub which is superseded by docs/index.md).
exclude_patterns = [
    "_build",
    "Thumbs.db",
    ".DS_Store",
    "userdoc/README.md",
]

# -- MyST Markdown configuration ---------------------------------------------

myst_heading_anchors = 3
myst_enable_extensions = [
    "colon_fence",
    "deflist",
    "strikethrough",
    "tasklist",
]
# MyST warns when strikethrough is used because LaTeX output does not support it;
# our Sphinx build targets HTML.
suppress_warnings = ["myst.strikethrough"]

# -- HTML output options -----------------------------------------------------

html_theme = "furo"
html_title = f"AutoPas {version}"
html_logo = "graphics/AutoPasLogo_Small.svg"
html_favicon = "graphics/AutoPasLogo_Small.png"

html_theme_options = {
    "source_repository": "https://github.com/AutoPas/AutoPas/",
    "source_branch": "master",
    "source_directory": "docs/",
}
