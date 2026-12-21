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
copyright = "Chair of Scientific Computing in Computer Science, TUM"
version, release = _read_autopas_version()

# -- General configuration ---------------------------------------------------

extensions = [
    "myst_parser",
    "sphinx_copybutton",
    "sphinx_design",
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

# Populate the right-hand "On this page" TOC with Breathe C++ classes/enums/methods
toc_object_entries = True
toc_object_entries_show_parents = "hide"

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
    "substitution",
    "tasklist",
]
myst_substitutions = {
    "version": version,
    "release": release,
    "version_badge": f"{{bdg-primary}}`v{release}`",
}
# MyST warns when strikethrough is used because LaTeX output does not support it;
# our Sphinx build targets HTML.
suppress_warnings = ["myst.strikethrough"]

# -- HTML output options -----------------------------------------------------

html_theme = "sphinx_book_theme"
html_title = f"AutoPas {version} Documentation"
templates_path = ["_templates"]
html_static_path = ["_static"]
html_css_files = ["custom.css"]
html_js_files = ["custom.js"]
html_favicon = "graphics/AutoPasLogo_Small.png"

html_theme_options = {
    "logo": {
        "text": "AutoPas",
        "image_light": "graphics/AutoPasLogo_Small.svg",
        "image_dark": "graphics/AutoPasLogo_Small_Dark.svg",
    },
    "repository_url": "https://github.com/AutoPas/AutoPas",
    "repository_branch": "master",
    "path_to_docs": "docs",
    "use_repository_button": True,
    "use_issues_button": True,
    "use_fullscreen_button": True,
    "search_as_you_type": True,
    "show_navbar_depth": 2,
    "home_page_in_toc": True,
    "primary_sidebar_end": ["sidebar-version.html"],
    "pygments_light_style": "friendly",
    "pygments_dark_style": "nord",
}


def _extract_itanium_parts(mangled_id: str) -> list[str]:
    """Decode length-prefixed identifiers from a Sphinx C++ _CPPv*N...E anchor ID."""
    match = re.match(r"^_CPPv\d+N(.+)E$", mangled_id)
    if not match:
        return []
    body = match.group(1)
    parts: list[str] = []
    pos = 0
    while pos < len(body):
        len_match = re.match(r"(\d+)", body[pos:])
        if not len_match:
            break
        length = int(len_match.group(1))
        start = pos + len_match.end()
        parts.append(body[start : start + length])
        pos = start + length
    return parts


def _clean_breathe_doctree(app, doctree) -> None:
    """Clean up Breathe-generated doctrees for readability.

    1. Remove noisy 'Subclassed by ...' CRTP instantiation lists.
    2. Disambiguate inner 'Value' enum TOC labels (e.g. ContainerOption::Value -> ContainerOption).
    """
    from docutils import nodes
    from sphinx import addnodes

    for para in list(doctree.findall(nodes.paragraph)):
        if isinstance(para.parent, addnodes.desc_content) and para.astext().startswith("Subclassed by "):
            para.parent.remove(para)

    for sig in doctree.findall(addnodes.desc_signature):
        if sig.get("_toc_name") == "Value":
            parts = [p for part in (sig.get("_toc_parts") or ()) for p in str(part).split("::")]
            if len(parts) >= 2 and parts[-1] == "Value":
                sig["_toc_name"] = parts[-2]
            else:
                for sid in sig.get("ids", ()):
                    id_parts = _extract_itanium_parts(sid)
                    if len(id_parts) >= 2 and id_parts[-1] == "Value":
                        sig["_toc_name"] = id_parts[-2]
                        break


def setup(app) -> None:
    """Register Sphinx event hooks (priority < 500 runs before TocTreeCollector)."""
    app.connect("doctree-read", _clean_breathe_doctree, priority=100)
