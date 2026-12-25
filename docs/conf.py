import os
import sys
from importlib import import_module
from pathlib import Path

project = "SBody"
copyright = "2021-2026, Tai Zhou"
author = "Tai Zhou"

extensions = [
    "sphinx.ext.githubpages",
    "sphinx.ext.mathjax",
    "sphinx.ext.todo",
    "breathe",
    "myst_parser",
]
myst_enable_extensions = ["dollarmath"]
exclude_patterns = ["agents", "AGENTS.md", "**/AGENTS.md", "Thumbs.db", ".DS_Store"]

html_theme = "pydata_sphinx_theme"
html_theme_options = {
    "github_url": "https://github.com/Tai-Zhou/SBody",
    "logo": {"text": project},
}
html_show_sourcelink = False

breathe_projects = {"SBody": "../doxygen"}
breathe_default_project = "SBody"

# Only import the extension selected by the CMake build that produced the XML.
module_file = Path(__file__).parent / breathe_projects["SBody"] / "sbopy.txt"
module_path = Path(module_file.read_text().strip()) if module_file.is_file() else None
if module_path and module_path.is_file():
    sys.path.insert(0, str(module_path.parent))
    if Path(import_module("sbopy").__file__).resolve() != module_path.resolve():
        raise ImportError(f"Expected the sbopy extension at {module_path}")
    extensions.append("sphinx.ext.autodoc")
elif os.environ.get("SBODY_REQUIRE_PYTHON_DOCS") == "1":
    raise ImportError(
        "Python API documentation requires sbopy. Configure with WITH_PYTHON=ON "
        "and BUILD_DOC_ONLY=OFF, then build the sbopy and docs targets."
    )
else:
    exclude_patterns.append("python")
