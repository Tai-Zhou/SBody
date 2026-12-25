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
