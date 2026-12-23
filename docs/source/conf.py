"""Sphinx settings. Build locally: sphinx-build -W docs/source docs/build/html"""
import glob
import os
import shutil
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
sys.path.insert(0, os.path.join(HERE, "..", "..", "src"))
from signalvelocity import __version__  # noqa: E402

project = "SignalVelocity"
author = "Wojciech Rosikiewicz"
copyright = "2025-2026, Wojciech Rosikiewicz"
release = version = __version__

extensions = ["myst_parser", "sphinx_copybutton", "sphinxarg.ext", "sphinx.ext.mathjax"]
myst_enable_extensions = ["dollarmath", "colon_fence", "deflist"]
myst_heading_anchors = 3
exclude_patterns = ["figures/*.py"]

html_theme = "sphinx_rtd_theme"
html_title = f"SignalVelocity {release}"
html_static_path = ["_static"]
html_css_files = ["custom.css"]
html_theme_options = {"navigation_depth": 3, "collapse_navigation": False}
html_context = {"display_github": True, "github_user": "forrest1988", "github_repo": "signalvelocity",
                "github_version": "dev/v0.3-easy-cli", "conf_py_path": "/docs/source/"}
html_show_sourcelink = False


def copy_example_pages(app, error):
    """Put the interactive pages of docs/examples next to the documentation, in examples/."""
    if error or app.builder.format != "html":
        return
    out = os.path.join(app.outdir, "examples")
    os.makedirs(out, exist_ok=True)
    for page in glob.glob(os.path.join(HERE, "..", "examples", "*.viewer.html")):
        shutil.copy(page, out)


def setup(app):
    app.connect("build-finished", copy_example_pages)
