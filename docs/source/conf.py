import os
import re
from sphinx import highlighting
from IPython.lib.lexers import IPythonConsoleLexer, IPyLexer
from sage_docbuild.conf import (
    html_theme_options,
    pygments_style,
    pygments_dark_style,
    html_css_files,
    skip_TESTS_block,
    mathjax3_config,
    default_role,
)

extensions = [
    # We need to use SageMath's autodoc to render nested classes in categories
    # correctly. Otherwise they just render as "alias for" in the
    # documentation.
    "sage_docbuild.ext.sage_autodoc",
    "sphinx.ext.todo",
    "sphinx.ext.mathjax",
    "sphinx.ext.viewcode",
    "sphinx.ext.intersphinx",
    # "myst_nb",
    # "jupyter_sphinx",
]

# The suffix of source filenames.
source_suffix = ".rst"

# The root toctree document.
root_doc = "index"

# General information about the project.
project = "sage-periods"
copyright = "2026, Stephen Melczer, John Hunn Smith"
release = "0.2.0"

source_repository = 'https://github.com/ACSVMath/sage_periods/'
source_branch = 'main'

# Allow linking to external projects, e.g., SageMath
intersphinx_mapping = {"sage": ("https://doc.sagemath.org/html/en/reference", None)}

# -- Options for HTML output ----------------------------------------------
html_theme = "furo"
html_css_files = [
    "https://doc.sagemath.org/html/en/reference/_static/custom-furo.css",
    "https://doc.sagemath.org/html/en/reference/_static/custom-jupyter-sphinx.css",
    "https://doc.sagemath.org/html/en/reference/_static/custom-codemirror-monokai.css",
]

html_theme_options["light_logo"] = html_theme_options["dark_logo"] = "oint_bold_outlined.png" # TODO: Make this into an SVG.
html_favicon = "_static/favicon.ico"
html_static_path = ["_static"]

html_theme_options.update({
    "source_repository": source_repository,
    "source_branch": source_branch,
    'source_view_link': source_repository + 'blob/main/docs/source/{filename}',
    'source_edit_link': source_repository + 'edit/main/docs/source/{filename}',
})

# Output file base name for HTML help builder.
htmlhelp_basename = "sage_periodsdoc"

highlighting.lexers['ipycon'] = IPythonConsoleLexer(in1_regex=r'(sage:|>>>)', in2_regex=r'([.][.][.][.]:|[.][.][.])')
highlighting.lexers['ipython'] = IPyLexer()
highlight_language = 'ipycon'

def setup(app):
    app.connect('autodoc-process-docstring', skip_TESTS_block)


pr_match = re.search(r'refs/pull/(\d+)/merge', os.environ.get('GITHUB_REF', ''))
if pr_match:
    pr_number = pr_match.group(1)
    pr_url = f'https://github.com/ACSVMath/sage_periods/pull/{pr_number}'
    banner = (
        f'This is a documentation preview for sage-periods version {release} '
        f'built with GitHub PR <a href="{pr_url}">#{pr_number}</a>.'
    )
    html_theme_options.update({ "announcement": banner })
