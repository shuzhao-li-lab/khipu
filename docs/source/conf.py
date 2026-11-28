# Configuration file for the Sphinx documentation builder.
#
# For the full list of built-in configuration values, see the documentation:
# https://www.sphinx-doc.org/en/master/usage/configuration.html

import sys, os

# If extensions (or modules to document with autodoc) are in another directory,
# add these directories to sys.path here. If the directory is relative to the
# documentation root, use os.path.abspath to make it absolute, like shown here.

dir_path = os.path.join(
    os.path.dirname(__file__),
    os.pardir,
    os.pardir,
)

sys.path.insert(0, os.path.abspath(dir_path))

# -- Project information -----------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#project-information

project = 'khipu'
copyright = '2023, Shuzhao Li, Shujian Zheng'
author = 'Shuzhao Li'

# single source of version: khipu/__init__.py (read as text, without importing khipu)
import re
with open(os.path.join(dir_path, 'khipu', '__init__.py')) as _f:
    release = re.search(r'^__version__ = "([^"]+)"', _f.read(), re.M).group(1)
version = release

# -- General configuration ---------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#general-configuration

extensions = [
    'sphinx.ext.autodoc',
    'sphinx.ext.coverage',
    'sphinx.ext.napoleon',
    'sphinx.ext.viewcode',
    'sphinx.ext.imgconverter',
    'myst_parser',
]

napoleon_custom_sections = [('Updates','params_style'),('Input','params_style')]



templates_path = ['_templates']
exclude_patterns = ['_build', 'Thumbs.db', '.DS_Store']

source_suffix = ['.rst', '.md']



# -- Options for HTML output -------------------------------------------------
# https://www.sphinx-doc.org/en/master/usage/configuration.html#options-for-html-output

# html_theme = 'alabaster'
# html_static_path = ['_static']
on_rtd = os.environ.get('READTHEDOCS', None) == 'True'
if on_rtd:
    html_theme = 'default'
else:
    # html_theme = 'default'
    html_theme = 'sphinx_rtd_theme'
