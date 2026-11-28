__version__ = "3.0.0.dev0"

# Submodules load on first use, so `import khipu` stays light.
# `khipu.analysis`, `khipu.extended` etc. work as before, e.g.
#     import khipu; khipu.extended.peaklist_to_khipu_list(...)
_SUBMODULES = {
    'analysis', 'command_line', 'dashboard', 'epdsConstructor', 'extended', 'formula_filter',
    'ion_patterns', 'isotopes', 'khipugram', 'main', 'model', 'parameters', 'plot', 'test', 'utils',
}


def __getattr__(name):
    if name in _SUBMODULES:
        import importlib
        return importlib.import_module('.' + name, __name__)
    raise AttributeError(f"module {__name__!r} has no attribute {name!r}")


def __dir__():
    return sorted(set(globals()) | _SUBMODULES)
