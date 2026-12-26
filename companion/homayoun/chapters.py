"""Import a chapter's companion module under a unique name.

Every chapter has its own `model.py` (and Chapter 1 an `inputs.py`). A plain
`import model` therefore depends on sys.path order and on what Python has
already cached: a test or a program of chapter 5 could silently get chapter
1's model. Use this loader whenever code needs another chapter's module, and
in every test:

    from homayoun.chapters import load
    m1 = load(1, "model")          # companion/ch01/model.py as "ch01_model"
    we2 = load(1, "we2_batches")   # its own imports resolve inside ch01
"""
from __future__ import annotations

import importlib.util
import os
import sys

ROOT = os.path.dirname(os.path.dirname(os.path.abspath(__file__)))
_SHADOW = ("model", "inputs", "common")  # plain-named modules several chapters define


def load(chapter: int, name: str):
    key = f"ch{chapter:02d}_{name}"
    if key in sys.modules:
        return sys.modules[key]
    folder = os.path.join(ROOT, f"ch{chapter:02d}")
    saved = {k: sys.modules.pop(k) for k in _SHADOW if k in sys.modules}
    # any other plain-named module of ANOTHER chapter (ch02 and ch23 both have a
    # photons.py) steps aside too, so this chapter's imports find their own file
    for f in os.listdir(folder):
        k = f[:-3]
        if f.endswith(".py") and k in sys.modules:
            src = os.path.abspath(getattr(sys.modules[k], "__file__", None) or "")
            if src.startswith(ROOT + os.sep) and os.path.dirname(src) != folder:
                saved[k] = sys.modules.pop(k)
    # the chapter's own plain-named modules, loaded fresh for this chapter
    own = {}
    sys.path.insert(0, folder)
    try:
        for dep in _SHADOW:
            path = os.path.join(folder, dep + ".py")
            if os.path.exists(path) and f"ch{chapter:02d}_{dep}" not in sys.modules:
                spec = importlib.util.spec_from_file_location(f"ch{chapter:02d}_{dep}", path)
                mod = importlib.util.module_from_spec(spec)
                sys.modules[dep] = mod                    # visible to the chapter's imports
                sys.modules[f"ch{chapter:02d}_{dep}"] = mod
                spec.loader.exec_module(mod)
                own[dep] = mod
            elif f"ch{chapter:02d}_{dep}" in sys.modules:
                sys.modules[dep] = sys.modules[f"ch{chapter:02d}_{dep}"]
        if name in _SHADOW:
            return sys.modules[f"ch{chapter:02d}_{name}"]
        spec = importlib.util.spec_from_file_location(key, os.path.join(folder, name + ".py"))
        mod = importlib.util.module_from_spec(spec)
        sys.modules[key] = mod
        spec.loader.exec_module(mod)
        return mod
    finally:
        sys.path.remove(folder)
        for k in _SHADOW:
            sys.modules.pop(k, None)
        sys.modules.update(saved)
