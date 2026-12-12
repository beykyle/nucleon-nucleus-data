"""Dump the decision registers as canonical text, to prove a register cleanup changes no value.

usage: python scripts/snapshot_register.py [OUT]       (stdout without OUT)

Every public module-level name of the register modules that is not a function, class or module is printed as
``module.NAME = <canonical repr>``. Sets and frozensets are sorted and dict keys keep their order, so the text does
not depend on hash seeds. Compare two snapshots with ``diff``; names that a cleanup deletes on purpose show up as
removed lines, and every value that is still there must be unchanged.
"""
from __future__ import annotations

import importlib
import inspect
import sys
import types

MODULES = ["decisions", "elm", "elm_light", "author_errors", "elm_evaluation", "spec", "sm3", "kinematics"]


def canon(v) -> str:
    if isinstance(v, (set, frozenset)):
        return f"{type(v).__name__}({{{', '.join(sorted(canon(x) for x in v))}}})"
    if isinstance(v, dict):
        return "{" + ", ".join(f"{canon(k)}: {canon(x)}" for k, x in v.items()) + "}"
    if isinstance(v, list):
        return "[" + ", ".join(canon(x) for x in v) + "]"
    if isinstance(v, tuple):
        return "(" + ", ".join(canon(x) for x in v) + ("," if len(v) == 1 else "") + ")"
    if callable(v):  # error-rule closures inside a table: name plus the values they close over
        cells = [canon(c.cell_contents) for c in (getattr(v, "__closure__", None) or ())]
        return f"<callable {getattr(v, '__qualname__', type(v).__name__)}({', '.join(cells)})>"
    return repr(v)


def snapshot() -> list[str]:
    lines = []
    for name in MODULES:
        mod = importlib.import_module(f"nn_corpora.{name}")
        for k, v in sorted(vars(mod).items()):
            if k.startswith("_") or isinstance(v, types.ModuleType) or inspect.isfunction(v) or inspect.isclass(v):
                continue
            if getattr(v, "__module__", None) == "typing":
                continue
            lines.append(f"{name}.{k} = {canon(v)}")
    return lines


if __name__ == "__main__":
    text = "\n".join(snapshot()) + "\n"
    if len(sys.argv) > 1:
        open(sys.argv[1], "w").write(text)
    else:
        sys.stdout.write(text)
