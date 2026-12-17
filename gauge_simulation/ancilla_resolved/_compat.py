"""Keep the patch targets from before the December 2026 refactor working.

``runs``, ``heavy_hex`` and ``executors.ibm`` used to be single modules, so code
and tests replaced functions there: for example
``mock.patch.object(runs, "executor_for_run", stub)``, so that fetching a run
never reaches IBM Runtime. Each is now a package. Its ``__init__`` re-exports
those functions, but the code inside the package calls them through its own
modules, and a replacement on the package does not reach those calls.
:class:`PatchPoints` lets the functions that reach a service, a backend or the
run lifecycle be replaced on either the package or the module that calls them.
"""

from __future__ import annotations

import sys
from typing import Any


class PatchPoints:
    """Functions of one module that may be replaced on the module or its package.

    Create it in the module, after the functions are defined or imported, from
    the functions themselves; each must be bound in the module under its own
    name, and the parent package must re-export it. ``points(name)`` returns
    the package attribute if it is no longer that function, which means it was
    replaced on the package (the path before the refactor). Otherwise it
    returns the module's current binding, so a replacement on the module takes
    effect as well.
    """

    def __init__(self, module_name: str, *functions: Any) -> None:
        module = sys.modules[module_name]
        self._namespace = vars(module)
        self._package = module.__package__ or ""
        self._originals = {function.__name__: function for function in functions}
        for name, function in self._originals.items():
            if self._namespace.get(name) is not function:
                raise ValueError(f"{module_name}.{name} is not bound to {function!r}.")

    def __call__(self, name: str) -> Any:
        original = self._originals[name]
        exported = getattr(sys.modules.get(self._package), name, original)
        return self._namespace[name] if exported is original else exported
