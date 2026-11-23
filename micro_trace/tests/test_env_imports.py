"""Core modules must import without torch (neural extra is optional)."""

from __future__ import annotations

import subprocess
import sys

CORE_MODULES = [
    "micro_trace.c1.models",
    "micro_trace.c1.features",
    "micro_trace.c1.cohort",
    "micro_trace.c2",
    "micro_trace.c3",
]

# Block torch with a meta-path finder rather than sys.modules['torch'] = None: scipy's
# array_api_compat probes sys.modules['torch'] and crashes on a None entry.
_BLOCKER = """
import sys
class _B:
    def find_spec(self, name, path=None, target=None):
        if name == 'torch' or name.startswith('torch.'):
            raise ImportError('torch blocked')
sys.meta_path.insert(0, _B())
"""

_IMPORTS = "\n".join(f"import {m}" for m in CORE_MODULES)


def _run(code: str) -> subprocess.CompletedProcess:
    return subprocess.run([sys.executable, "-c", code], capture_output=True, text=True)


def test_core_modules_import_with_torch_blocked():
    res = _run(_BLOCKER + _IMPORTS + "\nprint('ok')")
    assert res.returncode == 0, res.stderr
    assert res.stdout.strip() == "ok"


def test_core_import_does_not_load_neural_or_torch():
    res = _run(
        "import sys\n" + _IMPORTS
        + "\nprint('micro_trace.c1.neural' in sys.modules, 'torch' in sys.modules)"
    )
    assert res.returncode == 0, res.stderr
    assert res.stdout.strip() == "False False"
