"""Polyscope GUI for the three tools (optional: pip install -e ".[gui]").

    idsurf-gui                 # or: python -m idsurf.gui

The state, the worker and the tool jobs (state.py, worker.py, pipeline.py) do not import polyscope; app.py and
views.py do.
"""


def main(argv=None):
    from .app import main as _main
    return _main(argv)


__all__ = ["main"]
