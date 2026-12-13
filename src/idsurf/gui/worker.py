"""Run one tool at a time in a background thread so the window stays responsive.

Polyscope must only be called from the main thread, so a job never touches the viewer: it reports progress and its
result through a queue, and the GUI callback applies them on the next frame (Worker.poll).
"""
import queue
import threading
import time
import traceback


class Context:
    """Handed to a job function: report progress, and check whether the user asked to stop."""

    def __init__(self, name, events, stop_event):
        self.name, self._events, self._stop = name, events, stop_event

    @property
    def stop_requested(self):
        return self._stop.is_set()

    def report(self, **payload):
        self._events.put(("progress", self.name, payload))


class Worker:
    def __init__(self):
        self.events = queue.Queue()
        self.name = None                 # name of the running job, None when idle
        self.started = None
        self._thread = None
        self._stop = threading.Event()

    @property
    def busy(self):
        return self._thread is not None and self._thread.is_alive()

    @property
    def elapsed(self):
        return 0.0 if self.started is None else time.time() - self.started

    def submit(self, name, fn, *args, **kwargs):
        """Start fn(ctx, *args, **kwargs) in a thread. Returns False if a job is already running."""
        if self.busy:
            return False
        self._stop = threading.Event()
        ctx = Context(name, self.events, self._stop)
        self.name, self.started = name, time.time()

        def target():
            try:
                self.events.put(("done", name, fn(ctx, *args, **kwargs)))
            except Exception:                                       # reported in the GUI, never lost
                self.events.put(("error", name, traceback.format_exc()))

        self._thread = threading.Thread(target=target, name=f"idsurf-{name}", daemon=True)
        self._thread.start()
        return True

    def stop(self):
        """Ask the running job to stop at its next step (it returns what it has so far)."""
        self._stop.set()

    def poll(self):
        """Events since the last call: (kind, job name, payload) with kind 'progress', 'done' or 'error'."""
        out = []
        while True:
            try:
                ev = self.events.get_nowait()
            except queue.Empty:
                break
            out.append(ev)
            if ev[0] in ("done", "error"):
                self.name, self.started = None, None
        return out

    def join(self, timeout=None):
        if self._thread is not None:
            self._thread.join(timeout)
