"""Execution and memory diagnostics for long-running notebook reports."""

import gc
import os
import sys
import threading
import time
from contextlib import contextmanager
from datetime import datetime, timezone
from pathlib import Path

import numpy as np
import pandas as pd

report_progress_log_lock = threading.Lock()
report_cell_state = {"number": 0, "started": None, "preview": "none"}
report_phase_stack = []
report_phase_lock = threading.Lock()


def report_log(message):
    """Emit a short, timestamped progress line to the report diagnostics log."""
    timestamp = datetime.now(timezone.utc).isoformat(timespec="seconds")
    line = f"[{timestamp}] DE_REPORT {message}"
    progress_log_path = os.environ.get("DE_REPORT_PROGRESS_LOG")
    if progress_log_path:
        try:
            with report_progress_log_lock, open(progress_log_path, "a", encoding="utf-8") as log:
                log.write(line + "\n")
        except OSError:
            # A diagnostics file failure should never interrupt report generation.
            pass


@contextmanager
def report_phase(name, **details):
    """Mark the start, duration, and outcome of a substantial report phase."""
    started = time.monotonic()
    phase = {"name": name, "started": started}
    with report_phase_lock:
        report_phase_stack.append(phase)
    suffix = " ".join(f"{key}={value}" for key, value in details.items())
    report_log(f"phase_start name={name}" + (f" {suffix}" if suffix else ""))
    try:
        yield
    except BaseException as exc:
        report_log(
            f"phase_end name={name} status=error elapsed_seconds={time.monotonic() - started:.1f} "
            f"error={type(exc).__name__}"
        )
        with report_phase_lock:
            if phase in report_phase_stack:
                report_phase_stack.remove(phase)
        raise
    with report_phase_lock:
        if phase in report_phase_stack:
            report_phase_stack.remove(phase)
    report_log(f"phase_end name={name} status=ok elapsed_seconds={time.monotonic() - started:.1f}")


def _report_cell_start(info):
    """Log which notebook code cell started, with a short static source preview."""
    source = getattr(info, "raw_cell", "")
    preview = next(
        (line.strip() for line in source.splitlines()
         if line.strip() and not line.lstrip().startswith("#")),
        "empty",
    )[:100]
    report_cell_state.update({
        "number": report_cell_state["number"] + 1,
        "started": time.monotonic(),
        "preview": preview.replace("\n", " "),
    })
    report_log(
        f"cell_start cell_index={report_cell_state['number']} "
        f"source={preview!r}"
    )


def _report_cell_end(result):
    """Log notebook code cell completion and elapsed time."""
    started = report_cell_state.get("started")
    if started is None:
        return
    elapsed = time.monotonic() - started
    error = getattr(result, "error_before_exec", None) or getattr(result, "error_in_exec", None)
    status = "error" if error is not None else "ok"
    report_log(
        f"cell_end cell_index={report_cell_state['number']} status={status} "
        f"elapsed_seconds={elapsed:.1f}"
        + (f" error={type(error).__name__}" if error is not None else "")
    )
    report_cell_state["started"] = None


def _report_object_size(value):
    """Estimate shallow bytes held by a named dataframe/array-like object."""
    if isinstance(value, pd.DataFrame):
        return int(value.memory_usage(index=True, deep=False).sum())
    if isinstance(value, pd.Series):
        return int(value.memory_usage(index=True, deep=False))
    if isinstance(value, np.ndarray):
        return int(value.nbytes)
    if hasattr(value, "data") and isinstance(getattr(value, "data", None), np.ndarray):
        # Includes scipy sparse matrices without importing another optional API.
        size = value.data.nbytes
        for attribute in ("indices", "indptr"):
            component = getattr(value, attribute, None)
            if isinstance(component, np.ndarray):
                size += component.nbytes
        return int(size)
    if type(value).__name__ == "WGCNA":
        # PyWGCNA retains its dense expression, adjacency, and TOM matrices on
        # the network instance while findModules() is running.
        size = 0
        for attribute in ("datExpr", "adjacency", "TOM", "dissTOM", "geneTree", "MEs"):
            component = getattr(value, attribute, None)
            if isinstance(component, pd.DataFrame):
                size += int(component.memory_usage(index=True, deep=False).sum())
            elif isinstance(component, np.ndarray):
                size += component.nbytes
            elif attribute == "datExpr" and isinstance(getattr(component, "X", None), np.ndarray):
                size += component.X.nbytes
        return int(size)
    return sys.getsizeof(value)


def _report_object_shape(value):
    if isinstance(value, (pd.DataFrame, np.ndarray)):
        return "x".join(str(dimension) for dimension in value.shape)
    if isinstance(value, pd.Series):
        return str(len(value))
    if type(value).__name__ == "WGCNA":
        expression = getattr(value, "datExpr", None)
        shape = getattr(expression, "shape", None)
        return "x".join(str(dimension) for dimension in shape) if shape else "unknown"
    data = getattr(value, "data", None)
    return "x".join(str(dimension) for dimension in data.shape) if isinstance(data, np.ndarray) else "unknown"


def _report_rss_mib():
    """Read the notebook kernel RSS from procfs when available."""
    try:
        with open("/proc/self/status", encoding="utf-8") as status_file:
            for line in status_file:
                if line.startswith("VmRSS:"):
                    return int(line.split()[1]) / 1024
    except (OSError, ValueError, IndexError):
        pass
    return float("nan")


def _report_object_summary(report_namespace=None):
    """Summarize the largest named arrays/tables, including active function locals."""
    candidates = []
    seen = set()
    namespaces = [("global", report_namespace if report_namespace is not None else globals())]
    frames = sys._current_frames()
    frame = frames.get(threading.main_thread().ident)
    while frame is not None:
        namespaces.append((frame.f_code.co_name, frame.f_locals))
        frame = frame.f_back
    for scope, namespace in namespaces:
        try:
            objects = list(namespace.items())
        except RuntimeError:
            continue
        for name, value in objects:
            if name.startswith("_") or id(value) in seen:
                continue
            seen.add(id(value))
            if isinstance(value, (pd.DataFrame, pd.Series, np.ndarray)) or (
                type(value).__name__ == "WGCNA"
            ) or (
                hasattr(value, "data") and isinstance(getattr(value, "data", None), np.ndarray)
            ):
                try:
                    candidates.append((
                        _report_object_size(value), f"{scope}.{name}",
                        type(value).__name__, _report_object_shape(value),
                    ))
                except (AttributeError, RuntimeError, ValueError):
                    continue
    candidates.sort(reverse=True)
    return ",".join(
        f"{name}:{kind}:shape={shape}:shallow={size / 1024**2:.1f}MiB"
        for size, name, kind, shape in candidates[:10]
    ) or "none"


def _report_active_python_stack():
    """Return the active kernel call path for diagnosing a stalled cell."""
    frames = sys._current_frames()
    frame = frames.get(threading.main_thread().ident)
    stack = []
    while frame is not None and len(stack) < 12:
        function = frame.f_code.co_name
        if function not in {
            "_report_active_python_stack", "_report_periodic_memory_monitor", "report_log",
        }:
            filename = Path(frame.f_code.co_filename).name
            stack.append(f"{function}@{filename}:{frame.f_lineno}")
        frame = frame.f_back
    return "<-".join(stack[:6]) or "unavailable"


def _report_monitor_context():
    cell = report_cell_state
    cell_elapsed = (
        time.monotonic() - cell["started"] if cell.get("started") is not None else None
    )
    with report_phase_lock:
        phase = report_phase_stack[-1] if report_phase_stack else None
    phase_name = phase["name"] if phase else "none"
    phase_elapsed = time.monotonic() - phase["started"] if phase else None
    return (
        f"rss_mib={_report_rss_mib():.1f} active_cell={cell['number']} "
        f"active_cell_elapsed_seconds={cell_elapsed if cell_elapsed is not None else 'none'} "
        f"active_phase={phase_name} "
        f"active_phase_elapsed_seconds={phase_elapsed if phase_elapsed is not None else 'none'} "
        f"gc_counts={gc.get_count()} active_python_stack={_report_active_python_stack()}"
    )


def _report_periodic_memory_monitor(memory_monitor_stop, report_namespace):
    """Log lightweight stack heartbeats and a shallow object inventory separately."""
    interval = max(60, int(os.environ.get("DE_REPORT_MEMORY_INTERVAL_SECONDS", "300")))
    heartbeat_interval = max(
        30, int(os.environ.get("DE_REPORT_HEARTBEAT_INTERVAL_SECONDS", "300"))
    )
    report_log(
        f"memory_monitor_start snapshot_interval_seconds={interval} "
        f"heartbeat_interval_seconds={heartbeat_interval} {_report_monitor_context()}"
    )

    def heartbeat_monitor():
        report_log(f"memory_heartbeat_monitor_started interval_seconds={heartbeat_interval}")
        while not memory_monitor_stop.wait(heartbeat_interval):
            try:
                report_log(f"memory_heartbeat {_report_monitor_context()}")
            except Exception as exc:  # noqa: BLE001 - diagnostics must never interrupt analysis
                report_log(f"memory_heartbeat status=error error={type(exc).__name__}")

    def object_monitor():
        report_log(f"memory_object_monitor_started interval_seconds={interval}")
        while not memory_monitor_stop.wait(interval):
            started = time.monotonic()
            report_log(f"memory_snapshot_start {_report_monitor_context()}")
            try:
                objects = _report_object_summary(report_namespace)
                report_log(
                    f"memory_snapshot_end elapsed_seconds={time.monotonic() - started:.1f} "
                    f"largest_named_objects={objects}"
                )
            except Exception as exc:  # noqa: BLE001 - diagnostics must never interrupt analysis
                report_log(
                    f"memory_snapshot_end status=error elapsed_seconds={time.monotonic() - started:.1f} "
                    f"error={type(exc).__name__}"
                )

    heartbeat_thread = threading.Thread(
        target=heartbeat_monitor, name="de-report-heartbeat", daemon=True
    )
    object_thread = threading.Thread(
        target=object_monitor, name="de-report-object-snapshot", daemon=True
    )
    heartbeat_thread.start()
    object_thread.start()
    report_log(
        f"memory_monitor_threads_started heartbeat_alive={heartbeat_thread.is_alive()} "
        f"object_snapshot_alive={object_thread.is_alive()}"
    )
    return heartbeat_thread, object_thread


def start_report_monitoring(report_namespace=None):
    """Start report memory monitors and return their stop event and threads."""
    stop_event = threading.Event()
    threads = _report_periodic_memory_monitor(stop_event, report_namespace)
    return stop_event, threads
