"""Combine cooperative native limits with a supervised hard fallback."""
from contextlib import contextmanager
import json
import math
import os
from pathlib import Path
import time


def positive_seconds(value):
    """Treat absent, nonfinite and nonpositive limits as disabled."""
    if value is None:
        return 0.0
    seconds = float(value)
    return seconds if math.isfinite(seconds) and seconds > 0 else 0.0


@contextmanager
def native_stage(seconds, label):
    """Yield the native time budget and publish its hard fallback deadline."""
    master = positive_seconds(os.environ.get('EXOSTRIKER_MASTER_DEADLINE'))
    if master:
        remaining = max(1e-9, master - time.monotonic())
        seconds = min(positive_seconds(seconds) or remaining, remaining)
    path = os.environ.get('EXOSTRIKER_STAGE_DEADLINE_PATH')
    seconds = positive_seconds(seconds)
    if not path or not seconds:
        yield seconds
        return

    destination = Path(path)
    temporary = destination.with_suffix('.tmp')
    temporary.write_text(json.dumps({
        'deadline': time.monotonic() + seconds + 30.0,
        'seconds': seconds,
        'label': label,
    }))
    temporary.replace(destination)
    try:
        yield seconds
    finally:
        destination.unlink(missing_ok=True)
