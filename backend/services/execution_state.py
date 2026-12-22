"""Atomic local run state; server restart is not automatic resume."""
import json
import threading
import time
from pathlib import Path
from datetime import datetime, timezone
from uuid import uuid4

TERMINAL = {'executed_unvalidated', 'failed', 'blocked', 'infrastructure_error', 'interrupted', 'cancelled', 'limit_reached'}

# Windows may reject replacing a state file while another thread/process has
# it open, or during a transient antivirus scan. Serialize our own readers
# and writers; use bounded retries for external sharing/lock violations.
_STATE_IO_LOCK = threading.RLock()
_RETRY_DELAYS = (0.025, 0.05, 0.1, 0.2, 0.4, 0.8, 0.8)

def _retry_sharing(operation):
    for attempt in range(len(_RETRY_DELAYS)+1):
        try:
            return operation()
        except OSError as exc:
            # Windows access denied, sharing violation, and lock violation.
            # Do not hide permanent permissions, missing files or disk errors.
            if getattr(exc, 'winerror', None) not in (5, 32, 33) or attempt==len(_RETRY_DELAYS):
                raise
            time.sleep(_RETRY_DELAYS[attempt])

def write_json(path, value):
    path = Path(path)
    temp = path.with_name(path.name + '.' + uuid4().hex + '.tmp')
    # Serialize before touching the file; preserve the last good state if a
    # write/replace fails. Never fall back to a non-atomic in-place update.
    payload=json.dumps(value, ensure_ascii=False, indent=2, default=str)
    with _STATE_IO_LOCK:
        try:
            _retry_sharing(lambda: temp.write_text(payload, encoding='utf-8'))
            _retry_sharing(lambda: temp.replace(path))
        finally:
            # Successful replacement consumes temp. Clean up our own temp
            # on failure where possible without masking the original error.
            try:temp.unlink(missing_ok=True)
            except OSError:pass

def read_state(run):
    with _STATE_IO_LOCK:
        return json.loads(_retry_sharing(lambda: (run/'state.json').read_text(encoding='utf-8')))

def save(run, state, **fields):
    with _STATE_IO_LOCK:
        state.update(fields, updated_at=datetime.now(timezone.utc).isoformat())
        write_json(run/'state.json', state)
