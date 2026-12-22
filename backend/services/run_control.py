"""Optional per-thread controls; legacy execution uses existing defaults."""
import threading
import time

class StopRun(Exception):pass
_LOCAL=threading.local()

def set_control(control=None):_LOCAL.current=control
def current():return getattr(_LOCAL,'current',None)
def check():
    c=current()
    if c:
        if c.cancelled():raise StopRun('Cancellation requested')
        if time.monotonic()>=c.deadline:raise StopRun('Wall-time limit reached')
        if c.over_storage():raise StopRun('Workspace storage limit reached')
def limits():
    c=current()
    return (c.cpus,c.memory_gb,c.stage_seconds) if c else (2,4,600)
