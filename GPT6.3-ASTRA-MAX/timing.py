"""Per-process CPU measurement on Linux, always one benchmark child at a time."""

import os
from pathlib import Path
import resource
import subprocess
from time import perf_counter

HERE = Path(__file__).resolve().parent


def pin():
    # Both SU2 and the C++ solver inherit exactly the same core and environment.
    core = min(os.sched_getaffinity(0))
    os.sched_setaffinity(0, {core})
    os.environ.update(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1")
    return core


def measure(command, cwd, log):
    def used():
        u = resource.getrusage(resource.RUSAGE_CHILDREN)
        return u.ru_utime + u.ru_stime

    with log.open("w") as f:
        start = perf_counter()
        before = used()
        rc = subprocess.run(command, cwd=cwd, stdout=f, stderr=subprocess.STDOUT).returncode
        cpu = used() - before
        wall = perf_counter() - start
    if rc:
        raise RuntimeError(f"{command} exited {rc}. See {log}")
    return dict(process_cpu_s=cpu, wall_s=wall)
