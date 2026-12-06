#!/usr/bin/env python3
# Run a command and report wall time, CPU time and peak RSS of the child (the compute nodes have no /usr/bin/time).
# Usage: run_with_rusage.py <stdout_file> <stderr_file> -- <command> [args...]
import os, resource, subprocess, sys, time
out, err = sys.argv[1], sys.argv[2]
cmd = sys.argv[sys.argv.index("--") + 1:]
t0 = time.time()
with open(out, "w") as o, open(err, "w") as e:
    rc = subprocess.call(cmd, stdout=o, stderr=e)
ru = resource.getrusage(resource.RUSAGE_CHILDREN)
print("RUSAGE wall_s=%.1f user_s=%.1f sys_s=%.1f maxrss_MB=%.0f exit=%d" % (
    time.time() - t0, ru.ru_utime, ru.ru_stime, ru.ru_maxrss / 1024.0, rc))
sys.exit(rc)
