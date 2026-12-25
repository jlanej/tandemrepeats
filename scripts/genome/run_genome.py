#!/usr/bin/env python3
"""Run a command, keep its output and log, and sample the memory of its whole process tree.

  run_genome.py OUT LOG MEM STATS -- command ...

OUT takes standard output, LOG standard error. MEM gets one line every few
seconds: seconds since the start, the largest process (kB), all processes
together (kB), how many processes. STATS is written at the end as JSON.
"""
import json
import subprocess
import sys
import time

out, log, mem, stats = sys.argv[1:5]
command = sys.argv[sys.argv.index('--') + 1:]
EVERY = 5

started = time.time()
peak_total = peak_one = samples = 0
with open(out, 'w') as o, open(log, 'w') as l, open(mem, 'w') as m:
    proc = subprocess.Popen(command, stdout=o, stderr=l)
    while proc.poll() is None:
        ps = subprocess.run(['ps', '-axo', 'pid=,ppid=,rss='], capture_output=True, text=True).stdout
        rss, kids = {}, {}
        for line in ps.splitlines():
            f = line.split()
            if len(f) == 3:
                pid, ppid, kb = map(int, f)
                rss[pid] = kb
                kids.setdefault(ppid, []).append(pid)
        tree, stack = [], [proc.pid]
        while stack:
            x = stack.pop()
            tree.append(x)
            stack.extend(kids.get(x, []))
        sizes = [rss.get(x, 0) for x in tree]
        total, one = sum(sizes), max(sizes)
        peak_total, peak_one = max(peak_total, total), max(peak_one, one)
        samples += 1
        m.write(f'{time.time() - started:.0f}\t{one}\t{total}\t{len(tree)}\n')
        m.flush()
        time.sleep(EVERY)
with open(stats, 'w') as handle:
    json.dump({'seconds': round(time.time() - started, 1), 'exit': proc.returncode, 'samples': samples, 'every_s': EVERY,
               'peak_all_processes_kb': peak_total, 'peak_one_process_kb': peak_one, 'command': command[-4:]}, handle, indent=1)
print(f'exit {proc.returncode} after {time.time() - started:.0f} s; peak {peak_total / 1048576:.1f} GB in all processes, '
      f'{peak_one / 1048576:.1f} GB in the largest')
sys.exit(proc.returncode)
