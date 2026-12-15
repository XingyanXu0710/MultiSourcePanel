#!/usr/bin/env python3
"""Inspect, or stop, one verified R simulation process tree. Linux stdlib only.

Default is read-only. --stop is required before any signal is sent.
Never deletes results, signals a process group, or sends SIGKILL.
"""
from __future__ import annotations

import argparse
from dataclasses import dataclass
import errno
import os
from pathlib import Path
import signal
import sys
import time


@dataclass(frozen=True)
class Process:
    pid: int
    ppid: int
    starttime: int
    uid: int
    state: str


def parse_stat(text: str) -> tuple[int, int, int, str]:
    """Parse /proc/PID/stat even when the comm field contains spaces or ')'."""
    left, right = text.find("("), text.rfind(")")
    if left < 1 or right <= left:
        raise ValueError("Malformed /proc stat record")
    fields = text[right + 1:].split()
    if len(fields) < 20:
        raise ValueError("Truncated /proc stat record")
    return int(text[:left].strip()), int(fields[1]), int(fields[19]), fields[0]


def parse_r_command(argv: list[str]) -> tuple[str, str]:
    """Return script path and explicit --output for Rscript / R --file forms."""
    allowed = {"R", "Rscript", "R.bin", "Rscript.bin"}
    if not argv or Path(argv[0]).name not in allowed:
        raise ValueError("The saved PID is not an R/Rscript command")
    file_args = [x[len("--file="):] for x in argv[1:] if x.startswith("--file=")]
    if file_args:
        if len(file_args) != 1 or "--args" not in argv:
            raise ValueError("Cannot unambiguously parse R --file/--args")
        script = file_args[0]
        args = argv[argv.index("--args") + 1:]
    else:
        indexes = [i for i, x in enumerate(argv[1:], 1)
                   if Path(x).name in {"run_parallel.R", "run_simulation.R"}]
        if len(indexes) != 1:
            raise ValueError("Cannot identify one simulation entry script")
        index = indexes[0]
        script, args = argv[index], argv[index + 1:]
    if Path(script).name not in {"run_parallel.R", "run_simulation.R"}:
        raise ValueError("The saved PID runs a different R script")
    if not args or args[0] != "run":
        raise ValueError("The saved PID is not a simulation run action")
    options = args[1:]
    if len(options) % 2:
        raise ValueError("Malformed simulation option pairs")
    pairs = list(zip(options[::2], options[1::2]))
    if any(k not in {"--config", "--output", "--workers", "--cv", "--reps"}
           for k, _ in pairs):
        raise ValueError("Unrecognized simulation options; refusing to signal")
    outputs = [v for k, v in pairs if k == "--output"]
    if len(outputs) != 1:
        raise ValueError("Expected exactly one explicit --output option")
    return script, outputs[0]


def read_process(pid: int) -> Process | None:
    try:
        base = Path("/proc") / str(pid)
        first = parse_stat((base / "stat").read_text())
        uid_line = next(x for x in (base / "status").read_text().splitlines()
                        if x.startswith("Uid:"))
        uids = list(map(int, uid_line.split()[1:]))
        last = parse_stat((base / "stat").read_text())
        if first[0] != pid or first[2] != last[2]:
            return None
        if len(uids) != 4 or any(x != os.getuid() for x in uids):
            return None
        return Process(last[0], last[1], last[2], uids[0], last[3])
    except (FileNotFoundError, ProcessLookupError, PermissionError, StopIteration,
            ValueError):
        return None


def unchanged(proc: Process) -> bool:
    now = read_process(proc.pid)
    return now is not None and (now.starttime, now.uid) == (proc.starttime, proc.uid)


def process_tree(root: Process) -> list[Process]:
    current = {}
    for item in Path("/proc").iterdir():
        if item.name.isdigit():
            proc = read_process(int(item.name))
            if proc is not None:
                current[proc.pid] = proc
    found = {root.pid: root}
    while True:
        new = [p for p in current.values() if p.ppid in found and p.pid not in found]
        if not new:
            return list(found.values())
        found.update({p.pid: p for p in new})


class Signaler:
    """Use pidfds when available; otherwise recheck UID/starttime before signals."""
    def __init__(self) -> None:
        self.fds: dict[tuple[int, int], int] = {}

    def send(self, proc: Process, sig: int) -> bool:
        if not unchanged(proc):
            return False
        key = (proc.pid, proc.starttime)
        if hasattr(os, "pidfd_open") and hasattr(signal, "pidfd_send_signal"):
            try:
                if key not in self.fds:
                    fd = os.pidfd_open(proc.pid, 0)
                    if not unchanged(proc):
                        os.close(fd)
                        return False
                    self.fds[key] = fd
                signal.pidfd_send_signal(self.fds[key], sig)
                return True
            except ProcessLookupError:
                return False
            except OSError as exc:
                if exc.errno not in (errno.ENOSYS, errno.EINVAL, errno.ENODEV):
                    raise
                # Older Linux kernels do not implement pidfds.
        if not unchanged(proc):
            return False
        try:
            os.kill(proc.pid, sig)
            return True
        except ProcessLookupError:
            return False

    def close(self) -> None:
        for fd in self.fds.values():
            os.close(fd)


def verify_main(output: Path) -> tuple[Process | None, Path | None]:
    raw = (output / "MAIN_PID.txt").read_text().strip()
    if not raw.isdecimal():
        raise ValueError("MAIN_PID.txt must contain one positive integer")
    pid = int(raw)
    if pid <= 1 or pid == os.getpid():
        raise ValueError("Refusing an unsafe main PID")
    proc = read_process(pid)
    if proc is None:
        if (Path("/proc") / str(pid)).exists():
            raise ValueError("Saved PID exists but UID/identity could not be verified")
        return None, None
    base = Path("/proc") / str(pid)
    argv = [os.fsdecode(x) for x in (base / "cmdline").read_bytes().split(b"\0") if x]
    script_arg, output_arg = parse_r_command(argv)
    cwd = Path(os.readlink(base / "cwd"))
    script = Path(script_arg)
    if not script.is_absolute():
        script = cwd / script
    script = script.resolve(strict=True)
    expected = Path(output_arg)
    if not expected.is_absolute():
        # The launcher resolves --output against PACKAGE_ROOT, not shell cwd.
        expected = script.parent / expected
    if expected.resolve(strict=True) != output:
        raise ValueError("Saved PID belongs to a different --output directory")
    if Path(os.readlink(base / "exe")).name not in {"R", "Rscript", "R.bin", "Rscript.bin"}:
        raise ValueError("Saved PID executable is not an expected R executable")
    if not unchanged(proc):
        raise ValueError("Main process identity changed while verifying")
    return proc, script


def stop_tree(root: Process, seconds: float) -> int:
    signaler = Signaler()
    frozen: dict[tuple[int, int], Process] = {}
    try:
        # Freeze the scheduler first so it cannot replenish finished workers.
        if not signaler.send(root, signal.SIGSTOP):
            print("Main process exited before stopping; no signals sent to other PIDs.")
            return 0
        frozen[(root.pid, root.starttime)] = root
        deadline = time.monotonic() + 3
        while unchanged(root):
            now = read_process(root.pid)
            if now is not None and now.state in {"T", "t"}:
                break
            if time.monotonic() >= deadline:
                raise RuntimeError("Main did not stop promptly; aborting tree shutdown")
            time.sleep(.05)
        # Freeze descendants before termination, including any created during
        # the initial snapshot. No global user/job process matching is used.
        for _ in range(20):
            new = [p for p in process_tree(root)
                   if (p.pid, p.starttime) not in frozen]
            if not new:
                break
            for proc in new:
                if signaler.send(proc, signal.SIGSTOP):
                    frozen[(proc.pid, proc.starttime)] = proc
            time.sleep(.05)
        else:
            raise RuntimeError("Process tree kept growing; aborting tree shutdown")
        descendants = [p for p in frozen.values() if p.pid != root.pid]
        for proc in reversed(descendants):
            signaler.send(proc, signal.SIGTERM)
            signaler.send(proc, signal.SIGCONT)
        signaler.send(root, signal.SIGTERM)
        signaler.send(root, signal.SIGCONT)
        deadline = time.monotonic() + seconds
        while True:
            alive = []
            for proc in frozen.values():
                now = read_process(proc.pid)
                if (now is not None and now.starttime == proc.starttime
                        and now.state not in {"Z", "X"}):
                    alive.append(now.pid)
            if not alive:
                print(f"Stopped the verified run ({len(frozen)} processes). Results retained.")
                return 0
            if time.monotonic() >= deadline:
                print("Still alive after SIGTERM: " + ", ".join(map(str, alive)))
                print("No SIGKILL sent. Inspect these PIDs before any further action.")
                return 2
            time.sleep(.2)
    finally:
        # If verification fails part-way, do not leave processes suspended.
        for proc in frozen.values():
            try:
                signaler.send(proc, signal.SIGCONT)
            except OSError:
                pass
        signaler.close()


def main() -> int:
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("output", type=Path, help="Old run output directory containing MAIN_PID.txt")
    parser.add_argument("--stop", action="store_true", help="Send signals to the verified run; default is read-only")
    parser.add_argument("--wait", type=float, default=10, help="Seconds to wait after SIGTERM (default: 10)")
    args = parser.parse_args()
    if not sys.platform.startswith("linux"):
        parser.error("Run this helper on the Linux server; no local signals were sent")
    if not (0 < args.wait <= 60):
        parser.error("--wait must be between 0 and 60 seconds")
    output = args.output.expanduser().resolve(strict=True)
    root, script = verify_main(output)
    if root is None:
        print("Saved main PID no longer exists. No signals sent.")
        print("If workers were previously orphaned, inspect them separately; this helper will not guess.")
        return 0
    tree = process_tree(root)
    print(f"Verified main PID: {root.pid}; script: {script}")
    print(f"Output: {output}; currently observed processes: {len(tree)}")
    print("PIDs: " + ", ".join(str(p.pid) for p in tree))
    if not args.stop:
        print("READ ONLY: no signals sent. Add --stop to stop this verified run.")
        return 0
    return stop_tree(root, args.wait)


if __name__ == "__main__":
    try:
        raise SystemExit(main())
    except (OSError, ValueError, RuntimeError) as exc:
        print(f"REFUSED/FAILED: {exc}", file=sys.stderr)
        raise SystemExit(1)
