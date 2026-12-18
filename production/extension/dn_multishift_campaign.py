#!/usr/bin/env python3
"""Run and report the 780-task ALICE campaign for Problems 5.14 and 5.15."""

import argparse
from collections import Counter
from dataclasses import dataclass
import json
from pathlib import Path
import sys
from typing import Optional

import dn_multishift as search


GAP_SHARDS = 764
FAMILY_SHARDS = 16
GAP_RUN = "gap2b"
FAMILY_RUN = "family512"
GAP_MIN, GAP_MAX = 1, 2_000_000_000
FAMILY_HEIGHT = 512
PAUSE_SECONDS = 24 * 3600 - 600
EXTENSION_RUN = "gap2b_to_9250m"
EXTENSION_MIN, EXTENSION_MAX = GAP_MAX + 1, 9_250_000_000
EXTENSION_SHARDS = 780
EXTENSION_PAUSE_SECONDS = 7 * 24 * 3600 - 600
WITNESS_LABELS = {"5.14": "Quadruple witnesses (5.14)", "5.15": "Quintuple witnesses (5.15)"}
WITNESS_FILES = ("problem_5_14.jsonl", "problem_5_15.jsonl")


@dataclass(frozen=True)
class Run:
    name: str
    mode: str
    shards: int
    first: int
    last: int
    height: Optional[int] = None


def planned_runs(campaign="2b"):
    if campaign == "7day":
        return (Run(EXTENSION_RUN, "search", EXTENSION_SHARDS, EXTENSION_MIN, EXTENSION_MAX),)
    return (Run(GAP_RUN, "search", GAP_SHARDS, GAP_MIN, GAP_MAX),
            Run(FAMILY_RUN, "family", FAMILY_SHARDS, 0, FAMILY_HEIGHT * (2 * FAMILY_HEIGHT + 1) - 1,
                FAMILY_HEIGHT))


def worker_arguments(root, task, max_seconds, runs=None):
    if runs is None:
        runs = planned_runs()
    if task >= 0:
        for run in runs:
            if task < run.shards:
                if run.mode == "search":
                    options = ["--gap-min", str(run.first), "--gap-max", str(run.last)]
                else:
                    options = ["--height", str(run.height)]
                return [run.mode, *options, "--output", str(root / run.name),
                        "--shards", str(run.shards), "--shard", str(task),
                        "--max-seconds", str(max_seconds)]
            task -= run.shards
    raise ValueError(f"Production task ID must be in 0..{sum(run.shards for run in runs)-1}")


def collect_witnesses(journal, witnesses, *, live=False):
    with journal.open("rb") as stream:
        for lineno, line in enumerate(stream, 1):
            if not line.endswith(b"\n"):
                if live:
                    # An active writer can be partway through its last append.
                    return
                raise ValueError(f"{journal}:{lineno}: Incomplete record")
            try:
                row = json.loads(line)
                if row["kind"] == "parent":
                    continue
                entries, parameters = search.validate(row)
                previous = witnesses.setdefault(entries, row)
                if tuple(map(int, previous["n"])) != parameters:
                    raise ValueError("Conflicting parameter lists for a witness")
            except (ValueError, TypeError, KeyError) as exc:
                raise ValueError(f"{journal}:{lineno}: {exc}") from exc


def scan_run(root, witnesses, run, offset):
    pending = {"paused": [], "running": [], "missing": []}
    try:
        config = json.loads((root / "run.json").read_text(encoding="utf-8"))
    except FileNotFoundError:
        print(f"{root.name} awaiting its first worker")
        pending["missing"] = list(range(offset, offset + run.shards))
        return pending
    actual = (config["mode"], config["shards"], config["first"], config["last"], config["height"])
    expected = (run.mode, run.shards, run.first, run.last, run.height)
    if actual != expected:
        raise ValueError(f"{root} has a different search mode, interval, or shard count")

    counts = Counter()
    for shard in range(run.shards):
        folder = root / f"shard-{shard:05d}"
        journal = folder / "records.jsonl"
        try:
            state = json.loads((folder / "checkpoint.json").read_text(encoding="utf-8"))
        except FileNotFoundError:
            counts["missing"] += 1
            pending["missing"].append(offset + shard)
            if journal.is_file():
                collect_witnesses(journal, witnesses, live=True)
            continue
        search.check_state(state, config, shard, search.layout(config, shard).size,
                           journal.stat().st_size)
        status = state["status"]
        counts[status] += 1
        if status != "complete":
            pending[status].append(offset + shard)
        collect_witnesses(journal, witnesses, live=status != "complete")

    done = counts["complete"]
    print(f"{root.name}  {done}/{config['shards']} shards complete  "
          f"{counts['paused']} paused  {counts['running']} last marked running  "
          f"{counts['missing']} awaiting checkpoint")
    return pending


def show_witnesses(witnesses, complete):
    suffix = "" if complete else " so far"
    for kind, label in WITNESS_LABELS.items():
        rows = [(entries, row) for entries, row in sorted(witnesses.items()) if row["kind"] == kind]
        print(f"{label}{suffix} = {len(rows)}")
        for entries, row in rows:
            values = ", ".join(map(str, entries))
            parameters = ", ".join(map(str, row["n"]))
            print(f"{kind}  {{{values}}}  n = {parameters}")


def scan_campaign(root, runs):
    witnesses = {}
    pending = {"paused": [], "running": [], "missing": []}
    offset = 0
    for run in runs:
        waiting = scan_run(root / run.name, witnesses, run, offset)
        for state, shards in waiting.items():
            pending[state].extend(shards)
        offset += run.shards
    return witnesses, pending


def status(root, runs=None):
    witnesses, pending = scan_campaign(root, planned_runs() if runs is None else runs)
    show_witnesses(witnesses, not any(pending.values()))
    return 0


def merge(root, runs=None):
    if runs is None:
        runs = planned_runs()
    lock = search.core.ShardLock(root / "campaign-merge.lock")
    try:
        witnesses, pending = scan_campaign(root, runs)
        for state, label in (("paused", "Paused"), ("running", "Last saved as running"),
                             ("missing", "No checkpoint")):
            ids = ",".join(map(str, pending[state])) or "none"
            print(f"{label} Slurm task IDs ({len(pending[state])})  {ids}")
        retry = sorted(pending["paused"] + pending["running"] + pending["missing"])
        if retry:
            print("RESUME_ARRAY=" + ",".join(map(str, retry)))
            show_witnesses(witnesses, complete=False)
            return 2

        for run in runs:
            print(f"Verifying {run.name}", flush=True)
            result = search.merge(root / run.name)
            if result:
                return result

        witnesses = {}
        for run in runs:
            for filename in WITNESS_FILES:
                collect_witnesses(root / run.name / filename, witnesses)
        target = root / "witnesses.jsonl"
        search.core.atomic_text(target, "".join(search.core.encoded(row) + "\n"
                                                for _, row in sorted(witnesses.items())))
        show_witnesses(witnesses, complete=True)
        print(f"Verified witness file  {target}")
        return 0
    finally:
        lock.close()


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    parser.add_argument("--campaign", choices=("2b", "7day"), default="2b")
    sub = parser.add_subparsers(dest="command", required=True)
    task = sub.add_parser("task", help="Run a single production array task")
    task.add_argument("root", type=Path)
    task.add_argument("index", type=int)
    task.add_argument("--max-seconds", type=float)
    sub.add_parser("status", help="Show witnesses and progress during or after the run").add_argument("root", type=Path)
    sub.add_parser("merge", help="Verify completed runs and save one witness file").add_argument("root", type=Path)
    args = parser.parse_args(argv)
    runs = planned_runs(args.campaign)
    try:
        if args.command == "task":
            limit = args.max_seconds
            if limit is None:
                limit = EXTENSION_PAUSE_SECONDS if args.campaign == "7day" else PAUSE_SECONDS
            return search.main(worker_arguments(args.root, args.index, limit, runs))
        return status(args.root, runs) if args.command == "status" else merge(args.root, runs)
    except (OSError, ValueError, KeyError, TypeError) as exc:
        parser.exit(1, f"{exc}\n")


if __name__ == "__main__":
    sys.exit(main())
