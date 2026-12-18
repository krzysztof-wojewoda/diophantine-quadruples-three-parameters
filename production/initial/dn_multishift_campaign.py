#!/usr/bin/env python3
"""Run and report the 780-task ALICE campaign for Problems 5.14 and 5.15."""

import argparse
from collections import Counter
import json
from pathlib import Path
import sys

import dn_multishift as search


GAP_SHARDS = 764
FAMILY_SHARDS = 16
GAP_RUN = "gap2b"
FAMILY_RUN = "family512"
GAP_MIN, GAP_MAX = 1, 2_000_000_000
FAMILY_HEIGHT = 512
PAUSE_SECONDS = 24 * 3600 - 600
WITNESS_LABELS = {"5.14": "Quadruple witnesses (5.14)", "5.15": "Quintuple witnesses (5.15)"}
WITNESS_FILES = ("problem_5_14.jsonl", "problem_5_15.jsonl")


def worker_arguments(root, task, max_seconds):
    if not 0 <= task < GAP_SHARDS + FAMILY_SHARDS:
        raise ValueError("Production task ID must be in 0..779")
    if task < GAP_SHARDS:
        name, shards = GAP_RUN, GAP_SHARDS
        args = ["search", "--gap-min", str(GAP_MIN), "--gap-max", str(GAP_MAX)]
    else:
        name, shards = FAMILY_RUN, FAMILY_SHARDS
        task -= GAP_SHARDS
        args = ["family", "--height", str(FAMILY_HEIGHT)]
    return args + ["--output", str(root / name), "--shards", str(shards),
                   "--shard", str(task), "--max-seconds", str(max_seconds)]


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


def scan_run(root, witnesses, shard_count, offset):
    pending = {"paused": [], "running": [], "missing": []}
    try:
        config = json.loads((root / "run.json").read_text(encoding="utf-8"))
    except FileNotFoundError:
        print(f"{root.name} awaiting its first worker")
        pending["missing"] = list(range(offset, offset + shard_count))
        return pending
    if config["shards"] != shard_count:
        raise ValueError(f"{root} has {config['shards']} shards, expected {shard_count}")

    counts = Counter()
    for shard in range(shard_count):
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


def scan_campaign(root):
    witnesses = {}
    gap = scan_run(root / GAP_RUN, witnesses, GAP_SHARDS, 0)
    family = scan_run(root / FAMILY_RUN, witnesses, FAMILY_SHARDS, GAP_SHARDS)
    pending = {state: gap[state] + family[state] for state in gap}
    return witnesses, pending


def status(root):
    witnesses, pending = scan_campaign(root)
    show_witnesses(witnesses, not any(pending.values()))
    return 0


def merge(root):
    lock = search.core.ShardLock(root / "campaign-merge.lock")
    try:
        witnesses, pending = scan_campaign(root)
        for state, label in (("paused", "Paused"), ("running", "Last saved as running"),
                             ("missing", "No checkpoint")):
            ids = ",".join(map(str, pending[state])) or "none"
            print(f"{label} Slurm task IDs ({len(pending[state])})  {ids}")
        retry = sorted(pending["paused"] + pending["running"] + pending["missing"])
        if retry:
            print("RESUME_ARRAY=" + ",".join(map(str, retry)))
            show_witnesses(witnesses, complete=False)
            return 2

        runs = (GAP_RUN, FAMILY_RUN)
        for name in runs:
            print(f"Verifying {name}", flush=True)
            result = search.merge(root / name)
            if result:
                return result

        witnesses = {}
        for name in runs:
            for filename in WITNESS_FILES:
                collect_witnesses(root / name / filename, witnesses)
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
    sub = parser.add_subparsers(dest="command", required=True)
    task = sub.add_parser("task", help="Run a single production array task")
    task.add_argument("root", type=Path)
    task.add_argument("index", type=int)
    task.add_argument("--max-seconds", type=float, default=PAUSE_SECONDS)
    sub.add_parser("status", help="Show witnesses and progress during or after the run").add_argument("root", type=Path)
    sub.add_parser("merge", help="Verify both completed runs and save one witness file").add_argument("root", type=Path)
    args = parser.parse_args(argv)
    try:
        if args.command == "task":
            return search.main(worker_arguments(args.root, args.index, args.max_seconds))
        return status(args.root) if args.command == "status" else merge(args.root)
    except (OSError, ValueError, KeyError, TypeError) as exc:
        parser.exit(1, f"{exc}\n")


if __name__ == "__main__":
    sys.exit(main())
