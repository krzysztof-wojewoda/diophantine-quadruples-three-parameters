#!/usr/bin/env python3
"""Exact finite-extension search for D(n) quadruples, Problem 5.14.

Python 3.9+, standard library only; dn_search.py must be alongside this file.
No bound on n or fourth entries. Factor components must be below 2**64.
See ALICE_QUADRUPLES_README.txt and the accompanying mathematical note.
"""
from __future__ import annotations

import argparse
from collections import Counter
import hashlib
from itertools import combinations
import json
from math import comb, isqrt
import os
from pathlib import Path
import signal
import sys
import time

import dn_search as core
from dn_search import (Factorizer, StopRequested, ShardLock, atomic_text,
                       bounded_divisors, encoded, gap_factorization, square,
                       utc_now)

VERSION = "1.0"
LIMIT = 1 << 64


def validate_entries(entries, sizes=(3, 4)):
    entries = tuple(entries)
    if len(entries) not in sizes or any(type(x) is not int or x == 0 for x in entries):
        raise ValueError("Expected distinct, nonzero integer entries")
    if len(set(entries)) != len(entries):
        raise ValueError("Entries must be distinct")
    return tuple(sorted(entries))


def products(entries):
    return tuple(a*b for a, b in combinations(entries, 2))


def lower_roots(delta, components, factorizer):
    """All u>=0 with u*u+delta a square; include u=0 when delta is square."""
    if delta <= 0:
        raise ValueError("Square difference must be positive")
    if delta % 4 == 2:
        return
    if delta < LIMIT:
        components = (delta,)
    if any(not 1 <= x < LIMIT for x in components):
        raise ValueError("A required factor component is >=2**64; search is NOT complete. "
                         "Use smaller seed bounds or a certified larger-integer factorizer.")
    normalized, factors = gap_factorization(components, factorizer)
    if not normalized:
        return
    for h in bounded_divisors(factors, isqrt(normalized)):
        factorizer.heartbeat()
        k = normalized//h
        yield (k-h)//2 if delta % 2 else k-h


def parameter_values(entries, factorizer=None):
    """Complete sorted list of nonzero integer n for this triple or quadruple."""
    entries = validate_entries(entries)
    factorizer = factorizer or Factorizer()
    choices = []
    for a, b, c in combinations(entries, 3):
        for anchor, left, right in ((a, b, c), (b, a, c), (c, a, b)):
            u, v = sorted((anchor*left, anchor*right))
            components = (abs(anchor), abs(right-left))
            if v-u < LIMIT or all(1 <= z < LIMIT for z in components):
                choices.append((v-u, u, components))
    if not choices:
        raise ValueError("No product gap has supported <2**64 factor components")
    delta, u, components = min(choices)
    all_products = products(entries)
    values = []
    for root in lower_roots(delta, components, factorizer):
        n = root*root-u
        if n and all(square(p+n) for p in all_products):
            values.append(n)
    return sorted(values)


def covered_pairs(values, target):
    # Any target>=3 subset has two members in one of these two groups.
    if target == 2:
        yield from combinations(values, 2)
    else:
        middle = len(values)//2
        yield from combinations(values[:middle], 2)
        yield from combinations(values[middle:], 2)


def extend_triple(triple, values=None, target=3, positive_only=False,
                  factorizer=None, heartbeat=lambda: None):
    """Yield (sorted quadruple, complete n list) for every eligible fourth.

    If supplied, values MUST be the complete parameter list. The production
    search always recomputes it, including when loading existing triple hits.
    """
    triple = validate_entries(triple, (3,))
    if target < 2:
        raise ValueError("target must be >=2")
    factorizer = factorizer or Factorizer(heartbeat)
    if positive_only and min(triple) < 0:
        return
    values = parameter_values(triple, factorizer) if values is None else sorted(set(values))
    # A D(n) integer quadruple cannot have n == 2 (mod 4).
    eligible = [n for n in values if n and n % 4 != 2]
    if len(eligible) < target:
        return
    anchor = max(triple, key=abs)
    base_products = products(triple)
    seen = set()
    for low, high in covered_pairs(eligible, target):
        heartbeat()
        delta = high-low
        # Difference-of-squares components from an already verified seed edge.
        splits = []
        for p in base_products:
            r, s = isqrt(p+low), isqrt(p+high)
            splits.append((s-r, s+r))
        supported = [z for z in splits if all(1 <= v < LIMIT for v in z)]
        components = min(supported, key=max) if supported else min(splits, key=max)
        for u in lower_roots(delta, components, factorizer):
            heartbeat()
            numerator = u*u-low
            if numerator % anchor:
                continue
            d = numerator//anchor
            if not d or d in triple or d in seen or (positive_only and d < 0):
                continue
            seen.add(d)
            retained = [n for n in eligible if all(square(t*d+n) for t in triple)]
            if len(retained) >= target:
                yield tuple(sorted(triple+(d,))), retained


def make_record(quadruple, values, seed=None):
    q = validate_entries(quadruple, (4,))
    ns = sorted(set(values))
    record = {"schema": 1, "quadruple": list(map(str, q)), "n": list(map(str, ns)),
              "count": len(ns), "roots": [[str(isqrt(p+n)) for p in products(q)] for n in ns]}
    if seed is not None:
        record["seed"] = list(map(str, seed))
    verify_record(record)
    return record


def verify_record(record, complete=False):
    def exact_integer(value):
        if isinstance(value, bool) or not isinstance(value, (str, int)):
            raise ValueError("Certificate values must be integers or decimal strings")
        if isinstance(value, str) and (not value or value.strip() != value):
            raise ValueError("Invalid decimal integer string")
        return int(value)
    q = tuple(map(exact_integer, record["quadruple"]))
    if q != validate_entries(q, (4,)):
        raise ValueError("Quadruple must be canonical")
    ns = list(map(exact_integer, record["n"]))
    if type(record["count"]) is not int or ns != sorted(set(ns)) or 0 in ns or len(ns) != record["count"]:
        raise ValueError("Invalid parameter list")
    roots = record["roots"]
    if len(roots) != len(ns):
        raise ValueError("Invalid root certificate length")
    ps = products(q)
    for n, row in zip(ns, roots):
        rr = list(map(exact_integer, row))
        if len(rr) != 6 or any(r < 0 or r*r != p+n for r, p in zip(rr, ps)):
            raise ValueError("Incorrect square-root certificate")
    if complete and parameter_values(q) != ns:
        raise ValueError("Parameter list is not complete")
    return True


def read_records(path, repair=False):
    if not path.exists():
        return []
    raw = path.read_bytes()
    lines = raw.splitlines(keepends=True)
    records, valid = [], []
    for i, line in enumerate(lines):
        try:
            record = json.loads(line)
            verify_record(record)
        except (ValueError, KeyError, TypeError, ArithmeticError):
            if i == len(lines)-1 and not line.endswith(b"\n"):
                if repair:
                    path.with_name(path.name+".partial-tail").write_bytes(line)
                    atomic_text(path, b"".join(valid).decode("utf-8"))
                break
            raise ValueError("Corrupt result line %s:%d" % (path, i+1))
        records.append(record)
        valid.append(line)
    if repair and valid and not valid[-1].endswith(b"\n"):
        atomic_text(path, "".join(encoded(r)+"\n" for r in records))
    return records


def file_hash(path):
    digest = hashlib.sha256()
    with path.open("rb") as stream:
        for chunk in iter(lambda: stream.read(1024*1024), b""):
            digest.update(chunk)
    return digest.hexdigest()


def code_hash():
    return hashlib.sha256(Path(__file__).read_bytes()+b"\0"+
                          Path(core.__file__).read_bytes()).hexdigest()


def unrank_triple(index, size):
    """Lexicographic combination unranking, without allocating a box."""
    result, start = [], 0
    for remaining in (3, 2, 1):
        lo, hi = start, size-remaining
        total = comb(size-start, remaining)
        while lo < hi:
            mid = (lo+hi+1)//2
            before = total-comb(size-mid, remaining)
            if before <= index:
                lo = mid
            else:
                hi = mid-1
        before = total-comb(size-lo, remaining)
        index -= before
        result.append(lo)
        start = lo+1
    return tuple(result)


def box_triple(index, bound, positive_only):
    size = bound if positive_only else 2*bound
    indices = unrank_triple(index, size)
    def value(i):
        return i+1 if positive_only else (i-bound if i < bound else i-bound+1)
    return tuple(value(i) for i in indices)


class Search:
    def __init__(self, args):
        self.args = args
        if args.target < 2 or args.shards < 1 or not 0 <= args.shard < args.shards:
            raise ValueError("Require target>=2 and 0<=shard<shards")
        if args.max_seconds < 0 or args.checkpoint_seconds <= 0:
            raise ValueError("Time limits must be nonnegative and checkpoint interval positive")
        if args.box is not None and args.box < 2:
            raise ValueError("box must be >=2")
        if args.d1 and not (1 <= args.a_max < LIMIT and 1 <= args.b_max < LIMIT and 1 <= args.c_max < LIMIT):
            raise ValueError("D(1) bounds must be positive and below 2**64")
        self.config = {k: getattr(args, k) for k in
                       ("box", "d1", "a_max", "b_max", "c_max", "positive_only", "target", "shards", "shard")}
        self.config["seeds"] = str(Path(args.seeds).resolve()) if args.seeds else None
        self.config["seed_sha256"] = file_hash(Path(args.seeds)) if args.seeds else None
        self.digest = code_hash()
        self.directory = Path(args.output)/("shard-%05d" % args.shard)
        self.directory.mkdir(parents=True, exist_ok=True)
        self.lock = ShardLock(self.directory/"writer.lock")
        self.path = self.directory/"checkpoint.json"
        self.cursor = {"a": 1+args.shard, "r": 0, "c": 0} if args.d1 else args.shard
        self.stats, self.prior_seconds = Counter(), 0.0
        self.started = self.last_checkpoint = time.monotonic()
        self.stopping, self.status, self.reason = False, "running", ""
        self.factorizer = Factorizer(self.heartbeat)
        self.old_handlers = {}
        try:
            expected_results = None
            if self.path.exists():
                saved = json.loads(self.path.read_text(encoding="utf-8"))
                if saved["config"] != self.config or saved["code_sha256"] != self.digest:
                    raise ValueError("Resume configuration, seed input or code mismatch; use a NEW output directory")
                self.cursor, self.stats = saved["cursor"], Counter(saved["stats"])
                self.prior_seconds = saved["elapsed_seconds"]
                self.status = "complete" if saved["status"] == "complete" else "running"
                expected_results = saved.get("record_count", 0)
                if not (self.directory/"witnesses.jsonl").exists():
                    raise ValueError("Checkpoint exists but witnesses.jsonl is missing")
            elif (self.directory/"witnesses.jsonl").exists() and (self.directory/"witnesses.jsonl").stat().st_size:
                raise ValueError("Existing result file has no checkpoint")
            previous = read_records(self.directory/"witnesses.jsonl", repair=True)
            self.seen = {tuple(r["quadruple"]) for r in previous}
            if expected_results is not None and (len(self.seen) < expected_results or
                    (self.status == "complete" and len(self.seen) != expected_results)):
                raise ValueError("Result count disagrees with checkpoint; possible lost output")
            self.stream = (self.directory/"witnesses.jsonl").open("a", encoding="utf-8", newline="\n")
            for name in ("SIGINT", "SIGTERM", "SIGUSR1"):
                sig = getattr(signal, name, None)
                if sig is not None:
                    self.old_handlers[sig] = signal.signal(sig, self.stop_signal)
        except BaseException:
            self.lock.close()
            raise

    def stop_signal(self, signum, frame):
        self.stopping, self.reason = True, "signal "+str(signum)

    def checkpoint(self):
        now = time.monotonic()
        state = {"schema": 1, "version": VERSION, "code_sha256": self.digest,
                 "config": self.config, "status": self.status, "reason": self.reason,
                 "cursor": self.cursor, "stats": dict(self.stats),
                 "record_count": len(self.seen),
                 "elapsed_seconds": self.prior_seconds+now-self.started,
                 "updated_utc": utc_now()}
        atomic_text(self.path, encoded(state)+"\n")
        self.last_checkpoint = now
        print("PROGRESS", encoded(state), flush=True)

    def heartbeat(self):
        now = time.monotonic()
        if self.stopping or (self.args.max_seconds and now-self.started >= self.args.max_seconds):
            if not self.reason:
                self.reason = "session time budget"
            raise StopRequested()
        if now-self.last_checkpoint >= self.args.checkpoint_seconds:
            self.checkpoint()

    def source(self):
        a = self.args
        if a.box is not None:
            size = a.box if a.positive_only else 2*a.box
            for index in range(self.cursor, comb(size, 3), a.shards):
                self.heartbeat()
                yield box_triple(index, a.box, a.positive_only), index+a.shards
        elif a.seeds:
            with Path(a.seeds).open("r", encoding="utf-8") as stream:
                for index, line in enumerate(stream):
                    self.heartbeat()
                    if index < self.cursor or index % a.shards != a.shard:
                        continue
                    if not line.strip():
                        self.cursor = index+a.shards
                        continue
                    try:
                        record = json.loads(line)
                        raw = record["triple"] if isinstance(record, dict) else record
                        if any(isinstance(v, bool) or not isinstance(v, (int, str)) for v in raw):
                            raise ValueError("Entries must be integers or decimal strings")
                        triple = validate_entries(tuple(map(int, raw)), (3,))
                    except (ValueError, TypeError, KeyError) as exc:
                        raise ValueError("Invalid seed at physical line %d: %s" % (index+1, exc)) from exc
                    yield triple, index+a.shards
        else:
            saved = dict(self.cursor)
            for first in range(saved["a"], a.a_max+1, a.shards):
                self.heartbeat()
                residues = core.roots_one(first, self.factorizer)
                initial_r = saved["r"] if first == saved["a"] else 0
                for second, r in core.pairs_for_a(first, a.b_max, residues, initial_r):
                    for third, _, _ in core.extensions(first, second, r, a.c_max, residues, self.heartbeat):
                        if first == saved["a"] and r == saved["r"] and third <= saved["c"]:
                            continue
                        yield (first, second, third), {"a": first, "r": r, "c": third}
                    self.cursor = {"a": first, "r": r+1, "c": 0}
                self.cursor = {"a": first+a.shards, "r": 0, "c": 0}

    def write(self, record):
        key = tuple(record["quadruple"])
        if key in self.seen:
            return
        self.stream.write(encoded(record)+"\n")
        self.stream.flush()
        os.fsync(self.stream.fileno())
        self.seen.add(key)
        print("HIT", encoded(record), flush=True)

    def run(self):
        try:
            if self.status == "complete":
                print("Already complete", flush=True)
                return
            self.checkpoint()
            for triple, after in self.source():
                self.heartbeat()
                if not self.args.positive_only or min(triple) > 0:
                    ns = parameter_values(triple, self.factorizer)
                    for q, retained in extend_triple(triple, ns, self.args.target,
                                                    self.args.positive_only, self.factorizer, self.heartbeat):
                        self.write(make_record(q, retained, triple))
                    self.stats["eligible_seeds"] += len([n for n in ns if n % 4 != 2]) >= self.args.target
                self.stats["seeds_processed"] += 1
                self.cursor = after
            if self.args.seeds and file_hash(Path(self.args.seeds)) != self.config["seed_sha256"]:
                raise ValueError("Seed file changed during search; results cannot certify coverage")
            self.status = "complete"
        except StopRequested:
            self.status = "paused"
        except BaseException as exc:
            self.status, self.reason = "failed", str(exc)
            raise
        finally:
            self.checkpoint()
            self.stream.close()
            for sig, previous in self.old_handlers.items():
                signal.signal(sig, previous)
            self.lock.close()


def merge(output, verify_complete=False):
    output = Path(output)
    states = []
    records = {}
    paths = sorted(output.glob("shard-*/checkpoint.json"))
    if not paths:
        raise ValueError("No shard checkpoints found")
    reference = None
    for path in paths:
        state = json.loads(path.read_text(encoding="utf-8"))
        config = dict(state["config"])
        shard = config.pop("shard")
        identity = (config, state["code_sha256"])
        if reference is None:
            reference = identity
        if identity != reference or path.parent.name != "shard-%05d" % shard:
            raise ValueError("Incompatible shard configuration or directory")
        states.append(state)
        result_path = path.parent/"witnesses.jsonl"
        if not result_path.exists():
            raise ValueError("Missing witnesses.jsonl for shard %d" % shard)
        shard_records = read_records(result_path)
        actual_count = len({tuple(r["quadruple"]) for r in shard_records})
        expected_count = state.get("record_count", 0)
        if actual_count < expected_count or (state["status"] == "complete" and actual_count != expected_count):
            raise ValueError("Result count disagrees with checkpoint for shard %d" % shard)
        for record in shard_records:
            verify_record(record, complete=verify_complete)
            if record["count"] < config["target"]:
                raise ValueError("Result does not meet campaign target")
            key = tuple(map(int, record["quadruple"]))
            if key in records and records[key]["n"] != record["n"]:
                raise ValueError("Conflicting parameter lists for one quadruple")
            records[key] = record
    shards = reference[0]["shards"]
    present = {s["config"]["shard"] for s in states}
    missing = sorted(set(range(shards))-present)
    unfinished = sorted(s["config"]["shard"] for s in states if s["status"] != "complete")
    summary = {"schema": 1, "config": reference[0], "code_sha256": reference[1],
               "complete": not missing and not unfinished, "missing_shards": missing,
               "unfinished_shards": unfinished, "unique_quadruples": len(records),
               "seeds_processed": sum(s["stats"].get("seeds_processed", 0) for s in states),
               "certificate_verification": True, "full_n_recomputed": verify_complete,
               "updated_utc": utc_now()}
    atomic_text(output/"witnesses.jsonl", "".join(encoded(records[k])+"\n" for k in sorted(records)))
    atomic_text(output/"summary.json", encoded(summary)+"\n")
    print(encoded(summary), flush=True)
    return summary


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    p = sub.add_parser("search", help="Search a declared source, automatically resuming identical runs")
    source = p.add_mutually_exclusive_group(required=True)
    source.add_argument("--box", type=int, help="All seed triples in [-B,B] excluding zero")
    source.add_argument("--seeds", help="Immutable JSONL triples or existing dn_search hit records")
    source.add_argument("--d1", action="store_true", help="Generate positive D(1) seed triples")
    p.add_argument("--a-max", type=int, default=200)
    p.add_argument("--b-max", type=int, default=5000)
    p.add_argument("--c-max", type=int, default=1000000000)
    p.add_argument("--positive-only", action="store_true", help="Require all seed and fourth entries positive")
    p.add_argument("--target", type=int, default=3, help="Number of distinct nonzero n (default3; >=2)")
    p.add_argument("--output", required=True)
    p.add_argument("--shards", type=int, default=1)
    p.add_argument("--shard", type=int, default=0)
    p.add_argument("--max-seconds", type=float, default=0, help="Session seconds; 0 means no limit")
    p.add_argument("--checkpoint-seconds", type=float, default=300)
    p = sub.add_parser("check", help="Enumerate all nonzero parameters for 3 or4 entries")
    p.add_argument("entries", type=int, nargs="+")
    p = sub.add_parser("merge")
    p.add_argument("output")
    p.add_argument("--verify-complete", action="store_true", help="Independently recompute full n lists")
    args = parser.parse_args(argv)
    if args.command == "search":
        Search(args).run()
    elif args.command == "merge":
        merge(args.output, args.verify_complete)
    else:
        entries = validate_entries(args.entries)
        ns = parameter_values(entries)
        if len(entries) == 4:
            record = make_record(entries, ns)
        else:
            record = {"triple": list(map(str, entries)), "n": list(map(str, ns)), "count": len(ns)}
        print(encoded(record))


if __name__ == "__main__":
    try:
        main()
    except (ValueError, RuntimeError, ArithmeticError) as error:
        print("ERROR:", error, file=sys.stderr)
        sys.exit(2)

