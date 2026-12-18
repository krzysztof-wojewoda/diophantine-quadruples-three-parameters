#!/usr/bin/env python3
"""Signed integer searches for Problems 5.14 and 5.15. Python 3.9+.

Keep dn_search.py and dn_quadruples.py alongside this file. 'search' covers a
parameter-gap interval. 'seeds' completes all extensions of the specified
triples/quadruples. All commands use integer arithmetic.
"""
from __future__ import annotations

import argparse
import hashlib
import json
from itertools import combinations, combinations_with_replacement, product
from math import gcd, isfinite, isqrt, prod
import os
from pathlib import Path
import signal
import sqlite3
import sys
import tempfile
import time

import dn_quadruples as dq
import dn_search as core


def canonical(entries):
    """A permutation and its simultaneous negative have identical products."""
    entries = tuple(sorted(entries))
    if len(entries) not in (3, 4, 5) or 0 in entries or len(set(entries)) != len(entries):
        raise ValueError("Expected three to five distinct nonzero integers")
    return max(entries, tuple(-x for x in reversed(entries)))


def integer(value):
    if type(value) not in (int, str):
        raise ValueError("Expected an integer or decimal string")
    return int(value)


def offsets(gap, factors, components=None):
    """Possible lower squares for a pair of parameters at this distance."""
    return tuple(sorted(u*u for u in dq.lower_roots(gap, components or (gap,), factors)))


def full_parameters(entries, known, factors):
    """A known parameter gives a factorization route for each product gap."""
    ps = sorted(set(dq.products(entries)))
    roots = [isqrt(p + known) for p in ps]
    if any(r*r != p + known for p, r in zip(ps, roots)):
        raise ValueError("The supplied parameter fails a square condition")
    # In the gap campaign every generating root sum is <= the parameter gap.
    # On large imported data try other pairs if the smallest is unsupported.
    pairs = sorted(combinations(range(len(ps)), 2), key=lambda ij: ps[ij[1]] - ps[ij[0]])
    for i, j in pairs:
        delta = ps[j] - ps[i]
        parts = (roots[j] - roots[i], roots[j] + roots[i])
        if delta < dq.LIMIT or max(parts) < dq.LIMIT:
            others = [p for k, p in enumerate(ps) if k not in (i, j)]
            result = []
            for u in dq.lower_roots(delta, parts, factors):
                n = u*u - ps[i]
                if n and all(core.square(p+n) for p in others):
                    result.append(n)
            return tuple(sorted(result))
    raise ValueError("No supported product-gap factorization for these imported entries")


def pair_offsets(entries, low, high, factors):
    """Use an already verified edge to split even very large parameter gaps."""
    splits = []
    for p in set(dq.products(entries)):
        u, v = isqrt(p+low), isqrt(p+high)
        if u*u != p+low or v*v != p+high:
            raise ValueError("Unverified parameter pair")
        splits.append((v-u, v+u))
    return offsets(high-low, factors, min(splits, key=max))


def fifth_entries(quad, low, squares):
    allowed = set(squares)
    anchor = max(quad, key=abs)
    others = tuple(x for x in quad if x != anchor)
    for t in squares:
        e, rem = divmod(t-low, anchor)
        if not rem and e and e not in quad and all(x*e+low in allowed for x in others):
            yield e


def recover_quads(matchings, low, common_product):
    """Choose three edges incident to a. Their product divided by abcd is a^2."""
    choices = [tuple(dict.fromkeys((p-low, q-low))) for p, q in matchings]
    for ab, ac, ad in product(*choices):
        a2, rem = divmod(ab*ac*ad, common_product)
        if rem or a2 <= 0:
            continue
        a = isqrt(a2)
        if a*a != a2 or ab % a or ac % a or ad % a:
            continue
        quad = (a, ab//a, ac//a, ad//a)
        if len(set(quad)) == 4:
            yield canonical(quad)


def gap_quads(gap, squares, start_row=0, visit_row=lambda i: None):
    """Three opposite-edge matchings concur at an integral parameter.

    Each matching is an unordered pair WITH replacement. The sums of any
    two genuine matchings differ by a product of nonzero entry differences.
    """
    if len(squares) < 3:
        return
    lines = [(p+q, p*q, p, q) for p, q in combinations_with_replacement(squares, 2)]
    seen = set()
    for i in range(start_row, len(lines)-2):
        visit_row(i)
        total, intercept, p, q = lines[i]
        by_shift = {}
        for j in range(i+1, len(lines)):
            other_sum, other_intercept, r, s = lines[j]
            denom = total - other_sum
            if not denom:
                continue
            num = intercept - other_intercept
            if num % denom:
                continue
            m = num // denom
            if m == p or m == q or m == 0 or m == -gap:
                continue
            previous = by_shift.get(m)
            if previous is None:
                by_shift[m] = [(r, s)]
                continue
            common = (p-m)*(q-m)
            for other in previous:
                for quad in recover_quads(((p, q), other, (r, s)), m, common):
                    if (quad, m) not in seen:
                        seen.add((quad, m))
                        yield quad, m
            previous.append((r, s))


def classify(entries, ns):
    if len(entries) == 5:
        return "5.15"
    return "5.14" if len(ns) >= 3 else "parent"


def record(entries, ns, pair):
    entries = canonical(entries)
    ps = dq.products(entries)
    ns = tuple(sorted(ns))
    row = {"entries": list(map(str, entries)), "n": list(map(str, ns)),
           "roots": [[str(isqrt(p+n)) for p in ps] for n in ns],
           "pair": list(map(str, pair)), "kind": classify(entries, ns)}
    validate(row)
    return row


def validate(row, factors=None):
    entries = tuple(map(integer, row["entries"]))
    ns = tuple(map(integer, row["n"]))
    pair = tuple(map(integer, row["pair"]))
    if len(entries) not in (4, 5) or canonical(entries) != entries:
        raise ValueError("Invalid tuple certificate")
    if ns != tuple(sorted(set(ns))) or len(ns) < 2 or 0 in ns:
        raise ValueError("Invalid parameters")
    if len(pair) != 2 or pair[0] >= pair[1] or not set(pair).issubset(ns):
        raise ValueError("Invalid discovery pair")
    if row["kind"] != classify(entries, ns) or len(row["roots"]) != len(ns):
        raise ValueError("Invalid classification or root count")
    ps = dq.products(entries)
    for n, rr in zip(ns, row["roots"]):
        roots = tuple(map(integer, rr))
        if len(roots) != len(ps) or any(r < 0 or r*r != p+n for p, r in zip(ps, roots)):
            raise ValueError("Invalid square root")
    if factors is not None and full_parameters(entries, pair[0], factors) != ns:
        raise ValueError("Incomplete parameter certificate")
    return entries, ns


def examine(quad, ns, low, high, squares, emit):
    """Both questions share this parent. Keep the discovery pair for the fifth."""
    if low not in ns or high not in ns:
        raise ArithmeticError("Reconstructed quadruple did not verify")
    emit(quad, ns, (low, high))
    for e in fifth_entries(quad, low, squares):
        retained = tuple(n for n in ns if all(core.square(a*e+n) for a in quad))
        emit(canonical((*quad, e)), retained, (low, high))


def search_seed(seed, factors, emit):
    values = dq.parameter_values(seed, factors)
    if len(seed) == 3:
        quads = dq.extend_triple(seed, values=values, target=2, factorizer=factors,
                                 heartbeat=factors.heartbeat)
    else:
        quads = [(seed, values)]
    for quad, ns in quads:
        for low, high in combinations(ns, 2):
            examine(quad, ns, low, high, pair_offsets(quad, low, high, factors), emit)


def family_parent(v, w):
    """Dujella and Petricevic, arXiv:1902.00777v2, Proposition 2."""
    if w <= 0 or gcd(v, w) != 1:
        return None
    t = v*v-7*w*w
    q = (-t*t, 7*t*t, -(-2*v*v+v*w+7*w*w)*(2*v*v-3*v*w+7*w*w),
         (v*v-3*v*w+14*w*w)*(-v*v-v*w+14*w*w))
    n1 = 4*t*t*(2*v**4-v**3*w-20*v*v*w*w-7*v*w**3+98*w**4)
    n2 = 4*t*t*(2*v*v-7*v*w+14*w*w)*(v*v+7*w*w)
    if 0 in q or len(set(q)) != 4 or not n1 or not n2 or n1 == n2:
        return None
    components = (24, abs(t), abs(t), abs(v), w, abs(v-w), abs(v-7*w))
    if prod(components) != abs(n2-n1):
        raise ArithmeticError("Parameter-gap identity failed")
    return canonical(q), tuple(sorted((n1, n2))), components


def search_family(index, height, factors, emit):
    w_index, v_index = divmod(index, 2*height+1)
    parent = family_parent(v_index-height, w_index+1)
    if parent is None:
        return
    q, (low, high), parts = parent
    ns = full_parameters(q, low, factors)
    if high not in ns:
        raise ArithmeticError("Published parameter failed verification")
    emit(q, ns, (low, high))
    # A factored parameter difference from the polynomial formula. Stream its
    # lower roots: a dense specialization can have many more than a sweep gap.
    anchor = max(q, key=abs)
    others = tuple(x for x in q if x != anchor)
    for u in dq.lower_roots(high-low, parts, factors):
        e, rem = divmod(u*u-low, anchor)
        if rem or not e or e in q:
            continue
        if all(core.square(x*e+n) for x in others for n in (low, high)):
            retained = tuple(n for n in ns if all(core.square(x*e+n) for x in q))
            emit(canonical((*q, e)), retained, (low, high))


def read_seeds(path):
    seeds = set()
    for no, line in enumerate(path.read_text(encoding="utf-8-sig").splitlines(), 1):
        if not line.strip():
            continue
        obj = json.loads(line)
        raw = (obj.get("entries", obj.get("quadruple", obj.get("triple")))
               if isinstance(obj, dict) else obj)
        if not isinstance(raw, list) or len(raw) not in (3, 4):
            raise ValueError(f"{path}:{no}: expected a triple or a quadruple")
        seeds.add(canonical(tuple(map(integer, raw))))
    if not seeds:
        raise ValueError("Empty seed file")
    return sorted(seeds)


class Assignment:
    """Rotate block ownership once per wave to mix both size and divisibility."""
    def __init__(self, lo, hi, width, shards, shard):
        self.lo, self.width, self.shards, self.shard = lo, width, shards, shard
        blocks = (hi-lo)//width + 1
        waves, rem = divmod(blocks, shards)
        count = waves + int((shard+waves) % shards < rem)
        self.size = count*width
        if count and self.block(count-1) == blocks-1:
            self.size -= blocks*width - (hi-lo+1)

    def block(self, wave):
        return wave*self.shards + (self.shard+wave) % self.shards

    def value(self, index):
        wave, offset = divmod(index, self.width)
        return self.lo + self.width*self.block(wave) + offset


def digest(path):
    return hashlib.sha256(path.read_bytes()).hexdigest()


def manifest(root, config):
    """Publish a fully written immutable config, even when 800 jobs start together."""
    path = root / "run.json"
    if not path.exists():
        with tempfile.NamedTemporaryFile(dir=root, prefix=".run-", delete=False) as f:
            temp = Path(f.name)
            f.write(core.encoded(config).encode("utf-8"))
            f.flush()
            os.fsync(f.fileno())
        try:
            try:
                if os.name == "nt":
                    os.rename(temp, path)  # Windows rename refuses an existing destination.
                else:
                    os.link(temp, path)    # POSIX link publishes without replacing a winner.
            except FileExistsError:
                pass
        finally:
            temp.unlink(missing_ok=True)
    if json.loads(path.read_text()) != config:
        raise ValueError("Different bounds, seed file, shard layout or code in this run directory")


def read_journal(path, repair=False):
    """Only a final uncommitted partial line can be discarded, under the writer lock."""
    with path.open("rb+" if repair else "rb") as f:
        while True:
            start = f.tell()
            line = f.readline()
            if not line:
                return
            if not line.endswith(b"\n"):
                if not repair:
                    raise ValueError(f"Uncommitted tail in {path}. Resume the shard first.")
                path.with_suffix(".partial-tail").write_bytes(line)
                f.seek(start)
                f.truncate()
                f.flush()
                os.fsync(f.fileno())
                return
            obj = json.loads(line)
            validate(obj)
            yield obj


def layout(config, shard):
    return Assignment(config["first"], config["last"], config["block"], config["shards"], shard)


def check_state(state, config, shard, size, journal_size):
    tag = hashlib.sha256(core.encoded(config).encode()).hexdigest()
    if (state.get("manifest") != tag or state.get("shard") != shard
            or state.get("assigned") != size or not 0 <= state["index"] <= size
            or state["row"] < 0 or not 0 <= state["bytes"] <= journal_size
            or state["status"] not in ("running", "paused", "complete")):
        raise ValueError(f"Inconsistent checkpoint for shard {shard}")
    if state["status"] == "complete" and (state["index"], state["row"], state["bytes"]) != (size, 0, journal_size):
        raise ValueError(f"Inconsistent completion for shard {shard}")


def worker(args):
    if not 1 <= args.shards or not 0 <= args.shard < args.shards or args.block < 1:
        raise ValueError("Invalid shard layout")
    if not all(isfinite(x) and x >= 0 for x in (args.max_seconds, args.checkpoint_seconds)) or args.checkpoint_seconds == 0:
        raise ValueError("Invalid time setting")
    seeds = read_seeds(args.file) if args.command == "seeds" else None
    if args.command == "family":
        if args.height < 1 or 1024*args.height**4 >= dq.LIMIT:
            raise ValueError("The certified family domain requires H >= 1 and 1024 H^4 < 2^64")
        first, last = 0, args.height*(2*args.height+1)-1
    elif seeds is not None:
        first, last = 0, len(seeds)-1
    else:
        first, last = args.gap_min, args.gap_max
        if not 1 <= first <= last < dq.LIMIT:
            raise ValueError("Gap interval must lie in [1, 2**64-1]")
    config = {"schema": 1, "mode": args.command, "first": first, "last": last,
              "shards": args.shards, "block": args.block if seeds is None else 1,
              "height": getattr(args, "height", None),
              "source": digest(args.file) if seeds is not None else None,
              "code": [digest(Path(mod)) for mod in (__file__, dq.__file__, core.__file__)]}
    root = args.output
    root.mkdir(parents=True, exist_ok=True)
    manifest(root, config)
    folder = root / f"shard-{args.shard:05d}"
    folder.mkdir(exist_ok=True)
    lock = core.ShardLock(folder / "writer.lock")
    try:
        return run_locked(args, config, folder, seeds)
    finally:
        lock.close()


def run_locked(args, config, folder, seeds):
    assignment = layout(config, args.shard)
    checkpoint, journal = folder / "checkpoint.json", folder / "records.jsonl"
    if checkpoint.exists() and not journal.exists():
        raise ValueError("Missing journal for existing checkpoint")
    journal.touch(exist_ok=True)
    state = {"manifest": hashlib.sha256(core.encoded(config).encode()).hexdigest(),
             "shard": args.shard, "assigned": assignment.size, "index": 0, "row": 0,
             "bytes": 0, "status": "running"}
    if checkpoint.exists():
        state = json.loads(checkpoint.read_text())
        check_state(state, config, args.shard, assignment.size, journal.stat().st_size)
        if state["status"] == "complete":
            print("COMPLETE", core.encoded(state), flush=True)
            return 0
    known = {tuple(r["entries"]) for r in read_journal(journal, repair=True)}
    check_state(state, config, args.shard, assignment.size, journal.stat().st_size)
    started = last_save = time.monotonic()
    stopping = False

    def stop(signum, frame):
        nonlocal stopping
        stopping = True

    old_handlers = {}
    stream = journal.open("ab", buffering=65536)
    for name in ("SIGTERM", "SIGINT", "SIGUSR1"):
        if hasattr(signal, name):
            sig = getattr(signal, name)
            old_handlers[sig] = signal.signal(sig, stop)

    def save(status):
        nonlocal last_save
        stream.flush()
        os.fsync(stream.fileno())
        last_save = time.monotonic()
        state.update(status=status, bytes=journal.stat().st_size, records=len(known),
                     next_value=assignment.value(state["index"]) if state["index"] < assignment.size else None,
                     updated_utc=core.utc_now(), session_seconds=round(last_save-started, 3))
        core.atomic_text(checkpoint, core.encoded(state)+"\n")
        print("PROGRESS", core.encoded(state), flush=True)

    def heartbeat():
        now = time.monotonic()
        if stopping or (args.max_seconds and now-started >= args.max_seconds):
            raise core.StopRequested()
        if now-last_save >= args.checkpoint_seconds:
            save("running")

    def visit_row(i):
        state["row"] = i
        heartbeat()

    def emit(entries, ns, pair):
        key = tuple(map(str, canonical(entries)))
        if key in known:
            return
        data = record(entries, ns, pair)
        stream.write((core.encoded(data)+"\n").encode())
        known.add(key)
        if data["kind"] != "parent":
            stream.flush()
            os.fsync(stream.fileno())
            print("HIT "+data["kind"], core.encoded(data), flush=True)

    factors = core.Factorizer(heartbeat)
    try:
        save("running")
        while state["index"] < assignment.size:
            heartbeat()
            value = assignment.value(state["index"])
            if seeds is not None:
                search_seed(seeds[value], factors, emit)
            elif config["mode"] == "family":
                search_family(value, config["height"], factors, emit)
            else:
                squares = offsets(value, factors)
                for quad, low in gap_quads(value, squares, state["row"], visit_row):
                    ns = full_parameters(quad, low, factors)
                    examine(quad, ns, low, low+value, squares, emit)
            state["index"] += 1
            state["row"] = 0
        save("complete")
    except core.StopRequested:
        save("paused")
    finally:
        stream.close()
        for sig, handler in old_handlers.items():
            signal.signal(sig, handler)
    return 0


def merge(root):
    config = json.loads((root / "run.json").read_text())
    journals, missing, unfinished = [], [], []
    assigned = finished = 0
    for shard in range(config["shards"]):
        folder = root / f"shard-{shard:05d}"
        checkpoint, journal = folder / "checkpoint.json", folder / "records.jsonl"
        work = layout(config, shard).size
        assigned += work
        if not checkpoint.exists():
            missing.append(shard)
            continue
        state = json.loads(checkpoint.read_text())
        check_state(state, config, shard, work, journal.stat().st_size)
        finished += state["index"]
        if state["status"] != "complete":
            unfinished.append(shard)
            continue
        journals.append((journal, state["records"]))
    if assigned != config["last"] - config["first"] + 1:
        raise ArithmeticError("Shard layout does not cover the declared interval")
    complete = not (missing or unfinished)
    report = {"complete": complete, "mode": config["mode"], "first": config["first"],
              "last": config["last"], "finished_units": finished, "total_units": assigned,
              "missing": missing, "unfinished": unfinished}
    if complete:
        lock = core.ShardLock(root / "merge.lock")
        try:
            merge_journals(root, config, journals, report)
        finally:
            lock.close()
    print(json.dumps(report, indent=2))
    return 0 if complete else 2


def merge_journals(root, config, journals, report):
    # This private, disposable index keeps hundreds of thousands of parents
    # off the Python heap. No compute workers share a database.
    factors = core.Factorizer()
    with tempfile.TemporaryDirectory(prefix="dn-merge-") as temp:
        db = sqlite3.connect(str(Path(temp)/"records.db"))
        try:
            db.execute("CREATE TABLE records (entries TEXT PRIMARY KEY, ns TEXT, kind TEXT, body TEXT)")
            for journal, expected in journals:
                count = 0
                for row in read_journal(journal):
                    key, ns = core.encoded(row["entries"]), core.encoded(row["n"])
                    pair = tuple(map(integer, row["pair"]))
                    if config["mode"] == "search" and not config["first"] <= pair[1]-pair[0] <= config["last"]:
                        raise ValueError("Discovery pair outside declared gap interval")
                    previous = db.execute("SELECT ns FROM records WHERE entries=?", (key,)).fetchone()
                    if previous is None:
                        validate(row, factors)
                        db.execute("INSERT INTO records VALUES (?,?,?,?)", (key, ns, row["kind"], core.encoded(row)))
                    elif previous[0] != ns:
                        raise ValueError("Conflicting parameter lists across shards")
                    count += 1
                if count != expected:
                    raise ValueError("Journal count disagrees with checkpoint")
            db.commit()
            for kind, filename in (("parent", "two_parameter_parents"), ("5.14", "problem_5_14"),
                                   ("5.15", "problem_5_15")):
                target = root / (filename+".jsonl")
                temp_out = target.with_suffix(".tmp")
                report[filename] = 0
                with temp_out.open("w", encoding="utf-8", newline="\n") as out:
                    for (body,) in db.execute("SELECT body FROM records WHERE kind=? ORDER BY entries", (kind,)):
                        out.write(body+"\n")
                        report[filename] += 1
                    out.flush()
                    os.fsync(out.fileno())
                os.replace(temp_out, target)
            core.atomic_text(root / "summary.json", json.dumps(report, indent=2)+"\n")
        finally:
            db.close()


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__)
    sub = parser.add_subparsers(dest="command", required=True)
    search = sub.add_parser("search", help="All two-parameter quadruples in a gap interval, then extend")
    search.add_argument("--gap-min", type=int, default=1)
    search.add_argument("--gap-max", type=int, required=True)
    seeds = sub.add_parser("seeds", help="Independent input triples and quadruples")
    seeds.add_argument("--file", type=Path, required=True)
    family = sub.add_parser("family", help="Extend Proposition 2 quadruples at their published parameter pair")
    family.add_argument("--height", type=int, required=True, help="|v| <= H, 1 <= w <= H")
    for p in (search, seeds, family):
        p.add_argument("--output", type=Path, required=True)
        p.add_argument("--shards", type=int, default=1)
        p.add_argument("--shard", type=int, default=0)
        p.add_argument("--block", type=int, default=32, help="Consecutive gaps in a rotating block")
        p.add_argument("--max-seconds", type=float, default=0)
        p.add_argument("--checkpoint-seconds", type=float, default=300)
    sub.add_parser("merge", help="Require every shard, recheck roots and full parameter lists").add_argument("output", type=Path)
    args = parser.parse_args(argv)
    return merge(args.output) if args.command == "merge" else worker(args)


if __name__ == "__main__":
    sys.exit(main())

