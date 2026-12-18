#!/usr/bin/env python3
"""Complete bounded D(1)-triple search; Python 3.9+ standard library only.

Generate pairs by modular roots and ALL reduced Pell seed branches. Test
positive integer n by the smallest product gap. Results always include 1
and have at least four distinct parameters. See ALICE_README.txt and the
restriction note for proofs, scope, sources, and restart instructions.

Every entry must be < 2**64; products, roots, and n use unbounded integers.
No probabilistic prime decisions, floating-point square tests, or n cutoff.
"""
from __future__ import annotations

import argparse
from collections import Counter, OrderedDict
from datetime import datetime, timezone
import hashlib
import heapq
import json
from math import gcd, isqrt, prod
import os
from pathlib import Path
import random
import signal
import sys
import time

VERSION = "1.0"
ENTRY_LIMIT = 1 << 64
PRIME_BASES = (2, 3, 5, 7, 11, 13, 17, 19, 23, 29, 31, 37)
SMALL_PRIMES = PRIME_BASES + (41, 43, 47, 53, 59, 61, 67, 71, 73, 79, 83, 89, 97)
QR = {m: frozenset(x*x % m for x in range(m)) for m in (64, 63, 65)}
KNOWN = (
    ((4, 12, 420), (1, 436, 3796, 40756)),
    ((10, 44, 21252), (1, 825841, 6921721, 112338361)),
    ((4, 420, 14280), (1, 14704, 950896, 47995504)),
    ((40, 60, 19404), (1, 19504, 3680161, 93158704)),
    ((78, 308, 7304220), (1, 242805865, 4770226465, 13336497750865)),
    ((4, 485112, 16479540), (1, 16964656, 2007609136, 63955397832496)),
    ((15, 528, 32760), (1, 66609, 5369841, 15984081)),
    ((2070, 11928, 23936), (1, 14196736, 25378816, 29758820281)),
    ((20, 1980, 637602), (1, 327244681, 1328052649, 100997436001)),
    ((140, 204, 77913732), (1, 3216449236, 52716590641, 1517624007381076)),
    ((1122, 1260, 26917243084),
     (1, 15959775897241, 64008142845361, 181134461752349949481)),
)


def utc_now():
    return datetime.now(timezone.utc).isoformat(timespec="seconds")


def square(n):
    return n >= 0 and isqrt(n)**2 == n


def is_prime64(n):
    """Deterministic below 2**64: first twelve prime Miller-Rabin bases.

    Sorenson-Webster, Math. Comp. 86 (2017), Theorem 1.1 gives the first
    composite passing all twelve bases above 2**64. Reject larger inputs.
    """
    if not 0 <= n < ENTRY_LIMIT:
        raise ValueError("Primality input must be in [0, 2**64)")
    if n < 2:
        return False
    for p in PRIME_BASES:
        if n % p == 0:
            return n == p
    d, s = n - 1, 0
    while d % 2 == 0:
        d //= 2
        s += 1
    for a in PRIME_BASES:
        x = pow(a, d, n)
        if x in (1, n-1):
            continue
        for _ in range(s-1):
            x = x*x % n
            if x == n-1:
                break
        else:
            return False
    return True


class StopRequested(Exception):
    pass


class Factorizer:
    """Bounded factor cache, small-prime division, and Brent-Pollard rho.

    Rho only discovers divisors. Every final factor is deterministically
    prime; an interrupted factorization never becomes a rejected triple.
    """
    def __init__(self, heartbeat=lambda: None, cache_size=8192):
        self.heartbeat = heartbeat
        self.cache_size = cache_size
        self.cache = OrderedDict()
        self.calls = 0
        self.hits = 0

    def _rho(self, n):
        rng = random.Random(n)
        while True:
            y, c = rng.randrange(1, n), rng.randrange(1, n)
            g, length, steps = 1, 1, 0
            while g == 1 and steps < 262144:
                x = y
                for _ in range(length):
                    y = (y*y+c) % n
                steps += length
                k = 0
                while k < length and g == 1:
                    ys, q = y, 1
                    block = min(64, length-k)
                    for _ in range(block):
                        y = (y*y+c) % n
                        q = q * abs(x-y) % n
                    g = gcd(q, n)
                    k += block
                    steps += block
                    self.heartbeat()
                length *= 2
            if g == n:
                for _ in range(262144):
                    ys = (ys*ys+c) % n
                    g = gcd(abs(x-ys), n)
                    if g > 1:
                        break
                    if _ % 256 == 0:
                        self.heartbeat()
            if 1 < g < n:
                return g
            self.heartbeat()

    def factor(self, n):
        if type(n) is not int or not 1 <= n < ENTRY_LIMIT:
            raise ValueError("Factor components must be positive integers < 2**64")
        self.heartbeat()
        if n in self.cache:
            self.hits += 1
            self.cache.move_to_end(n)
            return self.cache[n]
        self.calls += 1
        original, factors = n, Counter()
        for p in SMALL_PRIMES:
            while n % p == 0:
                factors[p] += 1
                n //= p
        stack = [n] if n > 1 else []
        while stack:
            m = stack.pop()
            if is_prime64(m):
                factors[m] += 1
            else:
                root = isqrt(m)
                divisor = root if root*root == m else self._rho(m)
                stack.extend((divisor, m//divisor))
        result = tuple(sorted(factors.items()))
        if prod(p**e for p, e in result) != original:
            raise ArithmeticError("Incomplete factorization")
        if self.cache_size:
            self.cache[original] = result
            if len(self.cache) > self.cache_size:
                self.cache.popitem(last=False)
        return result


def roots_one(modulus, factorizer):
    """All residues x in [0, modulus) with x*x == 1 (mod modulus)."""
    roots, current = [0], 1
    for p, exponent in factorizer.factor(modulus):
        power = p**exponent
        if p != 2:
            local = (1, power-1)
        elif exponent == 1:
            local = (1,)
        elif exponent == 2:
            local = (1, 3)
        else:
            local = (1, power-1, power//2-1, power//2+1)
        inverse = pow(current, -1, power)
        roots = [x + current * ((y-x)*inverse % power)
                 for x in roots for y in local]
        current *= power
    return tuple(sorted(roots))


def residue_values(residues, modulus, low, high):
    """Increasing integers in a union of distinct residue classes."""
    heap = []
    for residue in residues:
        first = low + (residue-low) % modulus
        if first <= high:
            heap.append(first)
    heapq.heapify(heap)
    while heap:
        x = heapq.heappop(heap)
        yield x
        if x+modulus <= high:
            heapq.heappush(heap, x+modulus)


def pairs_for_a(a, b_max, residues, start_r=0):
    # a < b gives r >= a+1. No sweep over all b is needed.
    for r in residue_values(residues, a, max(a+1, start_r), isqrt(a*b_max+1)):
        b = (r*r-1)//a
        yield b, r


def extensions(a, b, r, c_max, residues, heartbeat=lambda: None):
    """All c with b<c<=c_max and ac+1=x*x, bc+1=y*y, once, increasing.

    Reduced seeds satisfy 1 <= x0 <= sqrt(a(b-a)/(2(r-1))). Enumerate
    every x0 == a square root of 1 modulo a, retain square y0**2, and
    include BOTH signs of y0. Dujella (2001), Lemma 1, with (a,c)->(a,b).
    The integral recurrence is (x,y)->(r*x+a*y, b*x+r*y).
    """
    seed_limit = isqrt(a*(b-a)//(2*(r-1)))
    heap = []
    for x0 in residue_values(residues, a, 1, seed_limit):
        heartbeat()
        c0 = (x0*x0-1)//a
        y0 = isqrt(b*c0+1)
        if y0*y0 != b*c0+1:
            continue
        for y in (-y0, y0):
            x = x0
            c = c0
            while c <= b:
                x, y = r*x+a*y, b*x+r*y
                c = (x*x-1)//a
                heartbeat()
            if c <= c_max:
                heapq.heappush(heap, (c, x, y))
    last = -1
    while heap:
        heartbeat()
        c, x, y = heapq.heappop(heap)
        if c != last:
            yield c, x, y
            last = c
        x, y = r*x+a*y, b*x+r*y
        c = (x*x-1)//a
        if c <= c_max:
            heapq.heappush(heap, (c, x, y))


def validate_triple(triple):
    if len(triple) != 3 or any(type(v) is not int for v in triple):
        raise ValueError("Expected three integers")
    a, b, c = triple
    if not 0 < a < b < c < ENTRY_LIMIT:
        raise ValueError("Expected 0 < a < b < c < 2**64")
    return a*b, a*c, b*c


def d1_roots(triple):
    products = validate_triple(triple)
    roots = tuple(isqrt(p+1) for p in products)
    if any(r*r != p+1 for r, p in zip(roots, products)):
        raise ValueError("Input is not a D(1) triple")
    return roots


def smallest_gap(triple):
    a, b, c = triple
    # The third gap b(c-a) is the sum of these two, hence never smallest.
    if a*(c-b) <= c*(b-a):
        return a*b, a*c, b*c, (a, c-b), (0, 1)
    return a*c, b*c, a*b, (c, b-a), (1, 2)


def gap_factorization(components, factorizer):
    gap = prod(components)
    if gap % 4 == 2:
        return 0, ()
    factors = Counter()
    for component in components:
        factors.update(dict(factorizer.factor(component)))
    if gap % 4 == 0:
        factors[2] -= 2
        if not factors[2]:
            del factors[2]
        normalized = gap//4
    else:
        normalized = gap
    result = tuple(sorted(factors.items(), reverse=True))
    if prod(p**e for p, e in result) != normalized:
        raise ArithmeticError("Gap factorization failed")
    return normalized, result


def bounded_divisors(factors, limit):
    """Stream exactly the divisors <= limit; do not allocate all divisors."""
    def visit(index, value):
        if index == len(factors):
            yield value
            return
        p, exponent = factors[index]
        for _ in range(exponent+1):
            if value > limit:
                break
            yield from visit(index+1, value)
            value *= p
    if limit >= 1:
        yield from visit(0, 1)


def scan_parameters(triple, factorizer, roots=None, target=0, stats=None,
                    modular=False):
    """Complete positive parameter list, OR None if target is provably missed.

    target=0 never applies cardinality rejection. For target>0, verified
    D(1) roots are required. None is a decision, NOT an empty parameter list.
    """
    validate_triple(triple)
    if target and roots is None:
        roots = d1_roots(triple)
    stats = stats if stats is not None else Counter()
    if target and min((roots[1]-roots[0]+1)//2,
                      (roots[2]-roots[1]+1)//2) < target:
        stats["root_gap_rejected"] += 1
        return None, None
    lower, upper, remaining, components, indexes = smallest_gap(triple)
    gap = upper-lower
    normalized, factors = gap_factorization(components, factorizer)
    if normalized == 0:
        return [], None
    raw_count = prod(e+1 for p, e in factors)//2  # Exclude equal factors: n>0.
    if target and raw_count < target:
        stats["divisor_count_rejected"] += 1
        return None, None
    limit = isqrt(normalized-1)
    if roots is not None:
        delta = roots[indexes[1]]-roots[indexes[0]]
        limit = min(limit, delta if gap % 2 else delta//2)
    values = []
    for h in bounded_divisors(factors, limit):
        factorizer.heartbeat()
        k = normalized//h
        u = (k-h)//2 if gap % 2 else k-h
        n = u*u-lower
        if n <= 0:
            continue
        stats["parameter_candidates"] += 1
        q = remaining+n
        if modular and any(q % m not in QR[m] for m in (64, 63, 65)):
            stats["modular_rejected"] += 1
            continue
        stats["square_tests"] += 1
        if square(q):
            values.append(n)
    values.sort()
    if len(values) != len(set(values)):
        raise ArithmeticError("Duplicate parameters in factor-pair enumeration")
    if roots is not None and 1 not in values:
        raise ArithmeticError("D(1) parameter lost")
    certificate = {
        "lower_product": str(lower), "upper_product": str(upper),
        "gap": str(gap), "normalized_gap": str(normalized),
        "factorization": [[str(p), e] for p, e in sorted(factors)],
        "divisor_limit": str(limit),
    }
    return values, certificate


def bucket_names(count):
    if count < 4:
        return ()
    if count == 4:
        return ("exactly4.jsonl",)
    if count == 5:
        return ("atleast5.jsonl",)
    return ("atleast5.jsonl", "atleast6.jsonl")


def witness_record(triple, values, certificate):
    products = validate_triple(triple)
    if len(values) < 4 or 1 not in values or values != sorted(set(values)):
        raise ValueError("Witness requires >=4 distinct positive parameters including 1")
    root_rows = []
    for n in values:
        roots = [isqrt(p+n) for p in products]
        if n <= 0 or any(r*r != p+n for r, p in zip(roots, products)):
            raise ArithmeticError("Invalid square-root certificate")
        root_rows.append([str(r) for r in roots])
    return {"schema": 1, "triple": [str(v) for v in triple],
            "count": len(values), "n": [str(n) for n in values],
            "roots_ab_ac_bc": root_rows, "enumeration": certificate,
            "known_control": triple in {row[0] for row in KNOWN},
            "found_utc": utc_now()}


def verify_record(record, complete=False, factorizer=None):
    triple = tuple(int(v) for v in record["triple"])
    values = [int(v) for v in record["n"]]
    fresh = witness_record(triple, values, record.get("enumeration"))
    if record["count"] != len(values) or record["roots_ab_ac_bc"] != fresh["roots_ab_ac_bc"]:
        raise ValueError("Inconsistent witness record")
    if complete:
        f = factorizer or Factorizer()
        expected, _ = scan_parameters(triple, f, roots=d1_roots(triple), modular=False)
        if values != expected:
            raise ValueError("Witness parameter list is incomplete")
    return triple


def encoded(value):
    return json.dumps(value, sort_keys=True, separators=(",", ":"))


def atomic_text(path, text):
    temp = path.with_name(path.name+".tmp")
    with temp.open("w", encoding="utf-8", newline="\n") as stream:
        stream.write(text)
        stream.flush()
        os.fsync(stream.fileno())
    os.replace(temp, path)


def read_records(path, repair=False):
    if not path.exists():
        return []
    raw = path.read_bytes()
    lines = raw.splitlines(keepends=True)
    records, valid = [], []
    for index, line in enumerate(lines):
        try:
            record = json.loads(line)
            verify_record(record)
        except (ValueError, KeyError, TypeError, ArithmeticError):
            if index == len(lines)-1 and not line.endswith(b"\n"):
                if repair:
                    backup = path.with_name(path.name+".partial-tail")
                    backup.write_bytes(line)
                    atomic_text(path, b"".join(valid).decode("utf-8"))
                break  # Live merges may see an incomplete final append.
            raise ValueError("Invalid result line in %s:%d" % (path, index+1))
        records.append(record)
        valid.append(line)
    if repair and valid and not valid[-1].endswith(b"\n"):
        atomic_text(path, "\n".join(encoded(r) for r in records)+"\n")
    return records


class Results:
    def __init__(self, directory):
        self.directory = directory
        self.path = directory/"witnesses.jsonl"
        records = read_records(self.path, repair=True)
        self.seen = {tuple(r["triple"]) for r in records}
        # Canonical append log is authoritative; reconstruct derived buckets.
        for name in ("exactly4.jsonl", "atleast5.jsonl", "atleast6.jsonl"):
            atomic_text(directory/name, "".join(encoded(r)+"\n" for r in records
                                              if name in bucket_names(r["count"])))
        self.streams = {name: (directory/name).open("a", encoding="utf-8", newline="\n")
                        for name in ("witnesses.jsonl", "exactly4.jsonl",
                                     "atleast5.jsonl", "atleast6.jsonl")}

    def write(self, record):
        key = tuple(record["triple"])
        if key in self.seen:
            return
        line = encoded(record)+"\n"
        for name in ("witnesses.jsonl",) + bucket_names(record["count"]):
            stream = self.streams[name]
            stream.write(line)
            stream.flush()
            os.fsync(stream.fileno())
        self.seen.add(key)
        print("HIT", " ".join(key), "count="+str(record["count"]),
              "n="+",".join(record["n"]), flush=True)

    def close(self):
        for stream in self.streams.values():
            stream.close()


class ShardLock:
    """OS advisory lock; released even after a killed worker. No stale lock deletion."""
    def __init__(self, path):
        self.stream = path.open("a+b")
        self.stream.seek(0, 2)
        if self.stream.tell() == 0:
            self.stream.write(b"0")
            self.stream.flush()
        self.stream.seek(0)
        try:
            if os.name == "nt":
                import msvcrt
                msvcrt.locking(self.stream.fileno(), msvcrt.LK_NBLCK, 1)
            else:
                import fcntl
                fcntl.flock(self.stream, fcntl.LOCK_EX | fcntl.LOCK_NB)
        except OSError:
            self.stream.close()
            raise RuntimeError("This shard already has a running writer")

    def close(self):
        self.stream.close()


class Search:
    def __init__(self, args):
        self.args = args
        self.config = {name: getattr(args, name) for name in
                       ("a_min", "a_max", "b_max", "c_min", "c_max",
                        "shards", "shard", "modular")}
        if not 1 <= args.a_min <= args.a_max < ENTRY_LIMIT:
            raise ValueError("Require 1 <= a-min <= a-max < 2**64")
        if not 1 <= args.b_max < ENTRY_LIMIT or not 1 <= args.c_min <= args.c_max < ENTRY_LIMIT:
            raise ValueError("Require positive b-max and 1 <= c-min <= c-max < 2**64")
        if not 0 <= args.shard < args.shards:
            raise ValueError("Require 0 <= shard < shards")
        if args.checkpoint_seconds <= 0 or args.max_seconds < 0:
            raise ValueError("Checkpoint seconds must be positive; max seconds nonnegative")
        self.directory = Path(args.output)/("shard-%05d" % args.shard)
        self.directory.mkdir(parents=True, exist_ok=True)
        self.lock = ShardLock(self.directory/"writer.lock")
        self.path = self.directory/"checkpoint.json"
        self.code_hash = hashlib.sha256(Path(__file__).read_bytes()).hexdigest()
        self.stats = Counter()
        self.cursor = {"a": args.a_min+args.shard, "r": 0, "last_c": 0, "pair_done": False}
        self.prior_seconds = 0.0
        self.status, self.reason = "running", ""
        self.started = time.monotonic()
        self.last_checkpoint = self.started
        self.next_poll = self.started
        self.stopping = False
        self.factorizer = Factorizer(self.heartbeat)
        try:
            if self.path.exists():
                saved = json.loads(self.path.read_text(encoding="utf-8"))
                if saved["config"] != self.config or saved["code_sha256"] != self.code_hash:
                    raise ValueError("Resume configuration/code mismatch: use the original code and bounds, or a NEW output directory")
                self.cursor, self.stats = saved["cursor"], Counter(saved["stats"])
                self.prior_seconds = saved["elapsed_seconds"]
                self.factorizer.calls = saved.get("factor_calls", 0)
                self.factorizer.hits = saved.get("factor_cache_hits", 0)
                if saved["status"] == "complete":
                    self.status = "complete"
            elif (self.directory/"witnesses.jsonl").exists() and (self.directory/"witnesses.jsonl").stat().st_size:
                raise ValueError("Existing results have no checkpoint; use a NEW output directory")
            self.results = Results(self.directory)
        except BaseException:
            self.lock.close()
            raise
        self.old_handlers = {}
        for name in ("SIGINT", "SIGTERM", "SIGUSR1"):
            sig = getattr(signal, name, None)
            if sig is not None:
                self.old_handlers[sig] = signal.signal(sig, self.stop_signal)

    def stop_signal(self, signum, frame):
        self.stopping = True
        self.reason = "signal " + str(signum)

    def checkpoint(self):
        now = time.monotonic()
        state = {"schema": 1, "version": VERSION, "code_sha256": self.code_hash,
                 "config": self.config, "status": self.status, "reason": self.reason,
                 "cursor": self.cursor, "stats": dict(self.stats),
                 "factor_calls": self.factorizer.calls, "factor_cache_hits": self.factorizer.hits,
                 "elapsed_seconds": self.prior_seconds+now-self.started,
                 "updated_utc": utc_now()}
        atomic_text(self.path, encoded(state)+"\n")
        print("PROGRESS", encoded({"status": self.status, "cursor": self.cursor,
              "triples_tested": self.stats["triples_tested"],
              "witnesses": self.stats["witnesses"],
              "elapsed_seconds": round(state["elapsed_seconds"], 2)}), flush=True)
        self.last_checkpoint = now

    def heartbeat(self):
        now = time.monotonic()
        if self.stopping:
            raise StopRequested()
        if now < self.next_poll:
            return
        self.next_poll = now+0.2
        if self.args.max_seconds and now-self.started >= self.args.max_seconds:
            self.reason = "session time budget; resubmit this shard to continue"
            raise StopRequested()
        if now-self.last_checkpoint >= self.args.checkpoint_seconds:
            self.checkpoint()

    def run(self):
        if self.status == "complete":
            print("Shard already complete", flush=True)
            return
        self.checkpoint()
        args = self.args
        try:
            a = self.cursor["a"]
            b_max = min(args.b_max, args.c_max-1)
            while a <= min(args.a_max, b_max-1):
                self.heartbeat()
                residues = roots_one(a, self.factorizer)
                for b, r in pairs_for_a(a, b_max, residues, self.cursor["r"]):
                    if r == self.cursor["r"] and self.cursor["pair_done"]:
                        continue
                    if r != self.cursor["r"]:
                        self.cursor.update(r=r, last_c=0, pair_done=False)
                    for c, x, y in extensions(a, b, r, args.c_max, residues, self.heartbeat):
                        if c <= self.cursor["last_c"]:
                            continue
                        if c >= args.c_min:
                            # Commit counters only after this triple finishes. Mid-factor
                            # checkpoints retain the previous c, so retries lose no work.
                            local = Counter()
                            values, cert = scan_parameters((a, b, c), self.factorizer,
                                        roots=(r, x, y), target=4, stats=local, modular=args.modular)
                            if values is not None and len(values) >= 4:
                                record = witness_record((a, b, c), values, cert)
                                self.results.write(record)
                                local["witnesses"] += 1
                                local["witnesses_"+str(len(values))] += 1
                            local["triples_tested"] += 1
                            self.stats.update(local)
                        self.stats["triples_generated"] += 1
                        self.cursor["last_c"] = c
                        self.heartbeat()
                    self.stats["pairs_completed"] += 1
                    self.cursor["pair_done"] = True
                self.stats["a_completed"] += 1
                a += args.shards
                self.cursor = {"a": a, "r": 0, "last_c": 0, "pair_done": False}
            self.status = "complete"
        except StopRequested:
            self.status = "paused"
        except BaseException as error:
            self.status, self.reason = "failed", type(error).__name__+": "+str(error)
            raise
        finally:
            self.checkpoint()

    def close(self):
        for sig, handler in self.old_handlers.items():
            signal.signal(sig, handler)
        self.results.close()
        self.lock.close()


def merge(output, verify_complete=False):
    root = Path(output)
    checkpoints = sorted(root.glob("shard-*/checkpoint.json"))
    if not checkpoints:
        raise ValueError("No shard checkpoints found")
    states = [json.loads(path.read_text(encoding="utf-8")) for path in checkpoints]
    common = {k: v for k, v in states[0]["config"].items() if k != "shard"}
    if any({k: v for k, v in state["config"].items() if k != "shard"} != common
           or state["code_sha256"] != states[0]["code_sha256"] for state in states):
        raise ValueError("Cannot merge different search configurations or code versions")
    records, factorizer = {}, Factorizer()
    for path in sorted(root.glob("shard-*/witnesses.jsonl")):
        for record in read_records(path):
            triple = verify_record(record, complete=verify_complete, factorizer=factorizer)
            if triple in records and record["n"] != records[triple]["n"]:
                raise ValueError("Conflicting parameter lists")
            records[triple] = record
    ordered = [records[t] for t in sorted(records)]
    for name in ("witnesses.jsonl", "exactly4.jsonl", "atleast5.jsonl", "atleast6.jsonl"):
        atomic_text(root/name, "".join(encoded(r)+"\n" for r in ordered
                    if name == "witnesses.jsonl" or name in bucket_names(r["count"])))
    indexes = {state["config"]["shard"] for state in states}
    missing = sorted(set(range(common["shards"]))-indexes)
    unfinished = sorted(state["config"]["shard"] for state in states if state["status"] != "complete")
    summary = {"updated_utc": utc_now(), "config": common,
               "complete": not missing and not unfinished, "missing_shards": missing,
               "unfinished_shards": unfinished, "witness_count": len(ordered),
               "by_parameter_count": dict(Counter(str(r["count"]) for r in ordered)),
               "full_parameter_lists_rechecked": verify_complete,
               "code_sha256": states[0]["code_sha256"]}
    atomic_text(root/"summary.json", encoded(summary)+"\n")
    print(json.dumps(summary, indent=2))


def self_test():
    f = Factorizer()
    for triple, expected in KNOWN:
        values, cert = scan_parameters(triple, f, roots=d1_roots(triple), target=4)
        if values != list(expected):
            raise AssertionError((triple, values, expected))
        verify_record(witness_record(triple, values, cert), complete=True, factorizer=f)
        a, b, c = triple
        if c not in {row[0] for row in extensions(a, b, isqrt(a*b+1), c, roots_one(a, f))}:
            raise AssertionError("Generator missed known witness " + str(triple))
    for a in range(1, 80):
        roots = roots_one(a, f)
        if roots != tuple(x for x in range(a) if (x*x-1) % a == 0):
            raise AssertionError("Incorrect modular roots")
        for b, r in pairs_for_a(a, 100, roots):
            actual = [row[0] for row in extensions(a, b, r, 1500, roots)]
            expected = [c for c in range(b+1, 1501) if square(a*c+1) and square(b*c+1)]
            if actual != expected:
                raise AssertionError((a, b, actual, expected))
    for triple, expected in (((1, 3, 8), [1]), ((2, 6, 16), [4]),
                            ((6, 48, 720), [36, 1921, 3076, 25956, 110601])):
        values, _ = scan_parameters(triple, f)
        if values != expected:
            raise AssertionError((triple, values, expected))
    if bucket_names(4) != ("exactly4.jsonl",) or bucket_names(6) != ("atleast5.jsonl", "atleast6.jsonl"):
        raise AssertionError("Output routing failed")
    print("PASS: 11 complete witness lists and generator recovery; modular roots; "
          "bounded Pell generation versus brute force; enumeration/decision boundaries.")


def main(argv=None):
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sub = parser.add_subparsers(dest="command", required=True)
    search = sub.add_parser("search", help="Generate and test a complete bounded region")
    for name in ("a-max", "b-max", "c-max"):
        search.add_argument("--"+name, type=int, required=True)
    search.add_argument("--a-min", type=int, default=1)
    search.add_argument("--c-min", type=int, default=1)
    search.add_argument("--shards", type=int, default=1)
    search.add_argument("--shard", type=int, default=0)
    search.add_argument("--output", required=True)
    search.add_argument("--checkpoint-seconds", type=float, default=600)
    search.add_argument("--modular", action="store_true",
                        help="Optional residue sieve; benchmark before enabling (off by default)")
    search.add_argument("--max-seconds", type=float, default=0,
                        help="Soft per-session limit (0=unlimited); rerun same command to resume")
    check = sub.add_parser("check", help="Compute a supplied D(1) triple's complete positive parameter list")
    check.add_argument("triple", nargs=3, type=int)
    merged = sub.add_parser("merge", help="Snapshot results and coverage, even while workers run")
    merged.add_argument("output")
    merged.add_argument("--verify-complete", action="store_true")
    sub.add_parser("self-test", help="Run portable arithmetic/generation checks")
    args = parser.parse_args(argv)
    if args.command == "search":
        runner = Search(args)
        try:
            runner.run()
        finally:
            runner.close()
    elif args.command == "check":
        triple = tuple(args.triple)
        values, cert = scan_parameters(triple, Factorizer(), roots=d1_roots(triple))
        if len(values) >= 4:
            print(json.dumps(witness_record(triple, values, cert), indent=2))
        else:
            print(json.dumps({"qualifies": False, "positive_parameter_count": len(values)}))
    elif args.command == "merge":
        merge(args.output, args.verify_complete)
    else:
        self_test()


if __name__ == "__main__":
    try:
        main()
    except (ValueError, RuntimeError, ArithmeticError, OSError) as error:
        print("ERROR:", error, file=sys.stderr, flush=True)
        sys.exit(2)

