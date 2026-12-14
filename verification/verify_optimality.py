#!/usr/bin/env python3
"""
Verification of OligoFit's optimality guarantee (Supplementary Note 2).

OligoFit tiles each fragment with a uniform-cost search (A* with h = 0, which is Dijkstra's algorithm) over the
state machine described in Methods. The search is exact for the objective it defines. This script checks that
claim three independent ways. It reuses the shipped per-oligo cost function (oligofit._evaluate_placement), because
the cost function is the objective, but it does NOT reuse the shipped search (oligofit._tile_fragment_dp).

  Check 1  Exhaustive enumeration. The state machine is re-implemented here and every complete tiling path of a
           small fragment is enumerated by depth-first search. The minimum over all paths must equal the cost
           returned by the shipped search. The number of complete paths is also counted by a separate
           dynamic program and the two counts must agree.
  Check 2  Independent exact dynamic program. A forward relaxation over the states in increasing order of
           position, with no priority queue and no closed set, on full-size fragments. Must reach the same
           optimum as the shipped search.
  Check 3  Random feasible paths. Complete random tilings are drawn per fragment. None may be cheaper than the
           shipped search's answer. (This check can only fail in one direction: it shows that nothing cheaper was
           found, so it supports Checks 1 and 2 and does not replace them.)

What the checks establish: the implementation finds the minimum of the objective it defines, within fragment
boundaries fixed before the search. They say nothing about the choice of objective, penalty weights, fragment
boundaries or molecular behaviour. Terminal oligos cost 0 in the objective (they carry no overlap), and 5'
cassettes (Golden Gate) are not modelled here.

Usage (run from the repository root):
    python verification/verify_optimality.py                      # quick: about 5 minutes
    python verification/verify_optimality.py --full               # all ten Note 2 enumeration cases (about 15 M paths each at 120 bp)
    python verification/verify_optimality.py --sequence my.fasta  # Checks 2 and 3 on fragments of your own sequence
    python verification/verify_optimality.py --only 2 3 --json out.json

Exit status is 0 when every check passed, 1 otherwise.
"""
import argparse
import inspect
import json
import math
import os
import random
import sys
import time
from functools import lru_cache

sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), ".."))
import oligofit as of  # noqa: E402

INF = float("inf")

# The ten enumeration cases of Supplementary Note 2: (label, length, GC, oligo range, overlap range, expected paths)
NOTE2_CASES = [
    ("random 50% GC",                100, 0.50, (40, 60), (15, 25), 212_981),
    ("random 50% GC",                110, 0.50, (40, 60), (15, 25), 1_910_611),
    ("random 50% GC",                120, 0.50, (40, 60), (15, 25), 14_805_101),
    ("random 35% GC",                120, 0.35, (40, 60), (15, 25), 14_805_101),
    ("random 65% GC",                120, 0.65, (40, 60), (15, 25), 14_805_101),
    ("homopolymer + dinucleotide",   120, 0.50, (40, 60), (15, 25), 14_805_101),
    ("random, narrowed windows",     160, 0.50, (40, 42), (19, 20), 46_656),
    ("random, narrowed windows",     180, 0.50, (40, 42), (19, 20), 279_931),
    ("random, narrowed windows",     200, 0.50, (40, 42), (19, 20), 1_676_776),
    ("random, narrowed windows",     220, 0.50, (40, 42), (19, 20), 9_910_471),
]
QUICK_CASES = [NOTE2_CASES[0], NOTE2_CASES[6]]   # 100 bp (212,981 paths) and 160 bp narrowed (46,656 paths)


def _say(msg=""):
    print(msg, flush=True)


# --------------------------------------------------------------------------------------------------------------
# The objective: shipped defaults and the shipped per-placement cost function
# --------------------------------------------------------------------------------------------------------------
def shipped_defaults() -> dict:
    """Default value of every parameter of design_oligos(), so this script always tracks the shipped defaults."""
    return {k: p.default for k, p in inspect.signature(of.design_oligos).parameters.items()
            if p.default is not inspect.Parameter.empty}


class Fragment:
    """One fragment, its constraint windows, and the shipped cost of every placement (computed on demand)."""

    def __init__(self, seq: str, oligo_range, overlap_range, params: dict):
        self.seq = seq.upper()
        self.n = len(self.seq)
        self.oligo_range = tuple(oligo_range)
        self.overlap_range = tuple(overlap_range)
        self.p = params
        self.penalties = {
            "tm": params["penalty_tm"], "gc": params["penalty_gc"],
            "homopolymer": params["penalty_homopolymer"], "dinucleotide": params["penalty_dinucleotide"],
            "hairpin": params["penalty_hairpin"], "homodimer": params["penalty_homodimer"],
            "gc_clamp": params["penalty_gc_clamp"], "misprime": params["penalty_misprime"],
            "hetdimer_map": params["penalty_hetdimer_map"],
            "body_homopolymer": params["penalty_body_homopolymer"],
            "body_dinucleotide": params["penalty_body_dinucleotide"],
            "severity_multiplier": params["penalty_severity_multiplier"],
        }
        self.risk_map = of._build_misprime_risk_map(sequence=self.seq, kmer_size=params["misprime_kmer_size"])
        self.hetdimer_map = of._build_hetdimer_risk_map(fragment=self.seq, kmer_size=params["hetdimer_kmer_size"])
        self._adj = {}

    # ---- the shipped search, called exactly as design_oligos() calls it -------------------------------------
    def shipped_search(self):
        p = self.p
        t0 = time.time()
        recs = of._tile_fragment_dp(
            fragment=self.seq, frag_idx=0,
            oligo_range=self.oligo_range, overlap_range=self.overlap_range,
            tm_range=p["overlap_tm_range"], tm_warning_buffer=p["tm_warning_buffer"], gc_range=p["overlap_gc_range"],
            max_homopolymer=p["max_homopolymer_run"], max_dinucleotide=p["max_dinucleotide_repeat"],
            vicinity_buffer=p["repeat_vicinity_buffer"], hairpin_dg_threshold=p["hairpin_dg_threshold"],
            mv_conc=p["mv_conc"], dv_conc=p["dv_conc"], dntp_conc=p["dntp_conc"], dna_conc=p["dna_conc"],
            frag_len_range=None, risk_map=self.risk_map, frag_global_start=0, penalties=self.penalties,
            homodimer_dg_threshold=p["homodimer_dg_threshold"],
            gc_clamp_length=p["gc_clamp_length"], gc_clamp_min_gc=p["gc_clamp_min_gc"],
            misprime_kmer_size=p["misprime_kmer_size"], hetdimer_risk_map=self.hetdimer_map,
            hetdimer_kmer_size=p["hetdimer_kmer_size"], gc_warning_buffer=p["gc_warning_buffer"],
            hairpin_dg_buffer=p["hairpin_dg_buffer"], homodimer_dg_buffer=p["homodimer_dg_buffer"],
            fwd_cassette="", rev_cassette="",
        )
        total = sum(r["penalty_score"] for r in recs)
        # each oligo's penalty is stored rounded to 6 decimals, so the sum can differ from the exact cost by 5e-7 per oligo
        return total, len(recs), time.time() - t0

    # ---- the state machine, implemented independently of the shipped search ---------------------------------
    def is_terminal(self, pos: int) -> bool:
        """The rest of the fragment fits in one (final) oligo, which closes the path at zero cost."""
        return self.n - pos <= self.oligo_range[1]

    def moves(self, pos: int, parity: int):
        """All (next_pos, cost) placements from state (pos, parity). Parity 0 = forward oligo, 1 = reverse."""
        key = (pos, parity)
        got = self._adj.get(key)
        if got is not None:
            return got
        min_ol, max_ol = self.oligo_range
        min_ov, max_ov = self.overlap_range
        remaining = self.n - pos
        direction = "forward" if parity == 0 else "reverse"
        p = self.p
        out = []
        for L in range(min_ol, min(max_ol, remaining - 1) + 1):
            for ov in range(min_ov, min(max_ov, L - 1) + 1):
                cost, _ = of._evaluate_placement(
                    self.seq, pos, L, ov, direction,
                    p["overlap_tm_range"], p["tm_warning_buffer"], p["overlap_gc_range"],
                    p["max_homopolymer_run"], p["max_dinucleotide_repeat"],
                    p["repeat_vicinity_buffer"], p["hairpin_dg_threshold"],
                    p["mv_conc"], p["dv_conc"], p["dntp_conc"], p["dna_conc"],
                    risk_map=self.risk_map, frag_global_start=0, penalties=self.penalties,
                    homodimer_dg_threshold=p["homodimer_dg_threshold"],
                    gc_clamp_length=p["gc_clamp_length"], gc_clamp_min_gc=p["gc_clamp_min_gc"],
                    misprime_kmer_size=p["misprime_kmer_size"], hetdimer_risk_map=self.hetdimer_map,
                    hetdimer_kmer_size=p["hetdimer_kmer_size"], gc_warning_buffer=p["gc_warning_buffer"],
                    hairpin_dg_buffer=p["hairpin_dg_buffer"], homodimer_dg_buffer=p["homodimer_dg_buffer"],
                )
                out.append((max(pos + L - ov, pos + 1), cost))
        self._adj[key] = out
        return out

    def build_all_states(self):
        """Evaluate every reachable state once (a breadth-first sweep); later checks then reuse the cached costs."""
        seen, frontier = {(0, 0)}, [(0, 0)]
        while frontier:
            nxt = []
            for pos, par in frontier:
                if self.is_terminal(pos):
                    continue
                for npos, _ in self.moves(pos, par):
                    s = (npos, 1 - par)
                    if s not in seen:
                        seen.add(s)
                        nxt.append(s)
            frontier = nxt
        return len(seen)

    def count_paths(self) -> int:
        """Number of complete tiling paths, from a counting dynamic program that uses no costs."""
        min_ol, max_ol = self.oligo_range
        min_ov, max_ov = self.overlap_range
        n = self.n

        @lru_cache(maxsize=None)
        def c(pos):
            remaining = n - pos
            if remaining <= max_ol:
                return 1
            total = 0
            for L in range(min_ol, min(max_ol, remaining - 1) + 1):
                for ov in range(min_ov, min(max_ov, L - 1) + 1):
                    total += c(max(pos + L - ov, pos + 1))
            return total

        return c(0)


# --------------------------------------------------------------------------------------------------------------
# The three checks
# --------------------------------------------------------------------------------------------------------------
def check1_enumeration(frag: Fragment):
    """Depth-first enumeration of every complete path; returns (minimum cost, number of paths, seconds)."""
    t0 = time.time()
    best = [INF]
    count = [0]
    sys.setrecursionlimit(10_000)

    def dfs(pos, parity, g):
        if frag.is_terminal(pos):
            count[0] += 1
            if g < best[0]:
                best[0] = g
            return
        for npos, cost in frag.moves(pos, parity):
            dfs(npos, 1 - parity, g + cost)

    dfs(0, 0, 0.0)
    return best[0], count[0], time.time() - t0


def check2_forward_relaxation(frag: Fragment):
    """Forward relaxation in increasing position order: no heap, no closed set. Returns (optimum, seconds)."""
    t0 = time.time()
    g = [[INF, INF] for _ in range(frag.n + 1)]
    g[0][0] = 0.0
    best = INF
    for pos in range(frag.n):
        for parity in (0, 1):
            cur = g[pos][parity]
            if cur == INF:
                continue
            if frag.is_terminal(pos):
                best = min(best, cur)
                continue
            for npos, cost in frag.moves(pos, parity):
                if cur + cost < g[npos][1 - parity]:
                    g[npos][1 - parity] = cur + cost
    return best, time.time() - t0


def check3_random_paths(frag: Fragment, n_paths: int, rng: random.Random):
    """Draw random feasible complete paths; returns (cheapest random cost, seconds)."""
    t0 = time.time()
    best = INF
    for _ in range(n_paths):
        pos, parity, total = 0, 0, 0.0
        while not frag.is_terminal(pos):
            npos, cost = rng.choice(frag.moves(pos, parity))
            total += cost
            pos, parity = npos, 1 - parity
        if total < best:
            best = total
    return best, time.time() - t0


# --------------------------------------------------------------------------------------------------------------
# Test fragments
# --------------------------------------------------------------------------------------------------------------
def random_dna(n: int, gc: float, rng: random.Random, tract: bool = False) -> str:
    seq = [rng.choice("GC") if rng.random() < gc else rng.choice("AT") for _ in range(n)]
    if tract:   # a homopolymer run and a dinucleotide tract, so that the repeat checks have something to price
        seq[30:38] = list("AAAAAAAA")
        seq[70:90] = list("AT" * 10)
    return "".join(seq)


def read_sequence(path: str) -> str:
    with open(path, encoding="utf-8") as fh:
        lines = [ln.strip() for ln in fh if ln.strip() and not ln.startswith(">")]
    seq = "".join(lines).upper()
    bad = set(seq) - set("ACGT")
    if bad:
        raise SystemExit(f"{path}: unexpected characters {sorted(bad)} (only A, C, G, T are accepted)")
    return seq


def split_into_fragments(seq: str, frag_range, params: dict, max_fragments):
    frags = of._fragment_sequence(
        seq, tuple(frag_range), junction_overlap=params["junction_overlap_length"],
        cut_search_window=params["cut_search_window"], max_homopolymer=params["max_homopolymer_run"],
        max_dinucleotide=params["max_dinucleotide_repeat"], cut_score_window=params["cut_score_window"],
        cut_score_repeat_penalty=params["cut_score_repeat_penalty"],
    )
    return frags[:max_fragments] if max_fragments else frags


# --------------------------------------------------------------------------------------------------------------
def main(argv=None) -> int:
    ap = argparse.ArgumentParser(description="Verify OligoFit's optimality guarantee (Supplementary Note 2).")
    ap.add_argument("--full", action="store_true", help="Check 1 on all ten Note 2 cases (the 120 bp cases enumerate 14.8 million paths each; slow)")
    ap.add_argument("--only", nargs="+", type=int, choices=(1, 2, 3), help="run only these checks")
    ap.add_argument("--sequence", help="plain or FASTA file; Checks 2 and 3 run on the fragments OligoFit cuts it into (default: a seeded random 50%% GC sequence)")
    ap.add_argument("--length", type=int, default=900, help="length of the default random sequence (default 900 bp, which gives two fragments)")
    ap.add_argument("--fragment-range", nargs=2, type=int, default=(400, 500), metavar=("MIN", "MAX"))
    ap.add_argument("--oligo-range", nargs=2, type=int, default=(40, 60), metavar=("MIN", "MAX"), help="oligo length window for Checks 2 and 3")
    ap.add_argument("--overlap-range", nargs=2, type=int, default=(15, 25), metavar=("MIN", "MAX"), help="overlap length window for Checks 2 and 3")
    ap.add_argument("--max-fragments", type=int, default=None, help="stop after this many fragments (Checks 2 and 3)")
    ap.add_argument("--random-paths", type=int, default=20_000, help="random paths per fragment in Check 3 (default 20,000)")
    ap.add_argument("--seed", type=int, default=2026)
    ap.add_argument("--json", help="write the results to this JSON file")
    args = ap.parse_args(argv)

    checks = set(args.only) if args.only else {1, 2, 3}
    params = shipped_defaults()
    rng = random.Random(args.seed)
    results = {"seed": args.seed, "check1": [], "check2_3": []}
    failures = []

    _say("OligoFit optimality verification (Supplementary Note 2)")
    _say(f"shipped defaults: overlap Tm {params['overlap_tm_range']}, GC {params['overlap_gc_range']}, "
         f"penalty_tm={params['penalty_tm']}, severity multiplier={params['penalty_severity_multiplier']}")

    # ---------------- Check 1 ----------------
    if 1 in checks:
        cases = NOTE2_CASES if args.full else QUICK_CASES
        _say(f"\nCheck 1. Exhaustive enumeration ({'all ten Note 2 cases' if args.full else '2 quick cases; use --full for all ten'})")
        _say("(the fragment sequences are generated from a seeded random number generator, so they are not the same sequences as in the"
             " manuscript table; the path counts depend only on length and windows and are compared with the manuscript's)")
        _say(f"{'case':30s} {'len':>4s} {'paths (counted)':>16s} {'paths (DFS)':>12s} {'paths in Note 2':>15s} {'enumeration min':>16s} {'shipped search':>15s}  result")
        for label, length, gc, orange, vrange, expected in cases:
            frag = Fragment(random_dna(length, gc, rng, tract=label.startswith("homopolymer")), orange, vrange, params)
            counted = frag.count_paths()
            if counted != expected:
                failures.append(f"path count for {label} {length} bp is {counted:,}, Note 2 says {expected:,}")
            shipped, n_oligos, t_ship = frag.shipped_search()
            frag.build_all_states()
            best, n_dfs, t_dfs = check1_enumeration(frag)
            tol = 1e-6 * max(1, n_oligos)
            ok = abs(best - shipped) <= tol and n_dfs == counted == expected
            if not ok:
                failures.append(f"Check 1 failed for {label} {length} bp: enumeration {best:.6f} vs shipped {shipped:.6f}, DFS paths {n_dfs:,} vs counted {counted:,}")
            _say(f"{label:30s} {length:4d} {counted:16,d} {n_dfs:12,d} {expected:15,d} {best:16.4f} {shipped:15.4f}  {'PASS' if ok else 'FAIL'}"
                 f"   ({t_dfs:.0f} s enumeration, {t_ship:.0f} s shipped search)")
            results["check1"].append(dict(case=label, length=length, oligo_range=orange, overlap_range=vrange,
                                          paths_counted=counted, paths_enumerated=n_dfs, paths_in_note2=expected,
                                          enumeration_min=best, shipped=shipped, passed=ok))

    # ---------------- Checks 2 and 3 ----------------
    if checks & {2, 3}:
        if args.sequence:
            seq = read_sequence(args.sequence)
            src = args.sequence
        else:
            seq = random_dna(args.length, 0.5, rng)
            src = f"seeded random 50% GC sequence, {args.length} bp"
        frags = split_into_fragments(seq, args.fragment_range, params, args.max_fragments)
        _say(f"\nChecks 2 and 3 on {len(frags)} fragment(s) of {src}: {[len(f) for f in frags]} bp "
             f"(oligo {tuple(args.oligo_range)}, overlap {tuple(args.overlap_range)})")
        _say(f"{'frag':>4s} {'len':>4s} {'shipped':>12s} {'forward DP':>12s} {'|diff|':>9s}  {'cheapest of ' + format(args.random_paths, ','):>22s} {'ratio':>7s}  result")
        for i, fs in enumerate(frags, 1):
            frag = Fragment(fs, args.oligo_range, args.overlap_range, params)
            shipped, n_oligos, t_ship = frag.shipped_search()
            tol = 1e-6 * max(1, n_oligos)
            row = dict(fragment=i, length=len(fs), shipped=shipped, passed=True)
            states = frag.build_all_states()
            dp_best = rnd_best = None
            ok = True
            if 2 in checks:
                dp_best, _ = check2_forward_relaxation(frag)
                row["forward_dp"] = dp_best
                if abs(dp_best - shipped) > tol:
                    ok = False
                    failures.append(f"Check 2 failed on fragment {i}: forward DP {dp_best:.6f} vs shipped {shipped:.6f}")
            if 3 in checks:
                rnd_best, _ = check3_random_paths(frag, args.random_paths, rng)
                row["best_random"] = rnd_best
                if rnd_best < shipped - tol:
                    ok = False
                    failures.append(f"Check 3 failed on fragment {i}: a random path cost {rnd_best:.6f} < shipped {shipped:.6f}")
            row["passed"] = ok
            diff = f"{abs(dp_best - shipped):9.1e}" if dp_best is not None else f"{'-':>9s}"
            ratio = (f"{rnd_best / shipped:7.1f}" if (rnd_best is not None and shipped > 0) else f"{'-':>7s}")
            _say(f"{i:4d} {len(fs):4d} {shipped:12.4f} {(dp_best if dp_best is not None else float('nan')):12.4f} {diff}  "
                 f"{(rnd_best if rnd_best is not None else float('nan')):22.4f} {ratio}  {'PASS' if ok else 'FAIL'}"
                 f"   ({states} states, {t_ship:.0f} s shipped search)")
            results["check2_3"].append(row)

    _say("")
    if failures:
        _say("VERIFICATION FAILED:")
        for f in failures:
            _say("  - " + f)
    else:
        _say("All requested checks passed: the shipped search returned the minimum of the objective it defines on every fragment tested.")
    if args.json:
        results["failures"] = failures
        with open(args.json, "w", encoding="utf-8") as fh:
            json.dump(results, fh, indent=2)
        _say(f"results written to {args.json}")
    return 1 if failures else 0


if __name__ == "__main__":
    sys.exit(main())
