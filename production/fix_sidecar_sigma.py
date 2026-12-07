"""Rewrite old-code sidecars so sigma_nb is the WRITTEN sample's cross section.

The old sigma_total() divided by the number of events that passed the majorant
accept-reject (`accepted`, or `accept2` under EXACT_ACCEPT), but the daughter
acceptance preset is applied further down the same loop, so events that failed
it are counted in that denominator and absent from the LUND file.  The written
sample's cross section is therefore sigma_nb * written / denom, with `written`
counted from the LUND file itself -- not from any bookkeeping field, so the
number is read off the deliverable rather than trusted.

Adding the `written` key is what makes the result indistinguishable from what
the fixed generator writes, and it is also the idempotence marker: a file that
already has it is left alone.

Usage:  python3 fix_sidecar_sigma.py <root> [--apply] [--backup DIR]
Without --apply it only reports.
"""
import argparse
import glob
import json
import os
import stat
import sys
import tempfile


def count_events(lund):
    """Number of LUND records: walk the header/particle structure, do not guess."""
    n = 0
    with open(lund) as f:
        line = f.readline()
        while line:
            if not line.strip() or line.startswith("#"):
                line = f.readline()
                continue
            k = int(line.split()[0])
            for _ in range(k):
                if not f.readline():
                    raise ValueError(f"{lund}: truncated record {n + 1}")
            n += 1
            line = f.readline()
    return n


def main():
    p = argparse.ArgumentParser()
    p.add_argument("root")
    p.add_argument("--apply", action="store_true")
    p.add_argument("--backup")
    a = p.parse_args()

    cfgs = sorted(glob.glob(os.path.join(a.root, "prov", "*", "*", "*.config.json")))
    if not cfgs:
        sys.exit(f"no sidecars under {a.root}/prov/*/*/")

    todo, skip, bad = [], 0, []
    for c in cfgs:
        base = os.path.basename(c)[: -len(".config.json")]
        arm, cfgname = os.path.basename(os.path.dirname(c)), \
            os.path.basename(os.path.dirname(os.path.dirname(c)))
        lund = os.path.join(a.root, "pool", cfgname, arm, base + ".lund")
        d = json.load(open(c))
        r = d["report"]
        if r.get("written") is not None:
            skip += 1
            continue
        if not os.path.exists(lund):
            bad.append((c, "no lund"))
            continue
        denom = r["accept2"] if r.get("accept2", 0) else r.get("accepted", 0)
        if not denom:
            bad.append((c, "no accepted/accept2"))
            continue
        try:
            n = count_events(lund)
        except Exception as e:                       # noqa: BLE001
            bad.append((c, str(e)))
            continue
        if n > denom:
            bad.append((c, f"written {n} > denom {denom}"))
            continue
        todo.append((c, d, n, denom))

    print(f"sidecars {len(cfgs)}:  to fix {len(todo)},  already fixed {skip},  "
          f"unusable {len(bad)}")
    for c, why in bad[:10]:
        print(f"  SKIP {os.path.basename(c)}: {why}")
    if todo:
        f = [n / den for _, _, n, den in todo]
        print(f"  correction factor written/denom: min {min(f):.6f}  "
              f"max {max(f):.6f}  mean {sum(f)/len(f):.6f}")
    if not a.apply:
        print("  (dry run -- nothing written; pass --apply)")
        return

    if a.backup:
        os.makedirs(a.backup, exist_ok=True)
    for c, d, n, denom in todo:
        if a.backup:
            dst = os.path.join(a.backup, os.path.relpath(c, a.root).replace("/", "__"))
            if not os.path.exists(dst):
                with open(dst, "w") as g:
                    json.dump(d, g, indent=2)
        r = d["report"]
        r["sigma_nb"] = r["sigma_nb"] * n / denom
        r["written"] = n
        mode = stat.S_IMODE(os.stat(c).st_mode)   # before the temp exists
        fd, tmp = tempfile.mkstemp(dir=os.path.dirname(c), suffix=".tmp")
        with os.fdopen(fd, "w") as g:
            json.dump(d, g, indent=2)
        os.chmod(tmp, mode)   # mkstemp is 0600 and ignores the umask, and a
                              # rename carries the SOURCE mode: without this
                              # the rewrite closes the sidecar to the group
        os.replace(tmp, c)                           # atomic: never a half file
    print(f"  rewrote {len(todo)} sidecars"
          + (f", originals under {a.backup}" if a.backup else ""))


if __name__ == "__main__":
    main()
