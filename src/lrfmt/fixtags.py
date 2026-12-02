"""Rewrite the stored type of BAM tags without changing their values.

    python -m lrfmt.fixtags IN.bam OUT.bam --tag HP:C [--tag PS:i] [--threads 8]

No existing tool does this: samtools copies tag types through unchanged.
"""

import argparse
import sys

import pysam

INT_TYPES = {"c", "C", "s", "S", "i", "I"}


def fix_tags(src, dst, wanted, threads=4):
    """Writes to DST.partial first and renames only when complete, so an
    interrupted job (time limit, full disk) never leaves a BAM that looks finished."""
    import os
    changed = 0
    part = dst + ".partial"
    with pysam.AlignmentFile(src, threads=threads) as i, \
         pysam.AlignmentFile(part, "wb", template=i, threads=threads) as o:
        for r in i.fetch(until_eof=True):
            for tag, vtype in wanted.items():
                if r.has_tag(tag):
                    value, have = r.get_tag(tag, with_value_type=True)
                    if have != vtype:
                        if have not in INT_TYPES or vtype not in INT_TYPES:
                            raise ValueError(f"{tag}: only integer types can be converted ({have} -> {vtype})")
                        r.set_tag(tag, value, value_type=vtype)
                        changed += 1
            o.write(r)
    os.replace(part, dst)
    pysam.index(dst)
    return changed


def main(argv=None):
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("src")
    p.add_argument("dst")
    p.add_argument("--tag", action="append", required=True, help="TAG:TYPE, e.g. HP:C")
    p.add_argument("--threads", type=int, default=4)
    a = p.parse_args(argv)
    wanted = dict(t.split(":", 1) for t in a.tag)
    n = fix_tags(str(a.src), str(a.dst), wanted, a.threads)
    print(f"rewrote {n} tag value(s); wrote {a.dst} and its index", file=sys.stderr)
    return 0


if __name__ == "__main__":
    sys.exit(main())
