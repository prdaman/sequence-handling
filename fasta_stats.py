#!/usr/bin/env python3
"""Report length, GC content and composition for every sequence in a FASTA file.

Usage:
    python fasta_stats.py INPUT.fasta
    python fasta_stats.py INPUT.fasta.gz -o report.txt

Uses only the Python standard library.
"""
import argparse
import gzip
import sys
from collections import Counter
from pathlib import Path

NUCLEOTIDE_CODES = set("ACGTURYSWKMBDHVN")


def read_fasta(path):
    """Yield (header, sequence) pairs from a plain or gzipped FASTA file."""
    with open(path, "rb") as handle:
        is_gzip = handle.read(2) == b"\x1f\x8b"
    opener = gzip.open if is_gzip else open

    header, chunks = None, []
    with opener(path, "rt", encoding="utf-8-sig") as handle:
        for number, line in enumerate(handle, start=1):
            line = line.strip()
            if not line or line.startswith(";"):
                continue
            if line.startswith(">"):
                if header is not None:
                    yield header, "".join(chunks)
                header, chunks = line[1:].strip(), []
            elif header is None:
                raise ValueError(f"line {number}: sequence found before any '>' header")
            else:
                # Drop spaces, alignment gaps and the stop symbol.
                cleaned = "".join(c for c in line.upper() if c not in " \t-.*")
                if cleaned and not (cleaned.isascii() and cleaned.isalpha()):
                    raise ValueError(f"line {number}: unexpected character in sequence")
                chunks.append(cleaned)
    if header is None:
        raise ValueError("no FASTA records found")
    yield header, "".join(chunks)


def guess_type(counts):
    """Guess 'nucleotide' or 'protein' from the letters present."""
    total = sum(counts.values())
    core = sum(counts[base] for base in "ACGTUN")
    if total and set(counts) <= NUCLEOTIDE_CODES and core / total >= 0.9:
        return "nucleotide"
    return "protein"


def gc_percent(counts):
    """GC% over bases whose GC status is known (S = G or C, W = A or T)."""
    gc = counts["G"] + counts["C"] + counts["S"]
    known = gc + counts["A"] + counts["T"] + counts["U"] + counts["W"]
    return 100 * gc / known if known else None


def composition_lines(counts):
    total = sum(counts.values())
    return [f"    {letter}: {n:>10}  ({100 * n / total:6.2f}%)"
            for letter, n in sorted(counts.items())]


def build_report(path, seq_type="auto"):
    lines = [f"File: {Path(path).name}", ""]
    lengths = []
    nucleotide_total = Counter()

    for header, seq in read_fasta(path):
        counts = Counter(seq)
        kind = guess_type(counts) if seq_type == "auto" else seq_type
        lengths.append(len(seq))

        lines.append(f">{header}")
        lines.append(f"  Type: {kind}")
        lines.append(f"  Length: {len(seq)}")
        if kind == "nucleotide":
            nucleotide_total += counts
            gc = gc_percent(counts)
            lines.append(f"  GC content: {gc:.2f}%" if gc is not None else "  GC content: n/a")
        else:
            lines.append("  GC content: n/a (protein)")
        lines.append("  Composition:")
        lines += composition_lines(counts) or ["    (empty sequence)"]
        lines.append("")

    lines.append("Summary")
    lines.append(f"  Sequences: {len(lengths)}")
    lines.append(f"  Total length: {sum(lengths)}")
    lines.append(f"  Shortest / longest: {min(lengths)} / {max(lengths)}")
    lines.append(f"  Mean length: {sum(lengths) / len(lengths):.1f}")
    overall = gc_percent(nucleotide_total)
    if overall is not None:
        lines.append(f"  Overall GC content (nucleotide records): {overall:.2f}%")
    return "\n".join(lines) + "\n"


def main():
    parser = argparse.ArgumentParser(description=__doc__.splitlines()[0])
    parser.add_argument("fasta", help="input FASTA file (.gz also accepted)")
    parser.add_argument("-o", "--output", help="save the report to this file")
    parser.add_argument("--type", choices=["auto", "nucleotide", "protein"],
                        default="auto", help="override sequence type detection")
    args = parser.parse_args()

    try:
        report = build_report(args.fasta, args.type)
    except (OSError, ValueError) as error:
        sys.exit(f"Error: {error}")

    if args.output:
        output = Path(args.output)
        output.parent.mkdir(parents=True, exist_ok=True)
        output.write_text(report, encoding="utf-8")
        print(f"Report written to {output}")
    else:
        print(report, end="")


if __name__ == "__main__":
    main()
