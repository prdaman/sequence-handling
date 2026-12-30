# Sequence handling

A Python script that reads a FASTA file and reports the length, GC content and composition of each sequence, plus a summary for the whole file.

## Requirements

Python 3.8 or newer. No extra packages.

## Usage

```
python fasta_stats.py INPUT.fasta
python fasta_stats.py INPUT.fasta -o report.txt
python fasta_stats.py INPUT.fasta.gz --type protein
```

## Dataset

Bacteriophage phiX174 reference genome, NCBI RefSeq accession NC_001422.1.

Download: https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=nuccore&id=NC_001422.1&rettype=fasta&retmode=text

Save it as `phix174.fasta`, then run:

```
python fasta_stats.py phix174.fasta -o phix174_report.txt
```

The output is in `phix174_report.txt`.

## How it works

- Lines starting with `>` begin a new record. The lines that follow are joined into one sequence.
- Gaps (`-`, `.`) and stop symbols (`*`) are not counted.
- GC content is (G + C + S) / (A + C + G + T + U + S + W). Other ambiguous bases such as N are left out of this calculation but still count towards length and composition.
- A record is treated as nucleotide if it uses only nucleotide codes and at least 90% of its letters are A, C, G, T, U or N. Otherwise it is treated as protein. This is a guess, so use `--type` to override it.
