# Changelog

## 0.3.0 — 2026-12 improvement loop

See `LOOP-2026-12.md` for every finding. Gene-level results, exports and
automatic code selection changed; the six-frame scan itself did not.

Numbers changes (each has a test):

- Numbers change: sequence ids containing `|` gave 0 predicted ORFs; they now give the same ORFs as any other id (STO-R1-01).
- Numbers change: a codon is in frame only when all three bases are consecutive coding positions; a Tyr codon split `TA|C` by an intron is no longer an internal TAG, and split premature stops and terminators are reported per gene (STO-R1-02, 18).
- Numbers change: bundled human mitochondrion CDS terminators go from 9 (two of them neighbouring AGA codons) to 7 genomic plus 6 "TAA completed by polyadenylation" (STO-R1-03).
- Numbers change: genes without unique ids keep their own terminator and internal stops (STO-R1-04).
- Numbers change: GTF, ID-less GFF3 CDS, ids repeated between contigs, circular GFF3 and pseudogene rows are read; e.g. 25 two-exon GTF genes are 25 CDS, not 50 (STO-R1-07, 23).
- Numbers change: repeated FASTA ids are all scanned (`a`, `a_2`); an annotation for another genome is dropped rather than applied (STO-R1-15, 16).
- Numbers change: exported proteins start with M at alternative start codons of complete genes (13 of 173 bundled proteins) and use U/O for Sec/Pyl (STO-R1-08).
- Numbers change: yeast, plant, fungal, worm, insect and urchin mitochondria, and nuclear genes for mitochondrial proteins, are no longer scanned with table 2 from their headers (STO-R1-09).
- Numbers change: tables 29, 30 and 32 are no longer read as table 11; table 27's context-dependent codon is TGA (STO-R1-10).
- Numbers change: `join(complement(b),complement(a))` is read like `complement(join(a,b))` (STO-R1-19).
- Numbers change: in coding mode, downloads now hold the stops shown (lambda: 71, not 3,811) with an `export_scope` column or comment; "All stops in six frames" restores the old contents (STO-R1-13).

Added:

- Legend key for all six figures (standalone SVG/PNG, legend sentence, place-on-figure switch); downloads for the two bar charts (STO-R1-06).
- A result line by the loaded files, a message by the charts, CI (`.github/workflows/test.yml`), and tests from 14 to 56.

Fixed:

- Excel export of large genomes (STO-R1-12); exports labelled with a genetic code that was not used (STO-R1-11).
- Circular plot drawing origin-spanning genes as the whole genome (STO-R1-14).
- Figure files: concrete fonts and colours, light ground (STO-R1-22).
- Protein or plain text is refused (STO-R1-17); gzip files are named.
- Warnings no longer pile up; phone sideways scroll; reduced motion (STO-R1-20, 21, 26, 29).
- "Non-coding gene" now reads "In a gene, outside its CDS"; "Intergenic" states it is same-strand (STO-R1-05, 31).

## 0.2.0 — 2026-09 audit fixes

This repo had no tracked version before this release; the prior, unversioned
state of `main` is treated as the implicit `0.1.0` baseline.

Fixes from the September 2026 sequence-utilities audit (SCF-1 through SCF-6;
see `AUDIT-2026-09.md` for the full disposition of every finding):

- Added NCBI genetic-code **table 15** (Blepharisma Nuclear, `TAG`→Gln) — the
  code used by crAss-like phages and Lak megaphages. (SCF-2)
- GFF3, BED, CSV, TSV, and Markdown exports now record the translation table a
  run used: GFF3/BED get a `# genetic code: table N — <name>` comment and a
  `transl_table=<id>` GFF3 attribute; CSV/TSV/Markdown get a `transl_table`
  column. (SCF-1)
- Origin-wrapping stop codons on circular replicons are no longer dropped from
  GFF3/BED exports — each is now emitted as two rows sharing one stable
  `ID`/name (the standard INSDC/GFF3 convention for origin-spanning features),
  instead of being silently omitted behind a `#`-comment count. (SCF-3)
- GFF3 spec conformance: the seqid column and `##sequence-region` id are now
  percent-encoded consistently with column-9 attribute values; the phase
  column is `.` (not the misleading `0`) for `stop_codon` features, which are
  never CDS; an empty `context=` attribute is no longer emitted. (SCF-4)
- NCBI table 33's alternative start codons now include `CTG` (previously only
  `GTG`/`TTG`). (SCF-5)
- Documented that circular-junction frame numbering only continues the linear
  reading frame across the origin when the replicon length is a multiple of 3
  (inherent to circular frames, not a bug). (SCF-6)
