# Changelog

## 0.3.1 — 2026-12 improvement loop, last round

Fixes to 0.3.0, mostly problems 0.3.0 itself introduced. Neither version has been
released. Bundled examples give the same results as 0.3.0.

- Numbers change: the GENCODE/Ensembl tags `cds_start_NF` and `cds_end_NF` on CDS rows are read, in GTF and GFF3. A gene whose start was not found keeps its own first residue: with CTG as first codon and phase 0, table 1, `MAAA` goes back to `LAAA`, as in 0.2.0 (0.3.0 had put an M there, under STO-R1-08). A gene whose end was not found no longer takes a stop codon directly after its last base as its terminator (`TAA` -> none in the test) (STO-V3-02).
- Known problem, not fixed: truncated genes from Prodigal (`partial=10`/`01`/`11`) and GTF genes marked `partial "true"` are still treated as complete, as in 0.3.0. One cut at its 5' end whose first codon is GTG is exported as `MAAA`; 0.2.0 gave the right `VAAA`. A fix was written for 0.3.1 and taken out again, because it dropped the real stop codon of GTF genes cut only at their 5' end (STO-V2-01, STO-V3-01).
- Numbers change: headers with "mitochondrial gene encoding mitochondrial protein" select the mitochondrial code again (human: 1 -> 2, *Drosophila*: 1 -> 5). 0.3.0 had read them as nuclear genes, so TGA was called a stop (STO-R3-01).
- Numbers change: "mitochondrial, complete cds", "mitochondrial DNA polymerase" (or helicase, ligase, ...) and "mitochondrial genome maintenance" no longer select a mitochondrial code, because the gene may be nuclear; the user is asked instead ("Homo sapiens superoxide dismutase 2, mitochondrial, complete cds" 2 -> no guess). The cost: a true mitochondrial gene worded the same way is asked about too ("Homo sapiens cytochrome b gene, mitochondrial, complete cds" 2 -> no guess, so table 11 with a warning until a code is chosen) (STO-R1-09).
- Numbers change: when two sequence files are chosen together, an annotation already loaded is checked against the one that is scanned. Before, choosing `a.fa` and `b.fa` could scan `b.fa` with the genes of `a.gff3` (STO-V2-02).
- A FASTA of about 110 Mb no longer crashes the browser tab, as it did in 0.3.0 (STO-V1-05).
- Circular genomes with thousands of genes load as fast as in 0.2.0, within 0.1 s; the plot is unchanged (STO-R3-02).
- Tests from 70 to 81.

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
- Numbers change: exported proteins start with M at alternative start codons of complete genes (13 of 173 bundled proteins) and use U/O for Sec/Pyl (STO-R1-08). Truncated genes marked only by Prodigal's `partial=` digits or GTF's `partial "true"` get this M too, wrongly (GTG: `VAAA` -> `MAAA`; STO-V2-01, open). So did GENCODE/Ensembl genes tagged `cds_start_NF`; corrected in 0.3.1 (STO-V3-02).
- Numbers change: yeast, plant, fungal, worm, insect and urchin mitochondria, and genes whose header says "nuclear gene", "nuclear-encoded" or "encoding mitochondrial", are no longer scanned with table 2 from their headers (STO-R1-09). The last of these also caught true mitochondrial genes; corrected in 0.3.1 (STO-R3-01).
- Numbers change: tables 29, 30 and 32 are no longer read as table 11; table 27's context-dependent codon is TGA (STO-R1-10).
- Numbers change: `join(complement(b),complement(a))` is read like `complement(join(a,b))` (STO-R1-19).
- Numbers change: a premature stop is counted for every CDS it cuts short, not only the shortest one holding the triplet. Two nested in-frame CDS sharing a TAG go from 0 and 1 internal stops to 1 and 1. A hit also takes its context from all the genes over it, so under table 2 (forced on the bundled phages) 9 lambda, 3 phiX174 and 1 MS2 stops go from out of frame to recoded; bundled gene summaries are unchanged (STO-V1-01).
- Numbers change: GFF3 `partial=true` / `start_range` / `end_range` are read: no stop is claimed past a truncated 3' end, and a truncated 5' end keeps its own first residue (STO-V1-03).
- Numbers change: more header and organism text now gives no automatic code, so the user is asked: a mitochondrion whose lineage is not listed (Salmo salar 2 -> no guess; "worm" or "annelid" mitochondrion 5 -> no guess), one that only mentions a parasite, pathogen, fungus or host ("(human whipworm) mitochondrion" 2 -> no guess; "(honey bee parasite) mitochondrion" 5 -> no guess), an English group name such as "insect" or "bee" that is not directly before "mitochondri..." (5 -> no guess), and the word "ciliate" (6 -> no guess). "Gracilibacteria bacterium" goes 11 -> 25. "Invertebrate mitochondrion" is table 5, as before (STO-R1-09, STO-V1-02).
- Numbers change: a predicted ORF whose stop codon straddles the origin of a circular sequence is no longer emitted (it was written with a start after its end) (STO-R1-18).
- Numbers change: in coding mode, downloads now hold the stops shown (lambda: 71, not 3,811) with an `export_scope` column or comment; "All stops in six frames" restores the old contents (STO-R1-13).

Added:

- Legend key for all six figures (standalone SVG/PNG, legend sentence, place-on-figure switch); downloads for the two bar charts (STO-R1-06).
- A mode or ORF-setting change reuses the six-frame scan (inputs up to 20 Mb) (STO-R1-28).
- A result line by the loaded files, a message by the charts, CI (`.github/workflows/test.yml`), and tests from 14 to 70.

Fixed:

- Excel export of large genomes (STO-R1-12); exports labelled with a genetic code that was not used (STO-R1-11).
- Circular plot drawing origin-spanning genes as the whole genome (STO-R1-14).
- Figure files: concrete fonts and colours, light ground (STO-R1-22).
- Protein or plain text is refused (STO-R1-17); gzip files are named.
- Choosing two sequence files (or two annotations) says which one was not read (STO-V1-04).
- The circular plot's gene key swatch matches the arcs (STO-V1-06).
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
