# Changelog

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
