# Stop Codon Finder

A self-contained, **100% client-side** web app that scans DNA for **stop codons**
across all **six reading frames**, maps each one to the **gene it falls in** when
you supply an annotation, and turns the result into stats, visualizations, a
per-gene summary, and downloadable reports in half a dozen formats.

No established free tool (NCBI ORFfinder, EMBOSS, ExPASy Translate, the Sequence
Manipulation Suite) classifies stop codons **against a genome annotation** —
telling you whether each stop *terminates* a coding sequence, sits *inside* one
(a possible readthrough / selenocysteine / pseudogene signal), or is *intergenic*.
That's what this tool does, entirely in your browser.

There is **no backend, no build step, and no external dependencies** — just static
HTML/CSS/JS. Your sequence data is read locally via the
[File API](https://developer.mozilla.org/en-US/docs/Web/API/File_API); nothing is
ever uploaded or transmitted.

---

## Quick start

1. **Open it** — double-click `index.html` (works from `file://`), or host it on
   GitHub Pages (see below).
2. Drop your file(s) on the drop zone, click **Choose File(s)…**, or pick a
   bundled sample from **Load example ▾** (including a real *Lambda* phage genome).
3. Optionally set the **genetic code**, indicate your **organism**, or choose a
   **scan mode** — sensible defaults are chosen for you.
4. Click **Run scan** and watch the progress panel (percent, throughput, ETA).
5. Explore the stat cards, visualizations, per-gene summary, and results table,
   then **download** in the format you need.

## Supported input

Formats are detected from file **content**, not just the extension.

| Input | Extensions | Provides |
|-------|-----------|----------|
| **FASTA** | `.fasta` `.fa` `.fna` `.ffn` `.txt` | Sequence (multi-contig OK) |
| **GenBank** | `.gb` `.gbk` `.gbff` `.genbank` | Sequence **and** annotation in one file |
| **GFF3 with `##FASTA`** | `.gff` `.gff3` `.gtf` | Sequence **and** annotation in one file |
| **FASTA + GFF3 pair** | drop both | Sequence from the FASTA, annotation from the GFF3 (matched by sequence ID) |

Sequences are normalized before scanning (uppercased, RNA `U`→`T`, gaps/whitespace/
digits stripped); unexpected characters trigger a warning so soft-masked or
lowercase genomes don't silently under-report. Ambiguity codes are handled
rigorously — a codon is called a stop only if **every** IUPAC resolution is a stop
(so `TAR`/`TRA` are stops, `TGN` is not).

## Gene annotation (the unique part)

With an annotation present, every stop codon is mapped to overlapping genes and
tagged with a **context**:

| Context | Meaning |
|---------|---------|
| `cds-terminator` | the stop codon that terminates a coding sequence |
| `orf-terminator` | terminates a predicted ORF (no-annotation mode) |
| `cds-internal-inframe` | an in-frame stop **inside** a CDS — a candidate **readthrough / selenocysteine / programmed frameshift / annotation-or-sequencing artifact** |
| `cds-internal-outframe` | a stop inside a CDS but in another frame |
| `cds-recoded` | a stop that is recoded there (`/transl_except` Sec/Pyl, or the CDS's own genetic code) |
| `within-noncoding-gene` | inside an annotated gene or transcript but not its CDS (rRNA, tRNA, UTR, intron, pseudogene); shown as "In a gene, outside its CDS" |
| `intergenic` | not inside any annotated feature **on the same strand** (it may still lie opposite a gene) |

A stop gets one context in the table: terminator, then in-frame internal, then
recoded, then out of frame. The per-gene summary counts a premature stop for
**every** CDS it cuts short, including one where the same triplet ends another
gene; in the hit table and exports that stop is listed once, as the terminator.

A codon counts as in frame only when all three of its bases are consecutive
coding positions. A stop split by an intron or frameshift join, or completed by
polyadenylation (`/transl_except aa:TERM`), has no genomic triplet: it appears in
the per-gene summary only (`terminator_note`, internal-stop count).

GFF3 and GTF are both read. CDS rows are merged into one gene by `ID` (GTF:
`transcript_id`), or, for rows without an ID, by `Parent`; if your GFF3 puts the
separate proteins of a polycistronic transcript on ID-less rows under one
Parent, give each an ID. GFF3 `partial=true` with `start_range`/`end_range` marks
truncated ends: no Met is substituted at a truncated 5' end and no stop is
claimed past a truncated 3' end. `partial=true` without a range does not say
which end, so both count as truncated. The GENCODE/Ensembl tags `cds_start_NF` and
`cds_end_NF` on a CDS row are read the same way, in GTF and GFF3. Prodigal's `partial=10`/`01`/`11` and GTF's
`partial "true"` are **not** read: such a gene is treated as complete, so if it is
cut at its 5' end and its first codon is an alternative start (GTG, TTG, ...), its
exported protein starts with a wrong M, and a stop codon directly after a cut 3'
end is taken as its terminator. One sequence file and one annotation file are
used at a time; to scan a chromosome and a plasmid together, put both sequences
in one FASTA.

You also get a **per-gene summary** (one row per CDS: gene, locus tag, product,
length, internal-stop count, terminating codon, with a possible-pseudogene flag),
and a **genetic-code sanity check** — if too many CDS lack a terminator or carry
in-frame internal stops, the app warns that your selected translation table may be
wrong for the data. GenBank locations are fully parsed, including
`complement(...)`, `join(...)` (spliced CDS), origin-wrapping features on circular
genomes, and `/transl_except` (so genuine Sec/Pyl recodings aren't reported as
premature stops).

## Genetic code (any organism)

A selector offers every **NCBI translation table** (1-6, 9-16, 21-33). In the
context-dependent codes the dual codons are named in the caption: in table 27
`TGA` (stop or Trp) is still listed as a stop; in tables 28 and 31 the dual codons
are not listed at all. The stop set is data-driven per table, so organisms
that reassign codons are handled correctly — e.g. **table 4** (Mycoplasma) drops
`TGA`, **table 6** (ciliates) keeps only `TGA`, **table 2** (vertebrate mito) adds
`AGA`/`AGG`, **tables 22/23** add the non-canonical stops `TCA`/`TTA`, and
**table 15** (Blepharisma Nuclear — the code used by crAss-like phages and Lak
megaphages) reassigns `TAG` to glutamine, leaving only `TAA`/`TGA` as stops. Per-CDS
`transl_table` declarations are honored. The table is auto-selected from a declared
`transl_table`, or inferred from organism keywords in the headers, or you can just
**indicate your organism** and let the tool pick — and you can always override it
manually. When a header does not settle the code (most mitochondria), the tool
asks you to choose instead of guessing.

## Scan modes

- **All stop codons** — every stop in all six frames (exhaustive).
- **Coding / predicted stops** — only stop codons that terminate a coding
  sequence. With an annotation that's each CDS's terminator; without one, an ORF
  finder predicts genes (ATG-only by default like NCBI ORFfinder, with an
  "include alternative start codons" toggle, and start-to-stop vs stop-to-stop).

## Exports

Every hit carries **one stable ID** (`stop_0001`, …) that cross-references across
all formats, so a row in one file maps to the same feature in another.

| Format | Notes |
|--------|-------|
| **CSV** / **TSV** / **Markdown** / **JSON** | full table + summary; every row/record carries `transl_table` (the NCBI genetic-code id the run used), and JSON also includes full provenance (organism, table, source) |
| **GFF3** (`.gff3`) | 1-based, inclusive; phase column `.` (frame is an attribute, not the phase — phase is only meaningful for CDS); percent-encoded attributes; `transl_table=<id>` attribute plus a `# genetic code: table N` comment; `Is_circular` for circular inputs; origin-wrapping stops are emitted as two same-`ID` features rather than dropped — drops into IGV/genome browsers |
| **BED** (`.bed`) | **0-based, half-open** (`chromStart = start − 1`); optional colored `itemRgb`; a `# genetic code: table N` comment; origin-wrapping stops are emitted as two same-`name` rows rather than dropped |
| **FASTA** (`.fna` / `.faa`) | extracted ORF nucleotides and translated proteins (coding/ORF mode) |
| **Figures** (`.svg` / `.png`) | every chart, as vector SVG or 2x PNG, always in the light palette on white |
| **Legend key** | for every chart: a standalone key (`.svg` / `.png`), a sentence to paste into a figure legend, and a switch that places the same key on the figure |

In coding mode, downloads contain the stops shown (one per gene) unless you pick
"All stops in six frames"; each file records its scope.

The coordinate convention is stated in-app: CSV/JSON/GFF3 are 1-based inclusive;
BED is 0-based half-open.

## Visualizations

Self-contained inline SVG (no libraries, theme-aware, colorblind-safe, downloadable):

- a **six-frame stop map** — ticks per stop across all six frame lanes along the
  sequence, colored by codon;
- a **stop-codon density** plot — counts in fixed adjacent bins (the last bin is
  usually shorter), forward and reverse;
- a **circular** plot for circular replicons (phages/plasmids).

## Learn / How this works

A built-in **Learn** section explains, accurately and at an undergraduate-friendly
level: what a stop codon is (and that the set changes with the genetic code), the
six reading frames and reverse complement (with a worked coordinate example),
translation-table variation across organisms, what an ORF is, and the coordinate
conventions. There's a **glossary**, inline help on every stat, and a
**Methods / how to cite / limitations** section.

## Deploying to GitHub Pages

1. Create a repository, e.g. `stop-codon-finder`.
2. Copy these files into the repo root, preserving structure (`index.html`,
   `css/`, `js/`, `blog.html`, `README.md`, `LICENSE`, `.nojekyll`). The included
   `.gitignore` keeps local test data out of the repo.
3. Commit and push:
   ```bash
   git add .
   git commit -m "Stop Codon Finder"
   git branch -M main
   git remote add origin https://github.com/<you>/stop-codon-finder.git
   git push -u origin main
   ```
4. **Settings → Pages → Build and deployment → Source: Deploy from a branch**,
   choose `main` / `/ (root)`, save.
5. Live at `https://<you>.github.io/stop-codon-finder/` within a minute or two;
   the blog is at `…/blog.html`.

## Privacy

Everything happens locally — files are read with `FileReader`, scanning/annotation
is plain JavaScript, and downloads use `Blob` + `URL.createObjectURL`. **No network
requests are made after the page loads**, so the app also works fully offline. You
can confirm this in your browser's Network tab.

## Biology & coordinate notes

- **Stop codons** in the standard/bacterial code are `TAA` (ochre), `TAG` (amber),
  `TGA` (opal); alternative genetic codes change this set.
- **Six frames**: forward +1/+2/+3 read the sequence as given; reverse −1/−2/−3
  read the reverse complement.
- **Coordinates** are 1-based, inclusive, and always reported on the **forward
  strand** for both strands. For a reverse-complement codon at 0-based index `j`
  in a length-`L` sequence: `start = L−2−j`, `end = L−j`. (BED export converts to
  0-based half-open.)
- **GC%** = (G+C)/length; **density** = stop codons per 1000 bp.

## Project structure

```
index.html         Page structure and layout
blog.html          Standalone blog / user guide (served by the same Pages site)
css/styles.css     Styling (light + dark themes, accessible palette)
js/tables.js       NCBI translation tables (stop sets, alt starts, organism->table)
js/parser.js       FASTA parsing + sequence normalization
js/genbank.js      GenBank parser (sequence + features; complement/join; circular; transl_except)
js/gff.js          GFF3 / GTF parser (+ phase column) -> normalized feature model
js/input.js        Format detection + one/two-file dispatch
js/scanner.js      reverseComplement, six-frame scan, ambiguity handling, circular junctions, chunked scanAll, stable IDs
js/annotate.js     Interval index + gene mapping + context classification
js/orf.js          ORF prediction (start-to-stop / stop-to-stop; start-codon policy)
js/runstate.js     What the results on screen were run with; export scope
js/figurekey.js    Figure legend keys and the light figure palette
js/report.js       Summary, per-gene summary, genetic-code sanity, CSV/JSON export
js/export.js       GFF3 / BED / FASTA / SVG / PNG exports
js/viz.js          Self-contained SVG visualizations
js/progress.js     Phase-weighted progress + throughput/ETA
js/sample.js       Bundled examples (incl. a real Lambda phage GenBank)
js/app.js          DOM wiring: loader, controls, tables, charts, downloads, theme, explainers
.nojekyll          Tells GitHub Pages not to run Jekyll on this folder
```

All scripts load as plain, global (non-module) `<script>` tags in dependency
order — deliberately, so the app works identically via `file://` and `https://`.

## Performance & limitations

- Scanning runs in chunks that yield via `MessageChannel` (not paused in
  background tabs the way `requestAnimationFrame` is), so the UI stays responsive.
  A 4.6 Mb synthetic sequence (378,000 stops) loads and scans in a few seconds.
- **Background-tab caveat:** browsers throttle CPU-bound main-thread work in tabs
  hidden for a while, so a large scan left in a background tab slows down until you
  return. Results are unaffected — only speed.
- Bundled real-genome examples (Lambda, phage N4, phiX174, MS2, human
  mitochondrion — spanning circular/linear, alternative genetic codes, and
  overlapping genes) add ~440 KB to the page; trim any from `js/sample.js` if
  you prefer a lighter download. `node tests/run.mjs` checks the genetic codes
  against NCBI's (via Biopython), protein translations against the bundled
  records' `/translation`, and known-answer cases for parsing, annotation,
  exports and figure keys.
- Recoding (selenocysteine, readthrough, frameshifts) **cannot be called from
  sequence alone** — the app flags candidates rather than asserting them. ORFs are
  not joined across a circular origin. Genetic code is applied globally (mixed
  `transl_table` files warn).
- On a **circular** replicon, frame numbering across the origin junction uses the
  same `(position % 3) + 1` rule as the linear pass, which only continues the
  same reading frame across the junction when the replicon length is a multiple
  of 3 — this is inherent to how reading frames wrap on a circle, not a bug, but
  it means the frame label of an origin-spanning codon can look discontinuous
  for replicon lengths not divisible by 3.

## Browser support

Any recent Chrome, Edge, Firefox, or Safari. Uses only standard Web APIs:
`FileReader`, `Blob`, `URL.createObjectURL`, `MessageChannel`, `<canvas>` (for PNG
export), `matchMedia`, and (optionally) `localStorage` for your theme preference.

## License

MIT — see [LICENSE](LICENSE).
