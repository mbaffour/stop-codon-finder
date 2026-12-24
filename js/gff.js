/*
 * gff.js -- Pure string parsing of GFF3 for Stop Codon Finder. NO network.
 *
 * Exposes a global `CodonGFF`:
 *   CodonGFF.parse(text) -> { records:[{id,seq}], features:[Feature], warnings:[] }
 *
 * - 9 tab-separated columns; blank lines and '#' comments ignored (except the
 *   ##FASTA directive, which switches to embedded-sequence mode).
 * - Spliced CDS = multiple rows sharing the same ID -> accumulated segments.
 * - Attributes URL-decoded; multi-values split on ','.
 * - A CDS inherits name/locusTag from its Parent gene when missing.
 */
(function (global) {
  'use strict';

  var KEEP_TYPES = {
    gene: 1, CDS: 1, mRNA: 1, tRNA: 1, rRNA: 1,
    transcript: 1, ncRNA: 1, tmRNA: 1, pseudogene: 1, ncRNA_gene: 1
  };

  function urlDecode(s) {
    if (s.indexOf('%') === -1) return s;
    try {
      return decodeURIComponent(s);
    } catch (e) {
      // Manual fallback for stray percent signs.
      return s.replace(/%([0-9A-Fa-f]{2})/g, function (_, h) {
        return String.fromCharCode(parseInt(h, 16));
      });
    }
  }

  function parseAttributes(col9) {
    var attrs = {};
    if (!col9) return attrs;
    var parts = col9.split(';');
    for (var i = 0; i < parts.length; i++) {
      var p = parts[i];
      if (!p) continue;
      var eq = p.indexOf('=');
      if (eq === -1) continue;
      var key = urlDecode(p.slice(0, eq).trim());
      var valRaw = p.slice(eq + 1);
      var vals = valRaw.split(',').map(function (v) { return urlDecode(v.trim()); });
      attrs[key] = vals.length === 1 ? vals[0] : vals;
    }
    return attrs;
  }

  function first(v) { return Array.isArray(v) ? v[0] : v; }

  // NCBI's partial=true;start_range=.,N;end_range=N,. attributes. The ranges are
  // coordinate-based ('.' = unbounded), whatever the strand. Rows of one spliced
  // feature each carry their own, so they accumulate on the feature.
  function notePartial(feat, attrs) {
    if (first(attrs.partial) === 'true') feat._partial = true;
    if (attrs.start_range && first(attrs.start_range) === '.') feat._openLow = true;
    if (attrs.end_range && attrs.end_range[1] === '.') feat._openHigh = true;
    // GENCODE/Ensembl tags name the biological end: "NF" = not found.
    var tags = [].concat(attrs.tag || []), minus = feat.strand === '-';
    if (tags.indexOf('cds_start_NF') !== -1) feat[minus ? '_openHigh' : '_openLow'] = true;
    if (tags.indexOf('cds_end_NF') !== -1) feat[minus ? '_openLow' : '_openHigh'] = true;
  }

  // GTF column 9: key "value"; key "value"; (or a bare number as the value).
  function isGtf(col9) { return /^\s*\w+\s+"/.test(col9) && !/^\s*[\w.]+=/.test(col9); }
  function parseGtfAttributes(col9) {
    var attrs = {}, re = /(\w+)\s+(?:"([^"]*)"|([^\s;]+))\s*;?/g, m;
    while ((m = re.exec(col9))) {
      var val = m[2] !== undefined ? m[2] : m[3];
      if (m[1] === 'tag') (attrs.tag || (attrs.tag = [])).push(val); // repeated, one value each
      else if (!(m[1] in attrs)) attrs[m[1]] = val;
    }
    return attrs;
  }

  // GTF names things by gene_id / transcript_id; map them onto the GFF3 fields.
  function gtfToGff(a, type) {
    var out = {};
    var gene = type === 'gene';
    out.ID = gene ? a.gene_id : a.transcript_id;
    if (!gene) out.Parent = (type === 'transcript' || type === 'mRNA') ? a.gene_id : undefined;
    out.gene = a.gene_name || a.gene_id;
    out.locus_tag = a.locus_tag;
    out.product = a.product;
    out.protein_id = a.protein_id;
    out.transl_table = a.transl_table;
    out.tag = a.tag;
    return out;
  }

  function parse(text) {
    var warnings = [];
    var records = [];
    var features = [];
    if (!text) return { records: records, features: features, warnings: warnings };

    var lines = text.split(/\r\n|\r|\n/);

    // Accumulator: feature rows keyed by a stable identity so spliced CDS rows
    // (sharing ID) merge into one feature.
    var byKey = {};       // key -> feature
    var order = [];       // preserve insertion order
    var idIndex = {};     // ID -> feature (for parent inheritance)
    var strandWarned = false;
    var fastaText = null;
    var skipped = 0;
    var circular = {};    // seqId -> true (Is_circular=true)

    for (var i = 0; i < lines.length; i++) {
      var line = lines[i];

      if (fastaText !== null) { fastaText += line + '\n'; continue; }

      if (line === '') continue;
      if (line.charAt(0) === '#') {
        if (/^##FASTA/i.test(line)) { fastaText = ''; }
        continue;
      }

      var cols = line.split('\t');
      if (cols.length < 8) { if (line.trim()) skipped++; continue; } // not a feature line

      var seqId = cols[0];
      var type = cols[2];
      var startNum = parseInt(cols[3], 10);
      var endNum = parseInt(cols[4], 10);
      var strand = cols[6];
      // Column 8 (0-based index 7) is the CDS phase: 0/1/2 = number of bases to
      // remove from the 5' end of THIS segment to reach the first base of the
      // next codon. Crucial for 5'-partial CDS (truncated at a contig edge):
      // without it the reading frame inside the feature is wrong.
      var phaseTok = cols[7];
      var segPhase = /^[012]$/.test(phaseTok) ? parseInt(phaseTok, 10) : null;
      var attrCol = cols[8] || '';

      if (/(?:^|;)\s*Is_circular=true/i.test(attrCol)) circular[seqId] = true;
      if (!KEEP_TYPES[type]) continue;
      if (isNaN(startNum) || isNaN(endNum)) {
        warnings.push('Skipped ' + type + ' row with bad coordinates in ' + seqId);
        continue;
      }
      if (strand !== '+' && strand !== '-') {
        if (!strandWarned) {
          warnings.push('One or more features had an undefined strand (' + strand + '); treated as forward (+).');
          strandWarned = true;
        }
        strand = '+';
      }

      var attrs = isGtf(attrCol) ? gtfToGff(parseGtfAttributes(attrCol), type) : parseAttributes(attrCol);
      var id = first(attrs.ID) || null;
      var parent = first(attrs.Parent) || null;

      // Identity for merging: the exons of a spliced CDS share an ID, or (ID-less
      // CDS rows) a Parent. Always per sequence: ids repeat between contigs.
      var key;
      if (id) key = [seqId, type, strand, 'id', id].join('\t');
      else if (type === 'CDS' && parent) key = [seqId, type, strand, 'parent', parent].join('\t');
      else key = [seqId, type, strand, startNum, endNum].join('\t');

      var lo = Math.min(startNum, endNum);
      var hi = Math.max(startNum, endNum);

      if (byKey[key]) {
        var f = byKey[key];
        f.segments.push({ start: lo, end: hi, phase: segPhase });
        if (lo < f.start) f.start = lo;
        if (hi > f.end) f.end = hi;
        notePartial(f, attrs);
      } else {
        var feat = {
          seqId: seqId,
          type: type,
          strand: strand,
          segments: [{ start: lo, end: hi, phase: segPhase }],
          orderedSegments: [{ start: lo, end: hi, phase: segPhase }],
          start: lo,
          end: hi,
          phase: null, // resolved in finalize from the 5'-most segment
          // Prefer the gene symbol (attrs.gene, e.g. "thrL") for display; on
          // NCBI RefSeq GFF a CDS row's Name= is the protein accession
          // (e.g. NP_414542.1), which is kept separately as proteinId.
          name: first(attrs.gene) || first(attrs.Name) || null,
          locusTag: first(attrs.locus_tag) || null,
          product: first(attrs.product) || null,
          proteinId: first(attrs.protein_id) || null,
          translTable: attrs.transl_table !== undefined ? parseInt(first(attrs.transl_table), 10) : null,
          id: id,
          parent: parent,
          partial5: false,
          partial3: false
        };
        notePartial(feat, attrs);
        byKey[key] = feat;
        order.push(feat);
        if (id) idIndex[seqId + '\t' + id] = feat;
      }
    }

    // Finalize: sort each feature's segments; inherit name/locusTag from parent.
    for (var o = 0; o < order.length; o++) {
      var ft = order[o];
      ft.segments.sort(function (a, b) { return a.start - b.start || a.end - b.end; });
      // Biological 5'->3' order: ascending for '+', descending for '-'. (GFF3
      // has no join() syntax, so origin-wrapping is not represented here.)
      ft.orderedSegments = ft.strand === '-'
        ? ft.segments.slice().reverse()
        : ft.segments.slice();
      // Feature-level phase = phase of the biological 5'-most segment (the only
      // one whose phase shifts the whole reading frame). Non-CDS rows stay null.
      if (ft.type === 'CDS' && ft.orderedSegments.length) {
        var p5 = ft.orderedSegments[0].phase;
        ft.phase = (p5 === 0 || p5 === 1 || p5 === 2) ? p5 : null;
        // A leading non-zero phase means the CDS is 5'-partial.
        if (ft.phase) ft.partial5 = true;
        // partial=true that says nothing about which end: trust neither.
        var vague = ft._partial && !ft._openLow && !ft._openHigh;
        var minus = ft.strand === '-';
        if (vague || (minus ? ft._openHigh : ft._openLow)) ft.partial5 = true;
        if (vague || (minus ? ft._openLow : ft._openHigh)) ft.partial3 = true;
      }
      delete ft._partial; delete ft._openLow; delete ft._openHigh;
      var pg = ft.parent ? idIndex[ft.seqId + '\t' + ft.parent] : null;
      if ((!ft.name || !ft.locusTag) && pg) {
        if (!ft.name && pg.name) ft.name = pg.name;
        if (!ft.locusTag && pg.locusTag) ft.locusTag = pg.locusTag;
        if (!ft.product && pg.product) ft.product = pg.product;
      }
      features.push(ft);
    }

    // Embedded ##FASTA -> records.
    if (fastaText !== null && global.CodonParser) {
      var recs = global.CodonParser.parseFastaBlock(fastaText)
        .filter(function (r) { return r.seq && r.seq.length > 0; })
        .map(function (r) { return { id: r.id, seq: r.seq }; });
      records = recs;
    }

    if (skipped) {
      warnings.push('Skipped ' + skipped + ' annotation line(s) that are not tab-delimited GFF3/GTF rows.');
    }
    records.forEach(function (r) { if (circular[r.id]) r.circular = true; });

    return { records: records, features: features, warnings: warnings, circular: circular };
  }

  global.CodonGFF = {
    parse: parse
  };
})(typeof window !== 'undefined' ? window : this);
