/*
 * input.js -- Content-sniffing dispatch across FASTA / GFF3 / GenBank for
 * Stop Codon Finder. NO network. Assembles the unified sequence + feature
 * model from 1 or 2 dropped files.
 *
 * Exposes a global `CodonInput`:
 *   CodonInput.detect(text) -> 'fasta'|'gff-no-fasta'|'gff-with-fasta'|'genbank'|'unknown'
 *   CodonInput.dispatch(files) -> { records:[{id,seq}], features:[Feature], warnings:[], errors:[] }
 *       files = [{name,text}] (1 or 2 entries)
 *
 * Detection is content-based; file extension is only a tiebreaker.
 */
(function (global) {
  'use strict';

  function detect(text) {
    if (!text || !text.trim()) return 'unknown';
    // GenBank first.
    if (global.CodonGenBank && global.CodonGenBank.looksLikeGenBank(text)) return 'genbank';
    var t = (global.CodonParser ? global.CodonParser.detectFileType(text) : 'unknown');
    if (t === 'genbank') return 'genbank';
    if (t === 'gff-with-fasta') return 'gff-with-fasta';
    if (t === 'gff-no-fasta') return 'gff-no-fasta';
    if (t === 'fasta') return 'fasta';
    return 'unknown';
  }

  // A nucleotide file is mostly A/C/G/T/U/N, with at most a few letters outside
  // the IUPAC DNA alphabet. Protein and prose fail one of the two.
  // Counted in a loop: collecting the letters with a regular expression needs an
  // array entry per base, which crashed the tab on a 110 Mb sequence.
  function looksLikeNotDna(seq) {
    if (!seq.length) return false;
    var other = 0, acgtn = 0;
    for (var i = 0; i < seq.length; i++) {
      switch (seq.charCodeAt(i)) {
        case 65: case 67: case 71: case 84: case 78: acgtn++; break;      // A C G T N
        case 82: case 89: case 83: case 87: case 75: case 77:             // R Y S W K M
        case 66: case 68: case 72: case 86: break;                        // B D H V
        default: other++;
      }
    }
    return other / seq.length > 0.05 || acgtn / seq.length < 0.5;
  }

  // Repeated ids within ONE file are separate records: keep them all, renamed.
  function renameDuplicates(out) {
    var taken = Object.create(null), dups = Object.create(null), renamed = [];
    out.records.forEach(function (r) { taken[r.id] = (taken[r.id] || 0) + 1; });
    var seen = Object.create(null);
    out.records.forEach(function (r) {
      if (!seen[r.id]) { seen[r.id] = 1; return; }
      var id = r.id, n = 2;
      while (taken[id + '_' + n]) n++;
      dups[id] = true;
      renamed.push('"' + id + '" -> "' + id + '_' + n + '"');
      r.id = id + '_' + n;
      taken[r.id] = 1;
    });
    out.dupIds = Object.keys(dups);
    if (renamed.length) {
      out.warnings.push('Repeated sequence id(s) in ' + out.name + ': every record was kept, renamed ' +
        renamed.slice(0, 5).join(', ') + (renamed.length > 5 ? ', …' : '') + '.');
    }
  }

  // Parse a single file into { kind, records, features, warnings }.
  function parseOne(file) {
    var text = file.text || '';
    var kind = detect(text);
    var out = { kind: kind, name: file.name, records: [], features: [], warnings: [], errors: [],
      circular: {}, dupIds: [] };
    // gzip magic number, as FileReader decodes it.
    if (text.charCodeAt(0) === 0x1F && (text.charCodeAt(1) === 0xFFFD || text.charCodeAt(1) === 0x8B)) {
      out.kind = 'unknown';
      out.errors.push(file.name + ' is gzip-compressed. Unzip it first, then load the unzipped file.');
      return out;
    }

    if (kind === 'genbank') {
      var gb = global.CodonGenBank.parse(text);
      out.records = gb.records.filter(function (r) { return r.seq && r.seq.length > 0; });
      out.features = gb.features;
      out.warnings = gb.warnings.slice();
    } else if (kind === 'gff-with-fasta' || kind === 'gff-no-fasta') {
      var gff = global.CodonGFF.parse(text);
      out.records = gff.records;
      out.features = gff.features;
      out.warnings = gff.warnings.slice();
      out.circular = gff.circular || {};
    } else if (kind === 'fasta') {
      var parsedRecs = global.CodonParser.parseFastaBlock(text)
        .filter(function (r) { return r.seq && r.seq.length > 0; });
      // Surface input-normalization diagnostics (soft-masked/RNA/gapped bases)
      // so a lowercase or U-containing genome does not silently mis-scan.
      var agg = { lowercase: 0, uConverted: 0, gaps: 0, unexpected: 0, ambiguous: 0 };
      parsedRecs.forEach(function (r) {
        if (!r._stats) return;
        agg.lowercase += r._stats.lowercase; agg.uConverted += r._stats.uConverted;
        agg.gaps += r._stats.gaps; agg.unexpected += r._stats.unexpected;
      });
      var notes = [];
      if (agg.uConverted > 0) notes.push('RNA input detected — ' + agg.uConverted + ' U base(s) read as T');
      if (agg.lowercase > 0) notes.push(agg.lowercase + ' lowercase (soft-masked) base(s) scanned as uppercase');
      if (agg.gaps > 0) notes.push(agg.gaps + ' gap/pad character(s) removed (positions refer to the ungapped sequence)');
      if (agg.unexpected > 0) notes.push(agg.unexpected + ' letter(s) that are not nucleotide codes kept in place as unknown bases');
      if (notes.length) out.warnings.push('Sequence normalized: ' + notes.join('; ') + '.');
      out.records = parsedRecs.map(function (r) { return { id: r.id, seq: r.seq }; });
    } else if (text.trim()) {
      // unknown/raw: last-ditch single-sequence path (existing behavior).
      var pi = global.CodonParser.parseInput(text);
      if (pi.records && pi.records.length) {
        out.records = pi.records.map(function (r) { return { id: r.id, seq: r.seq }; });
        out.kind = 'fasta';
        if (pi.warning) out.warnings.push(pi.warning);
      }
    }
    var bad = out.records.filter(function (r) { return looksLikeNotDna(r.seq); })[0];
    if (bad) {
      out.errors.push(file.name + ': "' + bad.id + '" looks like protein or plain text, not DNA, ' +
        'so nothing was scanned. Load a nucleotide FASTA, GenBank or GFF3 file.');
      out.records = [];
      return out;
    }
    renameDuplicates(out);
    return out;
  }

  function firstToken(id) {
    return String(id == null ? '' : id).split(/\s+/)[0];
  }

  function dispatch(files) {
    var result = { records: [], features: [], warnings: [], errors: [] };
    files = (files || []).filter(function (f) { return f && typeof f.text === 'string'; });

    if (files.length === 0) {
      result.errors.push('No sequence to scan. Please provide a FASTA, GFF3, or GenBank file.');
      return result;
    }

    var parsed = files.map(parseOne);
    parsed.forEach(function (p) {
      for (var w = 0; w < p.warnings.length; w++) result.warnings.push(p.warnings[w]);
      for (var e = 0; e < p.errors.length; e++) result.errors.push(p.errors[e]);
    });
    if (result.errors.length) return result;

    // Sequence priority per seqId: FASTA record -> GenBank ORIGIN -> GFF ##FASTA.
    // We approximate priority by source kind ranking.
    var kindRank = { fasta: 0, genbank: 1, 'gff-with-fasta': 2, 'gff-no-fasta': 3, unknown: 4 };
    var seqById = {};        // id -> {seq, rank}
    var recordOrder = [];    // preserve first-seen order

    parsed.forEach(function (p) {
      var rank = kindRank[p.kind] === undefined ? 5 : kindRank[p.kind];
      p.records.forEach(function (r) {
        if (!r.seq || r.seq.length === 0) return;
        var existing = seqById[r.id];
        if (!existing) {
          seqById[r.id] = { seq: r.seq, rank: rank, circular: !!r.circular };
          recordOrder.push(r.id);
        } else if (rank < existing.rank) {
          if (existing.seq !== r.seq) {
            result.warnings.push('Two sources supplied a sequence for "' + r.id + '"; kept the higher-priority one.');
          }
          // Preserve a circular topology declared by any source for this id.
          seqById[r.id] = { seq: r.seq, rank: rank, circular: !!r.circular || existing.circular };
        } else {
          if (r.circular) existing.circular = true;
          if (existing.seq !== r.seq) {
            result.warnings.push('Two sources supplied a sequence for "' + r.id + '"; kept the first one.');
          }
        }
      });
    });

    var circularIds = Object.create(null);
    parsed.forEach(function (p) { for (var id in p.circular) circularIds[id] = true; });
    var records = recordOrder.map(function (id) {
      return { id: id, seq: seqById[id].seq, circular: !!seqById[id].circular || !!circularIds[id] };
    });

    // Annotation = union of all features, dedupe by (seqId,type,strand,exon
    // signature). The exon signature -- not the collapsed start/end -- is load
    // bearing on circular replicons: genbank.js sets an origin-wrapping join()'s
    // start/end to minStart/maxEnd (1..L), so phiX174's three overlapping genes
    // A join(3981..5386,1..136), A* join(4497..5386,1..136) and B
    // join(5075..5386,1..51) all collapse to 1..5386 and would dedupe to a single
    // feature, silently dropping A* and B everywhere downstream. Keying on the
    // segment coordinates keeps distinct genes distinct; a single-segment feature
    // has segments = [{start,end}], so it keys exactly as before.
    var featSeen = {};
    var features = [];
    parsed.forEach(function (p) {
      p.features.forEach(function (f) {
        var segSig = (f.segments && f.segments.length)
          ? f.segments.map(function (s) { return s.start + '-' + s.end; }).join(',')
          : f.start + '-' + f.end;
        var k = f.seqId + '|' + f.type + '|' + f.strand + '|' + segSig;
        if (featSeen[k]) return;
        featSeen[k] = 1;
        features.push(f);
      });
    });

    if (records.length === 0) {
      result.errors.push('No sequence to scan. Provide a FASTA file, a GenBank file with an ORIGIN block, or a GFF3 with an embedded ##FASTA section.');
      // still return features so caller can message if needed
      result.features = features;
      return result;
    }

    var dupIds = Object.create(null);
    parsed.forEach(function (p) { p.dupIds.forEach(function (id) { dupIds[id] = true; }); });
    var ambiguous = features.filter(function (f) { return dupIds[f.seqId]; })[0];
    if (ambiguous) {
      result.errors.push('The annotation refers to "' + ambiguous.seqId + '", but several sequences have that ' +
        'id. Give each sequence a unique id and load the files again.');
      return result;
    }

    // Pairing by seqId: match features to records by first whitespace token.
    var recIds = {};
    records.forEach(function (r) { recIds[firstToken(r.id)] = true; });

    var distinctFeatSeq = {};
    features.forEach(function (f) { distinctFeatSeq[firstToken(f.seqId)] = true; });
    var distinctFeatSeqIds = Object.keys(distinctFeatSeq);

    var matched = [];
    var droppedBySeq = {};

    if (records.length === 1 && distinctFeatSeqIds.length === 1 && features.length > 0) {
      // Exactly one record and one feature seqId: pair regardless of id string.
      var onlyRecId = records[0].id;
      var onlyFeatSeq = firstToken(features[0].seqId);
      var mismatch = firstToken(onlyRecId) !== onlyFeatSeq;
      var fits = records[0].circular || features.every(function (f) { return f.end <= records[0].seq.length; });
      if (mismatch && !fits) {
        result.warnings.push('Annotation NOT used: its sequence id "' + features[0].seqId + '" differs from "' +
          onlyRecId + '" and its features run past the end of the sequence, so it belongs to another sequence.');
      } else if (mismatch) {
        result.warnings.push('Annotation seqId "' + features[0].seqId + '" did not match sequence id "' +
          onlyRecId + '"; paired them anyway (single sequence, single annotation). Check they belong together.');
      }
      (mismatch && !fits ? [] : features).forEach(function (f) {
        var nf = Object.create(null);
        for (var key in f) nf[key] = f[key];
        nf.seqId = onlyRecId; // re-key so annotate() joins on the record id
        matched.push(nf);
      });
    } else {
      features.forEach(function (f) {
        if (recIds[firstToken(f.seqId)]) matched.push(f);
        else droppedBySeq[f.seqId] = (droppedBySeq[f.seqId] || 0) + 1;
      });
    }

    var droppedIds = Object.keys(droppedBySeq);
    if (droppedIds.length) {
      var total = 0;
      droppedIds.forEach(function (id) { total += droppedBySeq[id]; });
      result.warnings.push('Dropped ' + total + ' annotation feature(s) on ' + droppedIds.length +
        ' sequence id(s) not present in the sequence file: ' + droppedIds.slice(0, 5).join(', ') +
        (droppedIds.length > 5 ? ', …' : '') + '.');
    }

    // Coordinates past the end: on a circular replicon they continue from
    // position 1 (the GFF3 convention); on a linear one they are reported.
    var lenById = Object.create(null), circById = Object.create(null);
    records.forEach(function (r) { lenById[r.id] = r.seq.length; circById[r.id] = r.circular; });
    var outside = 0;
    matched.forEach(function (f) {
      var L = lenById[f.seqId];
      if (L === undefined || f.end <= L) return;
      if (circById[f.seqId] && f.segments.length === 1 && f.start <= L && f.end - L < f.start) {
        var a = { start: f.start, end: L }, b = { start: 1, end: f.end - L };
        f.orderedSegments = f.strand === '-' ? [b, a] : [a, b];
        f.segments = [b, a];
        f.start = 1; f.end = L;
      } else {
        outside++;
      }
    });
    if (outside) {
      result.warnings.push(outside + ' annotation feature(s) extend past the end of the sequence. ' +
        'Check that the annotation belongs to this sequence.');
    }

    // A /transl_table this tool does not have must not silently act as another.
    var known = Object.create(null), unknown = Object.create(null);
    if (global.CodonTables) global.CodonTables.list().forEach(function (t) { known[t.id] = true; });
    matched.forEach(function (f) {
      if (f.translTable == null || known[f.translTable]) return;
      unknown[f.translTable] = true;
      f.translTable = null;
    });
    var unknownIds = Object.keys(unknown);
    if (unknownIds.length) {
      result.warnings.push('The annotation declares transl_table=' + unknownIds.join(', ') +
        ', which this tool does not have. The genetic code selected above is used instead.');
    }

    // Internal unique key per feature. Gene names, locus tags and ids repeat (or
    // are missing), so hits, gene rows and the gene map join on this instead.
    matched.forEach(function (f, i) { f.uid = 'u' + i; });

    result.records = records;
    result.features = matched;
    return result;
  }

  // Add newly chosen files to those already loaded. A new sequence replaces the
  // old one, a new annotation the old annotation; an old annotation that names
  // none of the new sequences is dropped rather than applied to another genome.
  function mergeFiles(existing, incoming) {
    var isAnn = function (f) { return f.kind === 'gff-no-fasta'; };
    var files = (existing || []).slice(), dropped = null;
    var hadSequence = files.some(function (f) { return !isAnn(f); });
    incoming.forEach(function (nf) {
      files = files.filter(function (ef) { return isAnn(ef) !== isAnn(nf); });
      files.push(nf);
    });
    // The new sequence file that is kept (the last one chosen), not one it replaced.
    var newSeq = incoming.filter(function (f) { return !isAnn(f); }).pop();
    if (hadSequence && newSeq && !incoming.some(isAnn) && files.some(isAnn)) {
      var ids = Object.create(null);
      parseOne(newSeq).records.forEach(function (r) { ids[firstToken(r.id)] = true; });
      files = files.filter(function (f) {
        if (!isAnn(f)) return true;
        var keep = parseOne(f).features.some(function (x) { return ids[firstToken(x.seqId)]; });
        if (!keep) dropped = f.name;
        return keep;
      });
    }
    // Files chosen together that another one of the same role replaced.
    var skipped = incoming.filter(function (f) { return files.indexOf(f) === -1; }).map(function (f) {
      return { name: f.name, annotation: isAnn(f),
        used: incoming.filter(function (g) { return isAnn(g) === isAnn(f) && files.indexOf(g) !== -1; })[0].name };
    });
    return { files: files.slice(-2), dropped: dropped, skipped: skipped };
  }

  global.CodonInput = {
    mergeFiles: mergeFiles,
    detect: detect,
    dispatch: dispatch
  };
})(typeof window !== 'undefined' ? window : this);
