/*
 * annotate.js -- Gene mapping / context classification for stop-codon hits.
 *
 * Exposes a global `CodonAnnotate`:
 *   CodonAnnotate.buildIndex(features) -> index
 *   CodonAnnotate.assignTerminators(hits, features, ctx) -> Map<hit,feature>
 *   CodonAnnotate.annotate(hits, features, options) -> Promise<void>  // mutates hits
 *   CodonAnnotate.classifyHit(hit, index, termMap, ctx) -> {context,...}
 *   (annotate's options.records lets it find junction-split and poly-A stops)
 *
 * cds-terminator / orf-terminator are assigned by assignTerminators (a
 * CDS/ORF-driven pass where each feature claims exactly ONE 3'-terminal stop); classifyHit reads that map. This keeps the
 * terminator count equal to the number of distinct true CDS terminators.
 *
 * The index is an augmented interval index: per (seqId,strand) an array of
 * segments sorted by start, plus a prefix-max of segment ends (maxEndPrefix)
 * so overlap queries run in O(log n + k). This is mandatory for large,
 * overlapping annotations (e.g. E. coli).
 *
 * Context enum (build brief 5.2):
 *   cds-terminator, cds-internal-inframe, cds-internal-outframe,
 *   within-noncoding-gene, intergenic, orf-terminator
 */
(function (global) {
  'use strict';

  var NONCODING_GENE_TYPES = { gene: 1, mRNA: 1, tRNA: 1, rRNA: 1, transcript: 1, ncRNA: 1, tmRNA: 1,
    pseudogene: 1, ncRNA_gene: 1 };

  function keyOf(seqId, strand) { return seqId + '\u0000' + strand; }

  function buildIndex(features) {
    var groups = {}; // key -> {segs:[{start,end,feat}], maxEndPrefix:[], wide:[]}
    features = features || [];
    for (var i = 0; i < features.length; i++) {
      var f = features[i];
      if (!f || !f.segments || !f.segments.length) continue;
      var k = keyOf(f.seqId, f.strand);
      if (!groups[k]) groups[k] = { segs: [], maxEndPrefix: [], wide: [] };
      for (var s = 0; s < f.segments.length; s++) {
        groups[k].segs.push({ start: f.segments[s].start, end: f.segments[s].end, feat: f });
      }
    }
    for (var key in groups) {
      if (!Object.prototype.hasOwnProperty.call(groups, key)) continue;
      var g = groups[key];
      g.segs.sort(function (a, b) { return a.start - b.start || a.end - b.end; });

      // Segregate abnormally wide segments (e.g. a eukaryotic gene/mRNA row
      // spanning tens of kb to Mb) into a small linear-scan bucket. The
      // augmented-interval prefix-max prunes only on the left, so a single wide
      // early segment keeps pref[i] high all the way to index 0 and degrades the
      // query to O(n). Pulling those few outliers out keeps the main index's
      // spans bounded so the prune terminates quickly; the bucket stays tiny.
      var spans = [];
      for (var m = 0; m < g.segs.length; m++) spans.push(g.segs[m].end - g.segs[m].start);
      var cutoff = wideCutoff(spans);
      var narrow = [];
      for (var n = 0; n < g.segs.length; n++) {
        if ((g.segs[n].end - g.segs[n].start) > cutoff) g.wide.push(g.segs[n]);
        else narrow.push(g.segs[n]);
      }
      g.segs = narrow;

      var pref = new Array(g.segs.length);
      var running = -Infinity;
      for (var j = 0; j < g.segs.length; j++) {
        if (g.segs[j].end > running) running = g.segs[j].end;
        pref[j] = running;
      }
      g.maxEndPrefix = pref;
    }
    return { groups: groups };
  }

  // Cutoff span above which a segment is treated as a wide outlier. Adaptive:
  // well above the median span, with an absolute floor so ordinary genes never
  // get bucketed. Correctness is independent of the cutoff (the bucket is always
  // scanned in full); it only affects performance.
  function wideCutoff(spans) {
    if (!spans.length) return Infinity;
    var sorted = spans.slice().sort(function (a, b) { return a - b; });
    var median = sorted[sorted.length >> 1];
    var adaptive = median * 16;
    var floor = 16384;
    return Math.max(adaptive, floor);
  }

  // Largest index i with segs[i].start <= value; -1 if none.
  function upperBoundStart(segs, value) {
    var lo = 0, hi = segs.length - 1, ans = -1;
    while (lo <= hi) {
      var mid = (lo + hi) >> 1;
      if (segs[mid].start <= value) { ans = mid; lo = mid + 1; }
      else hi = mid - 1;
    }
    return ans;
  }

  // Collect segments overlapping [qs,qe] on a given (seqId,strand) group.
  function querySegments(group, qs, qe) {
    var out = [];
    if (!group) return out;
    var segs = group.segs;
    var pref = group.maxEndPrefix;
    if (segs && segs.length) {
      var i = upperBoundStart(segs, qe);
      while (i >= 0 && pref[i] >= qs) {
        var seg = segs[i];
        if (seg.end >= qs && seg.start <= qe) out.push(seg);
        i--;
      }
    }
    // Wide outliers (kept out of the augmented index) are scanned linearly.
    var wide = group.wide;
    if (wide && wide.length) {
      for (var w = 0; w < wide.length; w++) {
        if (wide[w].end >= qs && wide[w].start <= qe) out.push(wide[w]);
      }
    }
    return out;
  }

  // Biological 5'->3' ordering + true termini for a feature, cached on it.
  // Uses feat.orderedSegments when the parser supplied it (this is what carries
  // ORIGIN-wrapping order for circular join() features); otherwise falls back to
  // deriving order from the ascending segments by strand. `three` is the forward
  // coordinate of the biological 3'-terminal base (where the stop codon ends),
  // NOT max/min(coord), so wrapped genes classify correctly.
  function getOrdered(feat) {
    if (feat._ord) return feat._ord;
    var ordered = feat.orderedSegments;
    if (!ordered || !ordered.length) {
      ordered = feat.segments.slice();
      if (feat.strand === '-') ordered.reverse();
    }
    var last = ordered[ordered.length - 1];
    var first = ordered[0];
    var three, five;
    if (feat.strand === '+') { three = last.end; five = first.start; }
    else { three = last.start; five = first.end; }
    var wraps = (feat.strand === '+') ? (five > three) : (five < three);
    feat._ord = { ordered: ordered, three: three, five: five, wraps: wraps };
    return feat._ord;
  }

  // The three forward coordinates of a hit, in READING order. An origin-wrapping
  // hit (end < start) spans the last base(s) of the replicon and the first; the
  // replicon length follows from that (start + 2 - end).
  function hitBases(hit) {
    var L = hit.end < hit.start ? hit.start + 2 - hit.end : Infinity;
    var p = [hit.start, hit.start + 1, hit.start + 2].map(function (x) { return x > L ? x - L : x; });
    if (hit.strand === '-') p.reverse();
    return p;
  }

  // Every 0-based coding offset of a forward position within a feature, in the
  // feature's own 5'->3' direction. Usually one; two where the segments of a
  // ribosomal-slippage join overlap; none in an intron or outside.
  function codingOffsets(feat, pos) {
    var ordered = getOrdered(feat).ordered;
    var acc = 0, out = [];
    for (var i = 0; i < ordered.length; i++) {
      var sg = ordered[i];
      if (pos >= sg.start && pos <= sg.end) out.push(acc + (feat.strand === '-' ? sg.end - pos : pos - sg.start));
      acc += (sg.end - sg.start + 1);
    }
    return out;
  }

  // Phase (0/1/2) of the feature's 5'-most segment: bases to skip at the 5' end
  // before the first codon. Set from GFF3 column 8 / GenBank /codon_start. A
  // 5'-partial CDS with phase 1 or 2 has its internal reading frame shifted, so
  // the in-frame test must subtract the phase.
  function framePhase(feat) {
    var p = feat.phase;
    return (p === 1 || p === 2) ? p : 0;
  }

  // True when the hit is a codon of the feature: all three of its bases are
  // consecutive coding positions (so none lies in an intron or past an end) and
  // the first is on a codon boundary after the phase.
  function inReadingFrame(feat, hit) {
    var b = hitBases(hit), ph = framePhase(feat);
    var o0 = codingOffsets(feat, b[0]), o1 = codingOffsets(feat, b[1]), o2 = codingOffsets(feat, b[2]);
    for (var i = 0; i < o0.length; i++) {
      var o = o0[i];
      if (o1.indexOf(o + 1) !== -1 && o2.indexOf(o + 2) !== -1 && (((o - ph) % 3) + 3) % 3 === 0) return true;
    }
    return false;
  }

  // ---- Per-feature genetic code + recoding awareness -------------------

  // The definite stop set for a feature's own genetic code: its /transl_table
  // (GenBank/GFF) when present, else the global run table. Cached on ctx.
  function featureStops(feat, ctx) {
    if (!ctx || !global.CodonTables) return null;
    var tid = (feat && feat.translTable != null) ? feat.translTable : ctx.tableId;
    if (tid == null) return null;
    var cache = ctx._stopCache || (ctx._stopCache = {});
    if (!cache[tid]) cache[tid] = global.CodonTables.stopSet(tid);
    return cache[tid];
  }

  // Is `codon` a stop under THIS feature's genetic code? Resolves ambiguity the
  // same way the scanner does. Returns true when no table info is available (so
  // behavior is unchanged for annotations without a declared code).
  function isStopInFeature(feat, codon, ctx) {
    var s = featureStops(feat, ctx);
    if (!s) return true;
    if (s[codon]) return true;
    if (global.CodonScanner && global.CodonScanner.resolveAmbiguousStop) {
      return !!global.CodonScanner.resolveAmbiguousStop(codon, s);
    }
    return false;
  }

  // If the hit position falls on a GenBank /transl_except record of this
  // feature, return its amino acid (e.g. 'Sec', 'Pyl') — a genuine recoding
  // that must NOT be reported as a premature stop. Returns null otherwise.
  function knownRecoding(feat, hs, he) {
    var te = feat.translExcept;
    if (!te || !te.length) return null;
    for (var i = 0; i < te.length; i++) {
      // aa:TERM is not a recoding: it marks a stop completed after transcription.
      if (te[i].aa === 'TERM') continue;
      if (te[i].start <= he && te[i].end >= hs) return te[i].aa || 'recoded';
    }
    return null;
  }

  function spanOf(feat) { return feat.end - feat.start; }

  // Choose the most specific feature for display naming: CDS/ORF preferred over
  // gene/mRNA, then smallest span.
  function moreSpecific(a, b) {
    if (!b) return a;
    if (!a) return b;
    var aCoding = (a.type === 'CDS' || a.type === 'ORF');
    var bCoding = (b.type === 'CDS' || b.type === 'ORF');
    if (aCoding !== bCoding) return aCoding ? a : b;
    return spanOf(a) <= spanOf(b) ? a : b;
  }

  // ---- Codons the genomic scan cannot see ------------------------------

  // The feature's spliced coding sequence with the forward coordinate of each base.
  function splicedBases(feat, rec) {
    var ordered = getOrdered(feat).ordered;
    var minus = feat.strand === '-';
    var seq = '', pos = [];
    for (var i = 0; i < ordered.length; i++) {
      var a = Math.max(1, ordered[i].start), b = Math.min(rec.seq.length, ordered[i].end);
      if (b < a) continue;
      var piece = rec.seq.slice(a - 1, b);
      seq += minus ? global.CodonScanner.reverseComplement(piece) : piece;
      for (var k = 0; k <= b - a; k++) pos.push(minus ? b - k : a + k);
    }
    return { seq: seq, pos: pos };
  }

  function codingLength(feat) {
    var n = 0;
    for (var i = 0; i < feat.segments.length; i++) n += feat.segments[i].end - feat.segments[i].start + 1;
    return n;
  }

  // /transl_except=(pos:...,aa:TERM): the stop is completed by polyadenylation.
  function polyATerm(feat) {
    var te = feat.translExcept || [];
    for (var i = 0; i < te.length; i++) if (te[i].aa === 'TERM') return true;
    return false;
  }

  // Walk each CDS's spliced sequence for the facts the genomic hit list cannot
  // carry: stops whose three bases are not adjacent in the genome (split by an
  // intron or a frameshift join) and stops completed by polyadenylation. Sets,
  // afresh on every run (they depend on the genetic code):
  //   feat.splitTerminator / feat.splitInternal (count) / feat.polyAStop
  function inspectCds(features, records, ctx) {
    var recById = Object.create(null);
    (records || []).forEach(function (r) { recById[r.id] = r; });
    features.forEach(function (feat) {
      if (feat.type !== 'CDS') return;
      feat.splitTerminator = null; feat.splitInternal = 0; feat.polyAStop = false;
      var rec = recById[feat.seqId];
      var polyA = polyATerm(feat);
      if (!rec || !rec.seq || (feat.segments.length < 2 && !polyA)) return;
      var sp = splicedBases(feat, rec);
      var ph = framePhase(feat);
      var rest = (sp.seq.length - ph) % 3;
      // Only claim TAA when the genomic bases really are its beginning (T or TA).
      if (polyA && rest > 0 && 'TAA'.indexOf(sp.seq.slice(-rest)) === 0) feat.polyAStop = true;
      var L = rec.seq.length, step = feat.strand === '-' ? -1 : 1;
      var adjacent = function (a, b) {
        return b - a === step || (!!rec.circular && (b - a - step) % L === 0);
      };
      var stops = featureStops(feat, ctx);
      if (!stops) return;
      for (var i = ph; i + 3 <= sp.seq.length; i += 3) {
        var p0 = sp.pos[i], p1 = sp.pos[i + 1], p2 = sp.pos[i + 2];
        if (adjacent(p0, p1) && adjacent(p1, p2)) continue;
        var codon = sp.seq.substr(i, 3);
        if (!stops[codon] && !global.CodonScanner.resolveAmbiguousStop(codon, stops)) continue;
        if (knownRecoding(feat, p0, p0) || knownRecoding(feat, p1, p1) || knownRecoding(feat, p2, p2)) continue;
        if (i + 3 === sp.seq.length) feat.splitTerminator = codon;
        else feat.splitInternal++;
      }
    });
  }

  // Whether the codon just past the CDS may be taken as its stop (annotation
  // that leaves the stop out of the CDS, as GTF does). Not when the CDS is
  // 3'-partial, ends in a partial codon, is completed by polyadenylation, or
  // already ends in a stop split across a junction.
  function stopMayFollow(feat) {
    if (feat.type !== 'CDS') return true;
    if (feat.partial3 || polyATerm(feat) || feat.splitTerminator) return false;
    return (codingLength(feat) - framePhase(feat)) % 3 === 0;
  }

  // ---- CDS/ORF-driven terminator assignment ----------------------------
  // The authoritative terminator pass. Instead of the old per-hit ±3 tolerance
  // test (which mislabelled coincidental stops sitting 1-3 nt from a gene end as
  // extra "terminators" in compact/AT-rich genomes), each CDS/ORF claims EXACTLY
  // ONE hit: the stop codon at its true 3' end. A CDS's terminator is either
  //   (a) stop-INCLUDED  -- the CDS's own last codon is an in-frame stop under
  //       the feature's genetic code (GenBank/RefSeq/GFF3 convention), or
  //   (b) stop-EXCLUDED  -- if (a) does not hold, the codon immediately 3' of
  //       the CDS is a stop (Ensembl GTF convention).
  // (a) is tried first, so a tandem stop in the very next codon of a
  // stop-INCLUDED CDS is never mis-claimed as a second terminator. A hit that is
  // merely NEAR a boundary but is not a CDS's actual terminating stop is left to
  // its real context (cds-internal-*/intergenic/...). Genuine co-terminal genes
  // that share one stop are preserved: several CDS may claim the same hit (it is
  // still a single terminator hit). Returns a Map: hit -> ARRAY of every CDS/ORF
  // feature that hit terminates (usually one; more than one ONLY for genuine
  // co-terminal shared-stop genes, e.g. phiX174 A/A*, lambda S105/S107) so the
  // per-gene summary can credit each co-terminal gene. Keys use a plain space
  // delimiter (never a NUL/control byte); real seqIds contain no spaces.
  // O(hits + features) with two coordinate hash indexes, so it scales to
  // multi-Mb genomes (E. coli ~9k features / ~360k hits).
  function assignTerminators(hits, features, ctx) {
    var termMap = new Map();
    if (!hits || !hits.length || !features || !features.length) return termMap;

    // Index hits by the forward coordinate of their biological 3' base (the
    // stop-INCLUDED anchor: `end` on '+', `start` on '-') and by the coordinate
    // a CDS 3' terminus would carry if this hit sat immediately after it (the
    // stop-EXCLUDED anchor: `start-1` on '+', `end+1` on '-'). Wrap hits (end <
    // start, origin-crossing) index by their wrapped coords just the same.
    var inclMap = {}, exclMap = {};
    function push(map, key, h) { (map[key] || (map[key] = [])).push(h); }
    for (var i = 0; i < hits.length; i++) {
      var h = hits[i];
      var base = h.seqId + ' ' + h.strand + ' ';
      if (h.strand === '-') {
        push(inclMap, base + h.start, h);
        push(exclMap, base + (h.end + 1), h);
      } else {
        push(inclMap, base + h.end, h);
        push(exclMap, base + (h.start - 1), h);
      }
    }

    for (var f = 0; f < features.length; f++) {
      var feat = features[f];
      if (feat.type !== 'CDS' && feat.type !== 'ORF') continue;
      var T = getOrdered(feat).three; // forward coord of the 3'-terminal base
      var keyBase = feat.seqId + ' ' + feat.strand + ' ';
      var chosen = null;

      // (a) stop-INCLUDED: the CDS's last codon is itself the terminating stop.
      var inclCands = inclMap[keyBase + T];
      if (inclCands) {
        for (var a = 0; a < inclCands.length; a++) {
          var hi = inclCands[a];
          if (feat.type === 'CDS' && !isStopInFeature(feat, hi.codon, ctx)) continue;
          if (!inReadingFrame(feat, hi)) continue;
          chosen = hi; break;
        }
      }
      // (b) stop-EXCLUDED: terminator is the codon immediately 3' of the CDS.
      if (!chosen && stopMayFollow(feat)) {
        var exclCands = exclMap[keyBase + T];
        if (exclCands) {
          for (var b = 0; b < exclCands.length; b++) {
            var he = exclCands[b];
            if (feat.type === 'CDS' && !isStopInFeature(feat, he.codon, ctx)) continue;
            chosen = he; break;
          }
        }
      }
      if (chosen) {
        var arr = termMap.get(chosen);
        if (arr) arr.push(feat); else termMap.set(chosen, [feat]);
      }
    }
    return termMap;
  }

  function classifyHit(hit, index, termMap, ctx) {
    var hs = hit.start, he = hit.end;
    var result = {
      context: 'intergenic',
      geneName: null, locusTag: null, product: null, featureId: null, inFrame: null,
      recodingCandidate: false, recodedAA: null, terminatorFeatureIds: null
    };

    var group = index.groups[keyOf(hit.seqId, hit.strand)];
    // Features sharing at least one base with the hit (two queries for a hit
    // that wraps the origin).
    var segs = !group ? [] : he < hs
      ? querySegments(group, hs, Infinity).concat(querySegments(group, 0, he))
      : querySegments(group, hs, he);
    var overlapping = [];
    for (var o = 0; o < segs.length; o++) {
      if (overlapping.indexOf(segs[o].feat) === -1) overlapping.push(segs[o].feat);
    }

    // Every CDS/ORF is judged on its own frame, genetic code and /transl_except:
    // one triplet can end one gene, be a premature stop in a second, a recoded
    // codon in a third and out of frame in a fourth.
    var claimants = (termMap && termMap.get(hit)) || [];
    var coding = null, premature = [], recoded = null, recodedAA = null;
    for (var c = 0; c < overlapping.length; c++) {
      var fc = overlapping[c];
      if (fc.type !== 'CDS' && fc.type !== 'ORF') continue;
      coding = moreSpecific(fc, coding);
      if (claimants.indexOf(fc) !== -1 || !inReadingFrame(fc, hit)) continue;
      // A GenBank /transl_except here is a KNOWN recoding (selenocysteine,
      // pyrrolysine); a codon that is not a stop in the feature's OWN code
      // (e.g. TGA in a transl_table=4 CDS) is recoded too.
      var known = (fc.type === 'CDS') ? knownRecoding(fc, hs, he) : null;
      if (known || (fc.type === 'CDS' && !isStopInFeature(fc, hit.codon, ctx))) {
        if (moreSpecific(fc, recoded) === fc) { recoded = fc; recodedAA = known; }
      } else {
        premature.push(fc);
      }
    }
    // Every gene this stop cuts short, whatever context the hit row ends up with.
    if (premature.length) result.internalFeatureUids = premature.map(uidOf);

    // The hit has one row, so one context: terminator, then in-frame internal
    // stop, then recoded, then out of frame.
    // Precedence 1: terminator, as decided by assignTerminators (authoritative):
    // this hit is a terminator iff one, or several co-terminal, CDS/ORF claimed
    // it as the stop at their true 3' end.
    if (claimants.length) {
      // Name the hit after the most specific claiming feature.
      var tf = claimants[0];
      for (var ci = 1; ci < claimants.length; ci++) tf = moreSpecific(claimants[ci], tf);
      result.context = (tf.type === 'ORF') ? 'orf-terminator' : 'cds-terminator';
      applyName(result, tf);
      result.inFrame = true;
      // Genuine CO-TERMINAL genes share ONE stop codon (one terminator hit).
      // Record every CDS/ORF this single hit terminates so the per-gene summary
      // credits each of them; the common single-claimant case keeps just
      // featureId (terminatorFeatureIds stays null).
      if (claimants.length > 1) {
        result.terminatorFeatureUids = claimants.map(uidOf);
        var ids = [];
        for (var cj = 0; cj < claimants.length; cj++) {
          var fid = claimants[cj].id || claimants[cj].locusTag || claimants[cj].name;
          if (fid != null && ids.indexOf(fid) === -1) ids.push(fid);
        }
        if (ids.length > 1) result.terminatorFeatureIds = ids;
      }
      return result;
    }

    if (!overlapping.length) return result; // intergenic

    // Precedence 2/3: inside a CDS/ORF. 'cds-internal-inframe' is a genuine
    // premature stop, flagged as a candidate for readthrough / selenocysteine /
    // frameshift / annotation or sequencing artifact.
    if (coding) {
      if (premature.length) {
        result.context = 'cds-internal-inframe';
        result.recodingCandidate = true;
        result.inFrame = true;
        applyName(result, premature.reduce(function (m, f) { return moreSpecific(f, m); }, null));
      } else if (recoded) {
        result.context = 'cds-recoded';
        result.recodedAA = recodedAA;
        result.inFrame = true;
        applyName(result, recoded);
      } else {
        result.context = 'cds-internal-outframe';
        result.inFrame = false;
        applyName(result, coding);
      }
      return result;
    }

    // Precedence 4: within a non-coding gene/mRNA/tRNA/rRNA.
    var bestNc = null;
    for (var n = 0; n < overlapping.length; n++) {
      if (NONCODING_GENE_TYPES[overlapping[n].type]) bestNc = moreSpecific(overlapping[n], bestNc);
    }
    if (bestNc) {
      result.context = 'within-noncoding-gene';
      applyName(result, bestNc);
      return result;
    }

    return result; // intergenic
  }

  // Join key between hits, gene rows and the gene map. CodonInput assigns `uid`;
  // ORF ids are already unique. The fallbacks serve hand-built feature lists.
  function uidOf(f) {
    return f.uid != null ? f.uid : (f.id != null ? f.id : (f.locusTag != null ? f.locusTag : f.name));
  }

  function applyName(result, feat) {
    result.featureUid = uidOf(feat);
    result.geneName = feat.name || null;
    result.locusTag = feat.locusTag || null;
    result.product = feat.product || null;
    result.featureId = feat.id || feat.locusTag || feat.name || null;
  }

  function annotate(hits, features, options) {
    options = options || {};
    var chunk = options.chunk || 20000;
    var onProgress = options.onProgress || function () {};
    var isCancelled = typeof options.isCancelled === 'function' ? options.isCancelled : function () { return false; };
    var yieldFn = (global.CodonScanner && global.CodonScanner.makeYield)
      ? global.CodonScanner.makeYield()
      : function (cb) { global.setTimeout(cb, 0); };

    // Genetic-code context: the global run table plus a per-feature stop-set
    // cache, so per-feature /transl_table is honored during classification.
    var ctx = {
      tableId: (options.tableId != null) ? options.tableId
                : (global.CodonTables ? global.CodonTables.DEFAULT_ID : null)
    };

    return new Promise(function (resolve, reject) {
      try {
        var index = buildIndex(features);
        hits = hits || [];
        inspectCds(features || [], options.records, ctx);
        // One authoritative CDS/ORF-driven terminator pass up front: each CDS/ORF
        // claims its single true 3'-terminal stop (see assignTerminators). The
        // per-hit classification below just reads this map, so terminators are
        // exact and never over-counted by boundary-adjacent coincidental stops.
        var termMap = assignTerminators(hits, features, ctx);
        var i = 0;
        var total = hits.length;

        function step() {
          if (isCancelled()) { resolve(); return; }
          var end = Math.min(i + chunk, total);
          for (; i < end; i++) {
            var h = hits[i];
            var c = classifyHit(h, index, termMap, ctx);
            h.context = c.context;
            h.geneName = c.geneName;
            h.locusTag = c.locusTag;
            h.product = c.product;
            h.featureId = c.featureId;
            h.featureUid = c.featureUid;
            h.inFrame = c.inFrame;
            h.recodingCandidate = c.recodingCandidate;
            h.recodedAA = c.recodedAA;
            // Only co-terminal terminator hits carry this (shared stop -> several
            // CDS); leave every other hit's shape unchanged (no new export field).
            if (c.terminatorFeatureIds) h.terminatorFeatureIds = c.terminatorFeatureIds;
            if (c.terminatorFeatureUids) h.terminatorFeatureUids = c.terminatorFeatureUids;
            if (c.internalFeatureUids) h.internalFeatureUids = c.internalFeatureUids;
          }
          onProgress({ done: i, total: total });
          if (i >= total) { resolve(); return; }
          yieldFn(step);
        }
        if (total === 0) { resolve(); return; }
        step();
      } catch (err) {
        reject(err);
      }
    });
  }

  global.CodonAnnotate = {
    uidOf: uidOf,
    buildIndex: buildIndex,
    querySegments: querySegments,
    assignTerminators: assignTerminators,
    classifyHit: classifyHit,
    annotate: annotate
  };
})(typeof window !== 'undefined' ? window : this);
