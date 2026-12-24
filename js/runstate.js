/*
 * runstate.js -- what a finished scan was run with, and what an export holds.
 * Pure (no DOM). Exposes `CodonRun`.
 *
 * The controls can change while results are still on screen (a rescan in
 * progress, or a cancelled one), so everything that describes the results must
 * come from the snapshot taken with them, never from the controls.
 */
(function (global) {
  'use strict';

  // UI settings that decide what a scan computes and how it is labelled.
  var KEYS = ['activeTableId', 'tableSource', 'tableUserSet', 'userOrganism', 'organismTableId',
    'declaredTableId', 'headerTableId', 'mode', 'modeUserSet', 'minOrfCodons', 'altStarts', 'requireStart',
    'hasCDS'];

  function snapshot(state) {
    var s = {};
    KEYS.forEach(function (k) { s[k] = state[k]; });
    return s;
  }
  // Put the controls' state back to what produced the results on screen.
  function restore(state, snap) {
    KEYS.forEach(function (k) { state[k] = snap[k]; });
  }

  // scope: 'shown' (what the screen shows) or 'all' (every six-frame stop).
  function exportHits(scope, hits, displayHits) {
    return scope === 'all' ? hits : displayHits;
  }

  function scopeText(run, scope) {
    if (scope === 'all' || run.mode !== 'coding') return 'all stop codons in six frames';
    if (run.hasCDS) return 'coding stops only: terminators of annotated CDS';
    return 'coding stops only: terminators of predicted ORFs (' +
      (run.requireStart === false ? 'stop-to-stop' : 'start-to-stop, ' +
        (run.altStarts ? 'alternative starts allowed' : 'ATG starts')) +
      ', minimum ' + run.minOrfCodons + ' codons)';
  }

  global.CodonRun = { snapshot: snapshot, restore: restore, exportHits: exportHits, scopeText: scopeText };
})(typeof window !== 'undefined' ? window : this);
