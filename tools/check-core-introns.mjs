import assert from 'node:assert/strict';
import {readFile} from 'node:fs/promises';
import {isCoreStrategy, withCoreDesign, withCoreRunTotals} from '../assets/core-introns.mjs';
import {refineDesign} from '../assets/design.mjs';
import {mergeSpans} from '../assets/segments.mjs';

const fixture = (exons, retained = exons, utr5 = []) => {
  const bp = retained.reduce((sum, [left, right]) => sum + right - left, 0);
  return {features: {Exon: exons, '5′ UTR': utr5}, designs: {core: {bp, native_bp: bp, added_bp: 0, retained}}};
};
const belowThreshold = fixture([[0, 500], [700, 1199]]);
assert.equal(withCoreDesign(belowThreshold).designs.core, belowThreshold.designs.core);
const atThreshold = withCoreDesign(fixture([[0, 500], [800, 1300]]));
assert.deepEqual(atThreshold.designs.core.retained, [[0, 600], [700, 1300]]);
const singleExon = fixture([[0, 1300]]);
assert.equal(withCoreDesign(singleExon).designs.core, singleExon.designs.core);
const fused = withCoreDesign(fixture([[0, 500], [800, 1301]]));
assert.deepEqual(fused.designs.core.retained, [[0, 600], [700, 1301]]);
assert.equal(fused.designs.core.bp, 1201);
assert.equal(withCoreDesign(fused), fused);
const shortIntron = withCoreDesign(fixture([[0, 510], [570, 1090]]));
assert.deepEqual(shortIntron.designs.core.retained, [[0, 1090]]);
const meetingFlanks = withCoreDesign(fixture([[0, 500], [700, 1200]]));
assert.deepEqual(meetingFlanks.designs.core.retained, [[0, 1200]]);
const threeExons = withCoreDesign(fixture([[0, 350], [570, 925], [1100, 1400]]));
assert.deepEqual(threeExons.designs.core.retained, [[0, 350], [570, 1400]]);
const cheapestPlan = withCoreDesign(fixture([[0, 400], [420, 820], [1020, 1420], [1440, 1840]]));
assert.deepEqual(cheapestPlan.designs.core.retained, [[0, 820], [1020, 1840]]);
assert.equal(cheapestPlan.designs.core.bp, 1640);
const isolatedLong = withCoreDesign(fixture([[0, 200], [500, 1700], [2000, 2200]]));
assert.deepEqual(isolatedLong.designs.core.retained, [[0, 300], [400, 1800], [1900, 2200]]);
const retainedIntron = fixture([[0, 600], [900, 1500]], [[0, 610], [900, 1500]]);
assert.equal(withCoreDesign(retainedIntron).designs.core, retainedIntron.designs.core);
const utrReachesThreshold = fixture([[0, 500], [800, 1300]], [[10, 500], [800, 1300]], [[0, 10]]);
const extended = withCoreDesign(utrReachesThreshold);
assert.deepEqual(extended.designs.core.retained, [[0, 600], [700, 1300]]);
assert.equal(withCoreDesign(extended), extended);

const dir = new URL('../data/', import.meta.url);
const json = async path => JSON.parse(await readFile(new URL(path, dir)));
const snapshot = await json('dashboard.json');
const updated = withCoreRunTotals(snapshot);
assert.equal(updated.runs['core-six'].bp, 29721);
assert.equal(updated.runs['core-full-utr-six'].bp, 37779);
assert.equal(updated.runs['core-full-utr-26'].bp, 139652);
assert.deepEqual(updated.runs['core-six'].genes, updated.runs['core-full-utr-six'].genes);
for (const [name, run] of Object.entries(snapshot.runs)) {
  if (!isCoreStrategy(run.strategy)) assert.equal(updated.runs[name], run);
}
function covered(retained, start, end) {
  return retained.reduce((bp, [a, b]) => bp + Math.max(0, Math.min(end, b) - Math.max(start, a)), 0);
}
for (const [name, {options}] of Object.entries(snapshot.isoforms)) {
  for (const {transcript} of options) {
    const {row} = await json(`genes/${name}/${transcript}.json`);
    const restored = withCoreDesign(row);
    const retained = restored.designs['core-full-utr'].retained;
    assert.equal(withCoreDesign(restored), restored);
    const original = row.designs.core.retained;
    for (const label of ['5′ UTR', '3′ UTR']) {
      for (const [start, end] of row.features[label]) {
        assert.equal(covered(retained, start, end), end - start, `${name}/${transcript} ${label}`);
        assert.throws(() => refineDesign(restored, 'core-full-utr', [{action: 'remove', start: start + 1, end: start + 1}]),
          /Core Full UTR keeps the full/);
      }
    }
    const expectedExonicCoverage = mergeSpans([...original, ...row.features['5′ UTR'], ...row.features['3′ UTR']]);
    const groups = [];
    let previousEnd;
    for (const [start, end] of row.features.Exon) {
      const bp = covered(retained, start, end);
      assert.equal(bp, covered(expectedExonicCoverage, start, end), `${name}/${transcript} exon ${start}–${end}`);
      if (!bp) continue;
      if (previousEnd !== undefined && !covered(retained, previousEnd, start)) groups.at(-1).push(bp);
      else groups.push([bp]);
      previousEnd = end;
    }
    for (const group of groups) {
      if (group.length > 1) assert(group.reduce((sum, bp) => sum + bp) < 1000, `${name}/${transcript} joined exon limit`);
    }
    if (row.designs.native) assert.equal(restored.designs.native, row.designs.native);
  }
}
const sod1 = updated.genes.SOD1;
const [[utrStart, utrEnd]] = sod1.features['3′ UTR'];
const truncated = sod1.designs.core;
assert.equal(covered(truncated.retained, utrStart, utrEnd), 57);
const adjusted = refineDesign(sod1, 'core', [{action: 'utr3', bp: 100}]);
assert.equal(adjusted.bp, truncated.bp + 43);
assert.equal(covered(adjusted.retained, utrStart, utrEnd), 100);
assert.throws(() => refineDesign(sod1, 'core-full-utr', [{action: 'utr3', bp: 57}]), /Core Full UTR keeps the full/);
assert.throws(() => refineDesign(sod1, 'core-full-utr', [
  {action: 'resize', from_start: utrStart + 1, from_end: utrEnd, start: utrStart + 1, end: utrEnd - 1},
]), /Core Full UTR keeps the full/);
const expanded = refineDesign(sod1, 'core-full-utr', [
  {action: 'resize', from_start: utrStart + 1, from_end: utrEnd, start: utrStart + 1, end: utrEnd + 1},
]);
assert.equal(expanded.bp, sod1.designs['core-full-utr'].bp + 1);
console.log('Verified all three Core run totals, Core cutoff adjustments, and full UTR protection for 74 isoforms.');
