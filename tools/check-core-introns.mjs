import assert from 'node:assert/strict';
import {readFile} from 'node:fs/promises';
import {withCoreIntrons, withCoreRunTotals} from '../assets/core-introns.mjs';

const fixture = (exons, retained = exons) => {
  const bp = retained.reduce((sum, [left, right]) => sum + right - left, 0);
  return {features: {Exon: exons}, designs: {core: {bp, native_bp: bp, added_bp: 0, retained}}};
};
const belowThreshold = fixture([[0, 500], [700, 1199]]);
assert.equal(withCoreIntrons(belowThreshold), belowThreshold);
const atThreshold = withCoreIntrons(fixture([[0, 500], [800, 1300]]));
assert.deepEqual(atThreshold.designs.core.retained, [[0, 600], [700, 1300]]);
const singleExon = fixture([[0, 1300]]);
assert.equal(withCoreIntrons(singleExon), singleExon);
const fused = withCoreIntrons(fixture([[0, 500], [800, 1301]]));
assert.deepEqual(fused.designs.core.retained, [[0, 600], [700, 1301]]);
assert.equal(fused.designs.core.bp, 1201);
assert.equal(withCoreIntrons(fused), fused);
const shortIntron = withCoreIntrons(fixture([[0, 510], [570, 1090]]));
assert.deepEqual(shortIntron.designs.core.retained, [[0, 1090]]);
const meetingFlanks = withCoreIntrons(fixture([[0, 500], [700, 1200]]));
assert.deepEqual(meetingFlanks.designs.core.retained, [[0, 1200]]);
const threeExons = withCoreIntrons(fixture([[0, 350], [570, 925], [1100, 1400]]));
assert.deepEqual(threeExons.designs.core.retained, [[0, 350], [570, 1400]]);
const cheapestPlan = withCoreIntrons(fixture([[0, 400], [420, 820], [1020, 1420], [1440, 1840]]));
assert.deepEqual(cheapestPlan.designs.core.retained, [[0, 820], [1020, 1840]]);
assert.equal(cheapestPlan.designs.core.bp, 1640);
const isolatedLong = withCoreIntrons(fixture([[0, 200], [500, 1700], [2000, 2200]]));
assert.deepEqual(isolatedLong.designs.core.retained, [[0, 300], [400, 1800], [1900, 2200]]);
const retainedIntron = fixture([[0, 600], [900, 1500]], [[0, 610], [900, 1500]]);
assert.equal(withCoreIntrons(retainedIntron), retainedIntron);

const dir = new URL('../data/', import.meta.url);
const json = async path => JSON.parse(await readFile(new URL(path, dir)));
const snapshot = await json('dashboard.json');
const updated = withCoreRunTotals(snapshot);
const affected = run => updated.runs[run].genes.filter(gene => updated.genes[gene] !== snapshot.genes[gene]).length;
assert.equal(affected('core-six'), 4);
assert.equal(affected('core-27'), 19);
assert.equal(updated.runs['core-six'].bp, 26990);
assert.equal(updated.runs['core-27'].bp, 129435);
for (const [name, run] of Object.entries(snapshot.runs)) {
  if (run.strategy !== 'core') assert.equal(updated.runs[name], run);
}
function covered(retained, start, end) {
  return retained.reduce((bp, [a, b]) => bp + Math.max(0, Math.min(end, b) - Math.max(start, a)), 0);
}
let alternatives = 0;
for (const [name, {options}] of Object.entries(snapshot.isoforms)) {
  for (const {transcript} of options) {
    const {row} = await json(`genes/${name}/${transcript}.json`);
    const restored = withCoreIntrons(row);
    if (restored !== row) alternatives++;
    const retained = restored.designs.core.retained;
    const groups = [];
    let previousEnd;
    for (const [start, end] of row.features.Exon) {
      const bp = covered(retained, start, end);
      assert.equal(bp, covered(row.designs.core.retained, start, end), `${name}/${transcript} exon ${start}–${end}`);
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
assert.equal(alternatives, 58);
console.log('Verified both Core runs and all 82 isoforms. Core flanks changed 58 isoform designs and preserved their retained exon intervals.');
