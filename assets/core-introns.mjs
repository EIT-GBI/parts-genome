import {mergeSpans} from './design.mjs';

const exonBlockLimit = 1000;
const flankBp = 50;

function overlapLength(retained, start, end) {
  return retained.reduce((bp, [left, right]) =>
    bp + Math.max(0, Math.min(right, end) - Math.max(left, start)), 0);
}

export function withCoreIntrons(gene) {
  const core = gene.designs.core;
  if (!core) return gene;
  const exons = gene.features.Exon;
  const groups = [];
  for (const [index, [start, end]] of exons.entries()) {
    const bp = overlapLength(core.retained, start, end);
    if (!bp) continue;
    const group = groups.at(-1);
    const previous = group?.at(-1);
    const exon = {index, start, end, bp};
    if (previous && !overlapLength(core.retained, previous.end, start)) group.push(exon);
    else groups.push([exon]);
  }

  const flanks = [];
  for (const group of groups) {
    if (group.length < 2 || group.reduce((bp, exon) => bp + exon.bp, 0) <= exonBlockLimit) continue;
    for (const [index, left] of group.slice(0, -1).entries()) {
      const right = group[index + 1];
      const firstIntronEnd = exons[left.index + 1][0];
      const lastIntronStart = exons[right.index - 1][1];
      flanks.push([left.end, Math.min(left.end + flankBp, firstIntronEnd)],
        [Math.max(right.start - flankBp, lastIntronStart), right.start]);
    }
  }
  if (!flanks.length) return gene;
  const retained = mergeSpans([...core.retained, ...flanks]);
  const native = retained.reduce((bp, [start, end]) => bp + end - start, 0);
  return {...gene, designs: {...gene.designs, core: {
    ...core, retained, native_bp: native, bp: native + core.added_bp, intervals: retained.length,
  }}};
}

export function withCoreRunTotals(dashboard) {
  const genes = Object.fromEntries(Object.entries(dashboard.genes).map(([name, gene]) => [name, withCoreIntrons(gene)]));
  const runs = Object.fromEntries(Object.entries(dashboard.runs).map(([name, run]) => [name, run.strategy === 'core'
    ? {...run, bp: run.genes.reduce((bp, gene) => bp + genes[gene].designs.core.bp, 0)}
    : run]));
  return {...dashboard, runs, genes};
}
