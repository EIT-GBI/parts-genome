import {mergeSpans} from './segments.mjs?v=synthetic-intron-flanks';

const exonBlockLimit = 1000;
const flankBp = 100;

function overlapLength(retained, start, end) {
  return retained.reduce((bp, [left, right]) =>
    bp + Math.max(0, Math.min(right, end) - Math.max(left, start)), 0);
}

function junctionFlanks(left, right, exons) {
  const firstIntronEnd = exons[left.index + 1][0];
  const lastIntronStart = exons[right.index - 1][1];
  return mergeSpans([
    [left.end, Math.min(left.end + flankBp, firstIntronEnd)],
    [Math.max(right.start - flankBp, lastIntronStart), right.start],
  ]);
}

function shortestFlankPlan(group, exons) {
  if (group.length < 2 || group.reduce((bp, exon) => bp + exon.bp, 0) < exonBlockLimit) return [];
  const junctions = group.slice(0, -1).map((left, index) => {
    const spans = junctionFlanks(left, group[index + 1], exons);
    return {spans, bp: spans.reduce((bp, [start, end]) => bp + end - start, 0)};
  });
  const best = Array(group.length + 1);
  best[group.length] = {bp: 0, cuts: 0, spans: []};
  // Try every legal first block and reuse the lowest-cost partition of the remaining exons.
  for (let first = group.length - 1; first >= 0; first--) {
    let exonBp = 0;
    for (let last = first; last < group.length; last++) {
      exonBp += group[last].bp;
      if (last > first && exonBp >= exonBlockLimit) break;
      const junction = junctions[last];
      const remaining = best[last + 1];
      const bp = (junction?.bp ?? 0) + remaining.bp;
      const cuts = Number(Boolean(junction)) + remaining.cuts;
      const current = best[first];
      if (!current || bp < current.bp || (bp === current.bp && cuts < current.cuts)) {
        best[first] = {bp, cuts, spans: junction ? [...junction.spans, ...remaining.spans] : []};
      }
    }
  }
  return best[0].spans;
}

export function retainIntronFlanks(retained, exons) {
  const groups = [];
  for (const [index, [start, end]] of exons.entries()) {
    const bp = overlapLength(retained, start, end);
    if (!bp) continue;
    const group = groups.at(-1);
    const previous = group?.at(-1);
    const exon = {index, start, end, bp};
    if (previous && !overlapLength(retained, previous.end, start)) group.push(exon);
    else groups.push([exon]);
  }

  const flanks = groups.flatMap(group => shortestFlankPlan(group, exons));
  return flanks.length ? mergeSpans([...retained, ...flanks]) : retained;
}

export const isCoreStrategy = strategy => strategy === 'core' || strategy === 'core-full-utr';
export const coreUtrSpans = ({features}) => [...(features['5′ UTR'] ?? []), ...(features['3′ UTR'] ?? [])];

function retainCoreUtrs(core, exons, utrs) {
  const hasMissingUtr = utrs.some(([start, end]) => overlapLength(core.retained, start, end) !== end - start);
  const withUtr = hasMissingUtr ? mergeSpans([...core.retained, ...utrs]) : core.retained;
  const retained = retainIntronFlanks(withUtr, exons);
  if (retained === core.retained) return core;
  const native = retained.reduce((bp, [start, end]) => bp + end - start, 0);
  return {...core, retained, native_bp: native, bp: native + core.added_bp, intervals: retained.length};
}

export function withCoreDesign(gene) {
  const core = gene.designs.core;
  if (!core || gene.designs['core-full-utr']) return gene;
  const {Exon: exons, '5′ UTR': utr5 = []} = gene.features;
  return {...gene, designs: {...gene.designs,
    core: retainCoreUtrs(core, exons, utr5),
    'core-full-utr': retainCoreUtrs(core, exons, coreUtrSpans(gene)),
  }};
}

export function withCoreRunTotals(dashboard) {
  const genes = Object.fromEntries(Object.entries(dashboard.genes).map(([name, gene]) => [name, withCoreDesign(gene)]));
  const runs = Object.fromEntries(Object.entries(dashboard.runs).map(([name, run]) => [name, isCoreStrategy(run.strategy)
    ? {...run, bp: run.genes.reduce((bp, gene) => bp + genes[gene].designs[run.strategy].bp, 0)}
    : run]));
  return {...dashboard, runs, genes};
}
