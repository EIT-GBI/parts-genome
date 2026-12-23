import {mergeSpans} from './segments.mjs?v=strategy-composition';

export const hap1Source = {id: 'hap1', label: 'HAP-1', group: 'Cell lines'};
export const usesDefaultAtac = ids => ids.size === 1 && ids.has(hap1Source.id);

export function inclusiveWithAtac(row, ids, {datasets, hap1Peaks, searchFlankBp, padding, chromosomeBp}) {
  const {designs, features} = row;
  const base = designs['regulatory-aware'];
  if (!ids.size) {
    return {...row, bounds: base.bounds, features: {...features, ATAC: []},
      atacTracks: {hap1: null, added: []}, designs: {...designs, inclusive: base}};
  }
  const exons = features.Exon;
  const tss = row.strand === '-' ? exons.at(-1)[1] : exons[0][0];
  const left = Math.max(0, tss - searchFlankBp);
  const right = Math.min(chromosomeBp, tss + searchFlankBp);
  const inWindow = intervals => intervals.filter(([start, end]) => start < right && left < end)
    .map(([start, end]) => [Math.max(left, start), Math.min(right, end)]);
  const hap1 = ids.has(hap1Source.id) ? inWindow(hap1Peaks) : null;
  const added = datasets.filter(source => ids.has(source.id)).map(({id, label, intervals}) => ({
    id, label, peaks: inWindow(intervals),
  }));
  const peaks = mergeSpans([...(hap1 ?? []), ...added.flatMap(source => source.peaks)]);
  const padded = peaks.map(([start, end]) => [Math.max(left, start - padding), Math.min(right, end + padding)]);
  const retained = mergeSpans([...base.retained, ...padded]);
  const bounds = [Math.min(left, base.bounds[0]), Math.max(right, base.bounds[1])];
  const bp = retained.reduce((sum, [left, right]) => sum + right - left, 0);
  return {...row, bounds, atacWindow: [left, right], features: {...features, ATAC: peaks}, atacTracks: {hap1, added},
    designs: {...designs, inclusive: {...base, retained, bounds, bp, native_bp: bp, intervals: retained.length}}};
}

export function withInclusiveRunTotals(dashboard, catalogue) {
  const inclusiveAtac = {...catalogue, padding: dashboard.sources.atac.feature_padding_bp,
    chromosomeBp: dashboard.sources.region.chromosome_bp};
  const ids = new Set([hap1Source.id]);
  const runs = Object.fromEntries(Object.entries(dashboard.runs).map(([name, run]) => [name, run.strategy === 'inclusive'
    ? {...run, bp: run.genes.reduce((total, gene) =>
      total + inclusiveWithAtac(dashboard.genes[gene], ids, inclusiveAtac).designs.inclusive.bp, 0)}
    : run]));
  return {...dashboard, inclusiveAtac, runs};
}

export function inclusiveAtacProvenance(source, ids, {datasets, searchFlankBp}) {
  const search = {flank_bp: searchFlankBp, anchor: 'Selected RefSeq transcription start site', bounds: 'Clipped to chromosome bounds'};
  const policy = 'Retain the portion of each ATAC peak within the window centred on the transcription start site. Clip feature padding to that window and merge with the Regulatory-aware intervals.';
  if (usesDefaultAtac(ids)) return {...source, policy, search};
  const selected = datasets.filter(item => ids.has(item.id)).map(({intervals, ...metadata}) => metadata);
  if (ids.has(hap1Source.id)) selected.unshift({...hap1Source, ...source});
  return {
    assembly: source.assembly, feature_padding_bp: source.feature_padding_bp,
    policy, search,
    selected_sources: selected,
  };
}
