import {mergeSpans} from './design.mjs?v=promoter-categories';

export const hap1Source = {id: 'hap1', label: 'HAP-1', group: 'Cell lines'};
export const usesDefaultAtac = ids => ids.size === 1 && ids.has(hap1Source.id);

export function inclusiveWithAtac(row, ids, catalogue, {padding, chromosomeBp}) {
  if (usesDefaultAtac(ids)) return row;

  const {designs, features, locus: [start, end]} = row;
  const hap1 = ids.has(hap1Source.id) ? features.ATAC : null;
  const added = catalogue.filter(source => ids.has(source.id)).map(({id, label, intervals}) => ({
    id, label, peaks: intervals.filter(([left, right]) => left < end && start < right),
  }));
  const peaks = mergeSpans([...(hap1 ?? []), ...added.flatMap(source => source.peaks)]);
  const padded = peaks.map(([left, right]) => [Math.max(0, left - padding), Math.min(chromosomeBp, right + padding)]);
  const base = designs['regulatory-aware'];
  const retained = mergeSpans([...base.retained, ...padded]);
  const bounds = [Math.min(start, padded[0]?.[0] ?? start), Math.max(end, padded.at(-1)?.[1] ?? end)];
  const bp = retained.reduce((sum, [left, right]) => sum + right - left, 0);
  return {...row, bounds, features: {...features, ATAC: peaks}, atacTracks: {hap1, added},
    designs: {...designs, inclusive: {...base, retained, bounds, bp, native_bp: bp, intervals: retained.length}}};
}

export function inclusiveAtacProvenance(source, ids, catalogue) {
  if (usesDefaultAtac(ids)) return source;
  const selected = catalogue.filter(item => ids.has(item.id)).map(({intervals, ...metadata}) => metadata);
  if (ids.has(hap1Source.id)) selected.unshift({...hap1Source, ...source});
  return {
    assembly: source.assembly, feature_padding_bp: source.feature_padding_bp,
    policy: 'Merge the selected ATAC peak sets that overlap each original locus, with feature padding.',
    selected_sources: selected,
  };
}
