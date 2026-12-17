export function mergeSpans(spans) {
  const result = [];
  for (const [start, end] of [...spans].sort((a, b) => a[0] - b[0] || a[1] - b[1])) {
    if (end <= start) continue;
    const last = result.at(-1);
    if (last && start <= last[1]) last[1] = Math.max(last[1], end);
    else result.push([start, end]);
  }
  return result;
}

export function partitionSegments(intervals, features, strategy, insertions = new Set(), nativePromoterSpans = [], atacTracks) {
  const exons = features.Exon;
  const introns = exons.slice(1).map(([start], index) => [exons[index][1], start]);
  const atac = [];
  if (strategy === 'inclusive') {
    atac.push(['atac', 'HAP1 ATAC', atacTracks ? (atacTracks.hap1 ?? []) : features.ATAC]);
    for (const {label, peaks} of atacTracks?.added ?? []) atac.push(['atac', `${label} ATAC`, peaks]);
  }
  const annotations = [
    ['native-promoter', 'Native promoter', nativePromoterSpans],
    ['cds', 'CDS', features.CDS], ['utr5', '5′ UTR', features['5′ UTR']],
    ['utr3', '3′ UTR', features['3′ UTR']], ['pls', 'PLS', features.Promoter],
    ['re2g', 'rE2G enhancer', features.rE2G], ...atac,
    ['exon', 'Exon', exons], ['intron', 'Intron', introns],
  ];
  const segments = [];
  for (const [start, end] of intervals) {
    const overlaps = annotations.map(([category, label, spans]) => [category, label,
      spans.filter(([a, b]) => a < end && start < b)]);
    const boundaries = new Set([start, end, ...[...insertions].filter(point => start < point && point < end)]);
    for (const [, , spans] of overlaps) {
      for (const [a, b] of spans) {
        boundaries.add(Math.max(start, a));
        boundaries.add(Math.min(end, b));
      }
    }
    const ordered = [...boundaries].sort((a, b) => a - b);
    for (let index = 1; index < ordered.length; index++) {
      const a = ordered[index - 1], b = ordered[index];
      const active = overlaps.filter(([, , spans]) => spans.some(([left, right]) => left <= a && b <= right));
      const [category, label] = active[0] || ['flank', 'Flank'];
      const annotations = category === 'native-promoter' ? [label] : active.map(([, name]) => name);
      const description = annotations.join(', ') || label;
      const previous = segments.at(-1);
      if (previous?.end === a && previous.description === description && !insertions.has(a)) previous.end = b;
      else segments.push({start: a, end: b, category, label, description, annotations});
    }
  }
  return segments;
}

export function partitionDesignSegments(design, {features, atacTracks}, strategy) {
  const insertions = new Set(Object.keys(design.events).map(Number));
  const nativePromoterSpans = design.synthetic_parts?.selections.promoter.id === 'native' ? design.nativePromoterSpans : [];
  return {insertions, segments: partitionSegments(design.retained, features, strategy, insertions, nativePromoterSpans, atacTracks)};
}

const insertedCategories = {promoter: 'pls', utr5: 'utr5'};

export function designComposition(design, gene, strategy, totals) {
  const {segments} = partitionDesignSegments(design, gene, strategy);
  for (const {category, start, end} of segments) {
    const key = category === 'native-promoter' ? 'pls' : category;
    totals.set(key, (totals.get(key) ?? 0) + end - start);
  }
  for (const events of Object.values(design.events)) {
    for (const event of events) {
      const key = insertedCategories[event.field] ?? 'synthetic';
      totals.set(key, (totals.get(key) ?? 0) + event.sequence.length);
    }
  }
}
