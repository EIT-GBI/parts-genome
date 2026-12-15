export const syntheticFields = ['promoter', 'utr5', 'adapter', 'utr3'];
const complement = {A: 'T', C: 'G', G: 'C', T: 'A'};
const annotations = {
  promoter: 'Synthetic promoter',
  utr5: 'Designed 5UTR',
  adapter: 'Start adapter',
  utr3: '3prime processing',
};
const spanLength = spans => spans.reduce((bp, [start, end]) => bp + end - start, 0);
const decade = value => Number.isFinite(value) && value > 0 ? Math.floor(Math.log10(value)) : undefined;

export function syntheticDefaults(gene, {parts, stats}) {
  const targetTpm = stats.genes[gene]?.tpm ?? null;
  const targetDecade = decade(targetTpm);
  const match = parts.promoter.find(part => part.referenceGene && targetDecade !== undefined &&
    decade(stats.promoterReferenceTpm[part.referenceGene]) === targetDecade);
  return {
    selection: {...parts.defaults, promoter: match?.id ?? 'native'},
    guidance: {
      target_tpm: targetTpm,
      method: match ? 'same_decade_endogenous_proxy' : 'native_fallback',
      reference_gene: match?.referenceGene ?? null,
      reference_tpm: match ? stats.promoterReferenceTpm[match.referenceGene] : null,
    },
  };
}

export function syntheticDesign(gene, config, overrides) {
  const stock = gene.designs.synthetic;
  if (!stock || !config) return stock;
  const {selection: defaults, guidance} = syntheticDefaults(gene.gene, config);
  const selection = {...defaults, ...overrides};
  const chosen = Object.fromEntries(syntheticFields.map(field => {
    const part = config.parts[field].find(option => option.id === selection[field]);
    if (!part) throw new Error(`Choose a listed Synthetic ${annotations[field]} element.`);
    return [field, part];
  }));
  const {CDS: cds} = gene.features;
  const native = chosen.promoter.id === 'native';
  const retained = native ? stock.retained : cds;
  const minus = gene.strand === '-';
  const low = cds[0][0];
  const high = cds.at(-1)[1];
  const nativePromoterSpans = stock.retained.flatMap(([start, end]) => {
    const span = minus ? [Math.max(start, high), end] : [start, Math.min(end, low)];
    return span[0] < span[1] ? [span] : [];
  });
  const front = ['promoter', 'utr5', 'adapter'].filter(field => chosen[field].sequence);
  const groups = minus ? [[low, 1, ['utr3']], [high, 0, front.reverse()]] : [[low, 1, front], [high, 0, ['utr3']]];
  const events = Object.fromEntries(groups.map(([anchor, order, fields]) => [anchor, fields.map((field, index) => {
    const part = chosen[field];
    const sequence = minus ? [...part.sequence].reverse().map(base => complement[base]).join('') : part.sequence;
    return {
      kind: 'synthetic', gene: gene.gene, transcript: gene.transcript, strand: gene.strand,
      annotation: `${annotations[field]} ${part.id}`, sequence, source: part.source ?? null,
      field, partId: part.id, partName: part.name,
      source_start: anchor, source_end: anchor, order: [order, gene.gene, index],
    };
  })]));
  const selections = Object.fromEntries(syntheticFields.map(field => {
    const {id, name, bp, source, source_detail} = chosen[field];
    return [field, {id, name, bp: bp ?? spanLength(nativePromoterSpans), source, source_detail}];
  }));
  const nativeBp = spanLength(retained);
  const addedBp = Object.values(events).flat().reduce((bp, event) => bp + event.sequence.length, 0);
  return {...stock, retained, events, protected: native ? stock.protected : cds, intervals: retained.length,
    nativePromoterSpans, native_bp: nativeBp, added_bp: addedBp, bp: nativeBp + addedBp,
    synthetic_parts: {selections, promoter_default: defaults.promoter, guidance},
  };
}

export function withSyntheticRunTotals(dashboard, config) {
  const run = dashboard.runs.synthetic;
  const bp = run.genes.reduce((total, gene) => total + syntheticDesign(dashboard.genes[gene], config).bp, 0);
  return {...dashboard, syntheticConfig: config, runs: {...dashboard.runs, synthetic: {...run, bp}}};
}
