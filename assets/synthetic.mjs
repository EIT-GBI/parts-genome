import {retainIntronFlanks} from './core-introns.mjs?v=synthetic-intron-flanks';

export const syntheticFields = ['promoter', 'utr5', 'adapter', 'utr3'];
const complement = {A: 'T', C: 'G', G: 'C', T: 'A'};
const annotations = {
  promoter: 'Synthetic promoter',
  utr5: 'Designed 5UTR',
  adapter: 'Start adapter',
  utr3: '3prime processing',
};
const spanLength = spans => spans.reduce((bp, [start, end]) => bp + end - start, 0);

export function promoterCategory(tpm) {
  if (!Number.isFinite(tpm) || tpm < 0) return null;
  return tpm < 10 ? 'weak' : tpm <= 100 ? 'medium' : 'strong';
}

export function syntheticDefaults(gene, {parts, stats}) {
  const targetTpm = stats.genes[gene]?.tpm ?? null;
  const category = promoterCategory(targetTpm);
  const band = parts.promoterCategories[category];
  const promoter = band?.default_promoter ?? 'native';
  return {
    selection: {...parts.defaults, promoter},
    guidance: {
      target_tpm: targetTpm,
      target_category: category,
      target_tpm_range: band?.target_tpm_range ?? null,
      method: band ? 'literature_strength_category' : 'native_missing_tpm',
      evidence_policy: 'qualitative_cross_cell_category_matching',
      matched_promoter: band ? promoter : null,
      cassette_tpm: null,
      reason: 'Qualitative literature strength categories are matched to gene TPM. The TPM ranges are design targets; cassette TPM remains unmeasured.',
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
  const retained = retainIntronFlanks(native ? stock.retained : cds, gene.features.Exon);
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
    const {id, name, bp, source, source_detail, expression_evidence, strength_category, category_basis} = chosen[field];
    return [field, {id, name, bp: bp ?? spanLength(nativePromoterSpans), source, source_detail,
      expression_evidence, strength_category, category_basis}];
  }));
  const nativeBp = spanLength(retained);
  const addedBp = Object.values(events).flat().reduce((bp, event) => bp + event.sequence.length, 0);
  return {...stock, retained, events, protected: native ? stock.protected : cds, intervals: retained.length,
    nativePromoterSpans, native_bp: nativeBp, added_bp: addedBp, bp: nativeBp + addedBp,
    synthetic_parts: {selections, promoter_default: defaults.promoter, guidance},
  };
}

export function withSyntheticRunTotals(dashboard, config) {
  const runs = Object.fromEntries(Object.entries(dashboard.runs).map(([name, run]) => [name, run.strategy === 'synthetic'
    ? {...run, bp: run.genes.reduce((total, gene) => total + syntheticDesign(dashboard.genes[gene], config).bp, 0)}
    : run]));
  return {...dashboard, syntheticConfig: config, runs};
}
