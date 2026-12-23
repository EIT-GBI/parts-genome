import {syntheticDesign} from './synthetic.mjs?v=synthetic-intron-flanks';
import {watermarkGene, watermarkVersion} from './watermark.mjs?v=coding-watermark-v2';
import {mergeSpans} from './segments.mjs?v=synthetic-intron-flanks';
import {coreUtrSpans} from './core-introns.mjs?v=core-variants';

export {mergeSpans};

const clipped = (spans, start, end) => mergeSpans(spans.map(([a, b]) => [Math.max(a, start), Math.min(b, end)]));
const lengthOf = spans => spans.reduce((total, [a, b]) => total + b - a, 0);

function trimUtr3(retained, gene, bounds, bp) {
  const utr = gene.features['3′ UTR'];
  if (!utr.length || !Number.isInteger(bp) || bp < 0 || bp > lengthOf(utr)) {
    throw new Error('Choose a retained 3′ UTR length within the annotated transcript.');
  }
  const [low, high] = bounds;
  const starts = [low, ...utr.map(([, end]) => end)];
  const ends = [...utr.map(([start]) => start), high];
  const outside = starts.flatMap((start, index) => clipped(retained, start, ends[index]));
  const minus = gene.strand === '-';
  for (const [start, end] of minus ? [...utr].reverse() : utr) {
    const keep = Math.min(bp, end - start);
    if (!keep) break;
    outside.push(minus ? [end - keep, end] : [start, start + keep]);
    bp -= keep;
  }
  return mergeSpans(outside);
}

function counts(design) {
  const native = lengthOf(design.retained);
  const added = Object.values(design.events).flat().reduce((total, event) => total + event.sequence.length, 0);
  return {native_bp: native, added_bp: added, bp: native + added, intervals: design.retained.length};
}

const enhancerPaddingBp = 100;

export function withIntermediateDesign(gene) {
  const base = gene.designs['regulatory-aware'];
  const [low, high] = base.bounds;
  const excludedEnhancers = mergeSpans(gene.features.rE2G.map(([start, end]) =>
    [Math.max(low, start - enhancerPaddingBp), Math.min(high, end + enhancerPaddingBp)]));
  const edits = excludedEnhancers.map(([start, end]) => ({action: 'remove', start: start + 1, end}));
  const intermediate = {...refineDesign(gene, 'regulatory-aware', edits, base), excludedEnhancers};
  return {...gene, designs: {...gene.designs, intermediate}};
}

export function withIntermediateRunTotals(dashboard) {
  const run = dashboard.runs['intermediate-sod1'];
  const genes = {...dashboard.genes};
  let bp = 0;
  for (const gene of run.genes) {
    genes[gene] = withIntermediateDesign(genes[gene]);
    bp += genes[gene].designs.intermediate.bp;
  }
  return {...dashboard, genes, runs: {...dashboard.runs, 'intermediate-sod1': {...run, bp}}};
}

export function refineDesign(gene, strategy, edits, design = gene.designs[strategy]) {
  if (!design) throw new Error('This gene is outside the selected strategy.');
  if (!Array.isArray(edits) || edits.length > 200) throw new Error('Submit up to 200 interval changes.');
  if (strategy === 'native' && edits.length) throw new Error('Native uses the full contiguous reference locus.');
  let retained = design.retained;
  const [low, high] = design.bounds;

  function interval(start, end) {
    if (!Number.isInteger(start) || !Number.isInteger(end) || start <= low || end < start || end > high) {
      throw new Error('Choose an interval within the selected locus.');
    }
    return [start - 1, end];
  }

  for (const edit of edits) {
    if (!edit || typeof edit !== 'object') throw new Error('Choose an interval and an action.');
    if (edit.action === 'utr3') {
      if (strategy === 'core-full-utr') throw new Error('Core Full UTR keeps the full 5′ and 3′ UTRs.');
      if (strategy !== 'core') throw new Error('3′ UTR cutoff adjustment is available for Core.');
      retained = trimUtr3(retained, gene, design.bounds, edit.bp);
      continue;
    }
    const [start, end] = interval(edit.start, edit.end);
    switch (edit.action) {
      case 'retain':
        retained = mergeSpans([...retained, [start, end]]);
        break;
      case 'remove':
        retained = mergeSpans([...clipped(retained, low, start), ...clipped(retained, end, high)]);
        break;
      case 'resize': {
        const [fromStart, fromEnd] = interval(edit.from_start, edit.from_end);
        if (!retained.some(([a, b]) => a <= fromStart && fromEnd <= b)) {
          throw new Error('The original segment must be fully retained before resizing.');
        }
        if (start >= fromEnd || fromStart >= end) {
          throw new Error('The resized interval must overlap the original segment.');
        }
        retained = mergeSpans([...clipped(retained, low, fromStart), [start, end], ...clipped(retained, fromEnd, high)]);
        break;
      }
      default:
        throw new Error('Choose Retain, Remove or Resize segment.');
    }
  }

  if (strategy === 'core-full-utr' && coreUtrSpans(gene).some(([start, end]) =>
    !retained.some(([left, right]) => left <= start && end <= right))) {
    throw new Error('Core Full UTR keeps the full 5′ and 3′ UTRs.');
  }
  if (strategy === 'intermediate' && design.excludedEnhancers.some(([start, end]) =>
    retained.some(([left, right]) => left < end && start < right))) {
    throw new Error('Intermediate excludes rE2G enhancers and their padding.');
  }
  if (!retained.length) throw new Error('Keep at least one native base in the draft.');
  for (const anchor of Object.keys(design.events).map(Number)) {
    if (!retained.some(([a, b]) => a <= anchor && anchor <= b)) {
      throw new Error(`Keep native sequence next to the synthetic insertion at hg38 boundary ${anchor.toLocaleString('en-GB')}.`);
    }
  }
  const updated = {...design, retained};
  if (edits.length && design.synthetic_parts?.selections.promoter.id === 'native') {
    const {selections} = design.synthetic_parts;
    const bp = lengthOf(design.nativePromoterSpans.flatMap(([start, end]) => clipped(retained, start, end)));
    updated.synthetic_parts = {...design.synthetic_parts, selections: {...selections, promoter: {...selections.promoter, bp}}};
  }
  return {...updated, ...counts(updated)};
}

const compareText = (a, b) => a < b ? -1 : Number(a > b);

export function assemblyComponents(design) {
  const anchors = Object.keys(design.events).map(Number).sort((a, b) => a - b);
  const components = [];
  const inserted = new Set();
  let offset = 0;

  function append(kind, sourceStart, sourceEnd, event) {
    const length = event ? event.sequence.length : sourceEnd - sourceStart;
    if (!length) return;
    components.push({kind, sourceStart, sourceEnd, start: offset, end: offset + length, event});
    offset += length;
  }

  for (const [start, end] of design.retained) {
    let cursor = start;
    for (const anchor of anchors) {
      if (anchor < cursor || anchor > end || inserted.has(anchor)) continue;
      append('native', cursor, anchor);
      const events = [...design.events[anchor]].sort((a, b) =>
        a.order[0] - b.order[0] || compareText(a.order[1], b.order[1]) || a.order[2] - b.order[2]);
      for (const event of events) append('synthetic', anchor, anchor, event);
      inserted.add(anchor);
      cursor = anchor;
    }
    append('native', cursor, end);
  }
  if (inserted.size !== anchors.length) throw new Error('A synthetic insertion lies outside the retained sequence.');
  return components;
}

async function sha256(value) {
  const hash = await crypto.subtle.digest('SHA-256', new TextEncoder().encode(value));
  return [...new Uint8Array(hash)].map(byte => byte.toString(16).padStart(2, '0')).join('');
}

const strategyCodes = {
  core: 'C', 'core-full-utr': 'CF', 'regulatory-aware': 'RA', intermediate: 'IM',
  inclusive: 'I', native: 'N', 'miniec-v3': 'M3', synthetic: 'S',
};

export function sequenceRecordId(name, strategy, geneCount) {
  return `${name}_${strategyCodes[strategy]}${geneCount}`;
}

export async function assembleGene(gene, strategy, design, readReference, watermark, geneCount = 1) {
  const contig = sequenceRecordId(gene.gene, strategy, geneCount);
  const components = assemblyComponents(design);
  const dna = [], bed = [], mapping = [];
  for (const {kind, sourceStart, sourceEnd, start, end, event} of components) {
    const label = event?.annotation ?? 'Retained reference';
    mapping.push([contig, start, end, kind, 'chr21', sourceStart, sourceEnd, label]);
    bed.push([contig, start, end, label.replaceAll(' ', '_'), 0, gene.strand]);
    if (event) {
      dna.push(event.sequence);
      continue;
    }
    dna.push((await readReference(sourceStart, sourceEnd)).toUpperCase());
    for (const [annotation, spans] of Object.entries(gene.features)) {
      if (annotation === 'ATAC' && strategy !== 'inclusive') continue;
      for (const [a, b] of clipped(spans, sourceStart, sourceEnd)) {
        bed.push([contig, start + a - sourceStart, start + b - sourceStart, annotation.replaceAll(' ', '_'), 0, gene.strand]);
      }
    }
  }
  const reference = dna.join('');
  if (reference.length !== design.bp || /[^ACGTN]/.test(reference)) throw new Error(`${contig} failed sequence validation.`);
  let marks;
  const {coding = true, noncoding = false} = watermark ?? {};
  if (watermark && (coding || noncoding)) {
    const randomId = (await sha256(JSON.stringify([
      watermarkVersion, watermark.seed, watermark.run, gene.gene, gene.transcript, design.retained,
      await sha256(reference),
    ]))).slice(0, 32);
    const id = coding && noncoding ? randomId : (await sha256(JSON.stringify([randomId, coding, noncoding]))).slice(0, 32);
    marks = watermarkGene(gene, strategy, components, reference, id, {coding, noncoding, randomId});
    for (const mark of marks.markers) {
      bed.push([contig, mark.start, mark.end, `Watermark_${mark.kind}`, 0, '.']);
    }
  }
  const sequence = marks?.sequence ?? reference;
  const lines = sequence.match(/.{1,80}/g) ?? [];
  const fasta = `>${contig}\n${lines.join('\n')}\n`;
  const manifest = {
    contig, gene: gene.gene, transcript: gene.transcript, strategy, strand: gene.strand,
    retained: design.retained, toronto_score: gene.fitness, ambiguous_bp: (sequence.match(/N/g) ?? []).length,
    sha256: await sha256(sequence), ...counts(design),
  };
  if (gene.atacWindow && strategy === 'inclusive') manifest.atac_search_window_hg38 = gene.atacWindow;
  if (strategy === 'intermediate') manifest.excluded_enhancers_hg38 = design.excludedEnhancers;
  if (marks) manifest.watermark = marks.summary;
  if (design.synthetic_parts) manifest.synthetic_parts = design.synthetic_parts;
  bed.sort((a, b) => a[1] - b[1] || a[2] - b[2] || compareText(a[3], b[3]));
  return {fasta, bed, mapping, manifest, markers: marks?.markers ?? []};
}

const tsv = rows => rows.map(row => row.join('\t') + '\n').join('');

export async function exportRun(name, run, sources, choices, loadGene, readReference,
  {seed, coding = true, noncoding = false, synthetic} = {}) {
  const watermark = seed !== undefined && (coding || noncoding)
    ? {seed, coding, noncoding, run: run.watermark_namespace ?? name} : undefined;
  const genes = await Promise.all(run.genes.map(async symbol => {
    const {transcript, edits = [], parts} = choices[symbol] ?? {};
    const gene = await loadGene(symbol, transcript);
    const design = run.strategy === 'synthetic' ? syntheticDesign(gene, synthetic, parts) : gene.designs[run.strategy];
    const refined = refineDesign(gene, run.strategy, edits, design);
    return assembleGene(gene, run.strategy, refined, readReference, watermark, run.genes.length);
  }));
  const manifestSources = {...sources};
  if (run.strategy !== 'inclusive') delete manifestSources.atac;
  if (run.strategy === 'synthetic' && synthetic) {
    manifestSources.synthetic_parts = {hap1_tpm: synthetic.stats.hap1Source,
      expression: 'Gene TPM selects a qualitative promoter strength category. The category ranges are heuristic design targets; cassette TPM remains unmeasured.',
      promoter_categories: synthetic.parts.promoterCategories,
      promoter_review: synthetic.parts.promoterReview};
  }
  const manifest = {
    sequences: genes.map(gene => gene.manifest), edits: choices, sources: manifestSources,
    coordinates: 'BED and mapping intervals are zero-based, half-open. Genomic interval edits are 1-based, inclusive.',
    orientation: 'hg38 reference forward. Each FASTA record contains one gene design.',
  };
  const columns = ['contig','start','end','kind','hg38_chrom','hg38_start','hg38_end','annotation'];
  if (watermark) manifest.watermark = {version: watermarkVersion, seed, coding, noncoding};
  const files = {
    [`${name}.fa`]: genes.map(gene => gene.fasta).join(''),
    [`${name}.bed`]: tsv(genes.flatMap(gene => gene.bed)),
    [`${name}.mapping.tsv`]: tsv([columns,...genes.flatMap(gene => gene.mapping)]),
    'manifest.json': JSON.stringify(manifest, null, 2) + '\n',
  };
  if (watermark) {
    const columns = ['contig', 'watermark_id', 'kind', 'feature', 'start', 'end', 'hg38_chrom', 'hg38_start', 'hg38_end',
      'hg38_chunk_start', 'hg38_chunk_end', 'substitution_offsets', 'signature_start', 'signature_end',
      'reference_signature', 'watermarked_signature'];
    files['watermark.tsv'] = tsv([columns, ...genes.flatMap(({manifest, markers}) => markers.map(mark => [
      manifest.contig, manifest.watermark.id, mark.kind, mark.label, mark.start, mark.end, 'chr21', mark.hg38Start,
      mark.hg38End, ...(mark.segment ?? ['', '']), mark.sites.join(','), mark.signatureStart, mark.signatureEnd,
      mark.referenceSignature, mark.signature,
    ]))]);
  }
  return files;
}
