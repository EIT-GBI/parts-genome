import {assembleGene, sequenceRecordId} from './design.mjs?v=short-fasta';

export const defaultNativeFlank = 10000;

function locusBounds(gene) {
  const features = [...gene.features.Exon, ...gene.features.Promoter, ...gene.features.rE2G];
  return [Math.min(...features.map(([start]) => start)), Math.max(...features.map(([, end]) => end))];
}

export function nativeFlankLimit(genes, region) {
  const loci = genes.map(locusBounds).sort((a, b) => a[0] - b[0]);
  const gaps = loci.slice(1).map(([start], index) => start - loci[index][1]);
  return Math.max(0, Math.min(region.end - region.start, ...gaps.map(bp => Math.floor(bp / 2))));
}

export function nativeDesign(gene, region, flank = defaultNativeFlank) {
  const [start, end] = locusBounds(gene);
  const bounds = [Math.max(region.start, start - flank), Math.min(region.end, end + flank)];
  const bp = bounds[1] - bounds[0];
  return {bounds, retained: [bounds], events: {}, native_bp: bp, added_bp: 0, bp, intervals: 1};
}

const tsv = rows => rows.map(row => row.join('\t') + '\n').join('');

export async function exportNativeRun(run, sources, genes, readReference, flank = defaultNativeFlank) {
  const {region, re2g} = sources;
  if (!Number.isInteger(flank) || flank < 0 || flank > nativeFlankLimit(genes, region)) {
    throw new Error('Choose a flank within the allowed range for this Native run.');
  }
  const name = genes.length === 1 ? genes[0].gene : region.chrom;
  const contig = sequenceRecordId(name, 'native', genes.length);
  const parts = await Promise.all(genes.map(gene =>
    assembleGene(gene, 'native', nativeDesign(gene, region, flank), readReference)));
  const dna = [], bed = [], mapping = [], loci = [];
  let offset = 0;
  for (const part of parts) {
    const {gene, transcript, strand, retained: [[start, end]], bp, ambiguous_bp, sha256} = part.manifest;
    const next = offset + bp;
    dna.push(part.fasta.slice(part.fasta.indexOf('\n') + 1).replaceAll('\n', ''));
    for (const [, a, b, label, score] of part.bed) {
      bed.push([contig, offset + a, offset + b, label === 'Retained_reference' ? `${gene}_locus` : `${gene}_${label}`, score, strand]);
    }
    mapping.push([contig, offset, next, 'native', region.chrom, start, end, gene]);
    loci.push({gene, transcript, strand, start: offset, end: next, hg38: [start, end], bp, ambiguous_bp, sha256});
    offset = next;
  }
  const sequence = dna.join('');
  const digest = await crypto.subtle.digest('SHA-256', new TextEncoder().encode(sequence));
  const sha256 = [...new Uint8Array(digest)].map(byte => byte.toString(16).padStart(2, '0')).join('');
  const manifest = {
    sequences: [{contig, strategy: 'native', bp: offset, native_bp: offset, added_bp: 0, intervals: loci.length,
      retained: loci.map(locus => locus.hg38), ambiguous_bp: loci.reduce((sum, locus) => sum + locus.ambiguous_bp, 0), sha256}],
    flank_bp_per_end: flank, loci, edits: {}, sources: {region, re2g, reference: run.reference},
    coordinates: 'BED and mapping intervals are zero-based and half-open.',
    orientation: 'Each locus is in hg38 reference-forward orientation. The FASTA concatenates the loci in the listed gene order.',
  };
  return {
    'native.fa': `>${contig}\n${sequence.match(/.{1,80}/g).join('\n')}\n`,
    'native.bed': tsv(bed),
    'native.mapping.tsv': tsv([['contig', 'start', 'end', 'kind', 'hg38_chrom', 'hg38_start', 'hg38_end', 'annotation'], ...mapping]),
    'manifest.json': JSON.stringify(manifest, null, 2) + '\n',
  };
}
