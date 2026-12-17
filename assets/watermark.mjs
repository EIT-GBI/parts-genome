import {partitionSegments} from './segments.mjs';

export const watermarkVersion = 'chr21-v2';
const bases = 'ACGT';
const complement = {A: 'T', C: 'G', G: 'C', T: 'A', N: 'N'};
const referenceTagLength = 31;
const tagChanges = 6;
const cdsRate = 0.01;
const exonFlankBp = 11;

const aminoAcids = 'FFLLSSSSYY**CC*WLLLLPPPPHHQQRRRRIIIMTTTTNNKKSSRRVVVVAAAADDEEGGGG';
const codons = [...'TCAG'].flatMap(first => [...'TCAG'].flatMap(second => [...'TCAG'].map(third => first + second + third)));
const geneticCode = new Map(codons.map((codon, index) => [codon, aminoAcids[index]]));

function seededRandom(id) {
  let [a, b, c, d] = [0, 8, 16, 24].map(offset => Number.parseInt(id.slice(offset, offset + 8), 16));
  if (!(a || b || c || d)) d = 1;
  return size => {
    const value = a ^ (a << 11);
    [a, b, c] = [b, c, d];
    d ^= (d >>> 19) ^ value ^ (value >>> 8);
    return (d >>> 0) % size;
  };
}

function projectCds(gene, components) {
  const positions = [];
  for (const [start, end] of gene.features.CDS) {
    const exon = gene.features.Exon.find(([left, right]) => left <= start && end <= right);
    for (const part of components) {
      if (part.kind !== 'native') continue;
      for (let hg38 = Math.max(start, part.sourceStart); hg38 < Math.min(end, part.sourceEnd); hg38++) {
        positions.push({
          index: part.start + hg38 - part.sourceStart,
          hg38,
          awayFromExonEdge: exon && hg38 >= exon[0] + exonFlankBp && hg38 < exon[1] - exonFlankBp,
        });
      }
    }
  }
  return gene.strand === '-' ? positions.reverse() : positions;
}

function makeCdsMarks(gene, components, reference, sequence, random, markers) {
  const annotated = gene.features.CDS.reduce((sum, [start, end]) => sum + end - start, 0);
  const positions = projectCds(gene, components);
  const target = Math.round(annotated * cdsRate);
  const result = {annotated_bp: annotated, retained_bp: positions.length, target_substitutions: target, substitutions: 0,
    min_exon_flank_bp: exonFlankBp, degenerate_sites: 'fourfold'};
  if (!annotated) return {...result, status: 'cds_absent'};
  if (positions.length !== annotated || components.some(part => part.kind === 'synthetic' &&
      gene.features.CDS.some(([start, end]) => start < part.sourceStart && part.sourceStart < end))) {
    return {...result, status: 'cds_interrupted'};
  }
  const minus = gene.strand === '-';
  const coding = source => positions.map(({index}) => minus ? complement[source[index]] : source[index]).join('');
  const before = coding(reference);
  if (before.length % 3 || /[^ACGT]/.test(before)) return {...result, status: 'cds_unresolved'};
  const translate = value => value.match(/.{3}/g).map(codon => geneticCode.get(codon)).join('');
  const protein = translate(before);
  if (protein.slice(0, -1).includes('*')) return {...result, status: 'cds_unresolved'};

  const candidates = [];
  for (let start = 3; start < before.length - 3; start += 3) {
    const site = positions[start + 2];
    if (!site.awayFromExonEdge) continue;
    const codon = before.slice(start, start + 3);
    const alternatives = [...bases].filter(base =>
      base !== codon[2] && geneticCode.get(codon.slice(0, 2) + base) === geneticCode.get(codon));
    if (alternatives.length === 3) candidates.push({offset: start + 2, site, alternatives});
  }

  const amount = Math.min(target, candidates.length);
  const bin = before.length / amount;
  let next = 0;
  for (let i = 0; i < amount; i++) {
    const center = bin * (i + 0.375 + random(251) / 1000);
    const last = candidates.length - (amount - i);
    while (next < last && Math.abs(candidates[next + 1].offset - center) < Math.abs(candidates[next].offset - center)) next++;
    const {site, alternatives} = candidates[next++];
    const base = alternatives[random(alternatives.length)];
    sequence[site.index] = minus ? complement[base] : base;
    markers.push({kind: 'CDS', label: 'Synonymous CDS', start: site.index, end: site.index + 1,
      hg38Start: site.hg38, hg38End: site.hg38 + 1, sites: [site.index]});
  }
  if (translate(coding(sequence)) !== protein) throw new Error(`${gene.gene} failed watermark translation validation.`);
  return {...result, substitutions: amount, translation_preserved: true, status: amount === target ? 'complete' : 'limited_sites'};
}

function reverseComplement(value) {
  return [...value].reverse().map(base => complement[base]).join('');
}

function containsSignature(value, signature) {
  return value.includes(signature) || value.includes(reverseComplement(signature));
}

function makeTag(part, segment, reference, sequence, random) {
  const {start: lo, end: hi, label} = segment;
  const first = part.start + lo - part.sourceStart;
  const length = hi - lo;
  const midpoint = Math.floor((length - referenceTagLength) / 2);
  const original = sequence.join('');
  for (let shift = 0; shift <= midpoint; shift++) {
    for (const offset of shift ? [midpoint + shift, midpoint - shift] : [midpoint]) {
      const start = first + offset;
      const end = start + referenceTagLength;
      const window = reference.slice(start, end);
      if (/[^ACGT]/.test(window)) continue;
      for (let attempt = 0; attempt < 16; attempt++) {
        const tag = [...window];
        const sites = [];
        for (let i = 0; i < tagChanges; i++) {
          const index = 3 + i * 4 + random(3);
          const alternatives = [...bases].filter(base => base !== tag[index]);
          tag[index] = alternatives[random(alternatives.length)];
          sites.push(start + index);
        }
        const signature = tag.join('');
        if (containsSignature(reference, signature) || containsSignature(original, signature)) continue;
        for (const index of sites) sequence[index] = tag[index - start];
        return {kind: 'noncoding', label, start, end, hg38Start: lo + offset,
          hg38End: lo + offset + referenceTagLength, segment: [lo, hi], sites};
      }
    }
  }
  return undefined;
}

export function watermarkGene(gene, strategy, components, reference, id, {coding = true, noncoding = false, randomId = id} = {}) {
  const sequence = [...reference];
  const random = seededRandom(randomId);
  const markers = [];
  const cds = coding ? makeCdsMarks(gene, components, reference, sequence, random, markers)
    : {status: 'disabled', substitutions: 0};
  const native = components.filter(part => part.kind === 'native');
  const insertions = new Set(components.filter(part => part.kind === 'synthetic').map(part => part.sourceStart));
  const chunks = noncoding
    ? partitionSegments(native.map(part => [part.sourceStart, part.sourceEnd]), gene.features, strategy, insertions)
      .filter(chunk => chunk.category !== 'cds' && chunk.end - chunk.start > 500)
    : [];
  const missed = [];
  for (const chunk of chunks) {
    const part = native.find(({sourceStart, sourceEnd}) => sourceStart <= chunk.start && chunk.end <= sourceEnd);
    const marker = part && makeTag(part, chunk, reference, sequence, random);
    if (marker) markers.push(marker);
    else missed.push({label: chunk.label, hg38_interval: [chunk.start, chunk.end]});
  }
  const marked = sequence.join('');
  const byPosition = markers.sort((a, b) => a.start - b.start).map(marker => {
    const flank = marker.kind === 'CDS' ? 15 : 0;
    const signatureStart = Math.max(0, marker.start - flank);
    const signatureEnd = Math.min(marked.length, marker.end + flank);
    const signature = marked.slice(signatureStart, signatureEnd);
    if (marker.kind === 'noncoding') {
      const first = marked.indexOf(signature);
      if (first !== marker.start || marked.indexOf(signature, first + 1) !== -1 ||
          marked.includes(reverseComplement(signature))) {
        throw new Error(`${gene.gene} has a repeated non-coding sequencing signature.`);
      }
    }
    return {...marker, signatureStart, signatureEnd, signature, referenceSignature: reference.slice(signatureStart, signatureEnd)};
  });
  return {
    sequence: marked, markers: byPosition,
    summary: {
      id, version: watermarkVersion, cds,
      noncoding: {enabled: noncoding, eligible_chunks: chunks.length, tagged_chunks: chunks.length - missed.length, missed},
    },
  };
}

export function watermarkSubstitutions(marker) {
  return marker.sites.map(site => {
    const offset = site - marker.signatureStart;
    return {
      hg38: marker.hg38Start + (site - marker.start),
      from: marker.referenceSignature[offset],
      to: marker.signature[offset],
    };
  });
}
