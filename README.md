# Parts Genome

Chromosome 21 minimisation designs for the 27 coding genes with HAP‑1 Toronto fitness below −0.4 in hg38 chr21:12,000,001–46,709,983. [Open the dashboard](https://eit-gbi.github.io/parts-genome/)

The site runs on GitHub Pages. JavaScript handles strategy navigation, isoform selection, segment edits, undo, plotting, and draft FASTA, BED and coordinate-map exports in the browser. Each draft ZIP includes the chosen transcripts, interval changes and sequence checksums. The Core strategy includes the measured 3′ UTR FWHM cutoff and length adjustment. Inclusive includes ATAC-seq peaks measured in wild-type HAP1 cells.

## Core exon junctions

Core groups consecutive retained exons into blocks under 1,000 bp using the smallest total length of restored intron sequence. At each selected junction, Core retains up to 50 bp from both native intron ends. Overlapping flanks retain the entire intron. A single exon of 1,000 bp or longer keeps its full retained sequence in its own block. The plan follows the selected RefSeq isoform.

## Synthetic elements and gene statistics

Each Synthetic gene and RefSeq isoform can select a promoter, designed 5′ UTR, start adapter and 3′ processing element. The retained segment strip shows the selected parts in FASTA order with their lengths in bp. The FASTA, BED, mapping TSV and manifest reflect the same selections.

Each strategy block displays the current sum across its genes. Segment edits, Undo, selected isoforms and Synthetic element choices update the totals. Run-specific edits stay with their design; shared isoform selections update every affected run.

Promoter defaults match gene TPM to three heuristic strength categories using relative activity across cell types. Weak (0–<10 TPM) uses minP, Medium (10–100 TPM) uses SCP1, and Strong (>100 TPM) uses the JeT variant. URB1 and HLCS default to minP; YBEY and CHAF1B to SCP1; SOD1 and GART to JeT. Native remains selectable. Category ranges are design targets, and cassette TPM remains unmeasured. Each promoter includes its assay context and source under **Promoter evidence**, and the export manifest carries the category and evidence. [Evidence review](docs/promoter-evidence.md)

The 500 bp PGK1 option is a custom hg38 upstream window. Its exact-fragment activity remains unmeasured, and its label identifies it as **PGK1 upstream window**. Published hPGK constructs can be this long; the deposited p5E-hPGK insert is 516 bp. [Deposited hPGK](https://www.addgene.org/82579/)

The gene stats table uses the port 8064 headers and fitness ranks from the same 216-gene region. The RNA score follows the selected isoform. [HAP‑1 controls](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE111272)

The part catalogue records a sequence source for each element. The promoter menu includes Promega minP, the JeT variant and SCP1. The 5′ UTRs come from published design sequences, and the 3′ processing menu includes the existing SV40 late element and synthetic poly(A). [minP and 3′ processing annotations](https://www.ncbi.nlm.nih.gov/nuccore/DQ904455.1) · [JeT variant](https://patents.google.com/patent/US10016514B2/en) · [SCP1](https://doi.org/10.1093/nar/gkag1052) · [Designed 5′ UTRs](https://doi.org/10.1038/s41467-024-49508-2)

## Sequence watermarking

The six editable runs start with seed `1` and CDS watermarking enabled. Select **Add non-coding watermark** to mark eligible non-coding chunks. Each run has separate CDS and non-coding controls. The seed, run, selected RefSeq accession, retained design and enabled watermark types determine each gene’s watermark. The same inputs recreate the same sequence. Hover over a purple mark to see the original and replacement bases at each affected hg38 position on the forward strand. **Download ZIP** exports the current run, including its isoforms, edits and watermark settings.

The CDS target is one synonymous single-base change per 100 annotated coding bases, rounded to the nearest base and distributed across the transcript. The exporter verifies the complete annotated CDS translation and records the achieved count. An interrupted CDS is skipped. When non-coding watermarking is enabled, the exporter targets each retained non-coding block longer than 500 bp for a 31-base sequencing signature with six substitutions. Block annotations follow the selected isoform. The ZIP records the seed, sequence IDs and per-site reference and marked signatures in `manifest.json` and `watermark.tsv`. TSV positions are zero-based on the exported FASTA and hg38.

Match sequencing reads covering a listed site to the expected marked and reference signatures. Published experiments demonstrated synonymous CDS watermarking and found that non-coding marks can affect regulatory activity. Effects on expression, splicing and regulation in this panel remain untested. [CDS proof of concept](https://pmc.ncbi.nlm.nih.gov/articles/PMC2375902/) · [Non-coding experiments](https://pmc.ncbi.nlm.nih.gov/articles/PMC2713970/)

## Data

The packaged snapshot contains seven baseline runs, 82 ranked coding RefSeq isoforms, the hg38 reference intervals covered by their designs, and the HAP‑1 RNA-seq display points and cutoff measurements used in the dashboard. The isoform score multiplies the exon–RNA coverage Jaccard index by the fraction of exons with positive coverage. The ranking and strategy plans were generated from the regional dashboard's fixed 27-gene cohort.

The combined baseline download has one folder per run. Native contains one unmodified **34,709,983 bp** reference record for chr21:12,000,001–46,709,983, including inter-element sequence and the ambiguous bases present in hg38. Its gene links open inspection views for the original loci. The other runs contain one FASTA record per gene design. BED and coordinate-map intervals are zero-based and half-open on the exported record. [UCSC hg38 chromosome FASTA](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/)

Inclusive starts with hg38 ChIP-Atlas MACS2 peaks (q < 10⁻⁵) from either of the two wild-type HAP1 C631 replicates in GSE108386. Each called peak that intersects the selected isoform's original locus is kept in full, with 100 bp on each side, and merged with the Regulatory-aware intervals. The export manifest records the selected source files and their SHA-256 checksums. [Replicate 1](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2897141) · [Replicate 2](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2897142) · [ChIP-Atlas processing](https://pmc.ncbi.nlm.nih.gov/articles/PMC9252733/)

The Inclusive gene view shows **HAP1 ATAC** beneath HAP1 RNA-seq. Coverage is the mean of the two ChIP-Atlas RPM profiles, averaged within genomic bins. Shading marks the called intervals before feature padding. [Replicate 1 coverage](https://chip-atlas.dbcls.jp/data/hg38/eachData/bw/SRX3503170.bw) · [Replicate 2 coverage](https://chip-atlas.dbcls.jp/data/hg38/eachData/bw/SRX3503171.bw)

Use **ATAC sources** and **Add** to combine HAP-1 with 16 optional ENCODE datasets from cell lines, primary T cells and adult tissues. Each added source has its own foldable ATAC track with binned fold change over control from the matching ENCODE BigWig and shading for the called peaks. Remove individual sources with their chip buttons. Selecting zero sources gives the Regulatory-aware intervals. Refinements are saved separately for each source combination during the session. See the [ATAC catalogue](data/atac-sources.json) for peak accessions and sample details, and the [K562 signal file](https://www.encodeproject.org/files/ENCFF102ARJ/) for an example of the source signal.

- [UCSC hg38 RefSeq](https://genome.ucsc.edu/cgi-bin/hgTrackUi?db=hg38&g=refSeqComposite)
- [HAP‑1 ENCODE-rE2G links](https://www.encodeproject.org/files/ENCFF144PYR/)
- [Akase et al. MiniECv3](https://doi.org/10.64898/2026.12.04.770914)

## Local preview

With Node.js 20 or later, run `npm start` and open [localhost port 8058](http://127.0.0.1:8058/). `npm start -- 8078 /parts-genome/` previews from a project subpath. The static site uses a local copy of [Plotly.js](https://plotly.com/javascript/) with its [licence](assets/plotly.LICENSE.txt).
