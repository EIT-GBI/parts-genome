# Parts Genome

Chromosome 21 minimisation designs for 26 coding genes with HAP‑1 Toronto fitness below −0.4 in hg38 chr21:12,000,001–46,709,983. The cohort excludes B3GALT5. [Open the dashboard](https://eit-gbi.github.io/parts-genome/)

The site runs on GitHub Pages. JavaScript handles strategy navigation, isoform selection, segment edits, undo, plotting, and draft FASTA, BED and coordinate-map exports in the browser. Each draft ZIP includes the chosen transcripts, interval changes and sequence checksums. Inclusive includes ATAC-seq peaks measured in wild-type HAP1 cells.

## Native loci

Native uses the same genes and order as MiniECv3. Each continuous hg38 interval includes the selected transcript, all catalogued promoters and all linked HAP-1 rE2G elements. Set **Flank per side (bp)** to extend both ends of each interval. The default is 10,000 bp. The input limit keeps the three loci separate, and the reference bounds cap flanks near the chromosome ends. The export concatenates the three intervals directly, preserving each interval's reference sequence and orientation. The BED, coordinate map and manifest identify the loci in the stitched FASTA. [HAP-1 rE2G catalogue](https://www.encodeproject.org/files/ENCFF144PYR/)

## SOD1 designs

The **1 gene (SOD1)** column has one run for each strategy. Intermediate starts with the Regulatory-aware intervals and excludes the linked rE2G enhancer with its 100 bp padding on either side. The other retained segments follow Regulatory-aware. Each column header's **Download ZIP** button bundles the current designs for that gene count, with one folder per run.

## Core and Synthetic exon junctions

Core, Core Full UTR and Synthetic group consecutive retained exons into blocks under 1,000 bp using the smallest total length of restored intron sequence. At each selected junction, the design retains up to 100 bp from each native intron end. Flanks that meet or overlap retain the entire intron. A single exon of 1,000 bp or longer keeps its full retained sequence in its own block. The plan follows the selected RefSeq isoform.

Core covers the 6-gene set with a full 5′ UTR and the previous truncated 3′ UTR baseline. The retained 3′ UTR length is adjustable. Core Full UTR covers both the 6- and 26-gene sets and retains every annotated 5′ and 3′ UTR interval before computing the intron flank plan. Refinements preserve those intervals in full. Both strategies show the measured FWHM boundary.

## Synthetic elements and gene statistics

Each Synthetic gene and RefSeq isoform can select a promoter, designed 5′ UTR, start adapter and 3′ processing element. The retained segment strip shows the selected parts in FASTA order with their lengths in bp. The FASTA, BED, mapping TSV and manifest reflect the same selections.

Each strategy block displays the current sum across its genes and a stacked bar showing the share of CDS, UTRs and other sequence categories. Hover over a segment for its bp count. Segment edits, Undo, selected isoforms and Synthetic element choices update the totals. Run-specific edits stay with their design. Shared isoform selections update every affected run.

Promoter defaults use the gene's endogenous TPM. URB1 and HLCS default to minCMV (Weak, 0–<10 TPM). YBEY and CHAF1B default to PGK1 (Medium, 10–100 TPM). SOD1 and GART default to CMV (Strong, >100 TPM). The menu also offers EF1α (Strong), UBC (Medium), and the previous promoter options. Cassette TPM remains unmeasured. **Promoter evidence** and the export manifest include fragment sources and assay context. [Evidence review](docs/promoter-evidence.md)

The **PGK1** default uses the reported 266 bp human PGK SSI-1 fragment. The custom 500 bp hg38 fragment remains available as **PGK1 upstream window**. [PGK SSI-1 sequence](https://patentimages.storage.googleapis.com/72/f6/23/3822af4b85c929/WO2025096560A1.pdf#page=33)

The gene stats table uses the port 8064 headers and fitness ranks from the same 216-gene region. The RNA score follows the selected isoform. [HAP‑1 controls](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE111272)

The part catalogue records a sequence source for each element. The promoter menu includes Promega minP, the JeT variant and SCP1. The 5′ UTRs come from published design sequences, and the 3′ processing menu includes the existing SV40 late element and synthetic poly(A). [minP and 3′ processing annotations](https://www.ncbi.nlm.nih.gov/nuccore/DQ904455.1) · [JeT variant](https://patents.google.com/patent/US10016514B2/en) · [SCP1](https://doi.org/10.1093/nar/gkag1052) · [Designed 5′ UTRs](https://doi.org/10.1038/s41467-024-49508-2)

## Sequence watermarking

The fifteen editable runs start with seed `1` and CDS watermarking enabled. Select **Add non-coding watermark** to mark eligible non-coding chunks. Each run has separate CDS and non-coding controls. The seed, run, selected RefSeq accession, retained design and enabled watermark types determine each gene’s watermark. The same inputs recreate the same sequence. Hover over a purple mark to see the original and replacement bases at each affected hg38 position on the forward strand. The gene panel's **Download ZIP** button exports the current run, including its isoforms, edits and watermark settings.

The CDS target is one synonymous single-base change per 100 annotated coding bases, rounded to the nearest base and distributed across the transcript. The exporter uses fourfold-degenerate third codon positions with at least 11 exon bases on each side. It verifies the complete annotated CDS translation and records the achieved count. An interrupted CDS is skipped. When non-coding watermarking is enabled, the exporter targets each retained non-coding block longer than 500 bp for a 31-base sequencing signature with six substitutions. Block annotations follow the selected isoform. The ZIP records the seed, sequence IDs, algorithm version and per-site reference and marked signatures in `manifest.json` and `watermark.tsv`. TSV positions are zero-based on the exported FASTA and hg38.

Match sequencing reads covering a listed site to the expected marked and reference signatures. Published experiments demonstrated synonymous CDS watermarking and found that non-coding marks can affect regulatory activity. Effects on expression, splicing and regulation in this panel remain untested. [CDS proof of concept](https://pmc.ncbi.nlm.nih.gov/articles/PMC2375902/) · [Non-coding experiments](https://pmc.ncbi.nlm.nih.gov/articles/PMC2713970/)

## Data

The packaged snapshot contains seventeen baseline runs, 74 ranked coding RefSeq isoforms, the hg38 reference intervals covered by their designs, and the HAP‑1 RNA-seq display points and cutoff measurements used in the dashboard. The isoform score multiplies the exon–RNA coverage Jaccard index by the fraction of exons with positive coverage. The ranking and strategy plans come from the regional dashboard. The three-gene Regulatory-aware run covers SOD1, CHAF1B and HLCS.

The combined baseline download has one folder per run. Native contains one FASTA record per run. The other strategies contain one FASTA record per gene design. FASTA headers contain short IDs such as `SOD1_C1` for the one-gene Core design and `chr21_N3` for the three-gene stitched Native design. Transcript, strand, strategy and watermark details are recorded in the manifest. BED and coordinate-map files use the same record IDs and zero-based, half-open coordinates. [UCSC hg38 chromosome FASTA](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/chromosomes/)

Inclusive starts with hg38 ChIP-Atlas MACS2 peaks (q < 10⁻⁵) from either of the two wild-type HAP1 C631 replicates in GSE108386. It searches 50 kb on either side of the selected RefSeq transcription start site (TSS), capped at the chromosome bounds. [ATAC replicate 1](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2897141) · [ATAC replicate 2](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM2897142)

Each peak that overlaps the window contributes its in-window portion plus up to 100 bp of in-window padding on each side. Inclusive merges those intervals with the Regulatory-aware baseline, which can extend beyond the ATAC search window. The export manifest records each gene's search window in zero-based, half-open hg38 coordinates and the selected data sources and checksums.

The Inclusive gene view shows **HAP1 ATAC** beneath HAP1 RNA-seq. Coverage is the mean of the two ChIP-Atlas RPM profiles, averaged within genomic bins. Shading marks the called intervals before feature padding. [Replicate 1 coverage](https://chip-atlas.dbcls.jp/data/hg38/eachData/bw/SRX3503170.bw) · [Replicate 2 coverage](https://chip-atlas.dbcls.jp/data/hg38/eachData/bw/SRX3503171.bw)

Use **ATAC sources** and **Add** to combine HAP-1 with 16 optional ENCODE datasets from cell lines, primary T cells and adult tissues. All sources use the same TSS-centred window. Each added source has its own foldable ATAC track with binned fold change over control from the matching ENCODE BigWig and shading for the called peaks. Remove individual sources with their chip buttons. Selecting zero sources gives the Regulatory-aware intervals. Refinements are saved separately for each source combination during the session. See the [ATAC catalogue](data/atac-sources.json) for peak accessions and sample details, and the [K562 signal file](https://www.encodeproject.org/files/ENCFF102ARJ/) for an example of the source signal.

- [UCSC hg38 RefSeq](https://genome.ucsc.edu/cgi-bin/hgTrackUi?db=hg38&g=refSeqComposite)
- [HAP‑1 ENCODE-rE2G links](https://www.encodeproject.org/files/ENCFF144PYR/)
- [Akase et al. MiniECv3](https://doi.org/10.64898/2026.12.04.770914)

## Local preview

With Node.js 20 or later, run `npm start` and open [localhost port 8058](http://127.0.0.1:8058/). `npm start -- 8078 /parts-genome/` previews from a project subpath. The static site uses a local copy of [Plotly.js](https://plotly.com/javascript/) with its [licence](assets/plotly.LICENSE.txt).
