# Promoter evidence reviewed on 15 December 2026

Promoter defaults use three heuristic strength categories informed by published activity across cell types. The target ranges are Weak 0–<10 TPM, Medium 10–100 TPM and Strong >100 TPM. A value of 10 enters Medium; 100 stays in Medium. Gene TPM determines the category. Actual cassette TPM remains unmeasured.

minP is assigned Weak because of its low basal activity. SCP1 is assigned Medium for its elevated basal activity as a compact core promoter; a reporter comparison places it above minP and miniCMV and below EFS. JeT is assigned Strong because its parent promoter drives high constitutive reporter activity. These assignments are design choices that use the literature qualitatively. [Basal promoter comparison](https://pmc.ncbi.nlm.nih.gov/articles/PMC13383607/) · [JeT study](https://pubmed.ncbi.nlm.nih.gov/12384282/)

## Why the PGK1 option is 500 bp

The dashboard used a fixed 500 bp window immediately upstream of the hg38 MANE Select PGK1 transcription start. That length came from the extraction rule. Its activity was inferred from endogenous PGK1 RNA-seq expression. This inference has been removed from automatic selection.

Native promoter constructs can include several hundred bases of regulatory sequence. The deposited [p5E-hPGK insert is 516 bp](https://www.addgene.org/82579/). The dashboard retains its existing sequence as the explicitly labelled **PGK1 upstream window**, with exact-fragment activity recorded as unmeasured. Its sequence and length are unchanged.

## What the measurements establish

| Dashboard part | Length | Published evidence | Implication for assignment |
| --- | ---: | --- | --- |
| Native | 500 bp before edits | HAP1 RNA-seq measures the endogenous gene in its original genomic context. [GSE111272](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE111272) | Manual choice; fallback when gene TPM is unavailable. |
| PGK1 upstream window | 500 bp | Sequence extracted from hg38. The published 516 bp hPGK insert is a separate construct. [Addgene 82579](https://www.addgene.org/82579/) | Exact-fragment expression remains unmeasured. |
| minP | 31 bp | Promega reports low basal activity for its TATA-based pGL4 minimal promoter, used with upstream response elements in luciferase assays. [TM259](https://worldwide.promega.com/-/media/files/resources/protocols/technical-manuals/0/pgl4-luciferase-reporter-vectors-protocol.pdf) | Weak design category. |
| JeT variant | 187 bp | The original approximately 200 bp JeT promoter was tested with GFP and SEAP reporters. Its randomized library spanned about tenfold activity. The installed 187 bp version is patent SEQ ID NO:8; the parent results have different sequence and assay contexts. [Tornøe et al., 2002](https://doi.org/10.1016/S0378-1119(02)00878-8) · [Variant sequence](https://patents.google.com/patent/US10016514B2/en) | Strong design category, informed by parent JeT activity. |
| SCP1 | 81 bp | The original study established strong core-promoter activity. The sequence-matched pMZ313 study reports mKate2 fluorescence with an AHR:ARNT enhancer in HeLa, HaCaT and HEK293T. [Juven-Gershon et al., 2006](https://doi.org/10.1038/nmeth937) · [Zaitsev-Chaikovsky et al., 2026, Tables 1–2](https://doi.org/10.1093/nar/gkag1052) | Medium design category, informed by basal reporter activity. |

The PARM study has measured native-promoter data in HAP1. Its synthetic 70 bp and 232 bp libraries were assayed in K562 and HepG2 with log₂ RNA/DNA activity. These measurements support activity comparisons within their assay contexts. They provide insufficient calibration for assigning the six HAP1 cassettes to absolute TPM bands. [Barbadilla-Martínez et al., 2026](https://doi.org/10.1038/s41586-025-10093-z) · [GSE301246](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE301246)

Promoter strength also varies with the host cell and construct. A constitutive-promoter comparison demonstrated substantial cell-dependent variation, especially for CMV. Transgene copy number, integration site and RNA processing/stability additionally enter the relationship between promoter activity and steady-state RNA abundance. [Qin et al., 2010](https://doi.org/10.1371/journal.pone.0010611) · [Ede et al., 2016](https://doi.org/10.1021/acssynbio.5b00266)

## Gene assignments

These TPM values are the dashboard's means for three HAP1 controls. They describe the endogenous genes and select each default promoter's design category.

| Gene | HAP1 gene TPM | Category | Default | Promoter bp |
| --- | ---: | --- | --- | ---: |
| SOD1 | 195.62 | Strong | JeT variant | 187 |
| GART | 136.83 | Strong | JeT variant | 187 |
| YBEY | 22.86 | Medium | SCP1 | 81 |
| CHAF1B | 21.42 | Medium | SCP1 | 81 |
| HLCS | 8.77 | Weak | minP | 31 |
| URB1 | 6.23 | Weak | minP | 31 |

The promoter dropdown preserves manual selection. The displayed sequence and ZIP follow that selection. The manifest stores the endogenous TPM target, category thresholds, default promoter, the selected part's category and evidence, and an explicit null cassette TPM.
