# Promoter evidence reviewed on 17 December 2026

Promoter defaults use three heuristic strength categories informed by published activity across cell types. The target ranges are Weak 0–<10 TPM, Medium 10–100 TPM and Strong >100 TPM. A value of 10 enters Medium; 100 stays in Medium. Gene TPM determines the category. Actual cassette TPM remains unmeasured.

CMV and EF1α are assigned Strong. PGK1 and UBC are assigned Medium. minCMV is assigned Weak. The GFP comparison reported consistently strong EF1α activity, cell-dependent CMV activity, and relatively low PGK and UBC output in its assay. Its PGK construct was murine. The new dashboard default uses the human PGK SSI-1 variant, which was measured separately in human T cells. [Qin et al., 2010](https://doi.org/10.1371/journal.pone.0010611) · [PGK SSI-1 experiments](https://patents.google.com/patent/WO2025096560A1/en#:~:text=Example%203%3A%20Improved)

## What the measurements establish

| Dashboard part | Length | Published evidence | Implication for assignment |
| --- | ---: | --- | --- |
| Native | 500 bp before edits | HAP1 RNA-seq measures the endogenous gene in its original genomic context. [GSE111272](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE111272) | Manual choice; fallback when gene TPM is unavailable. |
| CMV | 508 bp | pEGFP-N1 immediate-early enhancer and promoter, GenBank U55762.1 bases 61–568. A pEGFP-N1-derived CMV promoter gave high GFP output in some cell types. [Sequence](https://www.ncbi.nlm.nih.gov/nuccore/U55762.1) · [Qin et al.](https://doi.org/10.1371/journal.pone.0010611) | Strong default. |
| EF1α | 1,179 bp | pEF-DEST51 EF1α promoter including intron A, annotated bases 475–1653. Human EF1α gave consistently high GFP output in the comparison. [Vector map](https://www.snapgene.com/plasmids/gateway_cloning_vectors/pEF-DEST51) · [Qin et al.](https://doi.org/10.1371/journal.pone.0010611) | Strong option. |
| PGK1 | 266 bp | Human PGK SSI-1, SEQ ID NO:35. The fragment matches hg38 chrX:78,104,069–78,104,334. Example 3 reports surface expression in human T cells. [Sequence and experiments](https://patentimages.storage.googleapis.com/72/f6/23/3822af4b85c929/WO2025096560A1.pdf#page=33) | Medium default. |
| UBC | 1,210 bp | Invitrogen pLenti6/UbC/V5-DEST, annotated bases 1803–3012. Human UBC constructs showed broad activity in mice and lower relative output in a GFP comparison. [Vector map](https://www.snapgene.com/plasmids/gateway_cloning_vectors/pLenti6_UbC_V5-DEST) · [Schorpp et al.](https://doi.org/10.1093/nar/24.9.1787) · [Qin et al.](https://doi.org/10.1371/journal.pone.0010611) | Medium option. |
| minCMV | 59 bp | Ede et al. measured basal and induced output for this minimal promoter. [Core promoter assays](https://doi.org/10.1021/acssynbio.5b00266) · [Table S1 sequence](https://s3-eu-west-1.amazonaws.com/pstorage-acs-6854636/4787809/sb5b00266_si_001.pdf#page=4) | Weak default. |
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
| SOD1 | 195.62 | Strong | CMV | 508 |
| GART | 136.83 | Strong | CMV | 508 |
| YBEY | 22.86 | Medium | PGK1 | 266 |
| CHAF1B | 21.42 | Medium | PGK1 | 266 |
| HLCS | 8.77 | Weak | minCMV | 59 |
| URB1 | 6.23 | Weak | minCMV | 59 |

The promoter dropdown preserves manual selection. The displayed sequence and ZIP follow that selection. The manifest stores the endogenous TPM target, category thresholds, default promoter, the selected part's category and evidence, and an explicit null cassette TPM.
