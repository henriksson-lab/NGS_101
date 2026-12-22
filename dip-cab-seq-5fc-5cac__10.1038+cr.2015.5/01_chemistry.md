# DIP-CAB-seq: 2015 5fC / 5caC channels

Lu et al., *Base-resolution maps of 5-formylcytosine and 5-carboxylcytosine reveal genome-wide DNA demethylation dynamics*, Cell Research (2015), DOI[10.1038/cr.2015.5](https://doi.org/10.1038/cr.2015.5).

Private incomplete operational graph: `tools/chem.py`. The5fC and5caC channels are branches of this protocol, not separate entries. The2021 same-acronym5hmC/deamination assay is distinct and not used as evidence here.

## Bounded source scope

🟢 Exact published supplement, `source_pdf_49222db245fceaa530e3.pdf.txt`, printed title/authors1–17; Methods20–32,62–114,164–181; FigS1A223–227. Mandatory final-bundle scraper returned14candidates in one file; actual source lines were read. Oligos there serve dot-blot, spike-in/qPCR and Sanger validation, not an asserted NGS adapter inventory. No complete irrelevance or missing-sequence audit is claimed.

The official publisher `cr20155.html` is a free-account preview, not a full chemistry article. Its direct published SI link was retrieved by the standard fetcher. The articlePDF returned HTML; EuropePMC XML returned500, PMC page is in challenge cooldown, and official PMCCloud returned no usable file. These are actual route outcomes, not proof the article is universally unavailable. The capped source investigation is closed after the preview and published SI. Full main reading remains blocked; the positive SI chemistry supports the private model.

## Actual source preparation

🟢 Start with100µg sonicated Tdgfl/fl or Tdg−/− mESC genomic DNA, average400bp, in four parallel5fC or5caC IP reactions. The SI explicitly adopts the IP method above: antibody4°C4h in phosphate/NaCl/Triton buffer, prewashed ProteinG Dynabeads4°Covernight, three IP-buffer and three higher-salt washes, PK55°C2h, phenol/chloroform extraction and ethanol precipitation. The four recoveries are combined; FigS1A divides the enriched DNA into two halves for traditionalBS and chemical-assistedBS. Neither antibody enrichment nor wash partition is assumed perfect. PK degradation products remain until actual extraction.

🟢5fC protection:10mM O-ethylhydroxylamine in100mM MESpH5,37°C4h.5caC protection:20mM NHS/2mM EDC in75mM MESpH5,37°C0.5h; buffer exchange to100mM sodium phosphatepH7.5/150mMNaCl;10mM(4-aminomethyl)benzylazide37°C1h. The installed protection classes are kept distinct from native bases. There is no click-biotin capture step in this recipe. Protected DNA receives Zymo DNA Clean&Concentration cleanup followed by MethylCode bisulfite treatment; the source says to run the bisulfite thermal program twice for5fC. TraditionalBS and CAB remain independent physical preparations.

🟡 The local selected-state relation explicitly distinguishes an unprotected target's physical BS-derivedU, its reported referenceT and complementary first-copyA. A selected protected target retains a C-class and reportsC with complementaryG. This is a conditional selected molecular class, not a conversion-yield, chemical-structure or antibody-specificity prediction. Exact adduct bond geometry, heterogeneous conversion/degradation populations and kit recovery remain unassembled.

🟢50ng treatedDNA is allocated to EpiGnome Methyl-Seq adapter tagging/amplification; unused treatedDNA remains an independent unresolved fraction. The historical EpiGnome/MethylCode kit internals, sequences, enzyme choices and full endpoint geometry are not filled from modern kits. BioanalyzerDNA1000 consumes analytical aliquots; the production remainder becomes physical sequencing library. Genotype-matched, **nonenriched** genomic input controls are independent source preparations, not IP flowthrough; their exact chemical/library recipe is left opaque. Physical libraries are pooled with other study libraries and sequenced on HiScan rapid two-lane flowcells, SE100, TruSeqSBSv3-HS.

## Reporting, links and limits

🟢 Source comparison uses converted/unconverted counts, coverage and Fisher testing; those computational criteria do not alter DNA or establish perfect true-target identity. The two biological replicates/genotypes are not instantiated as invented sample-index assignments. Full adapter/index/primer/read geometry remains unassembled.

Directly cited compound synthesis original: Lu et al.2013, *Chemical modification-assisted bisulfite sequencing (CAB-Seq) for5-carboxylcytosine detection in DNA*, JACS135:9315–9317, SIreference9/source354–356. Its full original was not chased after this capped pass. SIreference2, Song et al.Cell2013 (the existingfCAB defining paper), is cited for nucleaseP1/alkaline-phosphatase digestion in analytical nucleoside validation (source126–127), not as proof of inherited NGS library chemistry. The separate genomic-preparation prose cites “Song et al.,2011” (source21–22), whose exact identity/applicability is unreviewed; it is not silently equated to that2013 reference. No module or whole-family recipe is imported. No missing-information claim is accepted.


### EpiGnome library handoff

The published supplement sends separate 50 ng treated aliquots into EpiGnome Methyl-Seq adapter tagging and PCR. The contemporaneous Illumina application note identifies the kit’s handoff from single-stranded treated DNA through 5′-tagged random-hexamer copying, 3′ terminal tagging of the new strand, and adapter PCR. The private model follows these classes separately for the traditional BS and CAB aliquots. It leaves the precise oligo sequences, binding footprints, study index choice and matched non-enriched control’s internal chemistry open. [Published study](https://www.nature.com/articles/cr20155) · [Illumina application note, Figure 1](https://www.illumina.com/documents/products/appnotes/appnote-methylseq-wgbs.pdf)

The December 2014 kit guide shows the completed sequence intervals and Read 1
contact in Figure 4. In the first-synthesis strand, the 5′ synthesis tag
leads to the P7 side and the 3′ terminal tag leads to the P5 side. Read 1
copies this strand and reports the sense-oriented insert. The inferred
vendor-family view therefore shows T for the selected unprotected uracil
and C for the protected derivative. The guide gives a six-base optional
index primer family. The study index and the exact pre-PCR tags remain open.
[2014 Illumina kit guide, Figure 4 and pp. 17–18](https://owl.fish.washington.edu/halfshell/bu-git-repos/LabDocs/protocols/Commercial_Protocols/Illumina_truseq-dna-methylation-library-prep-guide-15066014-a.pdf)

The selected Tdg fl/fl 5fC traditional and protected deposits are
GSM1361269/SRR1212044 and GSM1361270/SRR1212045. Each archives a fixed
100-base read. The paper’s supplement names HiScan, and both archive
records name HiSeq 2500. The figure is a kit reference for the library
orientation. The archive confirms the stored span. No reads were sampled.
[GEO series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE56429) · [Traditional BS run](https://www.ncbi.nlm.nih.gov/sra/SRR1212044) · [Protected run](https://www.ncbi.nlm.nih.gov/sra/SRR1212045)

The model carries the selected copied base from tagging into the paired
PCR product and through the Bioanalyzer split. In the traditional BS
example, the first copy contains A opposite the converted U and the
PCR duplex contains an A/T pair at that site. In the protected CAB
example, the corresponding bases are G in the first copy and G/C in
the duplex. These examples apply to both target channels and do not
assign sequence to the surrounding genomic fragment.

## Acquisition and pool handoff

The selected run acquired one 100-base read on Illumina HiScan. The inferred
EpiGnome structure places Read 1 inward from the P5 side, following the vendor's
directional library schematic. The independent BS and CAB duplexes remain
separate physical pool members from the sizing assay through submission. The
nonenriched input control and other study libraries also enter the pool. Their
individual structures, the study sequencing primer footprints and any index
acquisition stay open. No reads were sampled while the cited CAB originals
remain under review.
[Published supplement, pp. S6–S7](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fcr.2015.5/MediaObjects/41422_2015_BFcr20155_MOESM75_ESM.pdf)
[Illumina application note, Figure 1](https://www.illumina.com/documents/products/appnotes/appnote-methylseq-wgbs.pdf)

## Wave-4 source review and library ends, 21 December 2026

🟢 The published Letter was read in its PMC copy (PMC4349244, text lines
1140–1230). It has no Methods section. It cites the CAB-seq papers (refs 10
and 13) as earlier demonstrations, and the published Supplementary
Information gives every procedure. The supplement prints the complete
5fC and 5caC protection reactions and the one change to the MethylCode
instructions, so the cited papers do not supply a step.

🟢 Illumina's TruSeq DNA Methylation guide 15066014 Rev A (the renamed
EpiGnome kit) prints the finished library in Figure 4 (rendered p. 16).
It also gives the Index PCR Primer family on p. 17:
`5'-CAAGCAGAAGACGGCATACGAGAT NNNNNN GTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT-3'`.
Both adapter ends of the library finish in `...CTCTTCCGATCT` directly
beside the insert, and both PCR primers end in the same bases.

🟡 Under the 2026-12-20 rule for standard vendor chemistry, the schematic
draws these kit parts as inferred. The DNA synthesis primer tag and the
terminal-tagging oligo tag each show only the shared 12-base 3′ contact
`CTCTTCCGATCT`. The guide does not print the full tag lengths. The forward
PCR primer is drawn as the Figure 4 P5/Read 1 interval because its exact
3′ extent is not printed. The study index and whether an index read was
acquired are not reported. The pool step leaves molecules unchanged, so
the Read 1 readout traces back to the protected library.

The supplement names an Illumina HiScan with rapid two-lane flow cells.
GEO and SRA list HiSeq 2500. Rapid two-lane flow cells are a HiSeq 2500
run mode. Both sources are shown on the page as a declared discrepancy.

The matched nonenriched input library is described only as having been
made and sequenced, and GEO GSE56429 does not deposit it. It stays an
unresolved preparation in the pool.
