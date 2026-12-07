# ChIRP-seq

Chu et al.2011, DOI https://doi.org/10.1016/j.molcel.2011.08.027 . The schematic follows the deposited glutaraldehyde-crosslinked HeLa TERC odd-pool sample. Other capture and crosslinker branches remain outside this selected route.

🟢 Final Molecular Cell article retrieved from author-lab PDF; printed title/DOI/date/issue checked on originalp1. Published Methods1143–1275 govern the local scope. Associated manuscript PMC3249421 Methods86–124 was read first and compared only in selected chemistry, not promoted to whole-version equivalence. Actual SI/probe-table files remain PMC-gated.

🟢 Capture uses odd/even pools of tiling DNA probes with3′biotin and an18-carbon spacer arm. The spacer's full composition is unreviewed; no vendor iSp18 chemistry is silently substituted. Captured chromatinDNA is released by two RNaseA/H elutions, separated from bead companions, followed by crosslinker-specific processing and organicDNA recovery. It is not a DNA-probe biotin transfer or an RNA-sequencing endpoint.

The final article's Methods text1143–1275 supports the operational graph. Odd and even probe pools are alternative capture reactions, not physically pooled input probes. Glutaraldehyde and formaldehyde crosslink branches remain distinct: the GA branch has ProteinaseK65°C45min, whereas the FA branch has overnight reversal. The two RNaseA/H DNA eluates are actually pooled; remaining bead-associated material has unresolved fate. Organic extraction and ethanol recovery precede the cited Johnson2007 library interface and GenomeAnalyzerIIx36bp acquisition. For the selected sample, the authors’ GEO record independently supplies study-specific library steps, described below.

🟡 `ProbeBackbone` retains the ordered DNA/18-carbon arm/biotin relationship, without asserting the chemical identity of the spacer. Neither probe biotin nor its spacer is transferred onto captured chromatinDNA. Separate RNA/protein elutions, DNA dotblot and qPCR validation are not silently substituted for the DNA-sequencing preparation.

The mandatory scraper found12 candidates across the two read text sources; no exact tiling probe sequence is adopted. The actual supplement01.pdf route is blocked by PMC cooldown, and other named supplement targets remain uninspected. This earlier pass left the probe-table and historical kit evidence open. The source checklist is in `ref/MANIFEST.md` and the review record.


🟡 Each DNA elution records RNase A and RNase H as distinct catalysts.
The pooled eluate enters the crosslinker-specific treatment, followed by
transfer of the DNA-bearing aqueous phase after extraction with an equal volume of organic solvent. The source then precipitates DNA with ethanol overnight at −80 °C. The precipitation liquid is excluded at recovery. The paper leaves the resuspension conditions open. The graph keeps these
physical recovery steps separate from the delegated library construction.


## Selected TERC odd-pool library

🟢 The deposited GSM820431 record identifies HeLa S3 cells overexpressing
human telomerase and TERC, glutaraldehyde crosslinking, and Illumina DNA
Sample Kit 0801-0303. The recovered DNA enters end repair with T4 DNA
polymerase, Klenow fragment and T4 polynucleotide kinase. The record
describes the blunt 5′-phosphorylated product, 3′ dA tailing with Klenow
exo-minus, and subsequent ligation to the matching adapter 3′ dT.
Pages 2–3 of the historical Illumina ChIP kit protocol support the
repaired duplex with blunt 5′-phosphorylated ends and a single 3′ dA
at each end after tailing. The schematic carries the same unknown
genomic insert through those end changes. It shows the local dA:dT
contact separately from the whole adapter stock and sealed junction.
The PCR uses Illumina primers for 15 cycles and is followed by recovery
of the approximately 250 bp agarose band. [GSM820431, Extraction protocol](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM820431)

The experiment record SRX101817 links the same GSM and declares one
forward read. The paper states 36 bases on Genome Analyzer IIx, and the
repository metadata uses the broader Genome Analyzer II label. The
diagram shows the local dA:dT end geometry and the PCR precursor. Native
primer landing sites, genomic inserts and any index acquisition remain open. [SRX101817, Library and Spot descriptor](https://www.ncbi.nlm.nih.gov/sra/SRX101817)

🟡 The vendor's *Sample Preparation for ChIP* v1.0 identifies genomic DNA
kit 0801-0303 on p. 1. Its PCR section on p. 5 names 1.1 and 2.1 and
describes the 15-cycle pre-gel enrichment independently reported for this
sample. Illumina's *Adapter Sequences* document 1000000002694 v00, p. 29
prints the single-end genomic DNA primer bodies. The model uses both as
historical kit assignments and carries the primer-derived regions into
the selected product. The exact stock modifications, native first-copy
pairing, and final insert junctions remain open.
[Illumina ChIP kit protocol, v1.0](https://www.umassmed.edu/contentassets/7fa7f68e898e48bea56b6d58d839db50/illumina-chip-seq-protocol-v1_pb_041007.pdf)
[Illumina Adapter Sequences, v00](https://dnatech.ucdavis.edu/sites/g/files/dgvnsk15531/files/inline-files/illumina-adapter-sequences_1000000002694-00.pdf)

{{oligo: chem.PCR_1_1_STOCK}}

{{oligo: chem.PCR_2_1_STOCK}}

## Capture bead preparation

The published Hybridization and Washing section places chromatin dilution
before probe addition. It gives a separate C1 bead preparation with three
washes, yeast RNA and BSA blocking, three further washes and resuspension.
The schematic follows that bead stock into the aliquot added to the
hybridized chromatin. Its starting stock volume and any untransferred
amount remain unassigned.
[Published ChIRP article, p. 675](https://qulab.ustc.edu.cn/wp-content/uploads/2017/06/Genomic-Maps-of-Long-Noncoding-RNA-Occupancy-Reveal-Principles-of-RNA-Chromatin-Interactions.pdf)

The Illumina v1.0 guide for the matching kit lists a QIAquick recovery
after end repair, a MinElute recovery after dA-tailing, and a QIAquick
recovery after adapter ligation. The selected schematic marks these
as reference workups and carries each DNA eluate into the following
reaction. Their exact use and volumes in the study remain unassigned.
[Illumina ChIP kit protocol, v1.0, pp. 2–4](https://www.umassmed.edu/contentassets/7fa7f68e898e48bea56b6d58d839db50/illumina-chip-seq-protocol-v1_pb_041007.pdf)

### Post-PCR DNA recovery

The selected GSM820431 preparation reports 15 PCR cycles followed by
recovery around 250 bp. Pages 5–6 of the historical Illumina ChIP guide
separate post-PCR MinElute cleanup, excision of the chosen agarose band,
and QIAquick recovery of DNA from the slice. The workflow carries the
representative amplified duplex through those kit-supported workups to
the gel-recovered loading material. The specific cleanup conditions
remain conditional. Page 7 shows a further enrichment in the kit
reference, beyond the PCR and gel recovery reported for GSM820431.
[Illumina ChIP kit protocol, v1.0, pp. 5–7](https://www.umassmed.edu/contentassets/7fa7f68e898e48bea56b6d58d839db50/illumina-chip-seq-protocol-v1_pb_041007.pdf#page=5)

The deposited HeLa TERC odd sample's linked run confirms single-end acquisition averaging 36 bases. The archive identifies an Illumina Genome Analyzer II and the publication identifies the platform as IIx. Exact sequencing-primer landing and index acquisition remain open. [GSM820431](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM820431) · [SRR360703](https://www.ncbi.nlm.nih.gov/sra/SRR360703)
