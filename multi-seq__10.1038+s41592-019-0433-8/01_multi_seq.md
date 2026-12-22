# MULTI-seq: sample multiplexing for single-cell RNA sequencing using lipid-tagged indices

Defining DOI: https://doi.org/10.1038/s41592-019-0433-8

## Sources and version boundary

🟢 McGinnis et al., Nature Methods16:619–626(2019), DOI10.1038/s41592-019-0433-8. The primary local workflow follows the PUBLISHED supporting-information protocol in publisherMOESM1, PDFpp33–35. Original renderedp33 was checked against its text layer. The associated PMC6837808 article is explicitly an accepted manuscript, not a verified final-VOR copy; Methods149–158,live-cell labeling169 and library preparation185–229 were read for comparison. The mandatory scraper covered the fetched bundle; available large data workbooks were not chemistry-reviewed.

The sources give distinct oligo versions:

| Component | Published SI protocol,p33 | Final main article, Methods |
| --- | --- | --- |
| Anchor5′→3′ | `{Lipid}-TGGAATTCTCGGGTGCCAAGGgtaacgatccagctgtcact` | `{LA/Chol-TEG}-GTAACGATCCAGCTGTCACTTGGAATTCTCGGGTGCCAAGG` |
| Additive primer5′→3′ | `CTTGGCACCCGAGAATTCC` | `CCTTGGCACCCGAGAATTCC` |

The final published main article confirms the alternate anchor order and the additional 5′ C in the additive primer. This is a discrepancy between the final main article and the published SI protocol. The graph uses the SI oligos to represent that documented variant and separately shows the final main-text interface. The actual choice in individual experiments remains open. No recipe is merged across versions. SI uses generic lipid labels; the selected model does not fill their exact chemical identity from the manuscript's LA/PA description.

## Physical oligo complex and identifiers

🟢 Co-anchor: `AGTGACAGCTGGATCGTTAC` with a source3′lipid. Barcode: `CCTTGGCACCCGAGAATTCCANNNNNNNNA30`. Scene computes pairing of separate anchor,co-anchor and barcode strands for each source version; these do not become one covalent DNA strand. Barcode polyA and sample-tag regions are unpaired overhangs in the partial view, not extra complementarity to an overlapping domain.

The8base membrane barcode identifies the biological sample. It is separate from the later6base TruSeqRPIX sequencer library index. The source-named Chromium v2 architecture supplies a 16-base cell barcode and 10-base UMI in the representative tag-copy panel. Exact study bead and tag register remain open.

## Published SI route

🟢 Mix anchor/barcode1:1 before cell labeling. Associate5min on ice without BSA/serum, add co-anchor and wait5min, then add ice-cold1%BSA/PBS to quench free lipidoligos. Quenching is not physical disposal: BSA/reagent species persist until source centrifugation/washes. Wash at least twice, combine/filter samples and follow the historical10x workflow through cDNA retrieval. This handoff is explicitly unassembled. Synthetic DNA barcode molecules are not renamed RNA merely because the capture process also handles transcripts.

🟢 Amplification adds the SI19nt primer to the historical10xcDNA primer mix. At0.6×SPRI separation, endogenouscDNA remains on beads and barcode-derivedDNA remains in the SUPERNATANT; both fractions are retained. The endogenous branch remains a separate unresolved10x library handoff. Recover barcodeDNA using3.2×finalSPRI and1.8×isopropanol, then ethanol washes/EBelution.

🟢 Use3.5ng barcodeDNA in KAPAHiFiPCR with SIUniversalI5/P5 and TruSeqRPIX. The SI prints an instruction to repeat98/60/72°C steps8–12times; the model preserves that instruction rather than asserting a total-cycle interpretation. RPIX is `CAAGCAGAAGACGGCATACGAGATNNNNNNGTGACTGGAGTTCCTTGGCACCCGAGAATTCCA`. Final1.6×SPRI removes primers/contaminants physically, without assuming complete purity.

## Deferrals and lineage

Full historical10xv2 capture/RT/cDNA architecture, source barcode whitelist/run formats and final read-primer landing remain unassembled. Study-specific assignment of the two published variants remains unresolved; no absence claim is made. Main Methods explicitly bases its capture/library workflow on10xV2 and CITE-seq; SI provides its own workflow. The sample-tag architecture and Weber membrane-anchor strategy are component ancestry suggestions, not authority to reuse an antibody-conjugation or entire10x recipe. CMO and nuclei variants are separate unmodeled routes.

## Completion

Bounded original-source pass only. Catalogue remains notes. Private partial graphs retain explicit uncovered source inventory and unresolved terminal handoffs; passing structural/local checks does not complete source review. No two-reader missing-information pass has been performed.

## Bounded publication follow-up (2026-10-30)

The published SI's embedded protocol (December21,2018; PDFpp32–35/text2069–2226) positively describes a barcode-library PCR, final cleanup, Bioanalyzer measurement and sequencing independently or with endogenous libraries. Nevertheless, the required `unassembled_source` item still covers unimplemented historical10xV2 input/capture/RT, occupied intermediates and full strand/read assembly. Those obligations are not excluded merely because a coarse final library exists. Unselected barcode values and available-but-unread schedule tables are not unavailable disclosure documents.

For any later extension, preserve separate actual sample-labeling reactions before the documented sample pool, prepared22µl versus used20µl anchor/barcode and co-anchor stocks, and molecular BSA in quench/washes. Historical10x supplies cannot be represented solely as a condition. Actual KAPA ReadyMix components are co-present supplies from the stated stock, not invented fresh reagent doses; Qubit/Bioanalyzer and loading allocations need explicit retained stocks.

The SI anchor order and19nt additive remain distinct from the associated manuscript's reversed anchor-domain order and20nt additive (AM154/188). SI2165–2226 is selected for the modeled protocol. Its instruction to repeat cycling steps8–12 times retains an unassigned total-cycle convention; AM204's8cycles is not silently merged. The source's2µM/10X stock wording is retained without a corrected-molarity assumption. This preflight independently viewed the actual SI p33 oligo/stock panel and reread AM150–158/184–214 as a separately qualified comparison. Two originals, mandatory bundle scraper, no acquisition/model/build changes and no whole final/AM equivalence. Notes status remains a model-scope hold.

## Full input-ledger review, 2 November 2026

Published SI protocol steps9–12 (text2132–2145) were reread after the mandatory
bundle scraper. The historical 10x capture and RT procedure is a delegated component
inside MULTI-seq. The graph produces `post_rt` from the labeled cells. The private preview
links the Chromium3′v2 reference preparation with its exact historical revision
and full local substrate still unresolved. The `rpi` candidate is an actual PCR
primer, not another protocol's finished library. No v3 recipe or manuscript oligo
variant is silently imported.


## December 2026 follow-up

The final published main Methods, pp. 9–10 of the publisher-formatted PDF,
confirm the discrepancy in the table above. The primary panel uses the
published SI's anchor and additive primer. The final main-text panel uses
the main Methods sequence and retains its separate source identity.
[Final article PDF](https://gartnerlab.ucsf.edu/sites/pharm.ucsf.edu/files/2019-mcginnis-multiseq.pdf)

The published article says the preparation follows Chromium 3′ v2 up to
cDNA amplification and that the additive primer also rescues bead-primed
barcode copies lacking template switching. 10x CG000108 Rev. A, Fig. 4,
prints the bead oligo with a 22-base partial Read 1 handle, 16-base cell
barcode, 10-base UMI, and 30 T plus VN. The new panel shows the local
bead-primed barcode copy without template switching. The exact VN register
and geometry of the complete library remain unassigned.
[10x Chromium v2 configuration note](https://cdn.10xgenomics.com/image/upload/v1660261286/support-documents/CG000108_AssayConfiguration_SC3v2.pdf)

The final article assigns the first 16 bases of R1 to the cell barcode
and the first eight bases of R2 to the sample barcode, then refers to
R2 bases 17–26 for UMI extraction. The vendor geometry puts the UMI
immediately after the cell barcode, leaving its equivalent physical read
placement in this modified library open. Supplementary Table 2 gives instrument
and lane allocation by dataset. The required publication hold remains active.

## Barcode library endpoint

Published MOESM1 protocol steps 37–39 transfer the SPRI-cleaned barcode
library, measure a diluted Bioanalyzer High Sensitivity DNA aliquot and
sequence the barcode library independently or alongside the endogenous
library. The private graph now shows the analytical allocation separately
from the barcode library's sequencing handoff. The handoff does not imply
a selected pool proportion. The acquisition uses Read 1 and Read 2 as in
the published preprocessing description. Complete run cycles, index
acquisition and the physical UMI placement remain open, as does the
separate endogenous library preparation.

## GEM incubation and cDNA recovery

The published SI protocol, steps 9–12, delegates the preparation
through GEM recovery and then adds a MULTI-seq primer at amplification.
Chromium 3′ v2 Guide CG00052 Rev. D, steps 1 and 2.1, supplies the
reference for partitioning cells with gel beads, incubating the
partitions, recovering the aqueous phase and eluting the mixed DNA
from Silane beads. The private page now follows those physical
handoffs. The representative tag copy is a DNA-templated product in
the same incubation that generates endogenous cDNA from RNA. The
aqueous phase and Silane eluate each retain both classes in the
diagram, without a claim about their recovery or the precise
composition of the discarded fractions. The exact study guide
revision, native occupied template structures, the separate
endogenous library and precise sequencing geometry remain open. No
public sequencing reads were examined.
[10x Chromium v2 User Guide, Rev. D](https://assets.ctfassets.net/an68im79xiti/UhAMGmlaEMmYMaA4A4Uwa/274a813b81e42cba81345d49380432d7/CG00052_SingleCell3_ReagentKitv2UserGuide_RevD.pdf)

The selected supplement's barcode PCR primer can pair across a copied
20-base interval consisting of the 19-base additive primer and the first
base extended from it. The private reference keeps the adjacent
biological sample tag distinct from the index carried by the RPIX
primer. Whether the amplified barcode fraction contains that occupied
strand remains open.

### Barcode cDNA input to library PCR

The main library preparation Methods quantify the recovered barcode
cDNA on a Qubit before assigning 3.5 ng to indexing PCR. The graph
uses the concentration measurement to guide allocation of the retained
barcode cDNA. It leaves the analytical volume and unused stock open.
[Published Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6837808/)

### UMI read assignment

The published Barcode library pre-processing section places the UMI window at
Read 2 bases 17–26. The currently accessible study-linked
[deMULTIplex code](https://github.com/chris-mcginnis-ucsf/MULTI-seq/blob/master/R/MULTIseq.Align.Suite.R)
extracts its configurable UMI from Read 1 and the sample tag from Read 2.
The study code revision and run register remain unverified. The private model
leaves the UMI cycle assignment open.


### April 2019 source-code comparison

The paper-linked [April 11, 2019 deMULTIplex revision](https://github.com/chris-mcginnis-ucsf/MULTI-seq/blob/42b8ec9cca91eb51cc8535871bddeb6bf79be5c1/R/MULTIseq.Align.Suite.R#L227-L232) already places the v2 UMI at Read 1 bases 17–26, while the published barcode preprocessing text assigns those positions to Read 2. Both identify Read 1 bases 1–16 as the cell barcode and Read 2 bases 1–8 as the sample tag. The historical code is contemporaneous with the GEO release. The exact program and mask for the selected library remain open, and no archived reads were sampled.

### Companion CMO gene-expression library

The GEO series records the human HEK/HMEC CMO sample-tag library
GSM3716623 and the companion gene-expression library GSM3716610 separately.
The latter names the Chromium Single Cell 3′ v2 guide CG00052 Rev C.
The guide’s final-library diagram assigns the 16-base cell barcode and
10-base UMI to Read 1, endogenous transcript sequence to Read 2 and
the library index to i7. The guide is used for the companion endogenous
branch. The separate sample-tag preparation follows the selected
published supplementary procedure.

The official NCBI experiment SRX5676295 identifies the gene-expression
run SRR8890646 on HiSeq 4000 and reports fixed blocks of 26, 98 and 8 bases.
The blocks are consistent with the named guide’s layout. The instrument
cycle mask, precise index member and occupied sequencing sites remain
open. The tag-library run SRR8890635 separately stores 26 and 10 bases.
The endogenous guide leaves the paper and code discrepancy for the
tag-library UMI open.
[GEO series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE129578)
[Rev C manufacturer original](https://assets.ctfassets.net/an68im79xiti/UhAMGmlaEMmYMaA4A4Uwa/d1bbc66096ef4715a082a962fd031041/CG00052_SingleCell3_ReagentKitv2UserGuide_RevC.pdf)
[Gene-expression archive](https://www.ncbi.nlm.nih.gov/sra/SRR8890646)

## Disabled-protocol re-enable pass (2026-12-20)

Three holds were reviewed against the published Methods (PMC6837808, lines 152–190 and 260–262), Supplementary Information protocol (MOESM1, LMO orders and Library Preparation steps 9–39), the companion GEO record GSM3716610, the named 10x CG00052 Rev C user guide and the 10x CG000108 Rev A assay configuration.

- Barcode preparation variants: the SI and the Methods print different anchor arm orders and additive primers of 19 and 20 bases. Both are in the published article package. The open route uses the SI recipe. The Methods interface is a labelled comparison, and the difference is declared as a source discrepancy on the page and in the central register.
- Endogenous Chromium v2 library: GSM3716610 names CG00052 Rev C, which is now the procedural reference for the GEM steps. The v2 Read 2 adapter PN-220026, SI-PCR primer PN-220111, i7 sample-index family and the two cDNA primers come from CG000108 Rev A (Figure 4; Protocols 2.2, 3.3 and 3.5). These are standard vendor components, so under the 2026-12-20 rule they are drawn as inferred. The endogenous route is now modelled through dA-tailing, cohesive adapter ligation and SI-PCR to the published v2 library, with standard TruSeq Read 1, i7 and Read 2 primer sites. Rev C recommends 26/8/0/98 cycles. The study index member remains open.
- Barcode-library UMI read: the published Methods say bases 17–26 of R2. The paper-linked April 2019 deMULTIplex code reads the UMI from Read 1 bases 17–26. The selected deposit SRR8890635 stores 26- and 10-base blocks, so Read 2 has no bases 17–26. The model places the UMI after the 16-base cell barcode in Read 1. The conflict is declared as a source discrepancy.

The open route now starts at the stabilized membrane tag and runs through bead-primed tag copying, additive-primer amplification, the size split, enrichment and indexing PCR. The readout section follows all workflows and shows both libraries.
