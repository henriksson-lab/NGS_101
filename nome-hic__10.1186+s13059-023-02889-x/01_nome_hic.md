# NOMe-HiC

Fu et al.2023, DOI https://doi.org/10.1186/s13059-023-02889-x . Private capped source-qualified review; no public promotion or accepted absence claim.

🟢 Published PMC10018866 main Methods153/processing155–163 and published Additional file1 Supplementary Methods pp2–6 read. Original SI p3 rendered: the nuclei suspension is explicitly split into300µl for RNA and1200µl for DNA. Main153 instead says one-third for RNA. Both printed statements are preserved; the local model uses the explicit SI volume allocation, without claiming the source allocation statements agree.

🟢 DpnII digestion, biotin-dATP fill-in and in situ ligation precede M.CviPI/SAM footprinting. Protein crosslinks still constrain accessibility at this point. RNA and DNA are separate physical sample fractions, not two readouts from the same individual nucleic acid molecule. DNA is de-crosslinked, sonicated, streptavidin selected, end-repaired, A-tailed, methylated-stubby-adapter ligated and bisulfite treated before indexing PCR and PE150 acquisition. RNA isolation and SMARTer v2 library preparation form their own branch. Exact historical kit oligos and Stubby/primer ends remain open.

## Source-known operations

🟢 Formaldehyde crosslinking/glycine quench, nuclei recovery/permeabilization and overnight DpnII digestion precede heat inactivation. Klenow fills with the source-written biotin-dATP reagent and dGTP/dCTP/dTTP; biotin linker chemistry is not reconstructed from its abbreviated name. T4 DNA ligase performs in situ blunt-end proximity ligation. Nuclei are pelleted before two M.CviPI/SAM incubations. SAM is an independent consumed methyl donor; its reaction products stay in the preparation until actual cleanup. The model does not infer all accessible sites from sequence, methyltransferase perfection, complete ligation, or perfect capture specificity.

🟢 The SI RNA branch contains cells' DNA and protein as well as RNA. Protease and heat reverse crosslinks before Silane bead recovery/washing. DNase digestion products remain until recapture/washing. Recapture adds binding buffer/isopropanol to the existing Silane bead suspension; it does not introduce fresh beads. RNA is washed/eluted, and10ng is used in SMARTer Stranded Total RNA-Seq v2 Pico Mammalian634413. The exact kit's RT, depletion and PCR steps are represented below. Study oligo contacts and read geometry remain open. Independent implementation review identified and corrected the initial extra-bead inventory error, with a focused regression.

🟢 The SI DNA branch undergoes PK/SDS then NaCl/heat de-crosslinking, EtOH recovery, Covaris mean400bp sonication and1x AMPure cleanup. T1 streptavidin selection enriches source biotin-bearing molecules. On-bead PNK/T4 DNA polymerase/Klenow end repair, washing, Klenow exo-minus/dATP tailing, washing and methylated truncated IDT stubby adapter ligation/washing occur before unmethylated adapted-lambda addition. EZ DNA Methylation-Gold D5006 conversion precedes separation from beads and KAPA HiFi Uracil+ indexing PCR. Quantification/BioAnalyzer/QC aliquots are distinct from retained production libraries. The DNA branch reaches reported 150-base paired-end acquisition on HiSeq X Ten or NovaSeq 6000. The RNA analysis uses paired reads, with RNA-specific cycles and instrument assignment unresolved. The source also reports shallow MiSeq QC and RNA/PhiX balancing spike-ins. Exact kit/end/primer cycle geometry remains unassembled, including source sample-index members.

## Local model and readout

The `FootprintedDNA` selected relation accepts an explicit DNA sequence, caller-selected endogenous methylC sites and caller-selected installed GpC methylC sites. Construction checks the stated GpC relation; it does not select biological accessible sites or assert the enzyme has no side activity. Physical sequence and both mark sets are retained even when the computational analysis excludes ambiguous contexts. Selected bisulfite products containU at unprotectedC and copied DNA is distinct. GCG exclusion distinguishes HCG and GCH interpretation; source CpC side activity/CCG filtering remains computational and does not physically delete those residues. These rules do not constitute variant imputation or claim all bisulfite-resistant species are5mC.

The graph covers both actual fraction branches and source-known acquisition, with unresolved physical carryover/fate terminals where the inspected source does not specify later disposition. Direct NOMe-seq/Methyl-HiC predecessors, historical MagMAX/IDT/TruSeq/Zymo/KAPA originals, Additional file2 data table and file3 review history remain deferred/uninspected within this capped pass. No recipe is inherited merely by method name or similar sequence. No private schematic, full source audit, accepted absence claim or completed publication status is asserted. `ref/MANIFEST.md` and the review JSON retain original pointers and inspected sections.

## Bounded public-page review, 2026-10-30

Rechecked published main preparative Methods (within151–153) and published Additionalfile1 text73–104, two existing originals. Mandatory scraper reported zero sequences/files with hits; selected original paragraphs were read directly. No new rendered-page inspection or missing-information claim is asserted. Main one-third RNA versus SI300/1200µl allocation remains visible in the model and private workflow.

Formaldehyde, glycine and stop-buffer supplies contribute molecular material. M.CviPI and SAM now have distinct initial and fresh second additions, with the first mixture carried into the second interval. Source300µl digestion buffer and10µl protease are separate RNA-branch inputs. Actual10ng RNA is selected from the recovered30µl eluate; the remaining stock's presence/amount/fate is unassigned. The named SMARTer library workflow is documented below. A separate RNA-QA aliquot is no longer asserted by analogy with the explicit DNA-library QA; its exact internal kit/QA schedule remains unreviewed.

The lambda control is a physical template contribution to the DNA pool before conversion. Literal source coverage is limited to the inspected stages and does not satisfy original `pending`: historical/predecessor guides, full oligos/ends/products and acquisition layout remain open. Two source branches remain distinct nucleic-acid preparations, not paired RNA/DNA observations of one molecule. No public builder or completion marker is introduced.

## DNA indexing PCR precursor

The indexing PCR now shows the representative strand from the converted DNA
recovered after bead separation. The PCR product tracks newly copied DNA
and the possible presence of converted parent strands. The presence and
recovery of parent molecules remain unquantified. The drawn reaction uses
the published KAPA HiFi Uracil+ ReadyMix and its separate MgCl₂ supplement.
The exact methylated Stubby adapter, truncated TruSeq-compatible primer
sequences, and primer landing sites remain open.

The original Methyl-HiC bulk Methods establish the precedent for on-bead
adapter ligation followed by bisulfite conversion and PCR. That preparation
uses a different specified KAPA formulation and does not establish the
NOMe-HiC primer footprints.
[NOMe-HiC article and supplement](https://doi.org/10.1186/s13059-023-02889-x)
[Methyl-HiC Methods](https://doi.org/10.1038/s41592-019-0502-z)
## Selected filled DpnII contact

The published Additional file 1, Supplementary Methods “Biotin fill-in
and proximal ligation,” specifies Klenow fill-in with biotin-dATP and
the other three dNTPs before T4 DNA ligation. DpnII leaves a 5′ GATC
overhang. The private graph derives the resulting GATCGATC junction for
a selected fully filled and sealed contact, with fill-derived biotin-dA
on each strand. The flanking genomic sequences and the distribution of
partially filled, unligated or other products remain open. This local
junction precedes GpC footprinting and later library adaptation.
[Defining paper and Additional file 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC10018866/)
[DpnII cleavage specificity](https://www.neb.com/en/products/r0543-dpnii)

The published Methods add a separately prepared RNA-seq or PhiX
library to the bisulfite DNA sequencing pool to balance base
composition. The private graph records that physical contribution
as a separate library input and declares both 150-base DNA reads.
The actual balancing-library choice and index acquisition remain open.
[Published Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC10018866/)

## DNA end preparation on streptavidin beads

Additional file 1 describes end repair, two washes, Klenow exo-minus
and dATP tailing, and two more washes before Stubby ligation. The graph
shows a representative blunt DNA duplex after repair and a duplex with
opposing 3′ dA overhangs after tailing. Both views leave the insert bases
and length open. The ligation uses that substrate and separately identifies
the methylated Stubby adapter, Quick Ligase, and its buffer. The historical
adapter ends and exact covalent junction remain open.
[Published article and Additional file 1](https://doi.org/10.1186/s13059-023-02889-x)

## The named SMARTer RNA library kit

The supplementary RNA method specifies 10 ng of isolated nuclear RNA and
Takara SMARTer Stranded Total RNA-Seq v2 Pico Input Mammalian kit 634413.
The 040822 manual for that catalogue number shows random-primed reverse
transcription and template switching, followed by indexed PCR 1.
After AMPure recovery, R-Probes v2 and ZapR v2 cleave rRNA-derived cDNA.
The graph carries cleaved and uncleaved material into PCR 2, which enriches
intact library molecules. The final AMPure cleanup yields the RNA-derived
DNA library. Study-specific fragmentation settings, primer sequences,
index assignments and RNA read lengths remain open. The main article's
RNA analysis identifies paired-end RNA data. [Published NOMe-HiC methods](https://doi.org/10.1186/s13059-023-02889-x) · [Takara kit 634413 manual, 040822](https://www.uth.edu/cgc/documents/smarter-stranded-total-rna-seq-kit-v2-pico-input-mammalian-user-manual.pdf)

The private DNA schematic follows the adapter-ligated streptavidin beads
through two Tween-buffer washes, two Tris–HCl washes, and Tris–HCl
resuspension before the lambda control is added. Each wash has its own
removed liquid fraction. The library's exact index and sequencing primer
geometry remains open.
[Published supplementary methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC10018866/)

Additional file 1, “Biotin pull-down, end-repair, dA-tailing, and library preparation,” specifies a Tween prewash of the streptavidin beads and suspension in binding buffer before DNA capture. Two Tween washes of the DNA-bound beads at 55 °C precede end repair. The graph follows the retained beads and shows each excluded liquid fraction.

The published Additional file 1, pp. 2–3, text lines 51–63, instructs pelleting
the isolated nuclei, washing them in isolation buffer and pelleting again.
The recovered nuclei undergo SDS permeabilization, then receive Triton X-100
and water to stop permeabilization before DpnII digestion. Both library
branches inherit the resulting preparation.

### Stubby adapter end at library ligation

The defining supplement names the methylated IDT Stubby adapter after
dA tailing. IDT's November 2019 guide describes TA ligation and places
bisulfite conversion between ligation and library PCR. The schematic
uses this guide to show the inferred 3′ dT end facing the dA-tailed
substrate. The study stock's full strands and the sealed junction remain open.
[IDT NGS-10178-QR, p. 1](https://idtsfblobstage.blob.core.windows.net/sitefinity/docs/default-source/protocol/idt_xgen-stubby-adapter-and-udi-primer-pairs-quick-reference-guide.pdf#page=1)

### Converted DNA recovery into indexing PCR

Additional file 1 states that D5006-treated DNA is separated from
streptavidin beads after CT conversion. The private page now follows
that physical separation into the Zymo D5005/D5006 guide's conditional
column recovery, including capture, desulphonation and elution. It also
shows the 100 ng input specified in the published indexing PCR Methods
and retains any other converted DNA separately. The study's exact kit
revision and handling at the bead-to-column boundary remain open, as do
the methylated stubby adapter and indexing-primer contacts.
[Published supplementary methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC10018866/) ·
[Zymo D5005/D5006 guide, Sample Processing](https://files.zymoresearch.com/protocols/_d5005_d5006_ez_dna_methylation-goldga_o_kit.pdf#page=9)

### Pre-library quality assessment

The authors' published peer-review response states that converted DNA was assessed by Bioanalyzer before library construction, in addition to assessment of the amplified libraries. The diagram separates an analytical aliquot before the 100 ng preparative allocation. The response also reports shallow MiSeq QC of RNA and DNA libraries, separate from the deep library route shown. Exact allocation volumes and the shallow read layout remain open. Additional file 2 catalogs comparison datasets and analytical tables. [Published Additional files 2 and 3](https://pmc.ncbi.nlm.nih.gov/articles/PMC10018866/).

### Biotin positions within the filled contact

The published Additional file 1 specifies biotin-dATP during DpnII fill-in. The selected closed-junction display now marks the computed fill-derived adenine separately on each strand. The model still leaves the surrounding contact sequence, exact biotin attachment chemistry and complete library adapter geometry open. [Defining supplementary methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC10018866/).

## PCR ReadyMix and its magnesium condition

Additional file 1 identifies KK2801 for DNA library amplification and
reports 2.5 mM MgCl₂. [Roche technical data sheet KR0413, January 2019,
pp. 1–4](https://rochesequencingstore.com/wp-content/uploads/2017/10/2800_2801_2802_KAPA-HiFi-HotStart-Uracil-With-ReadyMix-Kit.pdf)
identifies its polymerase, DNA nucleotides and buffer, and lists 2.5 mM
MgCl₂ at 1×. The graph identifies contributions of one stock and retains
the published condition without assuming an additional magnesium dose or
the specific kit lot. Native input primer contacts and other historical
library components remain open.

The final DNA library now has separate qPCR and BioAnalyzer 2000 analytical routes. The retained library feeds the balancing pool. Analytical aliquot volumes and qPCR formulation remain open. [Fu et al., NOMe-HiC Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC10018866/)

The converted-DNA PCR now has the 10–15-cycle program as a separate input. A distinct handoff carries the balanced library pool to the reported HiSeq X Ten or NovaSeq 6000 paired 150-base acquisition. Platform choice for an individual sample, its balancing stock, and the indexing chemistry remain open.

## Separate IMR90 DNA and RNA archive records

The published Additional file 1 reports two 150-base reads for
the DNA library. In GSE189158, GSM5695527 identifies the IMR90
replicate 1 DNA library SRR16978250 and GSM5695532 identifies the
corresponding RNA library SRR16978255. Both records identify HiSeq X Ten
and report two reads per spot with 150 bases and zero length standard
deviation for each mate. This confirms the DNA deposit and establishes
the stored RNA layout for this sample. The RNA acquisition cycle mask,
study index assignments and native oligo contacts remain open. No reads
were sampled. [DNA archive XML](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRR16978250&rettype=full&retmode=xml)
[RNA archive XML](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRX13169044&rettype=full&retmode=xml)

The RNA diagrams distinguish the intact indexed cDNA duplex and the
separate cleaved rRNA-derived material at the depletion step. PCR 2
copies the intact class. Cleavage and the later cleanup are distinct
operations. The paired DNA reads support contact inference and
cytosine-state calls on the contact library. The separate RNA mates
support transcript quantification. [Published DNA and RNA analysis methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC10018866/)

## Rebuild 2026-12-21: finished schematic

🟡 DNA branch. The methylated xGen Stubby adapter is drawn as the canonical truncated TruSeq Y adapter (Read 1 arm and stem with a 3′ T, paired with the Read 2 stem and arm); the study prints no strand orders and IDT NGS-10178-QR names only the TA ligation. The selected contact fragment keeps the sealed GATCGATC junction with its two biotin-dA through sonication, capture, end repair, dA tailing and ligation. Bisulfite conversion leaves the methylated adapter cytosines intact. The indexing primers are drawn as P5-i5-TruSeq Read 1 and P7-i7-TruSeq Read 2; the P7 primer has an exact contact on the dA and Read 2 arm that end each converted strand, and its copy supplies the Read 1 site for the P5 primer. Index values are not reported.

🟢/🟡 RNA branch. Takara manual (050619, on disk with the endoviper-seq sources) Fig. 3 gives P7-i7-Read 2-XXX-RNA-Read 1-i5-P5: Read 1 is antisense to the RNA and the first three Read 2 bases come from the Pico v2 SMART Adapter. Indexes are Illumina TruSeq HT D501-D508 and D701-D712 (which ones the study used is not reported). Standard kit chemistry needs no exact revision (user decision 2026-12-20), so 050619 is used instead of 040822. 🔴 The random primer, SMART Adapter and both PCR primer sets are not printed; the two kit PCRs are recorded in `PCR_PRIMER_EXCEPTIONS` and the library is drawn with placeholders for those bases.

🔴 Published discrepancy declared on the page and in the central register: main Methods (JATS line 153) say one third of the nuclei goes to RNA; Additional file 1 p. 3 gives 300 µL for RNA and 1200 µL for DNA. The model uses the Additional file 1 volumes.

Sequencing: both libraries declare the TruSeq Read 1 and Read 2 primers on the inferred library constructs; the deposited archives SRR16978250 (DNA) and SRR16978255 (RNA) store two fixed 150-base mates. The RNA run cycles and all index reads remain unreported.
