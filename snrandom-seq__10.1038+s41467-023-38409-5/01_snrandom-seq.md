# snRandom-seq — source notes

Defining paper: Xu et al., *Nature Communications* 2023, [doi:10.1038/s41467-023-38409-5](https://doi.org/10.1038/s41467-023-38409-5).

## Sources read

- 🟢 PMC10182092 full-text XML, Methods from “In situ DNA blocking” through “Sequencing”, plus preprocessing.
- 🟢 Supplementary Note 1 protocol, Supplementary Table 1 primer sequences and Supplementary Table 2 three-round barcode lists in `41467_2023_38409_MOESM1_ESM.pdf`.

## Evidence trail

- 🟢 FFPE nuclei undergo deparaffinization, crosslink reversal and permeabilization. A handle+N7 block primer is extended first to reduce genomic-DNA capture.
- 🟢 Five handle-bearing random primers and five handle-bearing oligo(dT) primers are used for in-situ RT with twelve annealing ramps from 8 to 42 °C.
- 🟢 TdT plus dATP adds a dA tail to cDNA.
- 🟢 Acrydite hydrogel beads carry a deoxyuridine-containing oligo and are assembled through three split-pool ligations. The published product is `[10-base barcode1]TGGT[10-base barcode2]GAGA[10-base barcode3]N8T20`.
- 🟢 Droplet extension transfers the bead barcode to cDNA. Supplementary Note 1 §5 gives 20 cycles for the cDNA PCR with Primer1 and Primer2 after emulsion breakage and purification.
- 🟢 The named Vazyme universal Illumina kit performs end repair/adenylation, adapter ligation and library PCR. For the human–mouse mixture, Results (Fig. 2c) say the amplified cDNA was already suitable for sequencing without further fragmentation. The Library preparation Methods call the end-prep substrate “fragmented DNA” and describe no separate cutting operation. The schematic sends the purified amplicons from the Fig. 2c example directly into end preparation. Fragmentation for other preparations remains unresolved. Paired-end 150-base NovaSeq data use Read 1 for the 30-nt cell barcode plus 8-nt UMI and Read 2 for expression.
- 🟢 After the final AMPure XP purification, Qubit 2.0 measures library concentration and Qsep100 measures fragment size. The schematic allocates separate analytical samples from the purified library and sends the retained stock to NovaSeq. The study does not give sampling quantities.
- 🟡 The ND607 v8.1 manual supports the inferred 3′ dA/dT ligation interfaces. The study-selected adapter stock, outside fixed terminal bases and index allocation remain open.

## Oligos as printed

- Block primer: `GAGAATGTGAGTGAAGATGTATGGTGANNNNNNN`
- Random primers 1–5, respectively: `GGAGTTGGAGTGAGTGGATGAGTGATGGAAGGAATNNNNNNN`, `GGAGTTGGAGTGAGTGGATGAGTGATGGATGAATGNNNNNNN`, `GGAGTTGGAGTGAGTGGATGAGTGATGGATATGTGNNNNNNN`, `GGAGTTGGAGTGAGTGGATGAGTGATGGTGGTGTANNNNNNN`, `GGAGTTGGAGTGAGTGGATGAGTGATGGTAGGTTANNNNNNN`.
- Oligo(dT) primers 1–5, respectively: `GGAGTTGGAGTGAGTGGATGAGTGATGGAAGGAATTTTTTTTTTTTTTTT`, `GGAGTTGGAGTGAGTGGATGAGTGATGGATGAATGTTTTTTTTTTTTTTT`, `GGAGTTGGAGTGAGTGGATGAGTGATGGATATGTGTTTTTTTTTTTTTTT`, `GGAGTTGGAGTGAGTGGATGAGTGATGGTGGTGTATTTTTTTTTTTTTTT`, `GGAGTTGGAGTGAGTGGATGAGTGATGGTAGGTTATTTTTTTTTTTTTTT`.
- Bead anchor as printed: `/5Acryd/ATTATATATAT U GTG AGT GAT GGT TGA GGA TGT GTG GAGATA`; the separated `U` is deoxyuridine. Its precise release chemistry and retained terminal boundary remain unassigned in the inspected source scope. The three ten-base barcode pools are listed in Supplementary Table 2; their individual members are not interchangeable with one fixed barcode.
- Hydrogel anchor: `/5Acryd/ATTATATATAT U GTG AGT GAT GGT TGA GGA TGT GTG GAGATA`
- Barcoded bead primer: `[10 bases barcode1] TGGT [10 bases barcode2] GAGA [10 bases barcode3] NNNNNNNN TTTTTTTTTTTTTTTTTTTT`
- PCR primers: `GGAGTTGGAGTGAGTGGATGAGTGATG` and `GTGAGTGATGGTTGAGGATGTGTGGAGATA`.

## Historical bounded curation round 4 (2026-10-16)

Inspected: Published PMC10182092 JATS230–256, DNA block, in-situ RT, dA tailing, barcoding and library preparation.

Specified twelve 8–42°C RT annealing ramps followed by 42°C/30min, and TdT tailing at 37°C/30min. Confirmed droplet extension precedes PFO recovery, preamplification and Vazyme library conversion with paired150 reads.

Deferred: Published SupplementaryTable1 modified primer families, exact droplet-release chemistry, physical wash/PFO/AMPure stages, PCR cycle counts and vendor end geometry. This pass does not establish a complete source review or publication-wide absence.

The current endpoint removes the earlier inferred canonical outer-adapter shell. Native vendor ends and index acquisition are unassigned; inline barcode/UMI architecture remains source-qualified. A representative variant1 RT handle is used to explain strand order; other RT primer variants are separate molecules. No fixed TdT-tail length or deoxyuridine cleavage site is assigned.

## Historical native graph migration, batch 5 (2026-10-18)

Inspected: Published PMC10182092 JATS Methods230–266: DNA block, RT, dA tailing, bead synthesis, droplet barcoding, library preparation and preprocessing; original MOESM1 SupplementaryInformation Table1 (text190–260).

Removed generic TruSeq dual-index shell, fixed12-A TdT tract and unsupported enzymatic fragmentation inference. Preserved source-specific barcode/UMI features through role-level fragments, native adapter ends and library. Separate genome/RNA/cDNA populations, three washes after each nuclear operation, source deoxyuridine/acrydite bead tether, PFO aqueous recovery, AMPure before/after cDNA PCR, native endprep/ligation/size-selection/PCR/final cleanup. Both PCR geometries use actual precursors. Nonamplified genomic DNA/RNA remains unresolved; cleanup fractions do not assert species-specific removal. Native release site and fragmentation mechanism remain unassigned.

The published library-preparation Methods describe end repair and adenylation before addition of the working adapter. The [Vazyme ND607 v8.1 manual](https://cellagentech.com/content/product_files/Vazyme/ND607_VAHTS_Universal_Library_Prep-Kit_V3.pdf), Fig. 2, illustrates opposite 3′ dA overhangs for this kit family. The study does not pin the guide revision or adapter catalogue member.

Deferred: study-revision-specific Vazyme ND607-01 adapter and PCR source; exact fragmentation mechanism and native read-primer geometry; Bead predecessor Delley2021, full five-member RT primer population/whitelist scope and source-data workbook; no new absence claim accepted. This capped pass is not a complete source review and does not accept publication-wide absence.

🟢 The bead-primer Table1 line is `NNNNNNNNTTTTTTTTTTTTTTTTTTTT`: N8 followed by T20. This corrects this repository's earlier T21 transcription; it is not a publication discrepancy.

## Representative preamplification primer sites

The published Droplet barcoding Methods and Supplementary Table 1 support
a selected bead-extended cDNA window with a copied RT handle at one end
and the bead PCR2 handle at the other. The model checks PCR1 on the
copied RT handle, then PCR2 on the newly copied bead handle. It checks
opposing sites on the resulting duplex and preserves the three barcode
regions and UMI. The bead release boundary, other molecular classes and
native kit indexing geometry remain open.

Figure 2 and Step 1 of the ND607 v8.1 manual specify 5′ phosphates
and opposed 3′ dA tails after end preparation. Figure 2 also shows the
matching 3′ dT on the adapter. The graph now shows those end features
and identifies the kit-family ligase role. It retains Xu et al.’s
published incubation and AMPure workup. The study’s exact adapter
stock and complete sealed product remain open.
[Vazyme ND607 v8.1, Figure 2](https://cellagentech.com/content/product_files/Vazyme/ND607_VAHTS_Universal_Library_Prep-Kit_V3.pdf#page=6)

The ND607 v8.1 components and Step 3 distinguish the universal Primer
Mix 3 for full-length adapters from the separate indexed primers for
N321/N322. The study identifies the kit and a working adapter but leaves
the adapter and primer choices open. The workflow shows the two primer
roles as views of the selected contribution, with neither contact assigned.

The ND607-family local ligation reference carries the barcode and UMI
lineage through size selection into the kit PCR. Contact with either of
the alternative primer stocks requires the study’s actual adapter option.

## Sequencing boundary review, 2026-12-19

Supplementary Note 1 §5 specifies the 20-cycle preamplification, with
95 °C for 30 s, 60 °C for 30 s and 72 °C for 2 min per cycle. The
first and second PCR copies establish the duplex between the bead-side
PCR2 and RT-side PCR1 ends. In the Fig. 2c mixture, that cDNA can go
straight to end preparation. The retained amplicon, including both
PCR handles, the barcode linkers and UMI, now carries through end
preparation, dA/dT ligation, size selection and kit amplification.
The section below the production route shows the paired-end
150-base readout, with Read 1 from the bead side through the
identifiers and Read 2 from the RT side into the transcript copy.
[Xu et al., Results and Library preparation](https://pmc.ncbi.nlm.nih.gov/articles/PMC10182092/)
· [Supplementary Note 1 §§5–6](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41467-023-38409-5/MediaObjects/41467_2023_38409_MOESM1_ESM.pdf)

The named kit's available v8.1 reference offers several adapter
options, including 6- and 8-base single indexes and 8-base dual-index
options, as well as compatible custom adapters. Step 3 has different
PCR primer choices by adapter class. The inferred TA interface is
shared. Both outer sequences, full selected primer orders and index
acquisition remain open.
[Vazyme ND607 v8.1, §6.2, Fig. 2 and Step 3](https://cellagentech.com/content/product_files/Vazyme/ND607_VAHTS_Universal_Library_Prep-Kit_V3.pdf)

The primary Methods delegate the droplet platform to Wang 2020 and Ko
2021 (references 16–17). They use dissolvable beads and do not assign
the local barcode chemistry. Reference 19, cited at the enzymatic
bead-release sentence, is Delley and Abate. Their work supports
deoxyuridine cleavage. Their exact enzyme and auxiliary oligo are
unassigned in snRandom-seq. Reference 20, Zilionis 2017, concerns
device fabrication in the timing test. The Zilionis primer is released
by photocleavage in its own assay.

The open molecular route shows co-encapsulation, release of the bead
primer and release of the dA-tailed cDNA within droplets. The source
assigns cleavage to the deoxyuridine-bearing tether and describes
cDNA release during RNA degradation. The drawn released primer carries
its PCR handle, barcode and UMI. Its terminal chemistry at the release
junction remains open.
[Wang et al. 2020](https://doi.org/10.1002/advs.201903463)
· [Ko et al. 2021](https://doi.org/10.1021/acsnano.1c00782)
· [Delley and Abate 2021](https://doi.org/10.1038/s41598-021-90255-x)
· [Zilionis et al. 2017](https://doi.org/10.1038/nprot.2016.154)

The selected mouse-liver sample SAMC1213855 links to experiment CRX737303
and run CRR820073. The official JSON records *Mus musculus*, a paired layout,
NovaSeq 6000 S4 and a reported setting of 150 bases per mate. Its library
description names VAHTS Universal DNA Library Prep Kit for Illumina V3 and
calls the ligation reagent a working adapter. It describes fragmented DNA
at kit entry. The cut history and chosen adapter remain open for this sample.
The diagram follows a representative retained cDNA through end preparation,
library PCR and final AMPure recovery. It shows the two separate analytical
samples for Qubit 2.0 and Qsep100, with the retained duplex carried forward
to the NovaSeq 6000 S4 handoff after both checks. The study leaves the
loading concentration and acceptance thresholds open.
[Matched GSA metadata](https://ngdc.cncb.ac.cn/search/api/specific?q=CRX737303&db=gsa&size=10)

The manufacturer’s ND607 Version 23.1 is available in a July 2024 archive
capture. Printed p. 01 lists End Prep Mix 4, Rapid Ligation Buffer 2 and
Rapid DNA Ligase, plus VAHTS HiFi Amplification Mix and PCR Primer Mix 3
for ND607-01/02. Its pp. 04, 07 and 11 distinguish full-length adapter
options from the shorter N321/N322 adapters, whose separate indexed
primers are DM5XX and DM7XX. Full-length adapters can also be amplified,
so the published study’s use of PCR does not select the shorter family.
Version 23.1 specifies 20 °C and 65 °C for 15 minutes each in end
preparation. The matched mouse-liver record reports 50 ng entering end
preparation and 30 °C and 65 °C for 30 minutes each. The model follows
those recorded study conditions. The study's manual revision and exact
adapter and primer stocks remain open.
[Vazyme ND607 v23.1, original archive PDF](https://web.archive.org/web/20240706105811id_/https://v4.cecdn.yun300.cn/100001_2005205005%2FND607%EF%BC%88%E5%8D%95%E9%A1%B5%EF%BC%89V23.1.pdf)

The open route begins with the source-printed N7 blocking primer on
accessible genomic DNA. It shows a representative extended primer
within the blocked nuclear population. The barcoded cDNA carries the
three 10-base blocks with TGGT and GAGA between them, the 8-base UMI, the
bead primer's T20 and a separate variable interval potentially copied
from the added dA tail. The extent of that interval remains unassigned.
[Published in situ DNA block, dA tailing and preprocessing Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC10182092/)

The published analysis trims primer and dA-tail-derived bases. It then uses
Read 1 to extract the 30-base cell barcode and 8-base UMI, and Read 2 for
gene counting. The archive listing names `CRR820073_f1.fq.gz` and
`CRR820073_r2.fq.gz`. The metadata leave read start offsets, physical primer
orientation, index acquisition and trimming before deposition unassigned.
The Run page served a verification page in this environment. On December
20, 2026 the linked HTTPS directory failed to connect and the linked FTP
directory listing failed before returning file paths. No direct mate
URLs were verified and no reads were sampled.
[Published analysis](https://doi.org/10.1038/s41467-023-38409-5) · [GSA CRA010745](https://ngdc.cncb.ac.cn/gsa/browse/CRA010745)

The cited scifi-RNA-seq principle is a first well index during reverse
transcription before pooling. The Datlinger Methods and Figure 1a
show that principle using oligo(dT) primers and place their second index
by an independent ligation. The snRandom-seq workflow shown here uses
its own published RT, bead and barcode sequences.
[Datlinger et al. 2021](https://doi.org/10.1038/s41592-021-01153-z)

## Two compatible Vazyme single-index families

The version 5.1 manuals for N801/N802 and N805–N808 print the same
Universal Adapter, Read 2 arm and P7-facing sequence. The N801/N802
layout has six called i7 bases, with additional constant bases after
some members. N805–N808 specifies an eight-base i7 field. The folded
stock comparison shows their shared ends and the computed Read 1,
Read 2 and Index 1 contacts on the same cDNA amplicon with its TA joins.
ND607 lists further compatible stock families, and the original study
leaves the installed stock and native sequencing contacts open.
[N801/N802 original](https://www.lifesct.com/download/Manuals/N801-802-VAHTS-DNA-Adapter-Set.pdf) ·
[N805–N808 original](https://www.cellagentech.com/content/product_files/Vazyme/N805_N806_N807_N808_VAHTS_DNA_Adapters_Set3-Set6.pdf)

## ND607 document revisions

The public index for a manufacturer v8.3 manual describes complete
indexed adapters and a separate Adapter-S route with DM5xx and DM7xx
index primers. The comparison confirms that multiple stock choices
were documented. The index was accessible, while the document mirror
returned HTTP 403 to a direct request. The manufacturer’s current
ND607-01/02/03/04 product listing points to a v23.1 manual. Its linked
file returned HTTP 403 in the direct check. The July 2024 replay
recovers the exact printed Version 23.1. The listing gives no explicit
manual issue date, and the paper gives no study-used manual revision.
The v8.1 and v23.1 references support the illustrated dA/dT interface.
[Indexed ND607 v8.3 mirror](https://device.report/m/89941c7c603120c1353ad09a05ceaa143ebb6a211ca63c37656c49692678cfd6) · [Official Vazyme ND607 product listing](https://bio.vazyme.com/product/171.html)

The GSA project lists the Liver run CRR820073 under CRX737303 and SAMC1213855. It names the two submitted FASTQs `CRR820073_f1.fq.gz` and `CRR820073_r2.fq.gz` and lists the project workbook `CRA010745.xlsx`. The match establishes submitted filenames. Stored mate lengths, index acquisition and clipping remain open. [GSA project](https://ngdc.cncb.ac.cn/gsa/browse/CRA010745), [Liver run](https://ngdc.cncb.ac.cn/gsa/browse/CRA010745/CRR820073).

## Standard full-length adapter ends (2026-12-20)

Under the 2026-12-20 standard-chemistry rule, the ND607 library is drawn on the
full-length-adapter route with the standard TruSeq-style single-index adapter printed in the
Vazyme N801/N802 and N805–N808 v5.1 guides (eight-base i7 field) and PCR Primer Mix 3 drawn as
the standard P5/P7 outer primers (`{{= snrandom_seq.PRIMER_MIX3_P5 }}`,
`{{= snrandom_seq.PRIMER_MIX3_P7 }}`). 🟡 The study does not name its adapter or primer stock,
so both ends, the Read 1/Read 2 contacts and the index field are inferred. Requests #231 (ND607
8.3 PDF) and #232 (GSA manifest) were withdrawn.
