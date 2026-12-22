# Spatial-ATAC-Hi-C — bounded source notes

Defining DOI: https://doi.org/10.1038/s41592-026-03217-4

Published main PMC13645645 is CC-BY-NC-ND, open access, not an author manuscript; title/DOI/body verified. Published SI1 contains actual Tables1–2 (originalPDFp11–13 rendered/inspected). These are two originals. Source investigation closed before implementation; no third original needed for this selected partial scope. Preprint and other supplementary workbooks are excluded/unread, not absence authorities.

🟢 Sourcemain243–281: fresh-frozen7–10um tissue sections are thawedRT10min, fixed2%FA20min, quenched.2Mfinalglycine5min,2x1mlDPBSwashed.30ullysisbuffer4°C20min; source then literally adds36ul10%SDS62°C10min and30ul1%Triton37°C15min. Same-original publishedPDFp15 confirms36ul10%SDS; it is retained, not silently changed to a familiar recipe. Pre-tagmentation wash lists1MTris7.4/5MNaCl/1MMgCl2/10%Tween20/5%BSA/H2O without component volumes; these are kept as printed descriptors with final formulation unassembled, not treated as modelled final concentrations or a proven publication error.

🟢 Restrictionmix20.5ul:11ul10xCutSmart/1ul10%Triton/8ulDpnII/1.5ulHinfI37°C1h;2x200ulwater. Endrepair50ul:20ul.4mMbiotin-14-dATP,1ul10mM eachdCTP/dGTP/dTTP,5ul5UulKlenowM0210L,5ul10xCutSmart/17ulwater;RT1h. Contactligation100ul:10ul10xT4buffer/1ul20mgmlBSA/1ul10%Triton/10ulT4ligase/78ulwater16°Covernight. This physical contactligation precedes Tn5 fragmentation, unlike canonical accessibility-first HiCAR constructions; no predecessor recipe is inherited.

🟢 Tn5source orderings(main251–255/SI1Table1):

- Tn5ME-A: `TCGTCGGCAGCGTCAGATGTGTATAAGAGACAG`
- Tn5MErev: `/5Phos/CTGTCTCTTATACACATCT`
- Tn5ME-B: `/5Phos/CATCGGCGTACGACTAGATGTGTATAAGAGACAG`

🟢 Source transposome assembled from unloadedDiagenodeC01070010 by vendor instructions; fullhistoricalloading stoichiometry remains unassembled. Main100ultranspositionmix=7.5ulhomemadetransposome/50ul2xtagmentbuffer/33ulDPBS/1ul10%Tween/3.5ulwater;37°C1h;100ul40mMEDTART5min;2x500ulNEBuffer3.1 wash.

🟢 Two separate orthogonal50-channel devices apply annealedA1–50 thenB1–50,37°C30min each. Sourcepreanneal10ul100uMbarcode+10ul100uMlinker1or2+20ul2xannealbuffer(20mMTris7.5–8/100mMNaCl/2mMEDTA), finalbarcode25uM. Perchannel5ul=2ulligationmix+2ulNEBuffer3.1+1ul25uMannealedbarcode;ligationmix27ulT4buffer/72.4ulwater/5.4ul5%Triton/11ulligase. Wholelinker1/2 strands and occupiedligation products remain unassembled. Images guide the two device alignments; coordinates are row/column **spatial identities**, not molecularUMIs.

🟢 SI1Table2 actual representative whole orderings:

- A1: `/5Phos/AGGCCAGAGCATTCGAACGTGATGTGGCCGATGTTTCG`
- B1: `CAAGCGTTGGCTTCTCGCATCTAACGTGATATCCACGTGCTTGAG`

🟡 Source family comparison gives the shared8nt variable identity windowAACGTGAT in these two representative orderings; A and B identify different orthogonal channel axes even when their8nt bases match. Source-knownA5P is visible; B is shown as source-written unmodifiedDNA without inventing phosphorylation. Wholearray geometry/ligation occupancy are unassembled. Applying all channel reagents is not pooling the50barcode solutions into one vessel or physically splitting2500pixels into tubes.

🟢 WholeROIlysis100ul2mgmlPK/TE8/1%SDS65°C1h onslide, collectlysate65°Covernight, ZymoChIPDNA/elute50ulEB. ActualT1beads50ul10mgmlwash2x200ul1xB&W/resuspend50ul2xB&W;50ulDNA+50ulbeads1hrotator.2x200ulTWB55°C2minwash; retainbeads/resuspend30ulEB. Select10ul of this actual stock forPCR; remaining20ul is a separate untransferredstock, not consumed by assumption.

🟢 PCRsource50ul=25ul2xQ5/2.5ul25uMcustomindexedi7/2.5ul25uMcustomP5/10ulbeads/10ulwater.The one actual25ulQ5master-mix stock exposes copresent DNApolymerase, dNTP and buffer components; these are not fresh independent additions or an asserted complete historical formulation.72°C5min/98°C30s then10–13cycles98°C10s/63°C30s/72°C1min. SI1Table1 listsN501andN701–707 whole source primers. The local graph retains the firstN501/N701 source candidates, not an asserted actualsample pairing, samplemask or primerlanding.1xAMPure/elute50ulwater, double-size-selection0.55xthen0.15x as printed; exactintermediate transfer schedule remains unassembled. IlluminaXplus2x150PE.

🟢 Main287 preprocessing splits originalR2 (genomicDNA+spatialbarcodes) computationally into newR1DNA/newR2barcodes and keeps originalR1 as newR3DNA. The same sourcecontact-library readout yields accessibility and contact analyses; there are no physically separate ATAC and Hi-C libraries invented here.2500pixels are computational barcode classes, not aliquots.

🟡 The Klenow step leaves end-filled, biotin-labeled DNA in the reaction
mixture for contact ligation. The PCR graph references the actual selected
bead-bound DNA before the 72 °C hold. The representative primer orders
identify the adapter roles. Native barcode junctions, the sample index
choice, and exact binding positions remain open.

🟡 Private partial graph preserves sourcephysicalorder/stocks/wholeROI/T1selection/PCRaliquot/readclass distinction. LocalTn5duplex pairing is computed from source wholeoligos; it is not a complete transposition, contactligation or final-library proof. Wholelinker/vendorloading/occupiedDNA/enddistributions/PCRproducts remain unassembled. Actualcontrols(in-situHiC and no-spatialbarcodeHiC), microfabrication and other specimen branches remain outside selected scope; no absence conclusion.

## Conditional PCR contacts in the recovered mouse library

The original PCR Methods describe a 72 °C hold before amplification
of the selected bead-bound fraction. Supplementary Table 1 prints
N501 and N701. N501’s 3′ end matches Tn5ME-A, while N701’s terminal
21 bases match the barcode B constant prefix in Table 2. The
private reference checks the opposing contacts on a duplex with
these two terminal intervals. The complete transposed and
spatially ligated precursor is still open, as are the historical
primer-member assignment and exact read geometry. Both analyses
continue to draw from the same joint sequencing library.
No reads were sampled.

```
{{scene: chem.pcr_contact_reference()}}
```

## Conditional sequencing primer sites

The N501 and N701 orders in Supplementary Table 1 support two candidate
Nextera sequencing contacts on a representative PCR daughter. The Read 1
primer faces the genomic DNA side. The opposite primer faces the copied
barcode B constant prefix. The published data-processing Methods assign
genomic DNA and both spatial barcodes to the original Read 2. The
private duplex leaves their internal register, the actual sequencing
primers and the instrument index acquisition open.

```
{{scene: chem.conditional_sequencing_contacts()}}
```

[Published Methods and Supplementary Tables 1–2](https://pmc.ncbi.nlm.nih.gov/articles/PMC13645645/)


The published Methods distinguish proteinase K treatment on the slide
from overnight incubation after collecting the lysate into a 1.5 mL
tube (PMC13645645, line 279). The graph preserves that whole-region
transfer as a separate step. The two spatial identifiers remain on
molecules in the same lysate. The source also places proximity ligation
before transposition, with complete contact junctions unresolved.

### Checkpoint 3900 source follow-up

The authors’ wrapper passes original Read 2 to the splitter. The verified source slices identify positions 23–30 and 61–68 of the trimmed linker-filtered read as spatial barcodes A and B in pipeline Read 2. Positions 118 onward supply the genomic sequence in pipeline Read 1. Original Read 1 supplies the second genomic mate in pipeline Read 3. Contacts use both genomic mates. The accessibility pipeline aligns the fragment and assigns its spatial position from the barcodes. The published assay describes paired-end acquisition. The four GSE307620 RunInfo rows label their layout SINGLE and report 294–298 mean deposited bases per spot. Archive packing and physical contacts remain open. [Author splitter](https://github.com/wangjuan001/Spatial-ATAC-Hi-C/blob/main/bcsplit.py) [NCBI RunInfo](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=GSE307620)

### Checkpoint 4000 source follow-up

The Methods identify the final operation as physical double size selection and report both AMPure ratios. The graph exposes the two bead contributions along with retained and excluded material, leaving the intermediate fraction and transfer schedule open. It preserves one joint library for the human-tissue assay. [Published Methods, DNA extraction and library construction](https://pmc.ncbi.nlm.nih.gov/articles/PMC13645645/)

## Joint readout and the selected transposome

The open workflow follows ligated contact DNA through tagging, the two
spatial barcode reactions and the joint sequencing library. The published
readout is paired 150-base acquisition. Read 2 supplies both the spatial
barcodes and a genomic segment after preprocessing. The conditional
N501/N701 duplex is carried through library cleanup rather than appearing
only in a detached primer diagram. Its barcode junctions and actual
sample indexes remain open. The prewash gives stock strengths without
the individual component volumes.
[Published Methods and Supplemental Table 1](https://pmc.ncbi.nlm.nih.gov/articles/PMC13645645/)

The named Diagenode C01070010 manufacturer guide specifies an unloaded
enzyme and a paired 19-base mosaic end for the adapter duplex. In the
graph, the catalyst and adapters come from the same selected aliquot of
the assembled stock. Historical loading, the identity of occupied
dimers and the native tissue junctions remain open.
[Diagenode C01070010 assembly guide](https://www.diagenode.com/files/protocols/PRO_TransposomeAssemblyTagmentase.pdf)
## Selected library and exact archive layout

The inferred bead-bound library retains compatible terminal intervals
after the opening hold. The N701 primer can copy one strand, creating the
site for N501 on the resulting copy. The two checked contacts preserve the
selected barcode B constant end and Tn5ME-A interval in the recovered
library. The occupied native junctions and sample index remain open.

The Methods specify paired 150-base sequencing. Each of the four R6 and
R8 records lists original R1 and R2 files and two variable stored lengths.
Both experiment XMLs use the layout field SINGLE, leaving the reason for
that discrepancy open. The readout shows the published cycles and the
authors’ processing assignments. [Mouse brain R6](https://www.ncbi.nlm.nih.gov/sra/SRX30428684) · [Mouse brain R8](https://www.ncbi.nlm.nih.gov/sra/SRX30428685)

## Source review and publication readiness (2026-12-20)

🟢 The printed SDS step was rechecked: the JATS Methods (line 275) and the
published PDF p. 15 both give 36 µL of 10% SDS at 62 °C after the 30 µL lysis
buffer. No other authoritative source gives a different value, so the model
keeps it as printed. It is not declared as a publication error. The
pre-tagmentation wash lists stock strengths without component volumes. It is
drawn as a wash whose formulation is stated as open, and it does not change
the retained DNA.

🟢 The remaining published supplements were checked for chemistry:
MOESM2 is the reporting summary; MOESM3–MOESM17 are Supplementary Tables 4–10
and source data (pixel metrics, loops, SVs, GO terms, CNV clusters). None adds
a reagent, oligo or run setting. Methods delegations are to the device and
photomask fabrication (ref. 91, outside the molecular route) and to the
Diagenode C01070010 transposome guide (already read).

🟡 Still labelled as inference on the page: the loaded transposome
population, the spatial-barcode ligation junctions, N501/N701 primer contacts,
sample indexes and the archive layout field (SINGLE versus the published
paired 150-base run).

The `printed_reagent_descriptors` source item is covered and the selected
graph is publishable. No reads were sampled.
