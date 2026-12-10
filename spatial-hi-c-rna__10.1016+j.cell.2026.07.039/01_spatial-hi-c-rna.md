# Spatial Hi-C-RNA — bounded source notes

Defining DOI: https://doi.org/10.1016/j.cell.2026.07.039

Associated author manuscript NIHMS2201910/PMC13509204, not final/published-body equivalence. One original; corrected-proof/discovery identity does not authorize merging another version.

🟢 Source main238–286: DNA oligos are explicitly delegated to TableS7. Same-originalJATS SD8 identifies `NIHMS2201910-supplement-8.xlsx` as TableS7(primers/linkers/barcodes); otherS1–S6 captions describe contact statistics. The issue-version Table S7 workbook has since been recovered. Source80/200channel Ai/Bj uses 1:1annealedbarcode/linker and2xannealbuffer(100mMNaCl/20mMTris8/2mMEDTA); printed100μm not silently normalized into a derived stock model. Hi-C transposome uses Tn5MErev/ME-B **only**; ATAC's A+B preparation is a separate branch, not inherited.

🟢 Actual tissue10umsection: thaw37°C1min;1%FA/.05UulRNaseinhibitor5min;1.25Mglycine5min;3mMDSG/.05Uulinhibitor40min;glycine5min/waterwash/imaging. NP40lysis(.2%IGEPAL/10mMTris8/10mMNaCl/proteaseinhibitor/RNaseinhibitor)15min,DPBSstop,.5%SDS65°C10min,1%Triton5min,.5xDPBS5min. Adjacent H&Estain is a different tissue section, not productionRNA returned to same vessel.

🟢 RT mixture12.5ul5xbuffer/6.2ulMaximaHMinus/20.3ul.5xDPBS/9.6ulwater/.8ulinhibitor/10ul100uMRTprimer:RT30min then42°C90min. Whole primer/biotin placement/nucleotide inventory unassembled; source does not justify adding a guessed RToligo or repairing this printed recipe. Tissue stays onslide during subsequentcontactchemistry.

🟢 Hi-C digest200ul1xNEBr3.1,1Uul eachDpnII/DdeI/HinfI,.05Uulinhibitor/.1%Triton37°Covernight. WashNEBr2.1;blunt fill1xNEBr2.1/100uMdNTPmix/.2UulDNApolI RT2h, washT4buffer. Proximityligation1xT4buffer/16UulT4ligase/.1%Triton/inhibitorRTnight; **no biotin-dATP invented for this contactfill**. Then.1%SDS55°C1h,1%Triton/inhibitor5min;2xwash(10mMTris7.4/10mMNaCl/3mMMgCl2/1%BSA/.1%Tween/inhibitor).

🟢 Transposition50ul:1.87ulwater/5ulMErev-ME-Btransposome/16.5ulDPBS/25ul2xbuffer/.5ul1%digitonin/.5ul10%Tween/inhibitor,55°C1h;40mMEDTA5min/2xDPBSwash. Printed component summation/stock composition is retained without fabricated volume closure. A thenBorthogonal PDMSchannels applybarcodes37°C30min each, removing/washing chips between. Source master preparation1.5ulannealedbarcode+4ulmix gives5.5ul, while loading instruction says4.5ulperinlet: distinguish prepared stock and selected loading aliquot; leftover quantity/sourcehandling unassembled. DAPI300nMRT10min/2xwaterwash/imaging preserves spatialcoordinates; these are not extra molecularUMIs or physicalpixel aliquots.

🟢 WholeROI100ullysis(.4mgmlPK/1mMEDTA/50mMTris8/200mMNaCl/1%SDS)58°C2h; collectlysate60°Cnight. ZymoDNApurify/elute100ulwater. Actual40ulC1beads in100ul2xB&W capture100ulDNA RT1h; magnet separates **boundcDNA beads** from actual **gDNA supernatant**. No whole-lysate duplicate and no complete capture/yield claim. Source selects cDNA through streptavidin, but Table S7 identifies the internal biotin-dT in the RT primer.

🟢 Supernatant→Zymopurify20ulDNA,96°C5min/ice2min. Prepare12uMsplintP5mixture30.6ulwater/6ul100uMSL_P5_rc/8.4ul100uMS5MEA_N10/5ul10xRNA-ligasebuffer;95°C1min/cool.1°Cs to10°C/hold5min; dilute.75uM anduse10ul withDNA. Ligationmaster80ul recipe includes40ul50%PEG8000/12.5ulSCR(666mMTris8/132mMMgCl2)/10ul100mMDTT/10mMATP/1.25ul10UulPNK/6.25ul400UulT4ligase;37°C45min/65°C20min. Printed80ulrecipe sums/ATPvolume unassembled, not silently repaired. Source200ulPCRmixture150ulHighFidelity2xMasterMix/5ul10uMN70X/5ul10uMN50X/40ulwater;95°C5min/10–18cycles95°C30s56°C30s72°C60s/72°C5min; .7xSPRI/elute20ul. WholeP5splintsubstrates/primerroles/N10meaning remain unassembled; suffixN10 alone is not proof of a UMI.

🟢 BoundcDNAbeads:2x400ul1xB&W(.05%Tween/inhibitor),10mMTris8(.1%Tween/inhibitor),400ulwater. SourceTSOmixture described200ul but listedcomponents sum220ul(22uldNTP/44ul5xMaximabuffer/44ul20%Ficoll/88ulwater/5.5ul100uMTSO/11ulMaxima/5.5ulinhibitor); RT30min/42°C90min, washes. Model retains source mixture description/components without silently choosing a final concentration. Source220ulPCRmixture110ul2xKAPAHiFiHotStart/8.8ul10uMprimer1andprimer2/92.4ulwater is split into50ultubes; ambiguity whether8.8ul is each primer not silently resolved. Explicit50ul aliquots and remainder are preserved.95°C3min,5cycles98°C20s65°C45s72°C3min; **product separated from beads** before1xSYBR/qPCR. qPCR95°C3min;up to15cycles98°C20s65°C20s72°C3min, stopatplateau;72°C5min;.6xSPRI20ul.

🟢 Actual2ngcDNAstock aliquot diluted5ul,10ulTagmentDNA buffer/5ulAmpliconTagment mix55°C5min;5ulNTbufferRT5min. Add25ulPCRmastermix(15ulmix/1ulN50X/1ulN70X/8ulwater); source12cycles95°C10s55°C30s72°C30s with initial95°C30s/final72°C5min. .7xSPRI finalRNA library. Both libraryclasses have separate D5000QC/loading allocations, NovaSeqXPlusPE150. Computational sharedspatial assignment does not physically merge gDNA andcDNA branches.

🟡 Private partial source graph retains source-known onephysicalmastermix components/capturefractions/aliquots, explicit unavailable P5splintgeometry and exact source volume descriptions. Detailed catalytic/end/primer products, tableS7 oligos, read landing, actual sample/branch tube pooling and historicalvendor recipes remain unassembled. No complete chemistry/absence or published-error claim.

Source investigation closed at selected1/1/3originals beforeimplementation. Mandatorybundle scraper run; sourcefacts followed toselectedoriginals, inaccessibleoligos notcalledabsent.

Deferred:

- The PMC Table S7 route remains gated. The equivalent publisher table was recovered. SI1PDF chemistry relevance remains open.
- The cited Hi-C 3.0 contact steps were checked below. The Diagenode loading original remains unread.
- Exact occupied ligation and primer sites, complete native library
  geometry and the per-tube pooling and loading schedule remain open.


The RT, TSO, PCR, P5 splint, transposome and barcode/linker components
belong to their respective physical stocks. The model preserves these
stock identities and represents BSA as a component of the pre-tagmentation
wash. BSA carryover remains open.


## Cited contact-method review

The study's in situ Hi-C section cites Lafontaine et al. 2021, [Hi-C 3.0,
Basic Protocol 2, steps 13–23](https://doi.org/10.1002/cpz1.198).
That method digests with DdeI and DpnII and uses a Klenow fill-in mixture
that explicitly includes biotin-14-dATP before proximity ligation. The
Spatial Hi-C-RNA manuscript instead lists DpnII, DdeI and HinfI, then
DNA polymerase I and a dNTP mix for blunting. Its fill mix does not name
a biotinylated base. The graph now identifies blunt repair as the reaction
and leaves the inherited biotin chemistry unassigned. The study's later
streptavidin separation retains cDNA on beads and routes the genomic DNA
supernatant to the Hi-C library. The PMC download route returned a
preparing-download page. The publisher copy of Table S7 supplies the
downstream orders described below.


The associated manuscript's overview of Fig. 1A identifies the initial
RT reagent as a biotinylated poly(T) primer carrying a UMI and a universal
ligation linker. The RT graph now records those components and follows
the primer-derived biotin through to the cDNA capture. Table S7 gives the
complete order, including the ten-base UMI, linker and internal biotin-dT.

The study's [RNA preprocessing Snakefile](https://github.com/PengfeiGuo0123/Spatial-Hi-C-RNA/blob/3c03f58ffa2cef5dc370a1e213ce2c2ab463cb47/Data%20preprocessing/RNA_preprocess/Snakefile#L64)
specifies three forward-orientation motifs for Read 2 filtering, labeled
primer, linker 1 and linker 2. It skips Read 1 for those filters and permits
mismatches. These are search patterns in the sequenced read, so the model
uses Table S7 for the oligo orders and leaves physical junctions and exact
cycle spans open.

For the endogenous adult mouse-brain RNA preparation, the [accepted manuscript
STAR Methods, RNA library generation](https://pmc.ncbi.nlm.nih.gov/articles/PMC13509204/)
names N50X and N70X as separate components of the same prepared Nextera XT PCR
mixture. The graph follows the stopped tagmented cDNA into that amplification
and its product into the final SPRI cleanup. Table S7 defines the primer
families. The actual members and occupied sites remain open.

## Published Table S7 and the P5 splint stock

Cell's issue-version Table S7 is now in the source archive. The Primers
worksheet lists S5MEA_N10 with 5′ AmMC12 and 3′ AmMO, and SL_P5_rc with
5′ phosphate and 3′ AmMO. Their complementary handles define the
preannealed working duplex. The graph shows the selected aliquot in
the Hi-C P5 ligation step. The function of N10, its occupied genomic
contact and the sealed junction remain open.
[Published Table S7](https://ars.els-cdn.com/content/image/1-s2.0-S0092867426008718-mmc8.xlsx)

The Barcode Ai and Barcode Bj worksheets give the complete channel
orders. The preview uses A-1 and B-1 to show the independently
preannealed stock geometry for each array. Linker 1 pairs with the
A barcode and linker 2 with the B barcode in the computed stock views.
The same selected stock appears in its own ligation reaction. Its
placement on the incoming DNA or cDNA and the products of ligation
remain unresolved.

Table S7 lists four N50X and six N70X orders. The Hi-C PCR and
post-tagmentation RNA PCR both name these families. Their reagent
views show the common regions and variable index segment. The actual
member and occupied primer site in each preparation remain open. Each PCR shows a
selected duplex bounded by the reported primer families, with the
intervening sequence left unassigned. The same regional state is
carried into its own library cleanup, analytical split and loading.



## Genomic DNA library ligation and amplification

The accepted manuscript's “Hi-C library generation” section places
the custom P5 splint ligation on the denatured genomic DNA recovered
from the supernatant. That reaction feeds the separate N70X/N50X PCR
mixture and then SPRI purification. The model now records these as
ligation and amplification, with both primer contributions in the
single Hi-C PCR stock. Table S7 defines the splint and primer-family
orders. Their occupied contacts on the genomic DNA remain open.
[Accepted manuscript STAR Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC13509204/)

The accepted manuscript reports D5000 library QC and paired 150-base
acquisition on NovaSeq X Plus. Both library plans now record Read 1
and Read 2 explicitly. The QC aliquots are typed as analytical
material, and the Hi-C and RNA loading stocks stay separate. The
index run mask remains open. [Accepted manuscript, STAR Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC13509204/)

### Checkpoint 3900 source follow-up

The RNA library-generation Methods report a second amplification after bead separation and addition of SYBR Green. The graph now identifies the primers, polymerase and nucleotides carried by the recovered first-PCR material and represents the monitored reaction as physical PCR. Its product proceeds to SPRI and Nextera XT. The monitored PCR’s primer 1 and primer 2 assignments and their occupied contacts remain open. [Accepted STAR Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC13509204/)


## Read 2 in the separate Hi-C and RNA libraries

The published processing methods filter Hi-C Read 2 for the two
ligation linkers before alignment. The RNA workflow extracts both
spatial barcodes and the UMI from Read 2. Those assignments describe
the paired-end data used in analysis. Their base-by-base span on the
selected libraries and the loaded primer sites remain open.
[Published processing methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC13509204/)

## Read 2 intervals in the released preprocessing code

On the author repository's main branch, the Hi-C wrapper passes
linker-filtered original Read 2 to its barcode extraction script. That
script takes the two 8-base windows at 23–30 and 61–68, in B then A
order, and keeps base 118 onward for the second genomic alignment.
The separate RNA extractor uses the same barcode positions and reads the
RNA UMI from bases 99–108. These are one-based positions in the
filtered reads. The P5 splint's N10 interval has no assigned role in
this audit. The code at the archived tag was unavailable in this pass.
[Hi-C extractor](https://github.com/PengfeiGuo0123/Spatial-Hi-C-RNA/blob/main/Data%20preprocessing/HiC_preprocess/snakemake_Alignment/BC_process.py) · [RNA extractor](https://github.com/PengfeiGuo0123/Spatial-Hi-C-RNA/blob/main/Data%20preprocessing/RNA_preprocess/fastq_process.py)

The open Hi-C workflow starts at the retained genomic DNA supernatant.
The shared tissue preparation and the RNA-library path from captured
cDNA are in separate disclosures. For the Hi-C P5 ligation master, the
printed non-ATP volumes total 70 µL of a stated 80 µL. The remaining
10 µL are unassigned. The printed ATP value does not specify whether this
is stock or final concentration, and the diagram leaves its allocation
open.
[STAR Methods, Hi-C library generation](https://pmc.ncbi.nlm.nih.gov/articles/PMC13509204/)

## Retained intervals in both libraries

The selected Hi-C amplification keeps the genomic interval from the
earlier P5 ligation view. In the separate RNA branch, the selected
tagmented cDNA and indexed product keep the RT-primer UMI and a
transcript-derived interval. These are inferred views of the retained
regions. Their exact distance from the tag ends and the occupied
indexing-primer sites remain open.
[Associated STAR Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC13509204/)

For mouse-brain replicate 1, the Hi-C experiment SRX31223591 lists
eight runs, including SRR36186249. The companion RNA experiment
SRX31223592 lists SRR36186246. Both experiment records specify paired
NovaSeq X Plus libraries. The inspected metadata leave stored read
lengths open. The manuscript reports a paired 150-base instrument
program.
[Hi-C archive](https://www.ncbi.nlm.nih.gov/sra/SRR36186249)
[RNA archive](https://www.ncbi.nlm.nih.gov/sra/SRR36186246)
