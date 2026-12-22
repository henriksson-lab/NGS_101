# m6A-ORL-Seq

[Xie et al., Transcriptome-wide profiling of N6-methyladenosine via a selective chemical labeling method](https://doi.org/10.1039/d2sc03181g), Chemical Science2022.

🟢 Read the published defining main, PMC9600483, Figure1 and Methods73–121; published ESI part10, S20–S22, with actualPDFp20/21 tables and TableS1 oligos. The third original, supplementary XLSX-s001, was inspected only for its first `MeRIP_1` sheet header/coordinate rows: it is analytical data, not a chemistry source for this model. Mandatory whole-bundle scraper pointers were verified against the selected originals. The source investigation is closed at three originals. This is a private, source-qualified partial model.

## Selected chemical preparation

🟢 The selected branch begins with5µg HEK293T poly(A)+RNA, fragmented70°C15min to the source60–200nt range. RNA extraction/DNase/poly(A) capture is source-described upstream; complete historical kit operations and actual RNA sequences remain outside this graph. Model oligo, total-RNA, MeRIP and SELECT controls are not merged into this branch.

🟢 Main Figure1 and Methods describe sequential N-nitrosation of m6A to Nm6A, TDO reduction to Am6A, then BA-probe labelling to biotin-bearing Bm6A, with RCC purification after each chemical treatment. The RNA N-nitrosation route uses NO exposure and a4°C20h incubation in3M acetate4.5/2mM EDTA; the selected total/poly(A) RNA TDO route uses100mM TDO/300mM carbonate-bicarbonate10/2mM EDTA,50°C10min in30µl. BA labelling uses2mM BA/100mM MES/10%DMF5.5,37°C1h in50µl. Prepared NO, TDO and BA are physical molecular reactants, not catalyst defaults. Reagent manufacture is outside the graph.

🟡 The local typed residue markers follow that source order without asserting a complete atom map, conversion probability or occupied transcript. Unreacted RNA and side changes A→I, G→X and C→U remain possible/source-described classes; the nucleoside conversion yield is not assigned to transcript RNA. The source also discusses m6Am, so the preparation does not establish exclusive m6A specificity.

🟢 Add50µg yeast tRNA carrier **after** the three chemical treatments. Source25µl C1 streptavidin beads are prewashed twice with200µl100mMNaOH/50mMNaCl and twice with RNase-free water; resuspend in100µl binding solution (10µl source high-salt buffer plus90µl water). Bind for 1 h and carry only the bead fraction forward into three 1 ml high-salt washes. Binding supernatant and wash waste are separate fractions. The retained beads can carry background RNA. Elute first with50µl100mM DTT37°C15min, collect supernatant, then apply a second50µl DTT50°C5min to the residual beads. Pool the two actual eluates, RCC-clean and quantify with Qubit. Select50ng for library construction; stock and analytical aliquots remain separate.

🟢 Figure1B labels the released species Tm6A (thiolated m6A). DTT cleaves the **BA disulfide linker**, leaving a thiolated adduct attached to the RNA. It does not restore unmodified m6A or cleave the noncovalent biotin–streptavidin bond. Biotin-side material can remain with beads; whole fragment/adduct and carryover populations remain unassembled.

## Source library construction

🟢 ESI10a treats5µl RNA with1µl10×PNK buffer,1µlPNK,1µl inhibitor and2µl water,10µl total;37°C1h/65°C20min. The table lists no ATP addition. The model therefore does not claim this creates RNA5′ phosphate; the source-compatible intended3′OH ligation class remains unassembled rather than being assigned to every molecule.

🟢 ESI10b RNA3′ linker is `5′rAPP-AGATCGGAAGAGCGTCGTG-3SpC3`:{{= chem.RNA_LINKER_LENGTH }}DNA nucleotides, a5′ adenylate activation group and a non-nucleotide3′C3 blocker. The adenylate is an activation/leaving group, not an extra nucleotide in the linker backbone. Add1µl10µM linker to10µl RNA,65°C5min/ice; add14.5µl ligation mix (2.5µl buffer,2.5µl100mM DTT,7.5µl50%PEG8000,1µl Rnl2truncatedKQ,1µl inhibitor), making25.5µl. Incubate25°C2h/16°C overnight. Apply5′ deadenylase30°C1h **then** RecJf37°C1h. OCC-elute12µl and transfer10µl, retaining the untransferred remainder separately. Workup does not guarantee complete adapter/off-product removal.

🟢 RT primer is `ACACGACGCTCTTCCGATCT`,{{= len(chem.RT_PRIMER) }}nt. Its3′{{= chem.RNA_LINKER_LENGTH }}nt pair to the linker; the first5′A remains unpaired. Add1µl2µM primer to10µl RNA,65°C5min/ice, then9µl SSIII reaction mix (4buffer/2dNTP/1DTT/1enzyme/1inhibitor),20µl total. Source program is25°C3min/42°C7min/52°C30min/4°C hold. The immediately following instruction says not to raise samples above37°C to avoid denaturing conditions. Both are retained: its handling scope is ambiguous, and the model does not rewrite the stated RT program or impose a global37°C ceiling.

The following local duplex uses a partial postligation template: upstream RNA is inferred/unassembled, and the known19nt linker retains its3′C3 blocker. The donor's activating AMP has already left during ligation. Released AMP stays copresent with RNA/linker/off-products through the deadenylase/RecJf reaction mixture until OCC workup; its partition and recovery remain unassigned.

```
{{scene: chem.rt_binding_scene()}}
```

🟢 Add1µl ExoI37°C30min; then10µl1MNaOH/10µl0.5MEDTA/10µlwater65°C15min to hydrolyse RNA. OCC-elute7µl/transfer6µl. Add0.3µl80µM DNA5′ adaptor `5Phos-NNNNNNNNNNAGATCGGAAGAGCACACGTCTG-3SpC3` plus1µl DMSO,65°C5min/ice. This is{{= chem.DNA_ADAPTER_LENGTH }}backbone nucleotides; SpC3 is a non-nucleotide blocker, not an appended C. Add12.7µl mix (2buffer/.2ATP/9PEG/1.5Rnl1),20µl total;25°C overnight, OCC-elute30µl. Known donor ends are represented narrowly; whole cDNA acceptor geometry and product remain inferred/unassembled.

## Identifiers, QC and sequencing

🟢 Main119 calls the source N10 a random decamer barcode ligated to fragments, but also says preprocessing removes a **random hexamer**. ESI10d prints ten Ns. The physical model retains N10 and assigns only the stated random inline-barcode role; it does not infer a UMI, deduplication rule, cell identity or sample identity. The N10/N6 processing discrepancy remains unresolved and visible in the graph evidence notice; no silent normalization is applied.

🟢 ESI10e takes3µl of the30µl cDNA for10µl qPCR with5µl SYBR master mix and1µl each10µM forward/reverse primer. TableS1 gives FP `CAGACGTGTGCTCTTCCGATCT` ({{= len(chem.QPCR_FORWARD) }}nt) and RP equal to the RT primer. This QC aliquot is separate from production. ESI10f transfers23µl from the remaining27µl to50µl PCR with25µl Q5 UltraII master stock plus1µl each named NEB universal/index primer; nominal4µl remains untransferred. The one master stock supplies nucleotide/enzyme/buffer components, not separate fresh additions. Whole NEB primer bodies/index choices are unassembled rather than borrowed by product name. Cycles refer to qPCR; source98°C30s, cycling98°C10s/65°C75s,65°C5min final/4°C hold.

The one5µl prepared SYBR qPCR stock supplies copresent enzyme, nucleotide, fluorescent-dye and buffer components. Their separate doses and full identities remain unassigned.

🟢 Add45µl beads to50µl PCR (0.9×), elute23µl/transfer21µl and store at−20°C before sequencing. The actual loading allocation is separated from retained stock. Main reports HiSeqXTen PE150. Exact run primers, index identities/lengths and binding/read geometry remain unassembled; readout/peak-calling/trimming are computational, not physical cleanup. Physical RNA adducts, RT-stop signatures and copied DNA are distinct classes.

## Limits

🟡 Whole atom-resolved chemical products, RNA occupancy/end heterogeneity, reaction yields, all side products, RNA/cDNA ligation junctions, complete PCR/library molecules, kit operations and sequencing-primer landing remain unresolved. Source-labelled comparisons, chemical-reagent synthesis and predecessor recipes were not imported. The3′OH acceptor views are inferred by construction; narrow source-known donor ends do not establish all ligation products. No missing-information claim, full chemistry audit or second absence pass is made.

## Component ancestry and analytical primers, 2 November 2026

🟢 Published ESI section10 (text568) explicitly calls its library construction a
modified version of reference9. That reference is Li, Xiong et al., Molecular
Cell68:993–1005 (2017), the m1A-MAP paper, DOI10.1016/j.molcel.2017.10.019;
the cited authors and bibliographic identity were checked. This is a
post-enrichment library-construction relationship, not inheritance of m1A
selection chemistry or an imported m1A-MAP library.

The ESI TableS1 `FP-Library-qPCR` and `RP-Library-qPCR` are analytical primer
stocks for the section10e cycle-selection assay. Their names do not denote
upstream sequencing libraries. The assay consumes a cDNA aliquot and determines
the amplification schedule; it does not add a new biological identifier. Source
section10f's preparative PCR remains a separate operation. Exact occupied
whole-library geometry is still unassembled in this private model.


## Publication readiness

The selected 293T poly(A) RNA graph now has a working private preview. It displays the published adapter sequences in their ligation context, the local RT-primer duplex, and both published source discrepancies. The RNA concentration aliquot is typed as QC. The endpoint records paired-end 2 × 150 acquisition and leaves the index layout open.

The cited m1A-MAP author manuscript describes the same modified 3′ linker, RT primer and 5′ adapter, and the same deadenylase-before-RecJf order. Its method specifies TGIRT, distinct cleanup and explicitly written PCR primers. The m6A-ORL-seq ESI instead specifies SuperScript III, OCC workups and named NEB universal/index reagents. The predecessor documents inheritance of those local library components. Its PCR primers do not establish the reagent identities or study index choices in m6A-ORL-seq. [m1A-MAP author manuscript, STAR Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC5722686/)

The exact preparative NEB primer set and index choice remain unresolved and hold publication. The selected ESI's own library sequence and QC primers are preserved. Other historical kit details and complete physical library geometry also remain open.

## Conditional preparative PCR contact — 2026-12-04

Published ESI §10f names an NEB universal primer and an NEB index primer.
NEB's E7335/E7500/E7710/E7730 manual, Index Primers Set 1 table, gives
an index-primer 3′ tail that is complementary to the 22-base DNA adapter
body printed in ESI Table S1. The private page now computes this local
contact on the representative ligated cDNA. It leaves the primer's
upstream region unassigned and shows the contact as conditional. ESI §10f
names the Q5 master-mix catalog number, which does not identify a primer kit.
The exact study primer set, index choice and first-cycle occupancy remain
open. The m1A-MAP primer stock is not substituted.
[NEB index-primer manual, p. 5](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7335.pdf#page=5)

### Library handoff

Published ESI §10g describes transferring 21 µL of the 23 µL post-PCR
eluate to a new tube for storage at −20 °C, followed by HiSeq X Ten
paired-end 150-base sequencing. The graph retains that transfer. The
source section leaves the sequencer loading allocation unspecified.

### Universal primer on the first PCR copy

The NEB index-primer family manual prints the universal primer order,
including the phosphorothioate bond before its terminal T. A conditional
index-initiated copy can retain the complete complement of the source
RT primer, including the initially unpaired 5′ A. The terminal 20 bases
of the universal primer pair to that copy. The private page now shows
both conditional contacts in reaction order. The exact study primer
set, index and occupied PCR products remain open.
[Published ESI](https://pmc-oa-opendata.s3.amazonaws.com/PMC9600483.1/SC-013-D2SC03181G-s002.pdf) · [NEB manual, p. 5](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7335.pdf#page=5)

### Preparative primer and amplified-library recovery audit

ESI §10f names NEB universal and index primers. Table S1 prints the
analytical qPCR primers and several library components but does not
identify the ordered preparative set or selected index. The matched
293T poly(A) RNA record GSM5623229 also names NEB primers without
providing a set or sequence. The checked vendor-family contacts remain
reference views. The preparative-primer source item still blocks
publication, and the article’s linked analysis repository remains a
follow-up target for any sample sheet or primer evidence.
[Published ESI](https://www.rsc.org/suppdata/d2/sc/d2sc03181g/d2sc03181g2.pdf) ·
[Study sample GSM5623229](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM5623229)

ESI §10g supplies the selected workup. VAHTS beads capture the
amplified DNA, two ethanol washes are removed, and TE elutes the
library before the reported 21 µL transfer. The schematic now shows
those fractions separately. GSM5623229 describes bead or gel cleanup
alternatives without specifying their application to this workflow.

The study's [GEO sample GSM5623229](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM5623229)
links the treated 293T second replicate to SRA SRX12580374 and identifies
HiSeq X Ten. Its Data processing section describes adapter trimming,
duplicate filtering, terminal clipping and downstream use of properly
paired alignments. The ten-base trim settings do not independently settle
the physical random-region discrepancy between the source oligo order and
the step description. RunInfo identifies paired HiSeq X Ten run
SRR16301592, averaging 300 bases per spot, consistent with the reported
150-base mates. No reads were sampled.
[NCBI run metadata](https://trace.ncbi.nlm.nih.gov/Traces/sra-db-be/runinfo?acc=SRX12580374)


### Checkpoint 13380

The paper-linked analysis repository's README and top-level inventory describe trimming, mapping, peak calling and stop-site analysis. The linked mapping script could not be retrieved. The inventory supplies no study-specific primer set or selected index assignment. The private page now places the reported paired 150-base library readout before the selected cDNA route and gives the isolated qPCR aliquot and conditional PCR contacts their own disclosures. [Author repository](https://github.com/sqhan-whu/m6A-ORL-Seq) · [Published ESI](https://www.rsc.org/suppdata/d2/sc/d2sc03181g/d2sc03181g2.pdf)


## Mate-specific fragment-barcode processing

The study links an author mapping script. At revision `d436a357`, it runs paired adapter and quality trimming, then FASTUniq, then removes ten bases at the 3′ end of Read 1 and ten at the 5′ end of Read 2. That convention supports the library’s printed N10 fragment barcode and differs from the article’s random-hexamer wording. The readout states the trim positions in processed mates. It leaves the original acquisition register, study PCR primer pack and index open.

[Published Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC9600483/) · [Author mapping script](https://raw.githubusercontent.com/sqhan-whu/m6A-ORL-Seq/d436a35762090dd4c2e3487ddd47193afaa352fb/1_m6AMapping.py)

## NEBNext preparative primers and predecessor status — 2026-12-21

🟢 Published ESI §10f lists "Universal primer (NEB)" and "Index primer (NEB)" as separate 1 µL entries beside M0544L. 🟢 The RT primer `ACACGACGCTCTTCCGATCT` and the 5′ adaptor body `AGATCGGAAGAGCACACGTCTG` are printed in ESI §10c/§10d.

🟡 Under the 2026-12-20 standard-vendor-chemistry rule, the model now draws the NEBNext universal primer and the NEBNext single-index primer frame (P7, a six-base index, the TruSeq Read 2 arm) as inferred inputs. The index primer's Read 2 arm pairs over the 22-base adaptor body. The universal primer's 3′ 20 bases equal the RT primer and pair to the copied RT region. The page shows the resulting P5–P7 library with TruSeq Read 1/Read 2 sites. The selected sample index stays a placeholder, and the index read is listed as unassigned. [NEB E7335 manual, p. 5](https://www.neb.com/en/-/media/nebus/files/manuals/manuale7335.pdf#page=5)

🔴 ESI §10 begins "This protocol is a modified version according to a previous report [9]" (m1A-MAP, Li et al., Mol. Cell 2017, 68, 993). Only the PMC author manuscript is on disk. The publisher route returned an HTML page. Under the 2026-12-20 user rule, the version of record https://doi.org/10.1016/j.molcel.2017.10.019 is still needed, and the protocol stays disabled until it is downloaded and read.
