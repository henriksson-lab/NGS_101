# S1-END-seq

Matos-Rodrigues et al. (2022), *S1-END-seq Reveals DNA Secondary Structures In Human Cells*, [defining article](https://doi.org/10.1016/j.molcel.2022.08.007).

## Selected RKO library and source scope

The matched untreated RKO run has a single 75-base read. The recovered
publisher supplement's Figure S2 compares 150-base paired-end and
75-base single-end data from GM15851. It does not change the RKO
assignment. The Wu neuronal method cited by the paper uses its own S1
conditions and then refers to standard END-seq. That neuronal route
is outside the selected RKO workflow.
[Selected RKO sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM6180989)
[Publisher Supplemental Information, Figure S2](https://ars.els-cdn.com/content/image/1-s2.0-S1097276522007602-mmc1.pdf)

Wong's cited END-seq protocol puts KAPA HiFi HotStart ReadyMix in
the USER reaction and supplies a second addition in the PCR master
mix. The schematic follows those two contributions as an inferred
reference for the selected route. The RKO deposit specifies a
separate KAPA quantification assay. The study's exact polymerase
stock, occupied library contacts, index acquisition and
version-of-record Methods comparison remain open. No reads were sampled.
[Wong END-seq, §3.5 steps 10–12](https://ccr.cancer.gov/sites/default/files/2021-07/END-seq%20Protocol.pdf)

## Earlier source audits

🟢 Associated author manuscriptPMC9547894 mainMethods203/209, Fig1caption636 and KeyResources821/823 read. One original; mandatory scraper run. The exact associated SupplementaryFiguresPDF route is gated; it has not been read. Published final/AM recipe equivalence is unverified. No superseded preprint, inferred final replacement or upstream diagram is authority.

## Preparation

🟢 Source10–20millioncells embedded in1%agaroseplugs. For S1 branch, ProteinaseK1h50°C then7h37°C; oneWB/threeTE washes, RNaseA1h37°C; threeWB, EB, twoS1buffer equilibration washes, each15min. S1buffer40mMsodiumacetatepH4.5/300mMNaCl/2mMZnSO4. Add200UThermoFisherS1 in100µlbuffer perplug,37°C30min; quench10mMEDTA. This source explicitly distinguishes its200U from1.8Uusedfor neuronalSSB detection; do not merge those applications or infer equal cleavage behavior.

🟢 Source then delegates standardEND-seq. Fig1caption outlines biotinylatedadapterligation toDSBends, sonication, streptavidincapture and addition ofIlluminasequencingadapters. The historical complete END recipe remains unassembled here; known outline is not permission to import a predecessor constructor wholesale. Cleaved/unreacted structural classes remain mixed until actual workup; S1 sensitivity is not a guaranteed structure-specific conversion.

🟢 KeyResources explicitly lists both END hairpin whole-orderings with5′phosphate, dU, biotindT and terminalphosphorothioate. Inventory is retained verbatim; U is chemically dU, not silently replacedbyT/N in molecule inventory. Without inspecting linked END detailed originals, this inventory alone does not validate wholeproducts/USERcleavage/readlanding.

🟢 DefaultNextSeq550SE75; source also says150bp paired-end kits in'MiSeq200' (literal source label retained, not instrument correction). Treatment/control libraries run inparallel sameflowcell; exact loading quantities/pool composition unassigned. Neither independent PacBio WGS norcellcycleEdU/DAPI staining is incorporated into the S1library chemistry.

## Scope and open work

🟡 Notes/privatepartialgraph establish the source-specific200US1frontend and actual known outline; linkedEND operations, whole products, PCR/index/read geometry and originalSI remain unassembled. No publicationabsence or final/AM equivalence claim. P1 and baselineEND are same-paper branches, not automatically separate collected methods. No fabricated source document represents an unassigned value.

Computedwholemodified5′→3′orderings (dUretainedchemically; starsarePSbonds):

- Adapter1: {{= chem.RAW1 }}
- Adapter2: {{= chem.RAW2 }}

## Conditional adapter folds

The associated manuscript Key Resources entries (PMC9547894 text 821 and
823) give both modified adapter orders. The model checks complementary
terminal arms in a possible fold of each single strand and displays the
exposed terminal 3′ thymidine. The ordered dU, biotin and
phosphorothioate inventory is preserved. The prepared genomic recipient
ends and actual ligation junctions remain unassigned.

## Library finish after the second hairpin

The defining manuscript reports S1-END-seq on endogenous human DNA,
including the MCF10A comparison and the iPSC series. Its Methods refer
the post-S1 steps to standard END-seq. The [Canela 2016 END-seq Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6299834/)
open both dU-bearing hairpins with USER after the second ligation, then
amplify the linear preparation with TruSeq primers. The local model
shows those steps and carries a representative duplex into sequencing.
The exact opened termini, occupied primer sites, study cycle count and
index remain open. The Wong and Wu references and defining supplemental
figures still need review for scope and applicability.

The [associated manuscript Key Resources](https://pmc.ncbi.nlm.nih.gov/articles/PMC9547894/) lists KAPA Library Quantification Kit KK4824 under commercial assays. The [Roche technical sheet KR0405 v9.17](https://rochesequencingstore.com/wp-content/uploads/2017/10/KAPA-Lib-Quant-ILMN_9.17-IfU_1.pdf) identifies the Universal formulation and the P5/P7 primer pair. The manuscript sequencing paragraph does not assign that kit to a specific S1-END-seq library aliquot or state where both primers land.

## Selected untreated RKO readout

The selected RKO replicate's GEO extraction protocol specifies KAPA library
quantification and single-end 75-base sequencing on a NextSeq 550. The
private graph represents the quantification as a separate analytical
aliquot. The linked ENA run has 3,389,131,125 bases across 45,188,415
deposited spots, exactly 75 bases per spot. The relationship between the
study's indexes and the instrument's acquisition remains open.
[GEO GSM6180989](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM6180989)
[ENA SRR19364489](https://www.ebi.ac.uk/ena/browser/view/SRR19364489)

The associated manuscript refers the post-S1 library preparation to
END-seq. The cited 2016 Methods describe blunting and dA-tailing in
the plugs before the first hairpin. The inferred local view shows a
blunt selected duplex end and then the 3′ dA used for the first adapter.
After shearing and streptavidin capture, the cited method separately
repairs and dA-tails the new end before attaching the second hairpin.
The model draws each recipient end locally. The actual native ligation
junctions remain open. The 2016 Results assign Read 1 to the processed end, which
supports the readout for this referred method. The remaining delegated
procedural sources and defining supplement are open. No reads were sampled.
[Canela 2016 END-seq Methods and Results](https://pmc.ncbi.nlm.nih.gov/articles/PMC6299834/)

### Inferred hairpin contacts and selected RKO acquisition

The selected route keeps the first biotinylated adapter on the captured DNA across shearing and bead recovery. The cited END-seq route supports two prepared 3′ dA recipient ends, and the two exact ordered hairpins expose complementary 3′ dT ends in their inferred stems. The diagram follows one compatible ligated product class through USER opening. Exact native occupancy and the final PCR primer contacts remain open.

The [SRR19364489 run record](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRR19364489&rettype=full&retmode=xml) identifies GSM6180989 untreated human RKO as NextSeq 550 single-end. Its 45,188,415 deposited spots each contain one 75-base read. The archive has no deposited index stream. Instrument index acquisition, the exact study indexes, and the priming site remain open.

## Version-of-record attempt (2026-12-21)

🔴 The published Molecular Cell article ([doi:10.1016/j.molcel.2022.08.007](https://doi.org/10.1016/j.molcel.2022.08.007), PDF `https://www.cell.com/action/showPdf?pii=S1097-2765(22)00760-2`) returned HTTP 403 to the automated fetcher. The Methods are still read only in the author manuscript PMC9547894, which cannot stand in for the version of record. The `pending` hold on adapter junctions, kit allocations and primer sites stays open and the protocol stays disabled until the published Methods are downloaded interactively and compared.
