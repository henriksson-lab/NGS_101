# inDrops-2

**Defining source:** doi:10.1093/nar/gkae1312.

## Indexed libraries and primer contacts

**IVT.** The selected RNA fragment carries the bead-derived Read 1 handle, the
two barcode blocks, the UMI and part of the transcript. PE2-N6 reverse-transcribes
this fragment. Its fixed 34-base arm supplies the Read 2 site and its 3′ random
hexamer remains beside the copied transcript. PE1 binds through a 14-base shared contact
on the copied v1 handle and extends to make the full Read 1 arm. PE2-Ind binds
through its 13-base tail to the copy of the PE2-N6 arm, adding P7 and the sample
index. The inDrops-2 IVT Methods and Supplementary Protocol 1 use 90 seconds of
RNA fragmentation, Maxima H minus for second RT and ten indexing PCR cycles.
The HiSeq 2500 reference uses at least 58 Read 2 cycles and includes a separate
PhiX control. The main Methods report some other acquisitions at 35 cycles or more.

**Template switching.** The barcode-end fragment retains the 21-base v2 capture
handle. Its 3′ dA ligates to the phosphorylated Ligation FWD strand. The dA and
FWD sequence together encode the full Read 2 contact in the completed duplex.
The PE2-ind primer copies this covalently joined strand using its 21-base
contact, and the forward PCR primer uses the 21-base bead-derived site on that
copy to add P5. The successful copying path uses the demonstrated dA-to-adapter
bond. The reciprocal ligation on the companion strand remains open.

The six index members in corrected Table S1 define the six-variable-base
family shown for each branch. The selected sample member is open. The reported
eight-cycle i7 acquisition extends two cycles past the physical index. The IVT
full-length primer in the Methods and corrected Table S1 has a linker ending in
`CCTT`. Supplementary Protocol 1 and the published STAR setting instead end it
in `CCAA`. Protocol 1 also prints a shorter upstream PE1 handle. Both variants
produce the same complete Read 1 arm from their shared 14-base contact. The
diagram follows the shared Methods and workbook construction, with IVT first
barcode and UMI widths open. The TS diagram follows
the established 8 + 4 + 8 barcode/linker and eight-base UMI layout.

The cited NEBNext Ultra II FS E7805 manual, version 4.0 (July 2023), documents
fragmentation and end prep in one mixture, followed by addition of the ligation
mix. The study's own blocked duplex, cleanup and indexing primers apply here.
The performed manual revision and exact reciprocal fragment-end chemistry
remain open.
[Published article and corrected oligo workbook](https://pmc.ncbi.nlm.nih.gov/articles/PMC11724362/)
[NEBNext Ultra II FS instruction manual, §§1.1–1.2](https://www.neb.com/en/-/media/nebus/files/manuals/manuale6177-e7805.pdf)

## Sources read (round 2026-10-17-breadth-first-11)

Published article PMC11724362 (JATS `nar_gkae1312_PMC11724362.xml.txt`): Methods lines 105 (encapsulation, RT-lysis mixes, photo-release, RT), 113 (inDrops-2 IVT library), 117 (inDrops-2 TS library), 121–125 (V1/V2 bead synthesis and full-length primers). Corrected supplementary workbook, Table S1 (lines 16–55) and the heads of Tables S2–S5. Supplementary Protocols 1–4 were not re-read in this capped pass. The bioRxiv preprint is superseded and was not used.

## Molecular boundary

🟢 The two inDrops-2 implementations differ from encapsulation onward, so the model splits them before the droplet step (Methods line 105):

- **IVT:** v1 beads (T7 promoter, PE1 Read 1 site, two-part cell barcode, UMI, oligo(dT)); RT-lysis mix with Maxima H minus; UV photo-release; RT in droplets. Then second-strand synthesis (NEBNext Ultra II non-directional module, 2.5 h 16 °C), HiScribe T7 IVT (15 h 37 °C), RNA fragmentation (Ambion, 70 °C 1.5 min), random-primed RT with `PE2-N6` (Maxima H minus), and 10 cycles of KAPA HiFi PCR with `PE1` and `PE2-Ind` primers, 0.6–0.8× dual SPRI (line 113).
- **TS:** v2 beads; the RT-lysis mix itself contains 50 µM TSO, so template switching happens in the droplet RT. Then 14 cycles of KAPA cDNA PCR with cDNA FWD/REV primers, NEB FS DNA Library Prep fragmentation (8 min 37 °C) with end repair/dA-tailing (30 min 65 °C), ligation of the annealed modified adapter (55 nM, 15 min 20 °C), and 14 cycles of NEBNext Ultra II Q5 PCR with the Forward PCR index primer and `PE2-ind` primers (line 117).

🟡 Model correction: the earlier graph applied Tn5 tagmentation to both branches and placed template switching after a shared RT. Neither matches the article; both were replaced.

## Read layout

🟢 IVT: R1 54 cycles, i7 8, R2 ≥35 (NextSeq550/HiSeq2500). TS: R1 28 cycles, i7 8, R2 35–92 (line 117). The Table S1 PE2 indexes are 6 nt, so the 8-cycle i7 read runs 2 cycles past the printed index (🟡 derived).

## Published discrepancies

🟢 **v1 bead primer.** The Methods (line 121) give the full-length v1 primer as `/5Acryd/PC/CGATGACG TAATACGACTCACTATAGGG ATACCACCATGG CTCTTTCCCTACACGACGCTCTTCCGATCT[11 positions] GAGTGATTGCTTGTGACGCCTT[8 positions] NNNNNNNN T19`. Table S1 prints `CGATTGATCAACG [T7] ATACCACCATGG ...CCGATCT 1234567890 GAGTGATTGCTTGTGACGCCTT 12345678 NNNNNN TTTTTTTTTTTTTTTTTTTV`. The Table S2 bc2 primers (e.g. `bc2.1`) carry `AAAAAAAAAAAAAAAAAAA NNNNNNNN [8]`, which matches N8/T19. The Table S2 bc1 windows vary in length (8–11 nt). The model draws role-level barcode/UMI segments and does not choose between these values.

🟢 **v2 bead stub.** The Methods (line 123) give `/5Acryd/CGATGACG(PC)CTACACGACGCTCTTC-3′`. Table S1 lists a "V4 DNA stub" `/5Acryd/CGATGACG/PC/CTACACGACGCTCTTCCGATCT`. Table S4 `P_Bcd1` oligos begin `/5Phos/CGATCT…`. Ligating them to the Methods stub would rebuild `…CTTCCGATCT` (🟡 derived). The full-length v2 primer ends in T18 in the Methods (line 125) and T19 in Table S1. The page shows both discrepancies.

## Evidence boundary

🟢 The two amplification implementations remain explicit branches of one named protocol rather than being blended into one reaction.

## Oligo source audit

🟢 The published article's Methods (`nar_gkae1312_PMC11724362.xml.txt`, “Synthesis of V1 beads” and “Synthesis of V2 beads”) prints the full hydrogel-bead primer architecture for both versions, including the 5′ acrydite and photocleavable spacer. The corrected supplementary workbook `nar_gkae1312_supp_gkae1312_supplemental_files_gkae1312_Supplementary_Tables_Corrected.xlsx`, Table S1, gives the other reaction oligos with their modifications; Tables S2–S5 give the barcode primers and whitelists.

🟢 For the **IVT** branch, Table S1 identifies the v1 bead primer, `PE2-N6` "2nd step RT primer" (`GTG ACT GGA GTT CAG ACG TGT GCT CTT CCG ATC TNN NNN N` as spaced in the table), `PE1` PCR primer and six `PE2-Ind` indexing primers. The article describes a T7-promoter-containing v1 bead stub as `5′-/5Acryd/PC/CGATTGATCAACG TAATACGACTCACTATAGGGATACCATCTACACTCTTTCCCTACACGACGCTCTTCCG-3′`.

🟢 For the **template-switching** branch, Table S1 specifies a stub labelled "V4 DNA stub" `/5Acryd/CGATGACG/PC/CTACACGACGCTCTTCCGATCT`, template-switching oligo `AAGCAGTGGTATCAACGCAGAGTACATrGrGrG`, cDNA forward/reverse primers `CTACACGACGCTCTTCCGATCT` and `AAGCAGTGGTATCAACGCAGAGT`, and adapter-ligation oligos `/5Phos/GATCGGAAGAGCACACGTCTGAACTCCAGTCAC/3ddC` and `/5AmMC6/GCTCTTCCGATCT`. The table also gives the indexed PCR primers and marks the terminal `*` as a phosphorothioate linkage.

🟡 The barcode windows shown as numbered positions in Table S1 vary by bead. Tables S2–S5 contain the barcode families. The invariant primer contacts can be placed on each branch without choosing an individual barcode or index.

## TS adapter end and local ligation product

The published Methods (XML text line 117), corrected Table S1 (workbook text
lines 47–48), and Supplementary Protocol 2 (Table 2 and steps 5–7, text
lines 172–180 and 413–450) establish the dA-tailed fragment class, the
modified adapter strands, and their annealing before ligation. The
bundle's primer scraper was run, and the adapter sequences and modifications
were checked against both printed tables.

🟡 The terminal 12 bases of the paired core leave the REV strand's 3′ T
exposed. The fragment 3′ dA pairs with that T and its 3′ hydroxyl joins the
FWD strand's reported 5′ phosphate. The FWD strand retains its distal
3′ dideoxy-C block, and REV retains its 5′ amino modification. The local
product follows the barcode-bearing fragment at one end. Reciprocal
sealing requires a fragment 5′ phosphate, which remains unassigned in
this source scope. The indexed-library section shows the supported primer contacts on the selected fragment. Its fragmentation coordinate remains open.

Both published library-preparation Methods put 0.6–0.8× SPRIselect
after indexing PCR. The graph now follows each independent PCR
product through physical size selection to its retained sequencing
library. Recovery of individual fragment classes remains open.
[Published Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC11724362/)

## Recovery of barcoded cDNA from droplets

The published inDrops encapsulation Methods and Supplementary Protocols
1 and 2 describe heat inactivation, emulsion breaking and transfer of
the cDNA-containing supernatant to a centrifugal filter. The hydrogel
beads stay on the filter, while the barcoded cDNA flows through. Both
branches now show these independent workups before their distinct
downstream reactions. The rejected bottom phase and filter-retained
beads are separate fractions. Exact molecular recovery remains
unassigned.

## TS ligation cleanup and indexing input

The template-switching workflow now carries barcode-end and internal
fragments into the same ligation mixture. After the 0.8× SPRIselect
cleanup, the protocol recovers 40 µL and takes 20 µL into indexing
PCR. The other half stays separate. PCR requires the appropriate
primer sites, while the cleanup can retain different fragment classes.
[Published TS library Methods and Supplementary Protocol 2, steps 7–8](https://pmc.ncbi.nlm.nih.gov/articles/PMC11724362/)

### Final DNA QC and the two loading routes

Supplementary Protocol 1, steps 10–11, and Supplementary Protocol 2,
steps 9–10, specify examining a diluted aliquot of the size-selected
DNA on a High Sensitivity DNA chip. The workflow retains the rest of
each library for separate sequencing dilution. The IVT protocol gives
a HiSeq 2500 reference setup at 10 pM with 7.5% PhiX Control v3. The TS
protocol gives platform-dependent loading concentrations. These are
protocol settings. The main Methods describe other acquired run
configurations, which remain separate from this loading example.
[Published article and Supplementary Protocols](https://pmc.ncbi.nlm.nih.gov/articles/PMC11724362/)


For the TS route, corrected Table S1 supplies the retained Read 1 handle,
TSO DNA region and both cDNA-amplification primers. An inferred
representative switched strand enters recovery with its cell-barcode and
UMI features. The cDNA REV primer makes the founding copy, supplying the
opposite cDNA FWD site in the paired interval. The bounded PCR product
preserves the two identifiers through the reported 0.8× SPRI recovery.
The bead stub, poly(dT) extent and detailed switch junction remain open.


The main Methods specifies 14 cDNA amplification cycles and a 0.8×
post-PCR SPRI cleanup for the TS route. Supplementary Protocol 2,
section 4, lists 15 total cycles for primary cells and 12 for cell
lines, then 0.6× SPRI cleanup. The displayed route follows the main
Methods for these steps; sample-level assignments remain open.
