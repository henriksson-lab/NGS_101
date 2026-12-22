# snmC2T-seq — nuclear RNA and methylome

## Active source scope

Inspected in the capped2026-10-18 migration: Published PMC9004682 Results215 and Methods540–554; published mmc1.pdf title/FigureS1 specificity and modality-comparison caption; published mmc9.xlsx TableS8 Neuron Marker One_vs_Rest header/first entries, marker data not recipe. Source-qualified2018 finishing component reused from same-batch verified PMC6147798 Methods149–153 and MOESM1 SupplementaryMethods/Table2; no additional original opened for this reuse.

## Native declarations

Selected brain nuclear RNA/methylome subworkflow: source DNA-dU/C3 RT oligos and RNA/LNA TSO tail, newly synthesized5mC cDNA body,14-cycle nuclear cDNA PCR, UDG-only abasic treatment and later alkaline cleavage,25µlCT/90µl binding modifications. Independent genomic DNA/RNA/cDNA classes stay physically mixed; mCH modality partition is computational. Nuclear finishing explicitly inherits2018 RP-H/Adaptase/PCR/recovery order, while whole-cell2017/N9 assumptions are excluded. New copies encode methylation as bases rather than chemically inheriting5mC. The inherited invariant PCR ends and the selected AD001 barcode are represented. The selected dual index members and exact Adaptase junction remain open.

🟢 Published RT oligos contain **DNA deoxyuridines** that allow UDG treatment; U here does not make the primer an RNA strand. TSO_3 separately contains explicit `rGrG+G` RNA/LNA terminal modifications. The selected brain oligos have5′C3. Their later primer-derived end retention/abasic cleavage boundaries remain unassigned. Body cytosines newly synthesized using5-methyl-dCTP are distinguished from original oligo bases.

🟢 The selected brain-nuclear cDNA PCR has14cycles. Cultured nuclei use15cycles; whole cultured cells use12cycles and the earlier2017 snmC finish. Those routes are separate alternatives. Brain UDG-only treatment creates abasic sites; subsequent alkaline desulfonation supplies cleavage. Hydrolysis/abasic formation is not a physical discard fraction.

🟢 The nuclear finishing method explicitly cites2018 snmC-seq2; this justifies reuse of its RP-H-based operation order, not treating genomic DNA and methylated cDNA as identical substrates. The two populations stay distinct throughout copied/Adaptase states. No new chemically methylated bases are assumed during ordinary post-bisulfite copying. Transcriptome/methylome assignment by read-level non-CG methylation occurs after sequencing; no modality-specific barcode or covalent DNA/cDNA join is invented.

🟢 The selected brain nuclear read recipe is NovaSeq6000 S4 PE150. The original archive supports the AD001-side Read 1 entry. Read 2 primer coordinates and native index acquisition remain open. The broader snmCAT NOMe front end is outside this RNA/methylome subworkflow.

The linked authored snmCAT v1 was recovered and verified below. It describes
a later 5′ biotin modification and retains the 2018 finishing method. The
selected original preparation follows the 2022 publication’s 5′ C3 orders.

The PCR output and all subsequent cleanup drawings explicitly retain possible co-carried original DNA and blocked native template lineages, with integrity/abundance/partition unassigned. The expected amplified library is a separate molecule population in that same state. Cleanup fractions therefore do not silently assert physical elimination of originals or native precursor templates.

The TSO physical state separates the DNA/deoxyuridine tract, two RNA guanosines and one LNA guanosine; ordering text preserves `rGrG+G`. The methyl-dCTP condition explicitly feeds cDNA PCR as well as RT. Residual RNA/template hydrolysate after bisulfite conversion has an explicit unresolved fate, with no physical removal asserted.

## Founding ISPCR contacts

The published RT, TSO, and ISPCR23 oligos share the same handle. The selected switched cDNA model shows the first ISPCR23 contact on the copied TSO and the same primer binding a copied RT-primer interval on a daughter. Physical deoxyuridines in the primer and unassembled switch-junction geometry remain explicit. Later Adaptase PCR is a separate reaction.

The published RT mix supplies 5-methyl-dCTP and the other three
dNTPs. The amplification mix is added to the same well after the
RT temperature program. The schematic now follows the remaining
RT nucleotide supply into amplification and places the terminal
RT heat treatment after template switching.
[Published STAR Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC9004682/)

The production PCR checks the ISPCR23_2 contact on the copied TSO
handle. The contact retains the printed deoxyuridines, including
the terminal residue, and the 5′ C3 spacer. Binding on a later
copy remains a reference.

## Original brain-nucleus library ends, 2026-12-19

The 2022 paper specifies C3-blocked brain RT oligos, 14 cycles of cDNA
amplification, UDG alone before on-column desulfonation, and its own
25 µL CT and 90 µL binding changes. The authors’ July 2021 snmCAT v1
bench export (ID 51811) explicitly describes the original C3 blocking
and a later substitution of biotin in the RT primers and TSO.
Its step 15 directs the reader to snmC-seq2. The linked CEMBA protocol
and original 2018 published Supplementary Methods confirm RP-H
in the elution solution and the later separate Adaptase and P5L/P7L
steps. The diagram follows the original 2022-selected nuclear
chemistry.
[Luo et al. 2022 STAR Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC9004682/)
· [Author snmCAT_V1 export](https://www.protocols.io/view/snmcat-v1-bwubpesn.pdf)
· [Author snmC-seq2 linked bench attachment](https://content.protocols.io/v5rjqin.pdf)

The published 2018 Supplementary Table 2 contains 768 P5L and 768 P7L
orders. Within each family, the fixed flanks and downstream primer
sequence are shared across 384 members with an eight-base variable
interval and 384 with a ten-base variable interval. For the shorter
physical intervals, the tabulated ten-base codes include invariant
flanking bases. The diagram preserves the full invariant termini
and the native choice of interval widths. The sample’s A10 name does
not identify a particular pair from Table 2.
[Published snmC-seq2 Supplementary Methods and Table 2](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41467-018-06355-2/MediaObjects/41467_2018_6355_MOESM1_ESM.pdf)

The selected original brain sample GSM4163425 is titled A10_AD001.
Its experiment SRX7160425 has paired run SRR10470251. All 30,043
complete matched pairs from the first 2 MiB compressed bytes per mate
start Read 1 with the published AD001 sequence `ATCACG`. In 29,619
pairs, the following nine recorded bases contain no G. The tested
archive mates vary in length and include 151 bases. The
publication reports a 150-base paired recipe.
[GEO GSM4163425](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4163425)
· [ENA SRR10470251](https://www.ebi.ac.uk/ena/browser/view/SRR10470251)

Read 2 begins with 99.6%, 97.6% and 95.5% G or A at its first
three positions, declining to about 50% by position 15. This
supports a variable inherited Adaptase tail, which the 2018
paper places at the start of the reverse read. Eight Read 2
reads contain an exact partial opposite primer footprint next
to the AD001 reverse-complement interval. Two Read 1 reads carry
the distal P7 motif but leave its preceding index and footprint
unassigned. The exact Read 2 primer position and Adaptase junction
remain open. The finished molecules on both branches carry the
same expected P5L/P7L architecture, while the strands from genomic
DNA and transcript-derived DNA stay separate.
[Luo et al. 2018 Adaptase and mapping analysis](https://pmc.ncbi.nlm.nih.gov/articles/PMC6147798/)
· [ENA SRR10470251](https://www.ebi.ac.uk/ena/browser/view/SRR10470251)

## 2026-12-20 unresolved-primer pass

🟡 The Adaptase-attached end now carries an inferred P7L-priming interval, the reverse complement of the printed P7L 3′ footprint `GTGACTGGAGTTCAGACGTGTGCTCTT` (Luo 2018 Supplementary Table 2): the published P7L primers can only prime from that end if it carries this interval. The library PCR now checks this single P7L contact on the Adaptase-completed copy; the P5L contact is on the P7L-initiated daughter, which the input view does not contain. Still not published: the Swift Adaptase low-complexity tail length/composition and the full adapter (Swift does not disclose them), hence the 3′ end of the Read 2 primer site; the P5L/P7L members used for the selected library; the index-read cycles.
