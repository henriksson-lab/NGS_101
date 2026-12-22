# SPOTS

Defining published original: **Integration of whole transcriptome spatial profiling with protein markers**, DOI[10.1038/s41587-022-01536-3](https://doi.org/10.1038/s41587-022-01536-3).

Private,incomplete capped source pass (2026-10-29);no missing-information claim accepted. Structural graph validity is separate from source completeness.

## Sources inspected

- `s41587-022-01536-3_41587_2022_1536_MOESM1_ESM.pdf`: Published SI Library Preparation Workflow pp14–21; antibody pool buffer exchange, staining,RT handoff,second strand/amplification,0.6xbranchselection,two1.9xADTcleanups,ADTindexPCR/final1xcleanup. Rendered originalp21 verifies protectedoligos andRPI_B1.
- `s41587-022-01536-3_41587_2022_1536_MOESM3_ESM.xlsx`: PublishedSupplementaryTable1:CD4RM4-5 identity AACAAGACCCTTGAG;panelclone/barcode context.
- `s41587-022-01536-3_PMC10272089.xml`: Accepted manuscript Methods86–120;source-version identity,SPOTS workflow and NextSeq500/NovaSeq6000 runs. Different manuscript title has sameDOI;final-version equivalence not established.

## Chemistry and scope

🟢 The published SI is the operational authority here. This route represents the optional buffer exchange recommended for panels over20 antibodies. After fixation,blocking,saponin permeabilization and90min antibody staining,the slide is washed and imaged; tissue-removal enzyme/SDS permeabilization and SSC washes precede the historical Visium reverse-transcription handoff. Whole capture probes,antibody-conjugated polymers and historical guide recipe are unassembled.

🟢 Published SI adds2µl100µM FB additive primer to second-strand synthesis (77µl total),then1µl0.2µM to cDNA amplification (102µl total). The accepted manuscript instead gives8.8µl and4µl. These are different source versions,not an established publication error;the model uses the published SI without merging values. qPCR cycle determination is an analytical allocation,not all cDNA consumed before amplification.

🟢 A0.6xSPRI selection retains both fractions: RNA-derived cDNA enriched on beads;ADT-enriched supernatant retained. The latter undergoes two1.9xSPRI cleanups (130µl then95µl reagent),ethanol washes and45µl elution;SI-PCR/RPI PCR6–10cycles;final1xSPRI cleanup/30µl elution. GEX continues through the historical Visium library procedure,whose detailed original remains unread.

🟢 Published oligos verbatim: dT25block `TTTTTTTTTTTTTTTTTTTTTTT*T*T*/3InvdT/`;FB additive `CCTTGGCACCCGAGAATT*C*C*A`;SI-PCR `AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTC`;RPI_B1 `CAAGCAGAAGACGGCATACGAGAT AAGATTAC GTGACTGGAGTTCCTTGGCACCCGAGAATTCCA`. Its table Index field is `GTAATCTT`,distinct from the printed primer orientation. No sequencer orientation inference is made. The actual blocker strand carries an explicit3′inverted-dT block;both oligos display their source modification notation. The inverted terminaldT and phosphorothioates belong to the physical oligos;PCR copies do not inherit their backbone modifications.

🟢 CD4 antibody barcode example is `AACAAGACCCTTGAG`;this inventory is not the full conjugated oligo. Spatial barcode,UMI,antibody identity and sample index have distinct meanings. Source reports GEX/ADT NextSeq500 (spleen) orNovaSeq6000 (breast cancer);exact run cycles/read-primer binding unassembled.

Component ancestry: the published SI explicitly continues Visium Spatial Gene Expression UserGuide with local modifications;matching endpoint does not establish all source recipes. Staining/blocking adapted from source reference17 in accepted Methods;predecessor recipe not read. No automatic CITE-seq/DBiT recipe inheritance.

## Deferred

- Historical Visium Spatial Gene Expression User Guide exact cited revision and complete downstream GEX recipe
- Final published main Methods and applicability of accepted-manuscript-only values
- Whole capture/ADT polymers,all identifier widths/placements and read-primer geometry
- Remaining SI/linked source review and independent absence-audit passes

## Validation

Protocol-local source transcription and branch/order checks;sourceguard and scoped molecular audit recorded in source review. No full base-resolved products or chemistry completion claimed.

## Bounded public-page review, 2026-10-30

Rechecked two existing originals: published SI MOESM1 text669–691,920–1107,1107–1170 and associated AM PMC10272089 identity1–3/Methods84–102. The SI is operational authority; no final-VOR equivalence is inferred for the AM. The mandatory bundle scraper completed204hits/2files; pointers do not supply new facts. No new rendered oligo table or MOESM3 identity review is claimed. Existing verified oligo transcription remains unchanged.

Actual formaldehyde, blocking, saponin and amplification supplies now contribute molecular material rather than all being called catalysts. Staining is physical binding; imaging/saponin handling do not declare a covalent transformation. Historical RT, strand synthesis and PCR remain opaque molecular operations, not generic chemistry claimed complete. qPCR has a separate analytical fate. The fresh1µl0.2µM FB additive dose at cDNA amplification is distinct from the earlier2µl100µM second-strand dose; actual AmpMix/cDNA-primer contributions and the50µl ADT AmpMix are explicit. These stock groups do not establish internal kit ingredients or a new premix.

A literal inspected source inventory replaces graph-node enumeration and excludes unreviewed Visium internals and complete products. Original `unassembled` remains required: historical guide/revision, whole capture/ADT polymers and full product/read geometry. Both0.6xSPRI fractions are retained as source says. No missing-information claim or public completion marker is accepted.


The GEX and ADT readout tables report 28 and 90 stored bases for each matched spleen replicate 1 run. The Visium guide supplies the GEX read assignments and the SPOTS supplement supports the conditional ADT assignment. The RPI_B1 sequence match comes from the ADT filenames and Supplementary Note 2. [GEX run SRR18292191](https://www.ncbi.nlm.nih.gov/sra/SRR18292191) [ADT run SRR18292175](https://www.ncbi.nlm.nih.gov/sra/SRR18292175)

The private ADT schematic now carries the representative precursor region order from the 0.6× SPRI supernatant through both cleanup steps into PCR. The second bead addition enters the first bead resuspension directly. Only the clear 45 µl eluate after the second cleanup enters indexing PCR. Library quantification and sequencing are allocated separately after final bead cleanup. The expected precursor regions are drawn symbolically, with exact primer footprints left unresolved. [Published Supplementary Note 2 and Extended Data Fig. 2](https://www.nature.com/articles/s41587-022-01536-3)

## CD4 tag contact references

The bounded recheck covered the published detailed preparation, its staining and primer instructions (pp. 14–21), the BioLegend A0001 specification and the TotalSeq family comparison, after rerunning the local oligo scraper. The BioLegend specification (version 1, revised 13 July 2018, catalogue 100569) confirms that the RM4-5 mouse-CD4 reagent uses the same barcode as the study table. The family comparison specifies a poly(A) capture tract and its common PCR handle, which matches the study's FB additive and the 3′ arm of RPI_B1. [Published supplement](https://www.nature.com/articles/s41587-022-01536-3#Sec29), [A0001 specification](https://fo-biolegend-sbx1.mydwsite.com/en-dk/products/totalseq-a0001-anti-mouse-cd4-antibody-16176), [TotalSeq family comparison, p. 4](https://www.biolegend.com/Files/Images/BioLegend/literature/images/02-0025-03_TotalSeq_Brochure.pdf#page=4)

The private preview now checks local pairing of the dT25 blocker to a representative poly(A) window and the printed RPI_B1 3′ arm to the copied ADT handle. The first view retains the physical terminal inverted dT and annotates the phosphorothioates. The second leaves the SI-PCR footprint unresolved. Both views are conditional on the representative family sequence. Study-lot tag boundaries, exact slide-oligo sequence, inherited Visium steps, and the final run geometry remain open. The study deposit GSE198353 was identified without sampling reads while procedural source review is incomplete. [Study deposit](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE198353)

## Slide-to-tube cDNA handoff

The published SPOTS Supplementary Methods adds the FB primer to the Visium
second-strand mix. The historical Visium guide CG000239 Rev B, section 3.1,
identifies the separate kit primer, enzyme and second-strand reagent.
Section 3.2 then denatures and transfers the cDNA from the slide before
qPCR and amplification. The private workflow shows that handoff as a
guide-based inference. The exact study revision, occupied primer sites and
recovery remain open. The associated accepted manuscript and published supplement give different
additive volumes. The model follows the published supplement.
[Visium CG000239 Rev B](https://assets.ctfassets.net/an68im79xiti/5cIOt6AtSTrqVcHfvnnvL0/aeb72364a85f9e2065343ec20e8eb3ff/CG000239_VisiumSpatialGeneExpression_UserGuide_Rev_B.pdf#page=44)

The published supplementary workflow, cDNA Amplification and Cleanup
step 4.0, lists separate additions of Visium Amp Mix, Visium cDNA Primers
and fresh FB additive. The graph now types the operation as PCR and
traces the two primer roles to one supplied stock. The study-specific ordered primers and occupied contacts remain unresolved.
[Published article and supplement](https://doi.org/10.1038/s41587-022-01536-3)

## Gene expression library finishing

The published supplement transfers the antibody-tag supernatant and delegates
the retained GEX bead fraction to Visium step 4.3. The private workflow
continues from those beads into wash, cDNA elution and allocation, without
repeating the initial 0.6× split. The Rev B comparator supports combined
fragmentation, end repair and dA-tailing, two-sided cleanup, adapter ligation
and recovery, indexing PCR, and a second two-sided cleanup before library QC.
The dA ends are a representative product class. The exact study revision,
adapter ends, index primer orders, and acquired reads remain unresolved.
[Visium CG000239 Rev B, steps 4.3–5.7](https://assets.ctfassets.net/an68im79xiti/5cIOt6AtSTrqVcHfvnnvL0/aeb72364a85f9e2065343ec20e8eb3ff/CG000239_VisiumSpatialGeneExpression_UserGuide_Rev_B.pdf#page=50)

### On-slide reverse transcription

The published workflow (MOESM1 text lines 1025–1036) resumes the Visium
guide at Reverse Transcription after the SPOTS permeabilization and SSC
rinses. CG000239 Rev B §2.2 and its Appendix (p. 75) identify the
slide primer and template-switch oligo and show the GEX first strand.
The schematic models that first strand as a comparator, with the
spot barcode and UMI separately identified. The study's guide revision,
the values of the barcodes and the complete ADT first strand remain open.
[Visium CG000239 Rev B, p. 75](https://assets.ctfassets.net/an68im79xiti/5cIOt6AtSTrqVcHfvnnvL0/aeb72364a85f9e2065343ec20e8eb3ff/CG000239_VisiumSpatialGeneExpression_UserGuide_Rev_B.pdf#page=75)

Rev B p. 75 prints the 22-base second-strand primer (part 2000217)
and its GEX product. The schematic checks its full contact to the
TSO-derived end of the guide's first-strand sequence. The published SPOTS
workflow adds a separate FB primer whose occupied ADT sites remain open.
The reviewed source inventory covers the published operations and the
Rev B comparator operations already shown. The exact study revision
and the native adapter, index and sequencing contacts remain open.

Published Supplementary Note 2, “FB Antibody Sequencing Library
Amplification,” separates the final 1× SPRI binding and two ethanol washes
from water elution and transfer of the clear supernatant. The ADT branch now
carries the washed bead fraction into elution and the supernatant into
quantification and sequencing. The private page also renders the declared
Visium Rev B second-strand contact alongside its gene-expression workflow.
[Published supplementary methods](https://www.nature.com/articles/s41587-022-01536-3)

Supplementary Note 2, “FB Antibody Sequencing Library Amplification,” permits Qubit, Bioanalyzer or qPCR after final elution. The graph distinguishes the analytical material and its result from sequencing stock, leaving the choice among those assays unassigned.

## Source follow-up

The associated manuscript Methods specifies NextSeq 500 for both library types in mouse spleen and NovaSeq 6000 for both in the mouse breast cancer samples. The graph now preserves the tissue-to-instrument assignment. Exact acquired cycles and study primer landing remain open.

The cDNA amplification panel exposes the catalytic, nucleotide and condition roles from the single Visium Amp Mix listed in the published supplement. The study stock composition and primer occupancy remain unresolved.

The matched mouse spleen replicate 1 GEX and ADT experiments both list
NextSeq 500. The selected runs report fixed 28- and 90-base mates. The ADT
FASTQ filenames give the index label `GTAATCTT`, the index-read sequence
printed beside RPI_B1 in Supplementary Note 2. This supports that index
member for the matched ADT preparation. Instrument cycle masks and
native primer contacts remain open.
[GEX archive](https://www.ncbi.nlm.nih.gov/sra/SRR18292191) · [ADT archive](https://www.ncbi.nlm.nih.gov/sra/SRR18292175)

The shared amplification diagram now already contains independent
RNA-derived and antibody-tag classes before size separation. The
supernatant and bead branches carry their respective enriched products.

## FB second-strand contact

The printed FB additive pairs with the complement of the TotalSeq-A
handle on the representative CD4 first strand. In that orientation its
3′ end faces the copied barcode. The selected contact is a comparison
with the vendor tag family. Study-lot tag boundaries and actual occupied
sites remain open.

The published size split incubates the mixed amplified material with 60 µL SPRI reagent before magnetic separation. The model now follows the bead-bound RNA cDNA and transferred antibody-tag supernatant as two retained fractions. Native study Visium capture and index geometry remain open. [Published Supplementary Note 2, cDNA and Antibody-product Size selection](https://static-content.springer-cdn.net/esm/art%3A10.1038%2Fs41587-022-01536-3/MediaObjects/41587_2022_1536_MOESM1_ESM.pdf)

## Access check (2026-12-20)

The defining publisher article was requested again from nature.com (HTML and
PDF routes). Both returned the subscription page without Methods, and Europe
PMC has no open full text. The source hold therefore stays and the protocol
remains disabled. An interactive institutional browser download of the
published Methods would unblock the next review.

## Published main Methods (read 2026-12-21)

The user supplied the Nature Biotechnology version of record
(`user_spots_s41587-022-01536-3.pdf`). Its Methods (`.txt` lines 1484–1625)
and the Extended Data Fig. 2 legend were read; this supersedes the access
check above. The user copies of MOESM1 and MOESM3 are byte-identical to the
Springer copies already used.

🟢 The Methods give the solution recipes in full (2× blocking buffer,
saponin pre-staining permeabilization, antibody staining with 10 µl of
100 µM dT25 blocker, blocking with vanadyl complex and Fc block, wash
buffer), then fixation in 1% PFA, blocking, saponin, 90 min staining,
washes, imaging, Tissue Removal Enzyme/SDS permeabilization (9 min
spleen, 27 min breast cancer) and 0.1× SSC washes. The rest follows the
10x Visium Gene Expression protocol from step 2.2, with no revision named.
The only stated deviations are the FB additive primer at second-strand
synthesis (step 3.0) and cDNA amplification (step 4.2), retention of the
step 4.3 supernatant, two 1.9× SPRI cleanups (130 and 95 µl) with 45 µl
elution, and ADT indexing PCR with SI-PCR and a TruSeq Small RNA RPI
primer (45 µl ADT, 50 µl Amp Mix, 2.5 µl of each 20 µM primer;
10 cycles). GEX and ADT libraries ran on NextSeq 500 (spleen) or
NovaSeq 6000 (breast cancer).

**Published discrepancy (declared as `SourceDiscrepancy`, shown on the
page).** The main Methods give the FB additive as 8.8 µl of 100 µM
(second strand) and 4 µl of 0.2 µM (cDNA amplification). Published
Supplementary Note 2 gives 2 µl of 100 µM in 77 µl and 1 µl of 0.2 µM in
102 µl. The accepted manuscript PMC10272089 agrees with the main text. The
model follows Supplementary Note 2, which the main Methods name as the
extended protocol; no amount enters the molecular model. Minor difference,
not declared: the main text gives 10 ADT PCR cycles, the SI about 6–10.

## 2026-12-21 rebuild: cDNA primers, GEX finishing and readouts

🟡 The model work that held publication is done, drawn as inferred standard 10x chemistry from the Visium CG000239 Rev A appendix (Rev A and Rev F are on disk; the study names no revision):

- cDNA amplification: Visium cDNA Primers PN-2000089 are the Partial Read 1 forward primer (CTACACGACGCTCTTCCGATCT) and the Partial TSO reverse primer (AAGCAGTGGTATCAACGCAGAG). The reverse primer pairs to the copied template-switch end of the released first strand (a checked strand contact). The FB additive is a third primer.
- GEX finishing: the amplified duplex is Partial Read 1, 16-base spot barcode, 12-base UMI, poly(dT)VN, cDNA, copied TSO. After fragmentation, end repair and A-tailing, the Read 2 adaptor (Adaptor Oligos PN-2000094; 5′-GATCGGAAGAGCACACGTCTGAACTCCAGTCAC-3′ paired with 3′-TCTAGCCTTCTCG-5′) is ligated to the 3′ dA end through its 3′ T overhang, and Dual Index TT Set A primers add i5, i7, P5 and P7.
- Readouts are derived from the library and primers. GEX: TruSeq Read 1 and Read 2 (28 and 90 bases recommended by the guide and stored in the deposit). ADT: TruSeq Read 1; the deposit stores a 90-base Read 2, but the study names no Read 2 primer. The RPIx 3′ arm is drawn as a labelled candidate and Read 2 stays unassigned. A standard TruSeq Read 2 primer would not match the RPIx-derived end.

Published discrepancy added (declared on the page): the 10x guides print the TT i5 primer and the Read 2 adaptor strand differently from their own product lines (Visium Rev A and CG000330 Rev A, Appendix Step 5.5 and 5.3). The model draws the standard 29-base P5 end and the 33-base adaptor strand.

Page order: both workflows first, then the readout. No paper is missing; the exact Visium revision is not needed for standard chemistry.
