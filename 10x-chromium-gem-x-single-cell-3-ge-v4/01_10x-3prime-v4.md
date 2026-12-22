# 10x Chromium GEM-X Single Cell 3' Gene Expression v4 research notes

The source audit and chemistry comparison are preserved in the combined
[v2/v3/v4 note](../10x-chromium-single-cell-3-ge-v2/01_10x-3prime-v2-v4.md#v4-gem-x-cg000731-appendix).

The primary chemistry source is 10x Genomics user guide **CG000731 Rev A**.


## Current source and model boundary (16 October 2026)

The declaration follows the manual singleplex GEX workflow, rather than the separate
Kit C automation branch. Both the full source-printed bead oligo and final library
are now checked against the actual defining guide when its original is available.
The source-printed TT index pairs do not by themselves identify complete physical
PCR oligos. Sample-index segments remain placeholders; no plate well is assigned.

The current guide lists cDNA Primers **PN-2000089**. The predecessor guide prints
forward `CTACACGACGCTCTTCCGATCT` and reverse `AAGCAGTGGTATCAACGCAGAG` under that
same part number. These catalog-linked primers are declared locally and consumed
by cDNA PCR; assigning them to the current kit depends on formulation continuity.
The recovered single strand supports a checked reverse-primer first copy and
a forward-primer copy on the opposite strand, conditional on the predecessor-style
TSO sequence and matching PN-2000089 formulation. The derived duplex preserves
the barcode and UMI positions and gives two inward primer sites. The diagrams
mark both copy geometry and primer assignments as inferred. The native current-kit
TSO structure and sample-index PCR primer binding remain open.

CG000731 Rev A §§3.1–3.3 describes fragmentation, end repair and A-tailing
before size selection and addition of **Ligation Mix PN-2001109**. The workflow
shows a representative dA-tailed duplex and the named stock independently.
Stock strands, the ligating ends of the stock and the sealed junction remain open.
The RT precursor drawings remain conditional predecessor-based illustrations.

The separate **CG000791 Rev A** automation supplement (October 2024), pp. 5–9 and
11, uses manually generated CG000731/CG000733 cDNA in automated Kit C
**PN-1000774**, with Ligation Mix **PN-2001317**. This different reagent number
cannot identify manual Ligation Mix PN-2001109. Its CG000802 link concerns
aliquot volumes for that automated branch; it is not substituted into the manual
GEX declaration. Independent linked-source review remains in progress, and no
universal nondisclosure claim is accepted here.

## Bounded source pass (17 October 2026, round breadth-first-06)

Read in **CG000731 Rev A** (md5 077492df…, the defining revision; `CG000731_RevA.pdf.txt`):
kit contents lines 224–320 (TSO B PN-2001027, Ligation Mix PN-2001109, cDNA Primers
PN-2000089, Amp Mix PN-2000047, Library Amp Mix PN-2000531); Introduction pp. 12–17
including the rendered figures on pp. 14 and 16; §1.5 GEM-RT (48 °C 45 min, 85 °C 5 min);
§2.1–2.3 (Recovery Agent, Dynabeads MyOne SILANE, cDNA PCR 98/63/72 °C with 13/12/11
total cycles for <500/501–6,000/>6,000 targeted cells, SPRIselect 0.6X); §3.1–3.6
(Fragmentation Mix of Fragmentation Buffer and Enzyme on 10 µl = 25% of cDNA, 32 °C 5 min
then 65 °C 30 min end repair/A-tailing in the same tube; double-sided SPRIselect
0.6X/0.8X; Ligation Mix + DNA Ligase 20 °C 15 min; 0.8X cleanup; sample-index PCR
98/54/72 °C, 5–16 total cycles by cDNA input, with Library Amp Mix or Amp Mix and
Dual Index TT Set A; double-sided 0.6X/0.8X); Step 4 run parameters (28/10/10/90
recommended cycles); appendix p. 80 (bead primer and both strands of the final library).
Rev B's appendix (`CG000731_RevB.pdf.txt` lines 5060–5067) prints the same sequences.

- 🟢 The bead primer and complete final library already matched the appendix; the
  intro text names a 30-nt poly(dT) and notes that a separate Capture Sequence 1 bead
  primer is unused for GEX.
- 🟢 The p. 14 figure draws a TSO ending rGrGrG pairing with a first-strand CCC but
  prints no TSO B bases; the TSO remains an inferred predecessor-style illustration.
- Model corrections: the graph now shows the Recovery Agent/oil removal, the
  Dynabeads cleanup, the 0.6X cDNA cleanup, both double-sided size selections and the
  0.8X post-ligation cleanup with discarded fractions; fragmentation and end
  repair/A-tailing are one Fragmentation Mix; source temperatures and cycle ranges are
  in the step labels. The sequenced product is the size-selected library.
- Still open: TSO B and the exact current Ligation Mix formulation (drawn as inferred PN-2000094), physical TT index oligos and the
  current-kit identity of PN-2000089 (catalog-linked only). Not inspected this pass:
  CG000396, CG000479, CG00053, CG000748, CG000791, Rev B body text.

CG000731 Rev A §3.1 carries 10 µl of the purified cDNA into one
fragmentation, end-repair and A-tailing reaction. The remaining cDNA
can be stored for additional libraries. The workflow now follows both
physical fractions. Rev A and Rev B §§3.3–3.4 identify Ligation Mix
PN-2001109 and the post-ligation cleanup.

🟡 Read 2 half adaptor (2026-12-20). CG000731 Rev A/B print no oligo for
Ligation Mix PN-2001109. The predecessor CG000315 Rev F Appendix p. 62
(Protocol Step 3.3) prints Adaptor Oligos PN-2000094 verbatim as
5′-GATCGGAAGAGCACACGTCTGAACTCCAGTCAC-3′ paired with 3′-TCTAGCCTTCTCG-5′
(no modifications printed). The long strand is exactly the 33 bases that
follow the dA junction in the CG000731 p. 80 final library, the short strand
leaves a single 3′-T for the dA-tailed fragment of §3.1, and the same
PN-2001109 mix is drawn with this adaptor on the GEM-X 5′ V(D)J v3 page. The
model therefore draws this standard TruSeq-style half adaptor, marked
inferred, in the ligation and the sealed product; identity with the current
mix formulation and both 5′ terminal groups remain unstated. With the
adaptor drawn, both TT Set A primer families now land on the ligated
fragment (i5 13 nt on partial Read 1, i7 22 nt on the adaptor strand).

The “Amplified cDNA Processing (dual index)” diagram in CG000731 Rev A
p. 16 shows the barcode and UMI retained on the selected fragment. The
diagram places the Read 2-side tract on the duplex before sample-index
PCR. The workflow retains those identifiers during end preparation
and adds the inferred half adaptor directly at the dA junction.

CG000731 Rev A describes each TT Set A well as containing an i5 and
an i7 oligo and specifies one selected well per sample in §3.5.
The two primers in the workflow are views of that single contribution.
The index table identifies the index pairs. The full PCR oligos and
occupied contacts remain open.

### Post-library QC and pooled sequencing

CG000731 Rev A §3.7 uses the mean size in the 200–2,000 bp region
when determining library concentration. Separate fragment-sizing
and KAPA qPCR aliquots now provide the estimate used to allocate
the retained indexed stock. The illustrated pooled option follows
the guide's advice to use distinct sample indexes and set
contributions according to cell number and reads required per cell.
The actual instrument, dilution, aliquot sizes and contributions
remain unassigned. The optional repeat SPRIselect cleanup for peaks
below 200 bp is outside the illustrated route.
[10x CG000731 Rev A, §3.7, Sequencing, and KAPA qPCR appendix](https://www.10xgenomics.com/support/single-cell-gene-expression/documentation/steps/library-prep/chromium-gem-x-single-cell-3-reagent-kits-v-4-user-guide)


## TT Set A indexing primers

The current guide's sample-index PCR (§3.5) uses plate PN-3000431 in kit
PN-1000215. The [CG000399 Rev B oligo appendix](https://cdn.10xgenomics.com/image/upload/v1660261286/support-documents/CG000399_ChromiumNextGEMSingleCell3-_LT_v3.1_RevB.pdf#page=63)
prints the P5–i5–partial Read 1 and P7–i7–partial Read 2 primer families for the
same kit. The model uses those catalog-linked oligos with ten-base variable
index windows. The [vendor well table](https://cdn.10xgenomics.com/raw/upload/v1655151897/support/in-line%20documents/Dual_Index_Kit_TT_Set_A.csv)
assigns the sequences by well. No specific well is selected in this schematic.
Both primer families land on the inferred adaptor-ligated fragment.
