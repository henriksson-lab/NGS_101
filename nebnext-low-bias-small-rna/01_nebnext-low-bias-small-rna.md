# NEBNext Low-bias Small RNA

The selected page follows the original **E3420 manual v2.0_5/26**, with the **8A short-insert purification branch**. Its printed identity was checked. The later LV UDI manual **v2.0_6/26** is an explicitly dated reference; its eight-base index family does not establish an earlier executed primer lot or native selected width.

## Native chemistry and physical recoveries

🟢 Eligible RNA has a 5′ phosphate, 3′ hydroxyl and length below 120 nt. After denaturation and native 3′-adapter ligation, the removal enzyme processes excess adapter. These chemical products remain molecular classes until a physical separation; they are not labelled discarded merely because enzymatic processing occurred.

🟢 Figure 1 states that 5′-adapter ligation and enzymatic modification of the previously ligated 3′ adapter occur simultaneously, generating the RT primer. The source-derived priming component is represented without asserting a free versus tethered native topology. RT creates an antisense DNA-copy class beside the retained RNA-template class; their exact native adapter/primer connectivity remains unassigned.

🟢 The RT selection first binds large fragments with 1X beads, **retains the supernatant** and discards those beads (§6.6). A second 1X bead addition plus isopropanol retains bound cDNA, discarding supernatant and washes (§6.13 onward). This actual native precursor enters UDI PCR; the endpoint is not used as the template.

🟢 Selected post-PCR branch 8A discards large-fragment 1.2X beads while retaining supernatant, then adds 0.8X beads to recover the short library. The alternative 8B 2X broad cleanup remains a separate route, rather than a composite operation in the same reaction.

## Evidence limits

The E3420 v2.0_5/26 manual, p. 11, specifies standard TruSeq-style
read-through sequences for this particular kit. The schematic now shows
those known intervals inside the amplified and recovered library. It
displays the 5′→3′ orientation in which Read 1 traverses the insert,
with the Read 1 trimming motif downstream of the insert and the reverse
complement of the Read 2 motif upstream. The named LV UDI primer sets
and those two intervals support the inferred standard dual-index library
with P5 and P7 termini. The open production route carries that product
from PCR through both bead selections and elution. The complete
ligation adapters, activation and splint chemistry, first-copy contacts,
and sequences immediately outside the trimming intervals remain open.

The E3420 manual names the separately bought E3390/E3392/E3400/E3402/
E3404/E3406/E3408 LV UDI options. The separately inspected June 2026
LV UDI manual, §3, prints expected index reads for these product sets.
The eight-base windows on the inferred library show this reference
family. The chosen wells, full ordered primers and executed kit lot
remain open.
[NEB E3420 manual](https://www.neb.com/en/-/media/nebus/files/manuals/manuale3420.pdf)
[NEB LV UDI manual](https://www.neb.com/en-us/-/media/nebus/files/manuals/manuale3390_e3392_e3400_e3402_e3404_e3406_e3408.pdf)

The full standard Read 1 footprint matches the reverse complement of
the printed Read 2 trimming interval and enters the insert. For optional
paired-end sequencing, the other interval establishes a 32-base Read 2
contact, with one base of the standard primer lying outside the printed
interval. The vendor recommends one 56-base read for typical inserts and
also allows longer or paired reads. The example has no executed run.
[Illumina dual-index workflow](https://support-docs.illumina.com/SHARE/IndexedSeq/Content/SHARE/IndexedSequencing/DualIndexWorkflowPE.htm)

## Bounded migration pass

Read E3420 v2.0_5/26 and the later LV UDI reference only. Mandatory scraper hits followed to manual text; no new predecessor/FAQ hunt. Exact native chemistry, variant 8B, historical primer applicability and run selection remain deferred. No missing-information claim or historical status is upgraded.

The E3420 manual's library quantification section calls for measuring
size distribution and concentration after purification. The graph now
shows the analytical sample separately from the retained sequencing
library. The analytical volume and executed sequencing plan remain
unassigned. [NEB E3420 manual, §9](https://www.neb.com/en/-/media/nebus/files/manuals/manuale3420.pdf)

E3420 §§6.18–6.19 and 7.1 distinguish the 22 µL bead elution from the
20 µL cleared cDNA transferred to PCR. The UDI pair and master mix are
added directly to that recovered fraction. The first-copy primer
footprints remain unassigned.
