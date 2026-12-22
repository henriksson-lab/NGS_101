# ScISOr-seq2 — research notes

## Active native migration, 2026-10-18

The graph starts from source30ng native10x3′v3 cDNA. Cellbarcode and UMI retain structured identity with unassigned native widths/ordered kit strands; default16/12 windows are removed. It instantiates independent PacBio-selected and ONT-selected experimental preparations through the same source-owned LAP-CAP operations, rather than asserting that one unsupported aliquot was physically split into both platforms.

PartialRead1-only12cycle asymmetric extension produces actual new ssDNA alongside original/carry-over DNA. Source0.8XSPRI/two80%ethanol washes precedes six two-primer exponential cycles with PartialRead1 and PartialTSO, then0.6XSPRI/two80%washes/30µlEB. The two complete source primers are independently transcription tested. Actual asymmetric native input feeds the two-primer PCR; a completed platform library does not.

Source blocking/denaturation and24h65°C exon-probe hybridization precede M270-streptavidin capture. Probe chemistry, native hybrid geometry and affinity-tag placement remain unassigned rather than being fabricated from the kit name. WB1 at room temperature15min and three separate fresh WB2 washes at65°C10min are explicit. The source18µl-water bead suspension, with DNA/probes/blockers as distinct components, is the actual12cycle on-bead PCR input. Amplified supernatant is physically isolated from M270beads before source0.8XSPRI. Unbarcoded/unspliced molecules are not physically removed merely because asymmetric PCR or enrichment underrepresents them; original/nonproductive class recovery remains unresolved.

The PacBio-directed experiment takes source~500ng enriched cDNA into named SMRTbellExpressTemplatePrepKit2.0: damage repair37°C30min, endrepair/A-tailing20°C30min/65°C30min, adapter ligation20°C60min, then0.6XSPRI. The native3′A substrate is drawn; native5′ identity, ordered hairpin bodies and exact circuit and primer geometry remain unresolved. Source-known closed SMRTbell context is retained without an arbitrary18base/A-T shell. Unligated/partially ligated DNA is a molecular unresolved class.

The independent ONT-directed experiment takes source~75fmol enriched cDNA into SQK-LSK110, explicitly cited as Amplicons by Ligation ACDE_9110_v110_revC_10Nov2020. The exact old guide's internal workups/motor assembly are a bounded unread source stage; laterLSK114 is not substituted. SourcePromethION/FLO-PRO002/72h is a run specification, while Q>7 is computational filtering. Neither filter nor motor association is fabricated as physical DNA discard or a covalent DNA–protein polymer. Human/SnISOr and parallel10x short-read preparation remain separate scope.

This capped pass read 3 originals within the selected round and reran the mandatory bundle primer scraper. All historical review statuses and the independent two-reader missing-information gate are unchanged.

## Historical observations

The earlier material below retains its original scope; current source-owned declarations above replace family-selected geometry and later-version execution defaults.


## Sources read

- 🟢 Joglekar et al. 2024, *Nature Neuroscience*, DOI `10.1038/s41593-024-01616-4` (PMC11156538 author-manuscript JATS, local `s41593-024-01616-4_PMC11156538.xml.txt`): Methods "Linear/asymmetric PCR to remove non-barcoded cDNA" (line 212), "Exome capture to enrich for spliced cDNA" (line 216), "10× 3' library preparation and sequencing" (line 220), "Library preparation for PacBio" (line 224) and "Library preparation for ONT" (line 228).
- 🟢 Springer MOESM1 (supplementary figures/notes) and MOESM2 (reporting summary): scraper and keyword pass found no library oligo or reaction detail beyond the Methods.
- Not read: the PacBio SMRTbell Express Template Prep Kit 2.0 manual (100-938-900), the ONT SQK-LSK110 "Amplicons by Ligation" protocol ACDE_9110_v110_revC_10Nov2020, the Agilent SureSelectXT HSQ manual and the 10x CG000183 Rev C user guide.

## Construct path

🟢 Input: 30 ng of 10x Chromium Single Cell 3′ v3 cDNA (12 cycles of 10x cDNA amplification), so the cell barcode and UMI come from the original 10x RT product (lines 212, 220).

🟢 LAP: 12 linear/asymmetric cycles with Partial Read1 only (95 °C 3 min; 98 °C 20 s, 64 °C 30 s, 72 °C 60 s), 0.8× SPRIselect; then 6 exponential cycles with Partial Read1 + Partial TSO under the same conditions, 0.6× SPRIselect, eluted in 30 µl EB. KAPA HiFi HotStart ReadyMix is the polymerase for all these PCRs (line 212).

🟢 CAP: Partial Read1 and Partial TSO (`CTACACGACGCTCTTCCGATCT`, `AAGCAGTGGTATCAACGCAGAGTACAT`) are mixed as block oligos and bound to the cDNA ends (95 °C 5 min, 65 °C hold). Agilent SureSelect Human All Exon V8 or Mouse All Exon probes with SureSelectXT HSQ reagents hybridize for 24 h at 65 °C. The hybrids are captured on M-270 streptavidin Dynabeads and washed in WB1 (room temperature) and WB2 (65 °C, three changes). Bead-bound cDNA is then amplified for 12 cycles with Partial Read1 + Partial TSO (98 °C 20 s, 64 °C 60 s, 72 °C 3 min); the supernatant is kept and purified with 0.8× SPRIselect (line 216). The same two primers act as blockers and as PCR primers; they are not additional undisclosed oligos.

🟢 PacBio: ~500 ng LAP-CAP cDNA, SMRTbell Express 2.0: DNA damage repair 37 °C 30 min, end-repair/A-tailing 20 °C 30 min then 65 °C 30 min, adapter ligation 20 °C 60 min, 0.6× SPRIselect (line 224).

🟢 ONT: ~75 fmol LAP-CAP cDNA, SQK-LSK110 following protocol ACDE_9110_v110_revC_10Nov2020, PromethION flow cell FLO-PRO002 for 72 h, and Guppy basecalls with quality >7 (line 228). The page draws ONT end-prep plus adapter ligation as one vendor step with unavailable adapter geometry.

🟡 The PacBio hairpin T-overhang/dA geometry is the standard SMRTbell Express mechanism and is drawn as inferred; the kit manual was not read in this pass.

🔴 The paper names the PacBio and ONT kits but does not print their adapter or sequencing-primer bases. Those terminal commercial regions remain explicit placeholders.

The kit 2.0 [vendor training guide](https://www.pacb.com/wp-content/uploads/SMRTbell-Express-TPK-2.0-Overview-Large-Insert-gDNA-Library-Prep-Customer-Training.pdf) names Overhang Adapter v3 and
shows its terminal dT for ligation to the source dA-tailed end. Only that
local Watson–Crick pair is assigned. The full hairpin and run-primer
geometry remain unresolved.

The published exon-enrichment Methods take 5 µL of diluted LAP cDNA
at 100 ng/µL for blocking and capture. The graph allocates that
portion in each independent platform preparation and keeps any
unallocated cDNA separate. [Published Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC11156538/)

## PromethION flow-cell handoff

The original Methods identify FLO-PRO002 loading after library construction and cite ONT guide ACDE_9110_v110_revC_10Nov2020. The November 2020 Rev T MinION PDF and current vendor Rev W page are distinct revisions and do not establish the Rev C PromethION library construction. This pass resolves the reported flow-cell handoff.


The published ONT Methods identify independent LAP-CAP cDNA and a prepared SQK-LSK110 sequencing library. The prepared state now carries a separate unplaced adapter context. The exact Rev C PromethION manual and native junction remain unresolved.


The two-primer PCR stages carry the newly copied barcode/UMI-bearing
class and co-present originals to the following source-described
separation. The on-bead PCR retains capture context until the protocol
physically removes the beads and transfers the supernatant. The
identity and recovery of individual co-carried species remain open.

## Adapter bodies under the standard-chemistry rule (2026-12-20)

🟡 PacBio branch: the SMRTbell Express 2.0 Overhang Adapter v3 is now
drawn as the standard SMRTbell hairpin body with its 3′ dT
(`lib/pacbio.py`, inferred, kit named by the study). It is shown on the
adapter input and as one of the two identical caps of the closed
library. 🟡 ONT branch: the SQK-LSK110 adapter top strand is drawn with
the arm shared by the ONT-published Kit 14 ligation-adapter top strand
(CHTD_500) and the Dorado LSK109/110-era front template, ending in the
dT overhang (`{{= chem.ONT_ARM }}`-T, inferred). 🔴 The AMX-F leader
and motor protein stay a placeholder: ONT does not disclose them. The
cDNA end the ONT adapter joins stays unmodelled because the cited
ACDE_9110_v110_revC procedure revision has not been read.

## ONT adapter strands from the adapter-disclosure report, 2026-12-20

🟡 The SQK-LSK110 AMX-F adapter is drawn with the `CCTGT` start of ONT's Dorado LSK110 template (class b) and the 27-nt partner printed as the Kit 14 Ligation Adapter bottom strand in CHTD_500 rev AV section 15 (class a), assumed unchanged since LSK110 and marked inferred. Correction: the earlier drawing used the R9 `AATG` start for LSK110.

🔴 Still not published by ONT (class e): the motor protein and its loading, the leader and spacers 5′ of the drawn start, any modifications, and the partner strand's 3′ continuation or tether contact. The WO2018060740 SK007 patent adapter (class c) is not drawn as kit sequence. The AMX-F fuel-fix change is also undisclosed. Evidence and locators: `ref/concepts/ont_adapter_disclosure.md`.
