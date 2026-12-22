# PORE-cupine — selected in-vitro probing branch

Aw et al., *Determination of isoform-specific RNA structure with nanopore long reads*, [10.1038/s41587-020-0712-z](https://doi.org/10.1038/s41587-020-0712-z).

This private partial model covers only the published main-page ExtendedData4 caption's in-vitro Tetrahymena RNA example. It does not describe the complete native-cell preparation or full Methods. Three originals were read: the published main subscription preview with actual extended-data captions, and both linked correction bodies. Automatically downloaded SI/data files were not opened as chemistry authority.

## Positive preparation evidence

🟢 The main abstract combines chemical RNA-structure probing with direct long-read RNA sequencing. ExtendedData4f–i explicitly compares in-vitro transcribed full-length unmodified Tetrahymena RNA with NAI-N3-modified RNA at100mM for5minutes and25minutes, shows Bioanalyzer traces and describes the corresponding direct-RNA sequenced-read/mapping/length results. This ties an actual chemical RNA preparation to a native-RNA sequencing endpoint rather than relying on a method name or analysis alone.

The model selects only the100mM5minute modified example. The source comparator preparations are not assumed to be physical aliquots from one common stock, and the25minute condition is not silently substituted. RNA synthesis, full RNA sequences/ends, modification occupancy and chemical atom maps, detailed recovery workups, exact historical library/motor/adapter supplies and read landing remain unassembled. No precursor, present-day kit or2026 successor chemistry is imported.

🟡 The model retains a Bioanalyzer analytical allocation and a selected library-loading allocation with stock remainders. Their amounts and scheduling within the full recipe are unassigned; the caption establishes analytical measurements and sequencing but not a quantitative allocation recipe. Opaque direct-RNA finishing preserves the native RNA readout and does not imply the absence or presence of a protective cDNA component.

🟢 ExtendedData4 describes computational read filtering for length exceeding50% of annotated transcript length and transcript coverage thresholds of100modified/200unmodified reads. These are not physical RNA size-selection steps. Raw-current features and machine learning are computational observations, not chemical products.

## Actual corrections

🟢 [Author Correction](https://www.nature.com/articles/s41587-020-00755-w), body707: a second author affiliation and an acknowledgment were initially missing for Finnlay R.P. Lambert.

🟢 [Publisher Correction](https://www.nature.com/articles/s41587-021-00889-5), body713: the original accompanying ReportingSummary belonged to a different paper and was replaced.

Both correction bodies were actually read. Neither states a chemistry change. This scoped observation is not a claim of complete original/current recipe equivalence. The replacement reporting summary and chemistry SI were not inspected in this capped pass.

## Deferred scope

The full published main Methods were subscription-gated in the fetched main page until 2026-12-20 (see below). Most cached supplements remain unread. Modified RNA end geometry, control allocation, the exact kit revision, and complete molecular products remain open. No missing-information or complete validation claim is made.

## Bounded unlinked-page adjudication (2026-10-30)

The Bioanalyzer analytical allocation is now typed as QC material, matching its existing analytical terminal. The separate remaining RNA preparation continues into the unresolved native-RNA finishing interface. The published ExtendedData4 caption establishes the analytical comparison and direct-RNA sequencing, while analytical amounts, ordering in a full recipe and loading allocation quantities remain unassembled. This is a local typing correction, not verification of a quantitative aliquot recipe.

The original selected-scope and both correction SourceItems remain uncovered; no runtime graph-derived coverage is added. The source-positive 100mM/5min NAI-N3 Tetrahymena example does not reconstruct the full original RNA synthesis, workup, adapter/motor or sequencing preparation. Unmodified and25min examples are separate source comparisons, not invented common-stock aliquots or a physical pool. Native modified RNA remains the readout polymer; protective cDNA presence or absence is not inferred from the caption.

The closed pass reread only the published main preview abstract/ExtendedData4 and the actual two correction bodies. The author correction concerns affiliation/acknowledgment; the publisher correction concerns an initially wrong reporting summary. Those scoped findings establish neither whole-recipe equivalence nor the chemistry of the replacement summary. Current SI originals remain ordinary unread, not inaccessible or confirmed lacking information. No original acquisition, new access failure, public builder or completion marker is introduced.


## Tetrahymena adapter evidence

Supplementary Table 3 (MOESM5 workbook) lists Oligo A with a 5′ phosphate and
Oligo B Tetrahymena with no modification specified as the pair that replaces the RTA. Their stated sequences
support a 20-base duplex between A bases 1–20 and B bases 20–39, numbered
from each strand's 5′ end. A full straight duplex fails the pairing check at the flanks, so this
interval is a local pairing inference. The flank conformation is unresolved. The exact RNA docking interval
and the downstream motor-bearing junction remain open.

The Tetrahymena NAI-N3 sample GSM4490616 (SRX8237439) identifies MinION.
Its treatment field describes column purification, 3′ adapter ligation and
motor association. Its generic selection field says cDNA. The record leaves
the exact link between the modeled five-minute preparation and a run open. The full
Methods and applicability of the cited Garalde direct-RNA method remain open
before any read analysis. [GEO sample record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4490616)

The private preview keeps the standalone oligo inventory and the inferred
20-base contact separate from the selected library route. Only the local
contact is rendered as paired. The SRA construction field does not resolve
the selected branch's ligating geometry or determine whether the
preparation included protective cDNA. No sequencing reads were examined.

The [published Garalde et al. (2018) preview](https://www.nature.com/articles/nmeth.4577.pdf)
confirms native direct-RNA sequencing in the abstract. It links a historical
Oxford Nanopore direct-RNA protocol in reference 17. The preview does not
expose the Methods and the historical protocol link was inaccessible. This
blocks applying particular Garalde ligation, reverse-transcription or motor
operations to the PORE-cupine branch. The current Oxford Nanopore protocol
would not establish the version used in this experiment.

## Replacement adapter and acquisition evidence

Published Supplementary Table 3 identifies Oligo A as the shared strand
that anneals to a target-specific Oligo B to replace the reverse
transcription adapter (RTA). The private adapter panel identifies that
role for the Tetrahymena pair. The table leaves the RNA docking register
and motor junction open.
[Published Supplementary Table 3](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41587-020-0712-z/MediaObjects/41587_2020_712_MOESM5_ESM.xlsx)

The authors’ linked code README gives SQK-RNA001 and FLO-MIN106 as
Albacore configuration names. Those settings describe the analysis
workflow. The exact kit revision and physical flow cell for the selected
five-minute sample still need experiment-specific evidence.
[Author analysis repository](https://github.com/awjga/PORE-cupine#to-basecall-raw-fast5-output-for-both-fast5-and-fastq-is-required)

Extended Data Fig. 4f–i identifies NAI-N3 modification in the selected
five-minute Tetrahymena preparation. The graph now types the probing
step as chemical conversion and traces NAI-N3 as a molecular input.
Which RNA positions were modified and how the selected sample was
finished for sequencing remain open. [Published Extended Data Fig. 4](https://www.nature.com/articles/s41587-020-0712-z)

## Tetrahymena adapter-to-motor handoff

The private workflow now constructs the Table 3 Tetrahymena replacement
RTA from the two ordered oligos. The verified 20-base interval is paired
and the rest of each published oligo remains visible. The construction
metadata for the Tetrahymena NAI-N3 sample describes 3′ adapter ligation
followed by motor association. The model shows this as a conditional
finish, with the assembled RTA as the proposed adapter. The deposited
sample does not assign an exposure duration, and the precise RNA
docking register, motor junction, and historical kit implementation
remain open.
[Published Supplementary Table 3](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41587-020-0712-z/MediaObjects/41587_2020_712_MOESM5_ESM.xlsx) · [Tetrahymena NAI-N3 metadata](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4490616)

The published Extended Data Fig. 4f–i caption provides the Bioanalyzer readout. The private preview now follows the analytical sample through sizing and retains the production aliquot for native library construction. The caption leaves the aliquot volume, complete docking register, motor junction and instrument setup unresolved.

## Deposited Tetrahymena RNA preparation and acquisition

The preview shows the column-recovered RNA as the input to ligation and
marks its receiving 3′ end. Column chemistry, the exact flow cell and the
occupied adapter junction remain open. The independently deposited NAI
comparison is GSM4490615 (SRX8237438, SRR11676513).
[NAI-N3 sample record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM4490616) · [NAI comparison experiment](https://www.ncbi.nlm.nih.gov/sra/SRX8237438%5Baccn%5D)

## Reference-supported adapter junction and readout

The 3′ flank of the printed Tetrahymena Oligo B pairs to the last ten
bases of the cited 1X8W RNA. The neighboring twenty-base interval pairs
to the phosphorylated Oligo A and positions its 5′ end next to the RNA
3′ end. The preview shows the inferred splinted junction and carries
the paired region into the motor-associated library. The actual
occupied termini and motor interface remain open.
[Published Supplementary Table 3](https://media.springernature.com/original/springer-static/esm/art%3A10.1038%2Fs41587-020-0712-z/MediaObjects/41587_2020_712_MOESM5_ESM.xlsx) · [Cited 1X8W structure](https://www.rcsb.org/structure/1X8W)

SRX8237439 identifies one NAI-N3 Tetrahymena sample and four variable-length
MinION runs. Its construction field records direct RNA sequencing after
3′ adapter ligation and motor association. The exact exposure time is
unassigned for these archived runs. [Matched SRA experiment](https://www.ncbi.nlm.nih.gov/sra/SRX8237439)

## (2026-12-20) recovered source: full article (version of record)

The full article PDF was obtained by browser download
([version of record](https://www.nature.com/articles/s41587-020-0712-z.pdf)).
The earlier gate (“Full main Methods uninspected”) is lifted for the selected
in-vitro branch.

- 🟢 Methods, “In vitro transcription, folding and in vitro structure probing”:
  “RNA was transcribed from PCR-amplified inserts using the Hiscribe T7 High Yield
  Synthesis Kit (NEB)”; “CMCT, NAI and NAI-N3 were added to final concentrations of
  100 mM”; “Reactions were column purified (Zymo Research) and resuspended in
  nuclease-free water.” The column step is now source-positive (it was inferred
  from the GEO record).
- 🟢 Methods, “Direct RNA sequencing library preparation”: “an input of 500 ng of
  RNA for single templates”; “the direct RNA library preparation kit SQK-RNA001 from
  Oxford Nanopore Technologies was used for all sequencing runs. All preparation
  steps were followed according to the manufacturer’s specifications, except for
  the omission of a single RT step. The libraries were loaded onto R9.4.1 or R9.5
  flow cells and sequenced on a MinION device.”
- 🟡 Omitting the RT step means no protective cDNA strand is made: the
  sequenced strand is the native, probed RNA. The GEO “cDNA” selection field is
  a generic archive value. The model already had no reverse-transcription step;
  the page now says so.
- 🟢 “For the in vitro and 16S rRNA templates, the RTA DNA adapter from the
  sequencing kit in the first step was replaced with a DNA adapter complementary
  to the 3′ end of the RNA. The sequences of these adapters are detailed in
  Supplementary Table 1.”
- 🟢 Published citation discrepancy: Supplementary Table 1 (MOESM3) is “Direct RNA
  sequencing statistics of individual and pooled RNAs”. The adapter oligos are in
  Supplementary Table 3 (MOESM5), “Primers for direct RNA sequencing and structure
  probing”, which names Oligo A as the “General primer for annealing with Oligo B
  to form adapter replacing RTA”. The model uses the Table 3 sequences; the page
  shows the discrepancy.
- 🟢 “The sequencing parameters were modified for all runs” (MinKNOW parameter
  document in the authors’ GitHub repository; not read in this pass).
- 🟢 The currently attached Reporting Summary (MOESM2, “Last updated by author(s):
  Jun 16, 2020”) belongs to this study (Albacore 2.3.3 or Guppy 3.1.5; H9 cells)
  and has no library-preparation content. This accounts for the publisher
  correction's replacement.

Model and page changes: column and motor steps cite the Methods; the
sequencing limitation names SQK-RNA001 without RT, R9.4.1/R9.5 and MinION; the
selected-scope, adapter-role, basecalling and publisher-correction source items
are now accounted for. The graph has no remaining publication problems. The
page now puts the molecular route first and the readout in a
`sequencing-run` section after all reactions.

Still open: the SQK-RNA001 RMX motor adapter and its junction (proprietary),
the flow cell used for this sample, the occupied RNA 3′ register (inferred
from the 1X8W terminus), the MinKNOW parameter document, and the second
independent source pass.

## ONT adapter strands from the adapter-disclosure report, 2026-12-20

🟡 Oligo A 3′ overhang relabelled as the sequencing-adapter ligation contact and Oligo B 5′ tail as the probable tether site (class d); the motor note states that the motor adapter ligates at the overhang.

🔴 Still not published by ONT (class e): the RNA sequencing adapter strands (RMX for RNA001/002; RLA beyond the basecalled stretch for RNA004), the motor and the ligation register. Evidence and locators: `ref/concepts/ont_adapter_disclosure.md`.
