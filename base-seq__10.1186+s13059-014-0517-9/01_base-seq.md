# BAsE-Seq

Hong et al., *BAsE-Seq: a method for obtaining long viral haplotypes from short sequence reads*, Genome Biology (2014), [defining published article](https://doi.org/10.1186/s13059-014-0517-9).

## Sources inspected

🟢 Published PMC4269956 JATS: identity/licence, Results68–72/Figure1 overview, Methods346–356, sequencing/processing360–364, and separate Deep-Seq378. Published Additional file2, **last updated2July2014**, overview, oligo tablep3 and all Steps1–9 (text225–707); AppendicesA–C describe barcode carryover, amplification chimeras and dsDNA-circularization optimization. The rendered original tablep3 was inspected to verify underlined arms, the red internal-standard AT insertion, internal biotin-dT and phosphorothioate notation. Additional file1 FigureS1/caption explains barcode assignment versus later error removal; other result tables were not inspected. All three are source-qualified originals, acquired through PMC Cloud with assigned manifest URLs and checksums. The mandatory scraper returned28 hits across four extracted files; the original detailed table, not the scraper parsing of `/iBiodT/`, establishes that physical modified T.

This is a capped source pass, not a complete disclosure/linked-source audit. The historical NexteraXT Sample Preparation Guide is explicitly cited by the detailed recipe but has not been version-resolved/read. Available source facts are distinguished from product geometry not yet assembled. See [retrieval instructions](ref/MANIFEST.md).

## Distinct chemistry and input scope

🟢 Source long HBV DNA molecules receive a random genome barcode. Exonuclease-mediated nested deletion and intramolecular **dsDNA** ligation bring different portions of each amplified genome adjacent to that barcode; NexteraXT then fragments/tags the circular preparation. Short reads are grouped computationally by barcode to assemble viral haplotypes. This differs from independent droplet/bead co-barcoding and does not require a modified long-read sequencer. The same barcode is intentionally shared by amplified descendants: it is a linked-read genome identifier, not a fresh tag for every PCR copy.

🟢 The graph starts at full-length HBV genomes. Upstream plasmid construction, serum extraction and viral-load qPCR are documented in the article but outside this implementation. The separate Deep-Seq comparator uses another primer/library/read route and is not silently merged into BAsE-Seq. An internal-standard assignment primer carries an additional AT immediately before its random window; the standard is separately barcoded before source pooling.

## Source oligos

These are source ordering strings. Asterisks mark phosphorothioate bonds and `/iBiodT/` is a physical modified thymidine, not a nucleotide-free spacer. Canonical flow-cell and Nextera sequence components are imported; no current kit reaction recipe is substituted for the historical source.

| Source name | 5′→3′ ordering string |
|---|---|
| A-SbfI-ID20-HBV_For | {{= base_seq.assignment_primer().top() }} |
| A-SbfI-ID20v2-HBV_For | {{= base_seq.assignment_primer(internal_standard=True).top() }} |
| B-HBV_Rev | {{= base_seq.UNIB + base_seq.HBV_R }} |
| Uni-A-SbfI-Bio | {{= base_seq.UNI_A_BIO.ordering() }} |
| Uni-B | {{= base_seq.UNIB }} |
| NexteraXT-PE1 | {{= base_seq.FINAL_F }} |
| Illumina-PE2_HBV-For.RevComp | {{= base_seq.FINAL_R }} |
| Illumina_PE2 SVS.SeqPrimer | {{= base_seq.R2_PRIMER.ordering() }} |

The local modified-primer type preserves the internal biotin position and each PS bond between physical bases. A polymerase-made complementary copy is not assigned copied biotin or PS chemistry. The entire resulting biotinylated duplex is not yet assembled; the source reagent is an explicit physical input.

## Source operations

1. 🟢 Two Long-PCR cycles assign the20random-base barcode. ExonucleaseI digestion is followed by heat inactivation and1xAMPure recovery. Digestion does not itself remove soluble products or prove complete primer removal. The source warns that carryover assignment primers can assign further barcodes later.
2. 🟢 Two clonal-amplification stages use Uni-A-SbfI-Bio/Uni-B. Separate real-time reactions choose log-linear cycle counts; PCR1 is cleaned before distributing PCR2 among eight wells, pooling and cleaning again. No fixed universal cycle count, chimera-free copying, collision-free barcoding or unbiased recovery is inferred.
3. 🟢 SbfI-HF digestion generates a barcode-proximal4nt3′overhang that inhibits proximal ExonucleaseIII deletion. Source1.8xAMPure cleanup precedes the ExoIII time course. Aliquots at1/3/5/7/9minutes are quenched in EDTA, heat-inactivated, pooled and purified. S1 nuclease then processes exposed single-stranded regions, followed by EDTA quench and another cleanup. The heterogeneous full genomic ends and substrate-specific efficiencies remain unassembled.
4. 🟢 Streptavidin Dynabeads capture biotinylated DNA for15h. Magnet/washes remove the unretained fraction. **Two PBI dissociations at50°C**, each followed by magnetic separation, transfer DNA-containing supernatants onto the same MinElute column. The model does not retain all DNA permanently on the beads, discard the released fraction, or infer perfect biotin-class purity.
5. 🟢 T4DNApolymerase/T4PNK treatment supplies blunt ending/5′phosphorylation, then cleanup. T4DNAligase circularizes at10°C16h using≤100ng in45ml. The intended intramolecular dsDNA circles coexist with uncircularized DNA and possible intermolecular products. Appendices describe abandoning the less effective CircLigaseII ssDNA route; that is not the represented circle chemistry.
6. 🟢 Precipitation/washing/recovery precedes Lambda-exonuclease plus ExonucleaseI digestion. Products remain in the reaction until AMPure cleanup; SpeedVac concentrates the recovered preparation. Circle enrichment is not a complete purity or yield prediction.
7. 🟢 Historical NexteraXT transposomes fragment/tag the preparation. Source NPM PCR uses the custom primers rather than the kit's index primers, beginning with72°C3minutes and using the source14cycle program unless input is low. A0.65xAMPure size-selection step precedes quantification and sequencing. The source historical kit formulation, exact transposome ends, duplicated-target geometry and full final genomic strands are not reconstructed yet.

The graph records physical mixture/workup order, with separate retained/rejected capture and cleanup outputs. Soluble products persist until actual source separations. This does not establish every molecular claim: exact end/product assembly and linked-source coverage keep the graph incomplete and its preview private.

## Sequencing and computational fates

🟢 MiSeq paired-end150 is reported. The custom second-read primer anneals to the HBV forward priming sequence so the read starts at the genome barcode. A Scene computes that local body/arm binding relation; it is not a declaration of the entire final library. Exact physical final primer/index acquisition geometry remains unassembled. No additional sequencer sample index is invented from the presence of a NexteraXT Index Kit in the reagent list.

🟢 Read grouping, duplicate filtering, haplotype assembly and mismatch/error thresholds are computational operations. They do not physically remove molecules during preparation. The20random bases do not guarantee uniquely assigned genomes, and assignment-cycle errors can remain shared among all descendants of one barcode. No source sensitivity, error rate or chimerism estimate is turned into a constructor invariant.

## Remaining work

Full HBV-specific assignment/amplification strands, internal modified-primer propagation, SbfI/ExoIII/S1/end-repair product geometry, circle closure coordinates, historical NexteraXT guide identity/applicability, final library/read/index geometry, uninspected result tables and an independent complete original/linked-material review remain open. The available documents support preparative chemistry reading; they do not establish confirmed missing information or a finished schematic.


## Bounded publication adjudication — 2026-10-30, batch 12

🟢 Actual 20random-base genome-barcode assignment, two-stage universal amplification, protected barcode-proximal SbfI end, distal ExoIII timecourse/S1 trimming, physical biotin capture and twoPBIrelease, end repair/dsDNA dilute45mL circularization, exonuclease workup, historical tagmentation/custom PCR and MiSeq150x150 customR2 are supported. Genome barcode identity is not a dedup UMI, and computational consensus does not chemically repair input molecules.

🟡 Original required pending_geometry remains uncovered: Full HBV product, source enzyme/end chemistry, historical NexteraXT guide and sequencing-primer declarations. Detailed published Step8 explicitly delegates actual tagmentation to the historical Nextera XT Sample Preparation Guide, whose exact revision is not resolved/inspected locally. Known custom PCR/run primer sequences and source PE150 do not provide that required transposome/product assembly. Current endpoint is K.MOLECULAR with missing literal source-inventory target; typing/inventory-only fixes do not satisfy the original required item.

No model code changed in this adjudication. Existing source-qualified known primer modification declarations and custom R2 binding subrelation remain useful component evidence, not full historical Nextera XT/product assembly.

Inspected original scopes: Published PMC4269956 main XML/PDF: Methods346–356 HBV clone/input context and barcode/nested-deletion/library route; sampleS7.1 internal-standard mixing paragraph after356; Published MOESM2 detailed protocol dated2July2014 PDF: Actual original oligo tablep3; Step7 source45mL ligation/two22.5mL precipitation tubes; Step8 historical guide delegation/custom PCR; Step9 library quantification/MiSeq customR2, extracted585–707; Published MOESM1 PDF: FigureS1 source diagram labels and complete caption84–95: barcode assignment cycle errors vs later computational error removal.

Remaining bounded physical/model work: Document exact source/model hold, retain pending_geometry without renaming or exclusion. Preserve actual eight PCR2wells and1/3/5/7/9minute nested-deletion aliquots, as well as real45mL dilute ligation/two22.5mL precipitation tubes and combined pellets. Current scalar code labels these arrays but does not allocate actual stock contributions/QC/remainders. Expose physical dNTP/catalyst/PNK components, GlycoBlue in actual precipitation and loaded adapter+catalyst from the same true source transposome supply; do not represent the physical tagmentation adapter solely as a catalyst. Actual1ng input selected from6ul concentrated circle stock; Step8 25ul tagmented template+15ulNPM+5ul each5uM custom PCR primers. Respect separate known-source component supply, unknown historical kit polymer geometry remains explicit. Step8 adds water to100ul/65ulAMPure then25ul eluate; actual1ul Bioanalyzer QC, KAPAqPCR and18pM library loading contributions need stock remainders. No arbitrary sample index/PhiX or canonical Nextera endpoints. Original Tablep3 internal biotin is physical T with five PS bonds; customR2 has two terminal PS bonds, and two-base AT insertion marks internal standard. Main sampleS7.1 combines35000patient/5000internal genomes after separate barcoding; do not generalize every HBV preparation to that specific sample mixture.

The private preview remains private, and the original required source item remains uncovered. No requested scope was excluded, renamed or covered with an opaque library endpoint. Existing runtime source-inventory enumeration is recorded as technical debt, not accepted as an independent source inventory. Source documents deferred in the closed capped pass remain unreviewed; their information is not claimed absent. No new sources or architecture work were undertaken.

## Wave-4 triage (2026-12-21)

The Nextera XT Sample Preparation Guide cited by Additional file 2 Step 8 is
not needed under the 2026-12-20 standard-vendor-chemistry rule: Step 8 uses
the standard XT tagmentation and Nextera PCR Master Mix but replaces the kit
index primers with the study's printed NexteraXT-PE1 and
Illumina-PE2_HBV-For.RevComp primers. The page stays disabled because the
model still has no molecular states for the HBV route (barcode assignment,
SbfI/ExoIII nested deletion, S1 blunting, circularization, tagmentation and
the custom-primer final library), so it fails the ends, read-content and
visible-sequence gates.

## Molecular model and readout (2026-12-22)

This section supersedes the "Remaining work" list above. The page now follows one representative
molecule from the full-length HBV genome to the sequenced library, using only the Additional
file 2 oligo table (p3) and Steps 1–9.

- 🟢 Barcode assignment: the HBV 3′ arms of A-SbfI-ID20-HBV_For and B-HBV_Rev pair to the
  genome ends. The product carries Uni-A (with the SbfI site), the 20-base barcode, the HBV
  forward site, the genome, the HBV reverse site and Uni-B.
- 🟢 Uni-A-SbfI-Bio puts its internal biotin-dT 3′ of the SbfI cut (`CCTGCA^GG`), so the
  biotin stays on the barcode side.
- 🟡 SbfI leaves `{{= base_seq.SBFI_REMNANT }}` on the barcode-side top strand and a 3′
  `{{= base_seq.SBFI_OVERHANG }}` overhang on the bottom strand, which the source says protects
  that end from Exonuclease III. Exonuclease III shortens the top strand from the distal 3′
  end, and S1 trims the exposed single strand. The drawing keeps the proximal overhang through
  S1 because the source gives no S1 effect there. T4 DNA polymerase then removes it (Step 6,
  "blunt-ended and 5′-phosphorylated").
- 🟢 Dilute T4 DNA ligase closure joins the blunt deletion end to the Uni-A remnant, so HBV
  sequence from the deletion end sits next to the barcode.
- 🟡 The Nextera XT transposome adapters (S5/S7 + mosaic end), the 9-base gaps and the 72 °C
  gap fill are standard kit chemistry. They are drawn as inferred from `lib/nextera.py` with the
  kit named (user rule 2026-12-20). Step 8 replaces the kit index primers with NexteraXT-PE1
  (P5 + `TAGATCGC` + S5) and Illumina-PE2_HBV-For.RevComp (P7 + custom tail + reverse
  complement of the HBV forward site). PCR therefore enriches fragments that run from an S5 end
  through the circle junction and barcode to the HBV forward site.
- 🟢 Readout: MiSeq 2 × 150 (Step 9; Methods). The printed custom Read 2 primer
  (Illumina_PE2 SVS.SeqPrimer) anneals to the HBV forward site, so Read 2 starts with the
  barcode, continues through the Uni-A remnant, crosses the circle junction and enters HBV
  sequence at the deletion end. 🟡 Read 1 uses the standard Nextera Read 1 site and reads HBV
  from the Tn5 insertion. No index read is reported. The `TAGATCGC` bases come from the printed
  forward primer and are not read as an index.

The page shows a representative molecule. Deletion length, Tn5 position and HBV sequence are
placeholders. Fragments that lack the HBV forward site stay in the PCR as an unresolved
terminal and are not amplified exponentially.
