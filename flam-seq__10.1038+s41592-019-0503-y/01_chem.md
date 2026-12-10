# FLAM-seq — full-length RNA and retained poly(A)

Legnini and colleagues, *FLAM-seq: full-length mRNA sequencing reveals principles of poly(A) tail length control*, Nature Methods (2019), DOI [10.1038/s41592-019-0503-y](https://doi.org/10.1038/s41592-019-0503-y).

Capped source-positive collection, private incomplete graph; no public promotion or complete-source claim. The published supplementary protocol MOESM3 was read through its preparative, SMRTbell and sequencing setup sections. The published supplementary-information MOESM1 pp1–2 was checked for the specific anchoring/readout limitation. The original protocol p2 was rendered for its oligos after mandatory bundle scraping. The defining final main text was not obtained; Nature returned an inaccessible identity-provider redirect, and the standard collector recorded no open full text. Its preprint is superseded and was not used as chemistry authority.

🟢 The published protocol positively establishes two-round TruSeq poly(A) selection, G/I tailing using the named USB tail-length assay mix, bead cleanup, C-rich anchored reverse transcription with SMARTScribe and an iso-TSO, DNA bead recovery, Advantage 2 amplification, DNA cleanup, SMRTbell 1.0 SPv3 damage/end repair, adapter ligation, Exo III/VII treatment and two DNA cleanups. RNA and its RT primer are heated before the enzyme/TSO master mix is added at 42 °C. Sequencing setup separately conditions the v3 sequencing-primer stock at 80 °C, then anneals it to the template at 20 °C, binds Sequel polymerase 3.0, and cleans the bound complex using Magbead buffer with an explicit instruction to omit ethanol washing. Sequel SMRT Cell 1M v3 and sequencing kit 3.0 are named; movies span 360–600 minutes with diffusion loading, and CCS processing uses at least three passes. The recovered preparation is assayed by Qubit, then mixed with an independent diluted internal control and loading reagents before loading. These are source-specific historical components, not current-kit defaults.

🟢 Selected oligos as written in the published protocol:

| Oligo | As written |
|---|---|
| RT primer 1 | `GGTAATACGACTCACTATAGCGAGANNNNNNNNNNCCCCCCCCCTTT` |
| RT primer 2, alternative | `TGAGTCGGCAGAGAACTGGCGAANNNNNNNNNNCCCCCCCCCTTT` |
| Template-switch oligo | `iCiGiCAAGCAGTGGTATCAACGCAGAGTACATrGrGrG` |
| PCR primer 1, paired with RT 1 | `GGTAATACGACTCACTATAGCGAG` |
| PCR primer 2, paired with RT 2 | `TGAGTCGGCAGAGAACTGGCGAA` |

The source describes the `i` bases as stereoisomers of dC/dG. The physical noncanonical bases remain distinct from ordinary CGC. Terminal `rGrGrG` is RNA. The N10 region is the degenerate UMI interval identified below.

The supplementary protocol's oligo list pairs PCR primer 1 with RT primer 1.
Its amplification recipe calls for 5′ PCR Primer II A and Univ. RV Primer.
The workflow uses the recipe's stock names. The identity of Univ. RV Primer
relative to the listed PCR primer 1 and the occupied native sites remain
unresolved. A conditional Primer II A reference is described below.

🟡 For a selected canonical poly(A)-ending RNA and an explicitly resolved primer, the helper extends an anchored `C9TTT` primer by copying the remaining native tail and upstream RNA. The three anchoring Ts already occupy the final three native As; the helper neither double-counts them nor copies an invented entire artificial G/I tail. It does not model inosine pairing, switch-junction chemistry, kit composition, full molecule recovery or yield.

🟢 The published SI explicitly says terminal G/I addition plus the anchored three Ts excludes native terminal modifications from the selected library, and native guanylation cannot be distinguished from added G/I. Non-anchored alternatives are discussed but not implemented as the default. Thus a full-transcript/poly(A) preparation does not establish complete native 3′ end modification coverage.

RNA and other molecular companions are not destroyed by labeling a product “cDNA”: no RNA hydrolysis step is invented. Enzymatic digestion produces fragments before actual cleanup. Analytical aliquots remain separate from production material. The graph shows the optional Bioanalyzer withdrawal after recovery of the end-repaired preparation, before adapter ligation (published supplementary protocol, SMRTbell preparation step 9). Full GI enzyme/nucleotide identity, stochastic tailing, switch/copying geometry, PCR landing, SMRTbell adapter bases and sequencing-primer geometry remain unassembled; actual named historical kit originals and the linked PacBio loading reference are deferred. No missing component is claimed confirmed absent.


## Local blunt library ligation, 2026-12-03

The published Supplementary Protocol names end-repaired double-stranded cDNA
and the Annealed Blunt Adapter of SMRTbell Template Prep Kit 1.0-SPv3. A
[contemporaneous PacBio Iso-Seq checklist](https://dnatech.ucdavis.edu/sites/g/files/dgvnsk15531/files/inline-files/Procedure-Checklist-Iso-Seq-Template-Preparation-Sequel-Systems-Isoseq-Sequel.pdf)
also shows the same operation with these reagents. The study supplement is
the authority for the FLAM-seq mixture.

The private model carries a representative flush cDNA end through the AMPure
recovery into ligation and shows one sealed insert–adapter junction. Exact
adapter bases, terminal chemistry, both hairpins and full circular geometry
remain unresolved. The source also allows coexistence of unligated and partly
ligated products before exonuclease treatment.

## Primer-to-polymerase handoff, 2026-12-04

The published MOESM3 section “Sample setup and sequencing” separates primer
conditioning (steps 2–3), annealing to the cleaned library (steps 4–5), and
binding diluted Sequel Polymerase 3.0 (steps 6–7). The private graph carries
the independently conditioned Primer v3 into hybridization and the resulting
preparation into polymerase binding. The binding complex and unbound material
continue to Magbead cleanup (steps 8–11). The model leaves the primer
sequence, its landing site and the occupancy of individual molecules open.
The study-specific SMRT Link Sample Setup output and historical loading
reference in step 16 remain open at this checkpoint.

## The anchored reverse-transcription intermediate

The published Supplementary Information (MOESM1, discussion of terminal
poly(A) modifications) identifies a G/I tag and a dC tract anchored by three
terminal Ts. The Supplementary Protocol (MOESM3, Oligonucleotides and
First-strand cDNA synthesis) supplies RT primer 1 and adds the enzyme and isoTSO
after the RNA and primer have cooled. The private graph shows a selected local
AAA/TTT contact at the native poly(A) boundary, with the length, composition and
register of the G/I tract unresolved. The first strand retains the full RT
primer 1, including its dC tract and TTT anchor, through cleanup and the
analytical aliquot split. That state does not establish the functional 2019 PCR
stock aliases, the opposite handle, or the complete PCR product.

MOESM2 is a reporting summary. MOESM4–8 are the Figure 1–5 results workbooks.
Their sheet inventories distinguish them from the preparative protocol.

### Amplification stocks and local primer footprints

MOESM3 lists PCR primer 1 for RT primer 1. The amplification recipe
instead names 5′ PCR Primer II A and Univ. RV Primer, with separate
Advantage 2SA buffer, polymerase mix and dNTPs. The graph now uses
those separate supplies. A conditional contact checks the printed
PCR primer 1 against a complementary copy of the RT 1 handle.
Clontech's SMART PCR cDNA Synthesis Kit manual PT3041-1, version
PR752244, p. 8, prints the sequence for 5′ PCR Primer II A. A
second conditional contact checks that reference on a complementary
copy of the isoTSO handle from MOESM3. The SMART kit manual establishes
a same-name reference oligo and does not specify the study's stock
revision. The Univ. RV relationship and full native duplex remain open.
[Clontech PT3041-1, p. 8](https://takara.co.kr/file/manual/pdf/PT3041-1.pdf#page=8)

🟢 The Supplementary Protocol distinguishes preparing 85 µL per SMRT cell and loading that mixture. The acquisition plan keeps the Sequel movie separate from the computational CCS pass criterion.

### Retained 3′ end at the first copying step

The private view follows one poly(A) RNA with a terminal AAA into the
G/I tailing product. The appended tract is shown as a placeholder with
its composition class, while its order and length remain unassigned.
Quenching and bead recovery retain that representative view. The RT
anchor is drawn on the recovered RNA itself. The three dTs pair locally
to the native AAA; the upstream dC tract targets the appended G/I region
with its occupied register unresolved. Supplementary Protocol MOESM3,
GI tailing and cDNA synthesis, and Supplementary Note 1 establish this
end structure. The exact Protocol Exchange pex-398/v1 body remains
unread. No sequencing reads were examined.

## UMI position in the retained insert

The authors' FLAMAnalysis code extracts ten bases directly before
the nine dCs in the poly(T)-oriented consensus read. Its fallback
takes ten bases after the final ten bases of the PCR handle. This
ordering matches the ten degenerate positions between the outer
handle and dC tract of the printed RT primer. The physical UMI
assignment follows from the match. The diagram carries that
region and the neighboring G/I-derived interval from the
conditional cDNA copy into the repaired duplex and the local
SMRTbell junction. This region remains separate from the
unassigned PCR-defined termini, adapter hairpin and sequencing
primer.

The original study's HeLa S3 GEO records GSM3602165 and GSM3602166
link to SRR8568871 and SRR8568872, respectively. Their metadata
describes deriving CCS before orienting the adapter, UMI, added
tail and native poly(A) interval together. The original SRA XML
reports Sequel and variable stored lengths. The named Protocol
Exchange version remains inaccessible through the tested DOI,
manuscript PDF and publisher PDF routes, so exact PCR and SMRTbell
contacts are still open. No reads were sampled.

[Authors' QuantifyTail.py, lines 153–168](https://github.com/rajewsky-lab/FLAMAnalysis/blob/7616b4acc793df44485886b764876a29f40817c5/Source/QuantifyTail.py#L153-L168) ·
[Study GEO series](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE126465) ·
[Protocol Exchange pex-398/v1](https://doi.org/10.21203/rs.2.10045/v1)

## Retained library and nucleotide supply

The published Supplementary Protocol (MOESM3), “cDNA synthesis,” step 1,
lists dNTP mix, SMARTScribe, first-strand buffer, DTT, RNase inhibitor,
water and the isoTSO in the RT master mix. The private model tracks the
dNTPs as a structural nucleotide supply while preserving that single
physical mix and its timing. The default route follows the G/I tail
boundary, the RT-primer N10 region, the selected cDNA and the local
SMRTbell junction. Each displayed molecular state comes from the full
preparation graph. The selected archive contains variable-length reads,
and the exact SMRTbell sequencing primer contact remains open.
