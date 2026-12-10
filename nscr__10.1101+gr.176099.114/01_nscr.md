# NSCR

Defining DOI: https://doi.org/10.1101/gr.176099.114.

## Source scope

- `gr.176099.114_PMC4381527.xml.txt`: Published original main39/45/49/55 and Methods151/155–157. RNA-leader release with separate assay/NGS branches and experiment-specific library/acquisition.
- `gr.176099.114_supp_supp_gr.176099.114_Supplemental_Information.docx.txt`: Published Supplemental Methods49–54 including six-stepNSCR and control oligos51. Selected cellular native preparation and control roles read; synthetic RNA-DNA controls are not library adapters.

## Preparation and physical readout

🟢 Published main151/SupplementalMethods54: sourceMEF lysis5ml per~25millioncells,1%SDS/40mMEDTA/500mMNaCl/10mMTrispH8/0.5mg/mlPK,37C18h→phenol/chloroform. TRIzol DNA recovery removes bulkRNA while preserving the targeted RNA-DNA chains. Heat denaturation,16mlsucrosegradient and pooled400–2000ntfraction ethanol recovery precede5′thiophosphate labeling byT4PNK and biotin-maleimide coupling (SP1501/MB9001). No current/vendor end recipe is substituted.

🟢 StreptavidinNEBS1420S1hRT captures labeled RNA-DNA chains and directly tagged brokenDNA backgrounds. F flowthrough is collected. Source BufferA/B,4Murea70C5min,20xSSC twice70C10min,TE/RNB washes occur before a200µlRNB15minRT mock wash W. RNaseI0.02U/µl200µl15minRT acts before physical R-supernatant collection. Biotin remains on upstream RNA-containing fragments; no transfer onto releasedDNA. Exact released5′end/RNAremnant/partition is unassembled. Residual bead material contributes sourceC afterTEwash/0.4NNaOH5minRT/0.4NHCl neutralization and physical supernatant collection; residual beads remain separate; no unchangedRNA or guaranteed bead dissociation is inferred.

🟢 Methods151Klenow/randompriming is only the yield assay and Methods155 explicitly omits it forNGS. An unamplified fractionR control aliquot is saved beforeWGA, with no fabricated fraction size. Source experiment1 usesWGAIISEQX→NEBNextChIPSeq→HiSeq2000PE50; experiment2 usesSEQXE→IntegenXPrepXDNAChIP→PE72 (main55/155–157). Internal WGA/kit/primer polymers remain unassembled, without inferringPhi29 from the nameWGA. The local experiment_graph(1/2) keeps these source branches distinct.

🟢 Control oligos (SI51), verbatim: forward `rArUrCrArGrArUrCrArCrUrUCAGCTCCTCGGCTTAAAATG`; reverse `rGrGrUrGrCrArUrUrUrCrUrGTCCTCGCAGTAACGCAATAG`. These validate an RNA12-DNA20 control substrate; neither is a native sequencing adapter.

Open targets: original WGAII/NEBNextChIPSeq/IntegenXPrepX guide identities, exact capture/tag/release geometry, and cited later detailedNSCR protocol applicability. The later protocol is not inspected and its read length is not adopted. Failed PMC supplement index was not a failed original: the actualDOCX is available and read.

## Review limits

Capped first source/model pass, not a missing-information audit. Mandatory full-bundle scraper was run; hits are source pointers, not facts or evidence of absence. Historical kit/whole-polymer/read geometry remains open. Graph/private preview has explicit unreviewedSourceItem and no finished marker. No accepted missing-information claim.


## Bounded publication adjudication — 2026-10-30, batch 19

🟢 RNA-leader/chimericDNA and directly labelled brokenDNA can both enter streptavidin capture. MockW and RNaseI releaseR are separate actual fractions; upstream biotinRNA fragments remain in residualbeads rather than transferring biotin to releasedDNA. Csupernatant is physically collected afterNaOH/HCl. Saved unamplifiedR precedesWGA. Klenow random-primed duplex conversion belongs only to the yield assay and is explicitly omitted forNGS. Source experiment1PE50/SEQX and experiment2PE72/SEQXE remain distinct.

Source proteinaseK and T4PNK are now catalyst contributions. Biotin-maleimide SP1501 is a physical molecular reagent, with unresolved historical MB9001 coupling conditions separately declared; no atom-level linkage/donor recipe is invented. Actual WGA and historical library allocations are physical molecular supplies with packaging/stock count unassigned, not buffer-only conditions or invented premixes. Source F/W/R/C, residual beads, saved unamplifiedR and experiment1/2 distinctions are unchanged.

🟡 Original unreviewed_assembly is untouched and uncovered: Original WGAII/NEBNextChIPSeq/IntegenXPrepX documents and detailed cited NSCR method. Historical library_prep and library_prep_stock are also deliberately outside the current literal reviewed inventory. Typed handoff/physical reagent corrections do not establish full historical source/kit/end/primer assembly or complete library manufacturing.

A curator-written literal source inventory records only the actual reviewed operational/physical scope, not graph-node enumeration. All original broad required source items remain uncovered; no endpoint or opaque product covers them. No source information is claimed confirmed absent.

The existing two-original source scope was reused without additional source reads/acquisition. No later detailed protocol was substituted as an original2015revision.

Closed scopes: Published PMC4381527 main XML/PDF: Methods151–157 native nascent-strand isolation, label/release/yield assay versus actualNGS, saved unamplifiedR control, WGAIISEQX/SEQXE and sourcePE50/PE72 acquisition; Published Supplemental_Information DOCX: Actual text49–54 synthetic RNAleader/DNA controls and complete six-stepNSCR: source lysis/TRIzol/400–2000fractions/thiophosphate+maleimide, F/W/R and postalkaliC physical collection.

Private builders remain stable and have no finished-page markers. No new whole nucleotide sequence or shared architecture is introduced.

## SeqPlex review — 2026-12-03

🟢 Published Methods, “Next-generation sequencing of DNA methylation-independent
replication origins” library paragraph, and Figure 1 name SEQX for experiment 1
and SEQXE for experiment 2. Figure 1 identifies amplification as following kit
instructions. These catalog IDs identify two SeqPlex kits.

- [Sigma-Aldrich SEQX bulletin, 05/12-1](https://www.sigmaaldrich.com/deepweb/assets/sigmaaldrich/product/documents/278/847/seqxbul.pdf).
  Product Description p. 1 describes extension from a semi-degenerate 3′ priming
  region with a universal 5′ tail and displacement of new templates. A single
  common PCR primer amplifies the overlapping copies. The Procedure and FAQ
  specify cleanup after amplification, enzymatic primer removal and cleanup
  after primer removal, with residual primer possible.
- [Sigma-Aldrich SEQXE bulletin, 06/14-1](https://www.sigmaaldrich.com/deepweb/assets/sigmaaldrich/product/documents/419/804/seqxebul.pdf).
  Product Description p. 1 describes the same operation order. Procedure and
  Sequencing pp. 3–5 specify both cleanups, edition-specific primer removal,
  and 5′ phosphorylation with a two-base 3′ overhang at each terminus after
  successful removal. The model uses that end class for experiment 2 as a
  catalog-matched inference because the study does not give a kit lot. SEQX
  end geometry and overhang base identities remain open. The short
  nuclease-sensitive motifs in either bulletin cannot identify the full primers.

Follow-up remains open on the historical NEBNext ChIP-Seq and IntegenX PrepX
DNA ChIP kit revisions, downstream sequencing oligos and their junctions, the
SP1501/MB9001 end-labeling documentation, and matching the historical
kit instructions to the original experiment. Steps 26–28 of the
[authors’ later detailed NSCR methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC4778562/)
name SEQXE and PrepX DNA ChIP, matching the catalog family and library choice of
experiment 2. That later protocol recommends PE100. The original paper’s Illumina
sequencing section specifies PE50 and PE72 for experiments 1 and 2, respectively.
The private preview now shows both routes separately, with those original run
lengths recorded in the graph.
The June 2016 NEB E6200 v6.0 manual is a candidate locator whose relationship
to the study version remains unverified. No reads were sampled while the
procedural source review remains open. The native reaction steps still lack an
assigned exact sequence and the model remains a private preview.

### Experiment 1 NEBNext library preparation

The original Results name NEBNext ChIP-Seq Library Prep for experiment 1.
The accessible E6200 v6.0 manual, dated June 2016, establishes the
kit-family sequence from end repair and dA tailing through adapter
ligation, USER treatment for the offered NEBNext adapter route, PCR,
and bead recovery. The private schematic uses these operations as an
inferred reference for the experiment 1 workflow. The exact study
revision, adapter option, PCR and sequencing contacts remain open.
Experiment 2 retains its separate IntegenX PrepX workflow.
[Original NSCR Results](https://pmc.ncbi.nlm.nih.gov/articles/PMC4381527/)
[NEB E6200 v6.0 manual](https://www.neb.com/en/-/media/nebus/files/manuals/manuale6200.pdf)

### Thiophosphate transfer and historical kit scope

The published Supplemental Methods, step IV, specify T4 polynucleotide
kinase, Vector MB-9001 and SP-1501 biotin maleimide. Vector's accessible
MB-9001 guide LBL02301 identifies ATPγS as the thiophosphate donor. The
schematic shows that catalog-matched donor and the 5′ thiophosphate on
the potentially labeled RNA–DNA and broken-DNA classes. The reference
guide also describes phosphatase for phosphate-bearing inputs. The
specific historical kit revision and phosphatase use in NSCR remain
unassigned. The available contemporaneous Apollo 324 PrepX DNA workflow
is a genomic-DNA protocol. Its matching applicability to experiment 2's
named PrepX DNA ChIP kit remains unverified.
[Published article and Supplemental Information](https://pmc.ncbi.nlm.nih.gov/articles/PMC4381527/) ·
[Vector MB-9001 guide, p. 1](https://prod-vector-labs-wordpress-media.s3.amazonaws.com/productattachments/protocol/VL_MB-9001_UserGuide_LBL02301.pdf#page=1) ·
[IntegenX Apollo 324 genomic-DNA guide, p. 4](https://genome.med.harvard.edu/documents/illumina/IntegenX_Apollo324_PrepX_1_8_Genomic-Seq_Protocol_10012012.pdf#page=4)

Supplemental Methods step III separates pooling the 400–2000 nt sucrose-gradient fractions from their ethanol precipitation. Thiophosphate transfer consumes the recovered precipitate. The printed Mbd3 and lambda oligos constrain the artificial test and its multiplex PCR. Supplementary Fig. S1 genomic primers constrain the locus assays. None of these orders establishes the historical native sequencing-library adapters.

Koronowski et al. (2019), STAR Methods, ChIP-Sequencing, supplies a
same-named PrepX Illumina ChipSeq comparison on Apollo 324. Its end-repaired
and adenylated DNA is recovered before ligation of barcoded adapters.
The comparison constrains the displayed reference end, while the actual NSCR
lot, oligo and cleanup remain open.
[Koronowski et al., STAR Methods](https://escholarship.org/content/qt2500t299/qt2500t299.pdf)

## Published cycles and archived wild-type spots

The original Illumina sequencing Methods specify paired 50-cycle
sequencing for experiment 1 and 72-cycle sequencing for experiment 2
on HiSeq 2000. ENA identifies the wild-type experiment 1 and 2 samples
as SRR1553170 and SRR1553213. The exact SRA records show two fixed
50-base reads for each run. The reason why experiment 2 reports
72 cycles and deposits 50 bases per mate remains open, along with
the original index layout. No reads were sampled.
[Published Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC4381527/)
[Experiment 1 archive](https://www.ncbi.nlm.nih.gov/sra/SRR1553170)
[Experiment 2 archive](https://www.ncbi.nlm.nih.gov/sra/SRR1553213)

The same selected genomic interval is shown in the captured RNA–DNA
chain, after RNase I release, and through SeqPlex copying and primer
removal. The retained RNA tag stays separate from the liberated DNA.
Each library route carries its own selected interval forward. Full
native end sequence and historical kit contacts remain open.
