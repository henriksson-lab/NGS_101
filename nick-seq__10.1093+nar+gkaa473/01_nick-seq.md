# Nick-seq: complementary nick-translation and terminal-tailing libraries

Cao et al. (2020), [Nick-seq for single-nucleotide resolution genomic maps of DNA modifications and damage](https://doi.org/10.1093/nar/gkaa473).

## What maps a nick

The published analysis uses Read 1 for nick translation and Read 2 for
terminal-transferase tailing. Figure 1 places the nick-side boundary at the
start of the phosphorothioate-protected copy or next to the poly(T) tail,
respectively. Adapter removal and trimming the first three bases of Read 1
are computational preprocessing. Supplementary Table 3's coordinate, strand
and coverage fields are downstream calls for the separate Nb.BsrDI validation.
They cannot place the sequencing primers or identify the trimmed bases.
[Figure 1 and DNA sequencing data processing](https://pmc.ncbi.nlm.nih.gov/articles/PMC7337925/).

## Capped sources and scope

One reader,28October2026: published PMC7337925 main article, complete Materials and Methods and mechanism/discussion; published Supporting Information DOCX from the original supplementary ZIP (captions and source-file inventory). Mandatory complete-bundle scraper run; its high-scoring sequence hits are mapped genomic neighborhoods, not ordering oligos. The DOCX contains EMF images for Supplementary Figures1/2 and Table1; text extraction omits those graphics. Rendering was attempted with installed LibreOffice but failed in this sandbox, so those image details remain unread. No absence claim follows from the extraction. Publisher supplement originals are identified separately from the fetched superseded bioRxivv2; no preprint chemistry is adopted.

The graph represents the **published E.coli nicking-enzyme validation preparation**, followed by the positive NT and TdT libraries. The source's negative-control processing and lesion-specific applications are described below; their exact kit reactions are not silently borrowed or declared complete.

## Common preparation

1. Fragment1µg genomic DNA in **three separate restriction preparations**: NciI; HindIII+XhoI; SalI+XbaI+NdeI. Include RNaseA. Qiagen PCR-purify each and pool. The April 2015 QIAquick handbook gives the kit-family reference for PB membrane binding, PE washing and DNA elution. The study's handbook revision and elution settings remain open. [QIAquick Spin Handbook, pp. 18–21](https://c14750.wpmucdn.com/1814/files/2018/06/Manual-QIAquick-PCR-Purification-Kit-Handbook.pdf#page=18)
2. Shrimp alkaline phosphatase37°C30min removes3′ phosphates; heat70°C10min. PolI with ddNTPs37°C40min blocks pre-existing extendable ends. Add phosphatase37°C30min to process excess ddNTPs, heat75°C10min and DyeEx desalt. Nucleotide-processing products are not physically removed merely by phosphatase catalysis.
3. Create new nicks with Nb.BsmI and Nb.BsrDI65°C1h, heat80°C20min, cool slowly. The source proceeds without further purification. The new3′OH class is separate from the previously dd-blocked background. Split material between NT and TdT; do not label both halves as the same library chemistry.

## NT branch

PolI incorporates α-thio-dNTPs at15°C90min, generating nuclease-resistant phosphorothioate-containing copied DNA. The source negative control substitutes water for PolI. Heat75°C20min and DyeEx purify. ExoIII37°C1h,95°C3min/ice, RecJf37°C1h then80°C10min digest original/background DNA. Some complex samples receive additional RecJf. **Digestion products remain in the tube until Zymo Oligo Clean & Concentrator recovery.** Resistance is not a guarantee that every background molecule is destroyed.

The recovered material is converted to a library with the source-named **Clontech SMART ChIP-seq kit**, following its instructions, with12 final PCR cycles. Exact historical kit adapter/primer/template-switch polymers remain unassembled in this pass. AMPure size selection follows pooling with the corresponding source negative control. NextSeq500 paired-end75bp.

## TdT branch

Nick-converted DNA is denatured95°C3min, then **polyT-tailed**,37°C20min using TdT and the source DNA SMART T-Tailing Mix; terminate70°C10min. Primer annealing/template switching uses the source SMART ChIP-seq kit; Illumina primers supplied with the kit amplify for12cycles, followed by barcode-specific pooling/AMPure size selection. NextSeq500 paired-end75bp. Do not substitute polyA tails or invent a standard Nextera endpoint. T-tail length and exact kit oligos are unassigned here.

The combined analytical workflow uses complementary NT and TdT data, not a chemical ligation of their products. The source trims the first3bases of Read1 during processing; this is not evidence of a3-base UMI. Tail-based site calling is ambiguous near genomic thymines, and NT helps resolve that limitation. A readout intersection does not validate the chemical identity of every detected nick.

## Other source-qualified front ends

For natural phosphorothioate mapping, iodine treatment of blocked Salmonella DNA creates breaks, followed by phosphatase removal of3′ phosphate. These natural PT sites differ from PT backbones deliberately installed during NT. For oxidative AP-site mapping, EndoIV treats DNA from H2O2-exposed E.coli. Main Methods lists exposure concentrations0.1/0.5/1/2mM; Results describes a0.2mM application. This published concentration difference is retained rather than harmonized by inference; the represented nickase-validation graph depends on neither value. The article's suggested applicability to more than25 damage/modification types is not a claim that all were experimentally demonstrated.

## Deferred sources and ancestry

Historical SMART ChIP-seq kit originals and exact oligos; rendered DOCX graphics; source code version and complete index assignment; negative-control molecular library processing, alternative lesion-conversion branches, and independent reader. These are open source/model tasks, not confirmed omissions. The article cites Zhu et al.2001 on reverse-transcriptase template switching as conceptual SMART background; exact study kit implementation requires its own source. Comparisons with SSiNGLe, SSB-seq, Excision-seq and Click-code-seq do not establish recipe inheritance.

## Public schematic readiness, 30 October 2026

The public graph keeps the source three separate restriction reactions and per-reaction purification/pooling in explicitly opaque array boundaries, rather than one mixed-enzyme tube. A selected 1µg contribution enters blocking; remaining pool stock is unresolved. The second SAP dose and NT PolI are fresh source additions, not re-use of earlier enzyme input objects. TdT consumes a molecular T-Tailing Mix. Each source kit branch receives explicitly aggregate catalyst/nucleotide supplies with unknown individual formulation and packaging; no historical kit recipe is borrowed. Actual matched-control PCR libraries enter at an unresolved upstream preparation boundary and are physically pooled with their positive counterpart before AMPure. Loading contributions and remaining library stocks are separate. The graph does not reconstruct the negative-control upstream chemistry.

All inferred reference assemblies and source/version differences above remain visible on the schematic. The full workflow and unresolved molecular checks are available in its expandable section. The capped source pass was not expanded and establishes no confirmed missing-information claim.


## Visible molecular walkthrough — 16 November 2026

🟢 Re-read the published NT and TdT Materials and Methods and Figure1 mechanism. The visible walkthrough retains three separate restriction digests before pooling, old-end SAP/ddNTP blocking before nick creation, two positive branches and separately matched negative-control PCR pooling. Source PolI/alpha-thio-dNTP copying, ExoIII/RecJf order and denaturation before TdT remain distinct.

🟡 Local nick classes depict two fragments of the nicked strand against one intact complementary template; they do not invent a covalent join across a nick, actual genomic bases or complete conversion. NT-protected DNA and digestion debris remain copresent until physical purification. TdT tail length and historical kit bodies remain unassigned; no RNA/modern-kit recipe is substituted. This bounded presentation pass leaves the original supplemental-graphics and complete source/chemistry review boundaries open.


## 2026-11-17 — original embedded supplementary graphics inspected

🟢 The published Supporting Information DOCX now renders successfully with local
LibreOffice outside the restricted runtime. Converted a temporary PDF in/tmp and
inspected all three pages: FiguresS1/S2 show nickase-motif/overlap and AP-site
flanking-context analyses; original TableS1 is the paired-end read mapping-statistics
table with sample, method, reference, mapped-read and percentage columns. Page3
identifies the separately supplied locus-result workbooks. This is positive
identification of the inspected content, not a whole-bundle oligo-absence claim.
The mandatory source scraper was rerun; genomic-neighborhood hits are not treated
as ordering oligos. The prior failed-render description is historical.

The public source-limit statement now reflects that actual graphic inspection.
The already visible NT/TdT preparation remains unchanged: historical SMART ChIP-seq
whole oligos and occupied library geometry require further source-qualified assembly.
No preprint values, newly inferred kit primers or new absence conclusions are added.
Reproduce the visual inspection with LibreOffice headless DOCX-to-PDF conversion
into a temporary directory, then render pages1–3; the original DOCX remains in its
external source location and no source material is checked into the repository.

## Restriction preparations stay separate until pooling

The published Methods (PMC7337925, JATS line 135) specify separate NciI,
HindIII/XhoI, and SalI/XbaI/NdeI digestions, with RNase A in each. The
graph routes each DNA aliquot through its own digestion and column
cleanup, then pools the retained DNA for blocking. The individual
genomic fragment boundaries and historical SMART ChIP kit geometry
remain unassigned.

## DH10B sequence and kit follow-up

The defining Materials and Methods identifies laboratory E. coli DH10B for nickase validation. Figure 1 and the nickase-validation Methods are the scope of the drawn sequence-bearing steps. For one local target class, NEB's Nb.BsmI reference gives 5′-GAATGC-3′ with a nick on the opposite strand one base before the end of the motif. The figure now shows that recognition window and the resulting separate 5′-phosphorylated and 3′-hydroxyl strand fragments. This does not select a genomic coordinate or substitute the Nb.BsmI pattern for Nb.BsrDI. [Published Nick-seq article](https://pmc.ncbi.nlm.nih.gov/articles/PMC7337925/) · [NEB Nb.BsmI reference](https://www.neb.com/en-us/products/r0706-nbbsmi)

The directly delegated Clontech DNA SMART ChIP-Seq Kit manual, document 030316 for kits 634865–634867, sections V.C–E, specifies DNA SMART Poly(dA) pairing to the DNA SMART poly(dT) tail before DNA synthesis and template switching. The native TdT presentation now shows actual T/A pairing windows. The surviving full primer sequence, selected kit package and PCR primer orders remain open. Local 2020 denaturation, tailing and 12-cycle PCR conditions take precedence over the generic manual. The manual's Sequencing Analysis Guidelines explain three Read 1 bases from the kit's template-switch oligo and recommend a custom Read 2 primer. The article establishes trimming and read lengths. Actual use of that custom primer remains open. [Clontech DNA SMART ChIP-Seq manual](https://paperzz.com/doc/8607147/dna-smart%E2%84%A2-chip-seq-kit-user-manual)

## Switched DNA entering TdT-branch PCR

The published TdT Methods invoke the Clontech instructions for primer
annealing and template switching and specify 12 final PCR cycles. The
kit manual 030316, Figure 1 and §§V.D–E, identifies SMARTScribe copying
from the poly(dA) primer and adding a handle from the template-switch
oligo. The model now shows the resulting representative partial-adapter
duplex as the actual input class for TdT-branch PCR. It retains the
known A:T pairing window. Exact handle bodies, the switch junction,
the selected PCR primer pair and its native annealing geometry remain
unassigned. NT retains its separate unresolved kit handoff.

Zhu et al. (2001), Figure 2 and its accompanying discussion, describes
SMART switching from an RNA template. It supplies conceptual precedent
for terminal addition and switching. The DNA-specific configuration
comes from the Clontech manual. [Clontech kit original](https://paperzz.com/doc/8607147/dna-smart%E2%84%A2-chip-seq-kit-user-manual) · [Zhu et al., publisher PDF](https://www.tandfonline.com/doi/pdf/10.2144/01304pf02#page=4)

The published NT Methods identify a final 12-cycle PCR after the
kit-prepared precursor. The public workflow now shows that amplification
separately before collection with the matching negative-control library.
The NT pre-PCR assembly and occupied amplification sites remain open.
[Published NT Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC7337925/)

The published NT Methods delegate pre-PCR library preparation to the same
Clontech DNA SMART ChIP-Seq kit named in the TdT route. Clontech manual
030316, Fig. 1 and §§ V.C–E, supports an inferred preparation and priming
boundary followed by a distinct DNA-copying and template-switching
reaction before the study's final PCR. The recovered NT substrates,
native primer occupancy and exact kit revision remain unresolved.

## Sequenced ends of the paired positive libraries

The Clontech DNA SMART ChIP-Seq manual 030316, Figure 1, HT index table and
Sequencing Analysis Guidelines place the i5-bearing Forward PCR Primer HT
on the switch side and the i7-bearing Reverse PCR Primer HT on the poly(dA)
side. The 2015 Clontech FAQ pp. 2–3 confirms the TruSeq DNA HT index family.
The diagrams infer the conventional P5 and P7 ends for both PCR products.
The eight-base index positions are shown, with the selected members and
native connector bases open. The diagrams follow the positive molecules
through their respective matched-control pools and size selections. In NT
the negative control substitutes water for DNA polymerase I.

The article describes NextSeq 500 paired 75-base sequencing. GEO
GSE138173 and ENA PRJNA574988 identify the corresponding laboratory
DH10B Nb.BsmI validation runs SRR10203780 (NT) and SRR10203782 (TdT) as
paired HiSeq 2000 deposits. The first 4,096 complete records per mate
were read from the initial 524,288 compressed bytes of each ENA FASTQ.
All sampled reads were 40 bases. Starting from the reverse complement
of the TruSeq Read 1 footprint, exact prefix matches of at least 14
bases in Read 2 occurred in 12 NT and 3 TdT records. The longest exact
prefixes were 24 and 19 bases, respectively. Their occurrence in the
opposite read supports the shared Read 1 footprint but leaves the
uncaptured part inferred. The three trimmed bases belong to the
template-switch boundary and have mixed base identities in the
deposits. The FAQ and manual recommend a custom Read 2 primer. The
deposit does not identify its order or its use, and the diagrams keep
that landing unresolved while locating the tail side that supplies
the mapped TdT read. The deposited read lengths and instrument labels
are recorded separately from the article's acquisition.

[Clontech DNA SMART manual 030316](https://paperzz.com/doc/8607147/dna-smart%E2%84%A2-chip-seq-kit-user-manual) ·
[Clontech 2015 ChIP-Seq FAQ](https://www.mediray.co.nz/media/16240/is_clontech_dna_w-chip-seq_faqs.pdf#page=3) ·
[GEO GSE138173](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE138173) ·
[ENA NT run](https://www.ebi.ac.uk/ena/browser/view/SRR10203780) ·
[ENA TdT run](https://www.ebi.ac.uk/ena/browser/view/SRR10203782)

## Poly(dA)-side Read 2 adapter from read-through, 2026-12-20

🟡 A larger bounded sample read the first 200,000 records per mate of
SRR10203782 (TdT) and SRR10203780 (NT). The reads are kept outside the
repository. In Read 1, 105 TdT and 184 NT reads run from the poly(T) tail into
`AGATCGG…`. Of these, 96 and 155 match the TruSeq Read 2 adapter exactly up to the
end of the 40-base read. The longest exact run is
`{{= chem.R2_OBSERVED }}` (22 bases, NT). The poly(dA) primer's 5′ handle is
therefore drawn as the TruSeq Read 2 primer sequence. The last 22 bases are
read-supported, and the first 12 come from the TruSeq HT Reverse PCR Primer
family named in the Clontech FAQ. The switch-side handle uses the read-supported
24-base Read 1 footprint. The direct HT-index-to-Read 1 join of the TruSeq HT
Forward primer family replaces the former junction placeholder. The two kit PCR
primers are now assigned as TruSeq HT i5/i7 families, with the selected index
members not reported, so the PCR-primer exception is removed. Most NT Read 2
records in the sample start with an A run, as expected when a standard Read 2
primer ends at the tail. The TdT Read 2 starts in genomic-looking sequence,
which fits the kit's recommended custom Read 2 primer that spans the tail. That
use is inferred, not reported. All inferred handles remain marked; Clontech does
not print its oligos.
