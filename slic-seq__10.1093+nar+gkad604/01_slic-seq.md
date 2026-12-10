# Slic-seq

[Wei et al., Transcriptome-wide profiling of A-to-I RNA editing by Slic-seq](https://doi.org/10.1093/nar/gkad604), Nucleic Acids Research2023.

🟢 Selected sources: published main PMC10484733 Methods119, Data Processing127, Results173–181 and actualPDFp2–4; published supplementary `revised_NAR-SI_4.pdf`, originalp13 TableS1, Figure1 caption and the distinct targeted-amplicon scope of TableS2. Mandatory whole-bundle scraper pointers were verified against these originals. The source pass is closed at two originals; the nested database archive was not opened. This is a private partial preparation model, not a complete reaction or source audit.

## Selected RNA-end preparation

🟢 The selected treated HEK293T branch begins with total RNA isolated using TRIzol, oligo(dT) enrichment using Dynabeads Oligo(dT)25 and TURBO DNase treatment. Purified poly(A) RNA is fragmented with Ambion reagent70°C10min. Detailed historical kit internals and actual RNA transcripts, amounts and end distributions remain unassembled. Other cell types, tissue/input/control preparations, model-RNA tests and targeted validation libraries are separate branches.

🟢 Main119 states T4 PNK end repair, followed for treated samples by periodate and EndoV. The selected primary description does not specify an ATP addition or complete end-processing reaction; the graph does not assert PNK-generated5′ phosphate or borrow the PNK mixture from reference29. RNA3′ termini are blocked using50mM periodate25°C30min in the dark. EndoV treatment uses10mMTris7.5/0.5mMMnCl2/50mMKCl/1mMDTT/5%glycerol,37°C60min.

🟢 Results173–181 describes periodate oxidation of terminal vicinal hydroxyls to aldehyde ends, followed by EndoV cleavage at the second phosphodiester3′ of inosine, producing3′OH/5′P termini. The local qualitative end descriptor distinguishes old oxidized ends from newly generated acceptors. It does not assert quantitative oxidation/cleavage, perfect specificity or exclusive selection; unreacted/background/other end classes remain possible. Inosine remains a physical RNA residue, whereas its apparent A-to-G signal in copied reads is a separate readout. Complete atom mapping, cleavage distributions and actual occupied transcripts are unassembled.

## Published adapter disagreement

🟢 Main Methods119, actualPDFp2, prints RNA3′ adapter `/5rApp/NNNNNNTGGAATTCTCGGGTGCCAAGG/3ddC/` and DNA5′ adapter `/5Phos/NNNNNNNNNNAGATCGGAAGAGCACACGTCTG/3ddC/`.

🟢 Published SI TableS1, originalp13, instead prints RNA3′ linker `5′rAPP-NNNNNNAGATCGGAAGAGCGTCGTG-3SpC3` and DNA5′ adapter `5′Phos-NNNNNNNNNNAGATCGGAAGAGCACACGTCTG-3SpC3`. Both sources give RT primer `ACACGACGCTCTTCCGATCT`.

The model retains all four whole modified orderings as separate source-qualified components. Main RNA3′ has a different fixed arm from SI RNA3′; both main adapters have an appended physical ddC nucleotide, while both SI C3 spacers are non-nucleotide blockers. These alternatives are not merged or called an author error. Actual study usage remains unresolved. The main RNA3′ backbone is{{= chem.adapter_length('main', 'RNA3') }}nt including terminal ddC; SI RNA3′ is{{= chem.adapter_length('si', 'RNA3') }}nt. Main DNA5′ is{{= chem.adapter_length('main', 'DNA5') }}nt including terminal ddC; SI DNA5′ is{{= chem.adapter_length('si', 'DNA5') }}nt.

🟡 For its limited local binding/ligation geometry, the graph explicitly selects the **SI-qualified** adapters. The RT primer pairs to the SI19nt arm with an unpaired5′A; it does not provide that binding relation for the main small-RNA arm. The partial RNA-bound template has inferred upstream RNA and an inferred junction, retains the SI3′C3 blocker and has already released the activating AMP. Narrow source-known adapter ends do not establish whole ligated RNA/cDNA products.

```
{{scene: chem.si_rt_binding_scene()}}
```

🟢 Main119 orders RNA3′ adapter ligation,5′ deadenylase and RecJf digestion, purification, SuperScriptIII RT, DNA5′ adapter ligation, purification, qPCR-guided PCR using named NEB primers, and cleanup. The model preserves that sequence without importing ligase identities, volumes, primer doses, RT conditions, RNA hydrolysis or other operations from reference29. Activated-adapter ligation releases AMP into the same reaction mixture; byproduct fates and cleanup recovery remain unassigned. Physical ddC/C3 blockers are not copied as sugar or spacer modifications onto newly synthesized DNA.

## Identifier and reporting limits

🟢 Main127 calls the ligated barcode a “random hexamer” while printing ten Ns, and says these random barcodes distinguish PCR duplicates from different fragments with identical sequences. Main181 separately says six random positions on the RNA3′ adapter improve sequencing quality. The physical model retains source N10 on DNA5′ and N6 on RNA3′. N10 has a structured random inline-barcode feature with the source's duplicate-discrimination purpose and an explicit mapping limitation; N6 is sequencing-diversity material, not assigned a deduplication, cell or sample role. The exact processing-to-window mapping and the hexamer/N10 wording remain unresolved. The targeted-amplicon section's explicit UMI processing is not imported into this branch.

🟢 A real qPCR aliquot, of unspecified volume, is separated from production stock. Whole qPCR reagent/primer identities and PCR reagent composition and physical stock packaging are unassigned in this selected main/SI scope. Production uses the remaining cDNA and source-named NEB primers, whose full bodies, index identities and acquired landing remain unassembled. The chosen final cleanup is NEBNext Sample Purification Beads; the source's low-melting-point agarose alternative remains a separate option. Purification retains uncertain molecular recovery/carryover rather than perfectly deleting background.

🟢 Main127 reports HiSeqXTen PE150. An actual loading allocation is separated from retained stock. Trimming, alignment, duplicate removal, background filtering and inosine calling are computational operations; they do not physically purify the library. Exact run primers/index cycles and complete molecular read geometry remain unassembled.

## Remaining scope

🟡 Whole RNA/cDNA sequences, end heterogeneity, both adapter variants' actual experimental use, complete ligation/PCR products, primer/index identities, processing-window interpretation and reagent/kit details remain open. Reference29 is explicitly cited as a modified predecessor but its recipe is not inherited. Vendor/predecessor originals remain ordinary unread targets, not confirmed missing disclosures. No absence claim or second absence-review pass is accepted.

The defining article's bibliography identifies reference29 as Zhou et al., *Evolution of a reverse transcriptase to map N1-methyladenosine in human messenger RNA*, [10.1038/s41592-019-0550-4](https://doi.org/10.1038/s41592-019-0550-4). This is a source-qualified library-preparation attribution, not evidence that Slic-seq inherits that paper's modified reverse transcriptase, reaction conditions or complete chemistry. The associated author manuscript was reviewed in the follow-up below.

## RNA3 adapter processing and first-strand copying

The published Methods (PMC10484733 JATS line 119) places 5′ deadenylase
before RecJf digestion and purification, then SuperScript III copying.
The model separates deactivation of excess free adapter from its
digestion and retains the joined RNA backbone until purification. The
representative views use the supplementary Table S1 adapter with its
3′ SpC3 blocker. The cDNA starts with the printed RT primer, followed by
the copied diversity region and a variable RNA-derived extension. Exact
reaction recovery, the working adapter variant and the downstream PCR
primer landings remain unassigned.

### Adapter-joined cDNA at the qPCR split

The published “Slic-seq library preparation” Methods put DNA5 adapter
ligation and purification before qPCR and PCR. Table S1 supplies the
representative DNA5 donor with a 5′ phosphate, random N10, a fixed arm
and a 3′ SpC3 blocker. The private model retains that representative
single-stranded junction and both fixed arms through purification and
the qPCR aliquot split. The retained stock is the production PCR input.
The Methods print a ddC-blocked donor, so the Table S1 representation
does not assign the actual lot or blocker. The NEB primer stock identities,
first-copy contacts and complete amplification products remain open.

Zhou et al.'s reference 29 author manuscript, NIHMS1536713, was checked
at “Library Preparations for Next-generation Sequencing,” pp. 14–15,
for the biological RNA branch. It delegates to its Extended Protocols
and m¹A-Map. The Slic-seq Methods supply the local SuperScript III and
post-RT adapter workflow. The predecessor’s extended recipe and
publication-version comparison remain deferred, along with exact NEB
stock identification. [Reference 29 author manuscript](https://pmc.ncbi.nlm.nih.gov/articles/PMC6884687/pdf/#page=14)

## qPCR cycle decision

The published library preparation uses qPCR to choose the production PCR
cycle count. The analytical aliquot now supplies the cycle decision, and
the separately retained cDNA supplies the production template. The assay
primer orders and native occupied contacts remain open.


## Archive evidence for the paired-read trims

The deposited treated HEK293T replicate 1 is GSM6185838 / SRX15432266 /
SRR19373811. Run statistics give two 150-base mates with zero length
variation on HiSeq X Ten. The sample record prints the same adapter
orderings as the main Methods, including the longer RNA3 arm and ddC
blockers. This adds sample-level documentation for that version. The
Table S1 version remains the reference for the illustrated local geometry,
and the physical assignment is still open.
[GEO sample record](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM6185838) · [Deposited run](https://www.ncbi.nlm.nih.gov/sra/SRR19373811)

The authors’ published code snapshot at Zenodo 8084456 describes removing introduced random bases after adapter trimming and FASTUniq. Its `00_mapping.pl` example trims ten bases from the 3′ end of Read 1 and ten from the 5′ end of Read 2. The README also gives an alternative with six bases removed at the 5′ end and ten at the 3′ end. These are processed-read settings. Neither one identifies a physical variant of the source’s RNA3 or DNA5 adapters.

The open workflow follows the selected RNA from the inosine-adjacent cleavage through the Table S1-qualified adapter, retained ligated RNA, cDNA and copied library. The main Methods and supplementary oligo table still disagree about adapter blockers and the fixed RNA3 arm.

[Published Slic-seq Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC10484733/) · [Archived analysis code](https://zenodo.org/records/8084456)

## Predecessor adapter scope and processed readout

Zhou et al. Extended Protocols steps 38–40 give the same fixed RNA3 arm
and C3 blocker as Slic-seq Table S1, the same RT primer, and the same
N10 DNA5 adapter with a C3 blocker. The predecessor RNA3 adapter lacks the
Slic-seq N6 addition. The defining Slic-seq source names SuperScript III.
This supports the elements of the Table S1 representation while the
conflicting ddC orders in the defining Methods and matching GEO record
remain open. The upstream m¹A-MAP dependency still needs its own review.

The 150-base stored mates support paired mapping. The mismatch discussed
in the main Results belongs to a processed, strand-oriented read.
The author trims document processing, with alternative trims in the
sample record. Exact raw cycle, occupied read-primer sites and index
acquisition remain open.
[Defining Slic-seq article](https://doi.org/10.1093/nar/gkad604) ·
[Zhou Extended Protocols](https://www.ebi.ac.uk/biostudies/files/S-EPMC6884687/NIHMS1536713-supplement-2.docx)
