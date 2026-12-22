# Cappable-seq

🟢 Ettwiller et al., 2016, [defining publication](https://doi.org/10.1186/s12864-016-2539-z). Published final PMC4782308, Methods150–190 and selected Results44–70; published Supplemental text Note A opening read. Two originals, capped positive review rather than complete source audit.

The front end distinguishes RNA 5′ end classes by adding a desthiobiotin-tagged cap to reactive di/triphosphorylated RNA with Vaccinia capping enzyme. This is introduced GTP-derived labeling, distinct from capturing an endogenous NAD cap. The source uses 3′-desthiobiotin-TEG-GTP; its 2′ positional alternative is a distinct tested reagent. SAM is present; the exact cap structure is not assembled here.

🟢 E.coli total RNA is isolated with FastRNA Blue, DNase I and Megaclear. A separate Bioanalyzer measurement reports RIN9. The selected preparation caps3µg RNA in50µl with50U VCE,0.5mM DTB-GTP and0.1mM SAM,37°C30min. Zymo Clean and Concentrator-5 retains≥200nt RNA, four washes,100µl eluate. Fragmentation adds2.5µl10×T4PNK buffer,94°C5min; AMPure/ethanol recovery returns100µl.

🟢 Seventy-five microlitres enters a15min 3′-phosphate removal reaction with8.2µl buffer and4µl **ATP-free T4PNK**, prepared by dialysis. The paragraph does not assign temperature; the local model does not default it. The unused25µl and subsequent unused PNK mixture are explicit unresolved physical remainders.

🟢 Fifty microlitres enters the first streptavidin capture. Beads are prepared with two400µl low-saltB washes followed by two400µl high-saltA washes. Capture lasts20min at room temperature; post-binding washes are twice200µlA then twice200µlB. Competitive biotin elution uses30µlB/1mM biotin for20min. AMPure/ethanol recovery gives60µl; **30µl enters a second capture**, with the other half retained outside the selected path. The second eluate is recovered into30µl. Physical washes/elution are not ideal biological class filters.

🟢 RppH15U/3.3µl Thermopol buffer,37°C60min removes the introduced cap to leave a5′ monophosphate;0.5µl0.5M EDTA and94°C2min terminate the reaction. AMPure recovery gives20µl. Historical NEBNext Small RNA library preparation and15PCR cycles precede E.coli MiSeqV3 single-end100nt acquisition. No current kit adapter is substituted. The source's non-enriched control omits streptavidin capture; its local route leaves intermediate allocation/workup unassembled rather than borrowing the enriched capture fractions.

🟡 The graph distinguishes the cap donor, capping catalyst and SAM-containing buffer. Representative 5′ end labels show the acquired desthiobiotin cap and the monophosphate exposed by RppH. The EDTA/heat stop precedes physical RNA cleanup. Exact cap structure, historical kit internals and primer/read geometry remain open. The analysis trimming string is not treated as an ordering oligo. No missing-information conclusion is claimed.

## MG1655 sequencing and library kit scope

The published Methods (PMC4782308, lines 156, 178, 184 and 188) identify
the K-12 MG1655 analytical route and a single 100-base MiSeq v3 read. The
readout derives the transcript start from the most 5′ mappable coordinate
after adapter trimming. The private graph records that acquisition for
the enriched library and the matched control.
[Defining publication](https://pmc.ncbi.nlm.nih.gov/articles/PMC4782308/)

The article names the NEBNext Small RNA Library Prep kit without a
catalogue number. The related 2018 NEB Cappable-seq note names E7330 in
its library-prep section, while the current vendor protocol names E7300.
The kit used in the original preparation remains unassigned. Exact oligo
orders and physical primer placement still require a matching
historical source.
[2018 NEB note, p. 14](https://www.neb.com/en/-/media/nebus/files/expressions/nebexpressions_issuei_2018.pdf#page=14)
[Current NEB protocol](https://www.neb.com/en-us/protocols/cappable-seq-for-prokaryotic-transcription-start-site-determination)

## Conditional adapter ligation and reverse-transcription geometry

The November 2015 NEB v3.0 manual supplies the kit-family 3′ adapter,
5′ RNA adapter and SR RT primer. The inferred schematic shows the
activated 3′ adapter joining a compatible RNA hydroxyl, the SR RT primer
annealing to both ligated and excess free 3′ adapter, and RNA 5′ phosphate
ligation to the 5′ adapter hydroxyl. Reverse transcription uses the
primer already present from annealing. The exact study kit revision,
index member and whole PCR and sequencing geometry remain open.
[November 2015 NEB manual](https://paperzz.com/doc/7038866/manual-nebnext-multiplex-small-rna-library-prep-set-for-i...)

The same November 2015 manual (PCR step 15 and p. 25) specifies the
universal SR PCR primer, including its phosphorothioate bond before the
terminal A. The private page shows the primer’s 3′ tract paired to the
copy of the 5′ SR adapter on a selected first strand. This is a
kit-family reference contact. The study stock assignment, indexed
primer contact, and complete amplicon remain open. The separate GTF
supplement contains called transcription-start coordinates and scores.


## Conditional forward copy and index-primer contact

In the November 2015 NEB kit reference, the SR forward PCR primer
copies the first cDNA toward its RT-primer end. The copied terminal
interval pairs with the last 21 bases shared by the kit's index
primers. The schematic retains the original cDNA alongside that
selected forward-primer copy. The ordered index family is a kit
reference. The actual study member and any pairing upstream of
the checked 21-base interval remain unassigned.

[November 2015 NEB manual, pp. 25 and 33–34](https://paperzz.com/doc/7038866/manual-nebnext-multiplex-small-rna-library-prep-set-for-i...)

The indexed-primer contact from the November 2015 NEB kit reference now
extends to one computed daughter strand. The model checks the primer's
3′ pairing on the initial forward copy and carries the six-base sample
index feature into the daughter while leaving its value unassigned.
These are representative copies within the study's 15-cycle PCR.
The exact original kit, selected index, and native PCR and sequencing
contacts remain open.

### Checkpoint 3800 source follow-up

The defining E. coli data-processing Methods give the Cutadapt 3′ search string. Its first 21 bases match the conditional small-RNA 3′ adapter shown in the graph. The selected Read 1 annotation now places this clipping before inference from the mapped RNA end. The trailing bases of the search string do not establish the full historical library oligo or occupied primer. The scope is the MG1655 analytical readout. [Published E. coli data-processing Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC4782308/)


The graph now preserves the conditional indexed lineage through final amplification and submission. For the selected MG1655 library, the published Methods establish a single acquired 100-base read. The historical adapter occupancy and read-primer geometry remain open.

The common PCR step now checks the forward and index contacts on the
two retained reference strands. The source inventory records the
published extraction boundary, capping, fragmentation, capture and
decapping separately from the 2015 kit-family comparison. The
historical kit and actual primer occupancy still limit publication.

The 2016 Methods identify the kit family. The 2018 NEB Cappable-seq
article specifies E7330, while a separate vendor PDF export identifies
E7300. Both are comparisons for the named kit family. The study's
kit catalogue number, revision and index acquisition remain open.
[NEB Expressions 2018, p. 14](https://www.neb.com/-/media/nebus/files/expressions/nebexpressions_issuei_2018.pdf#page=14)
[NEB Cappable-seq procedure, PDF export p. 3](https://www.neb.com/en-au/protocols/2018/01/19/cappable-seq-for-prokaryotic-transcription-start-site-determination?pdf=true#page=3)

## Deposited MG1655 read lengths

The original project contains two enriched MG1655 MiSeq runs, ERR930221
and ERR930222. Their SRA records each report one populated read per spot,
with a mean of 101 bases and zero length standard deviation. The paper
describes 100-base single-end sequencing. The native cycle mask and index
acquisition remain unassigned. ERR930223 is the separate non-enriched
MG1655 control.
[Study archive](https://www.ebi.ac.uk/ena/browser/view/PRJEB9717) ·
[ERR930221 run XML](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=ERR930221&rettype=full&retmode=xml) ·
[ERR930222 run XML](https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=ERR930222&rettype=full&retmode=xml)

## Conditional Read 1 contact at the transcript start

The recovered decapped RNA supplies the insert in the November 2015
NEB kit comparison. The calculated contact spans the copied 5′ SR
adapter and ends immediately before the transcript-derived bases. The
vendor's read-trimming guidance independently places the sequencing
primer immediately before the insert. This supports a kit-family
contact, while the actual historical kit revision, primer stock and
index acquisition remain open.
[Published article](https://pmc.ncbi.nlm.nih.gov/articles/PMC4782308/),
[Vendor read-trimming guidance](https://www.neb.com/en/faqs/how-should-my-nebnext-small-rna-library-be-trimmed)

## Hold review for publication (2026-12-20)

The remaining hold covered the native small-RNA kit assignment and sequencing contacts.
The published Methods (PMC4782308 lines 150–190) and the complete Additional file 1
Supplemental text (Notes A–D, figure legends and Table S2) were reread. The library step
names only the NEBNext Small RNA Library Prep kit and 15 PCR cycles, with no study
modification. Under the user decision of 2026-12-20, this standard vendor chemistry needs
no exact historical revision. The November 2015 NEBNext Multiplex Small RNA manual supplies
the inferred adapters, SR RT primer, SR PCR primer and index-primer family, marked inferred
with the kit named. The hold is discharged as modelled at the sequenced library.

Open questions remain open on the page: the study's catalogue number (E7300 versus E7330),
the index member and the index acquisition. The published 100-base read versus the two
101-base enriched MG1655 SRA runs is declared as a source discrepancy. The page now opens
with the capping, selection and decapping explanation. The adapter route follows, and the
sequencing readout comes after the workflow.
