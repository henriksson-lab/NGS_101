# MAD-DASH

Hardigan et al.2019, *CRISPR/Cas9-targeted removal of unwanted sequences from small-RNA sequencing libraries*, [DOI10.1093/nar/gkz425](https://doi.org/10.1093/nar/gkz425). This is source-qualified preparative documentation with a private incomplete graph, not a finished schematic or an accepted missing-information audit.

🟢 Three published originals inspected: VORPMC6698666 Methods52–62; SupplementalMaterials_v3 detailed protocol1085–1468; SupplementalTables_v2 original workbook TableS1 ordering/RT/PCR rows. Original workbook shared strings and corresponding row associations were checked, not just scraper output. Mandatory oligo scraper was run. The automatically linked bioRxiv version is superseded and excluded from active chemistry.

The graph selects the actual brain/multiplex-adapter/bead-cleanup study route in main Methods. It does not combine every recommendation of the longer reproduced protocol. Source50ng brain totalRNA receives the3′adapter, RTprimer hybridization, then the equimolar four-RNA5′adapter pool. No initial size selection or universal miRNA purity is asserted. Adapter-terminal6nt diversity improves ligation representation; it is not a sample index or UMI. Actual PCR Index01 has7nt `CAAACGC`, separately represented as a sample identifier and selected inventory component, not an assigned study sample.

🟢 TableS1 gives the3′adapter ordering body `ACGGGCTAATATTTATCGGTGG`. RTprimer is computed as `GCT` plus its reverse complement. Four5′adapter bodies are RNA, with all `rN` sugar assignments retained in chemical inventory; their DNA alphabet is used only for coordinates/source matching. PCR arms come from canonical `illumina` sequences and the source-specific RT arm/index. The same sample primer species is used in PCR1 and PCR2, with fresh physical aliquots; the RTprimer already present in the ligation mixture is retained rather than added again.

🟢 Source mainstudy allocation is described as a1:2 split with11µl used for RT; the other material has an unresolved later fate. The SI generic26.5→11µl recipe explicitly stores its backup at−80°C, but that different allocation is not silently imposed on the mainstudy branch. SuperScriptII produces cDNA, four-cyclePCR produces the dsDNA substrate, and1.8×AMPure purification precedes Cas9 treatment. Main study15min precomplexing inNEBuffer3.1 is distinct from SI20min/NEBuffer3. Source37°C2h cleavage is followed by RNaseA, ProteinaseK and95°C inactivation, then11-cyclePCR2 with **no intervening cleanup**. RNA digestion and proteolysis create remnants; they do not physically discard cleaved DNA or other companions. Conditional cleavage is not perfect target depletion or off-target specificity.

🟢 Double-sided cleanup retains the transferred supernatant after the printed0.9×/45µl first bead addition, then uses the printed90µl addition called1.8×original PCR volume. No effective-ratio reinterpretation or perfect size boundary is asserted. Analytical KAPAqPCR is separate from retained production. The actual study normalizes libraries to5nM and pools2µl adapter-dimer-depleted versus1µl undepleted inputs where included; exact cohort membership remains unassigned. Its brain/bead-cleanup libraries useHiSeq2500SE50. Plasma/bead-cleanup plus miRNA-band libraries useNextSeqSE75 in another branch, not a replacement readout for the default graph. SI1.25nM submission advice is a separate recommendation.

## Published source wording and unresolved chemistry

The main calls the3′adapter preadenylated. The published SI1135–1145 instead places its adenylation at the **3′end** and its3-carbon spacer at the **5′end**. That wording appears reversed relative to the conventional ligation-compatible5′adenylate/3′block assignment. The complete authoritative ordering/end chemistry was not verified within this pass. The model retains the literal source wording, records the conventional assignment only as an inferred hypothesis, and leaves ligation geometry explicitly unavailable. It does not silently repair the publication or render either terminal assignment as established. The source-known ordering body remains distinct from this unresolved end chemistry.

The SI also starts its MAD-DASH reaction at20µl, adds1µl RNaseA and1µl ProteinaseK, then specifies30µl of PCR2 additions while its cleanup refers to50µl PCR products. Exact transfer/allocation is unreviewed; no unreported2µl removal or normalization to a52µl bead ratio is invented. This quantity question does not establish absent disclosure. Input masses, RTanneal schedules, stock formulations and normalization recommendations of main versus reproduced SI remain individually scoped rather than declared erroneous merely because they differ.

The selected-break helper conserves both pieces of caller-supplied DNA and is inferred by default. It does not predict Cas9 cut offsets, PAM recognition, binding, yields or amplifiability across an unassembled library. Whole RNA/RT/adapter/junction/PCR/read geometry, guide-stock molecular inventory, direct Roberts2015/Alon2011 predecessor originals and authoritative modified-adapter ordering records remain deferred. The supplement explicitly attributes adaptation of DASH, but no predecessor constructor is imported. No source information is accepted as confirmed absent.

### First-copy precursor

The PCR1 input shows a representative extended cDNA carrying the published RT primer at its 5′ end. The copied RNA and adapter tract remains a placeholder. Main Methods and Supplementary Methods steps 8–10 put PCR1 directly after reverse transcription in the same reaction mixture, which also carries the original RNA and other remaining ligation components. Roberts et al. reference 22 was checked for the conventional adapter, RT and PCR order. The current model uses the MAD-DASH study’s own PCR allocation and leaves exact primer footprints and full duplex geometry open. [Roberts et al. 2015](https://doi.org/10.1093/nar/gkv724)

### Conditional PCR1 contacts in the human-brain library

The bounded recheck used the published main small-RNA sequencing Methods, Supplementary Methods reverse transcription and PCR1 steps 8–11, and the published Table S1 adapter and primer rows after rerunning the local oligo scraper. A reference cDNA derived from a successfully ligated small RNA carries the copied 5′ adapter at its 3′ end. The published Reverse PCR primer pairs to the copied shared adapter arm. Its contact excludes the six-base variable region. The resulting copy exposes the complement of the RT primer for the indexed Forward PCR primer. The diagrams show one member of the four-adapter pool and Index01 as examples. The representative indexed duplex is carried into the first bead purification.

```
{{scene: chem.pcr1_copying_reference()[0]}}
```

```
{{scene: chem.pcr1_copying_reference()[1]}}
```

These conditional contacts leave the source's 3′ adapter terminal-polarity discrepancy, actual ligation products, and run-primer geometry unresolved. The study lists GSE116029. No reads were sampled. [Study deposit](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE116029)

### PCR2 contacts in the selected human-brain library

The defining Methods state that PCR2 uses the same primer species
as PCR1. The private reference checks both terminal contacts on
one intact duplex derived from the PCR1 example. It carries a
separate indexed PCR2 daughter through the two recovery steps.
The diagram leaves the composition of the treated reaction
mixture and its actual occupied products open. The sequencing
plan records the reported 50-base single-end brain-library read.
The historical adapter-end discrepancy, index-member assignment
and complete occupied library geometry remain open. No reads were
sampled.
[Defining MAD-DASH Methods and Table S1](https://pmc.ncbi.nlm.nih.gov/articles/PMC6698666/)

```
{{scene: chem.pcr2_contact_reference()}}
```

## Library quantification

The study measured the cleaned libraries with the KAPA Library
Quantification Kit and normalized the retained stock to 5 nM before
pooling. The schematic now shows the aliquot, analytical reaction,
concentration estimate and production normalization. The historical
kit guide specifies two premixed primers that pair with the selected
intact duplex at P5 and P7. The study's exact kit revision and native
assay template population remain open. The plasma adapter-dimer qPCR
used distinct primers and conditions.
[Published MAD-DASH Methods](https://pmc.ncbi.nlm.nih.gov/articles/PMC6698666/),
[KAPA KR0405 v8.17 guide](https://rochesequencingstore.com/wp-content/uploads/2017/10/KAPA-Library-Quantification-Kit-for-Illumina.pdf)

## What survives into sequencing

The open route follows one intact insert-bearing library duplex through
adapter-dimer depletion and the second PCR. A broken dimer can remain in
the reaction mixture. Its fragments lack one continuous template between
the two primer sites. In the sequencing analysis, a read was assigned to
the adapter-dimer class when trimming left no bases. Insert-bearing reads
were considered separately, including short reads that failed the length
filter. See the published Methods under Data analysis.

GSM3207685 identifies a brain-RNA replicate with bead cleanup, multiplex
adapter and adapter-dimer depletion. Its metadata records a HiSeq 2500
and agrees with the selected preparation. The paper supplies the
50-base read length. The sample record leaves the actual PCR index and
index cycles open. [Matched GEO sample](https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSM3207685)
