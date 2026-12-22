"""Published2022 MALBAC-DT: source-owned original and automated plate routes."""
from chemdraw import Construct,Scene,Segment,feature
from protocol_model import role
from protocol_graph import (DepositedReadLayout,ProtocolGraph,StepKind,MaterialKind,InputRole,SequencingPlan,
                            Terminal,Disposition,Highlight)
from illumina import P5, P7_RC
from nextera import ME, S5, READ1_PRIMER
from pcr import PCRGeometry
import seqprimers as sp

TITLE='MALBAC-DT — high-detectability single-cell transcriptomics'
NOTES='01_malbac_dt.html'
SOURCE='<a href="https://doi.org/10.1073/pnas.2206938119">Chapman, Lee et al., PNAS2022, PMC9907105</a>, published Methods original/automated MALBAC-DT and Sequence Processing. The directory names the superseded preprint; it is not active recipe authority.'
SUMMARY = ("The view starts with the first-strand mixtures from the separate original and "
           "automated plate experiments. Earlier poly(T)-primed reverse transcription supplies "
           "the barcode and UMI roles. Native primer strands and their exact identifier order "
           "remain open. The original route follows the selected PCR library through "
           "inferred recovery to its matched HiSeq acquisition.")
CAVEAT = ("The original-plate RT panel shows a local poly(A)/oligo(dT) window. "
          "Complete native primer strands, tracts, junctions and index geometry remain unassigned. "
          "The 20-base consensus UMI pattern comes from sequence processing and does not resolve "
          "the physical region order. The linked protocol identity remains unresolved.")

AUTOMATED_WORKUP_REFERENCE = (
    "Tan et al. 2021, DOI 10.1016/j.cell.2020.12.032, STAR Methods, MALBAC-DT; "
    "conditional reference from a separate automated preparation using TruePrep."
)

GAT_SOURCE = "Chapman 2015, PLOS ONE e0120889, Primer sequences; cited as reference 4 by PNAS 2022."
NEXTERA_SOURCE = "Illumina Adapter Sequences, Nextera DNA and S5XX/Nextera XT index table."
TRU2_LAYOUT_SOURCE = (
    "PNAS original MALBAC-DT Methods and WO2018222548 A1 Figure 3 and Examples II–IV. "
    "The same-inventor indexed library establishes role order, with stock and run settings open for U2OS 210_1."
)
ORIGINAL_FINISH_SOURCE = (
    "PNAS original MALBAC-DT Methods; WO2018222548 A1 Figure 3 and Example III; "
    "Illumina Nextera DNA 15027987 v01, Clean Up Libraries, as supporting evidence "
    "for the inferred retained route."
)
U2OS_RUN = (
    "The HiSeq 2500 archive records for U2OS 210_1 and 210_6 each have 151 bases per mate. "
    "Both runs contain a TruSeq-class technical fragment with the complete P7 cap. Its link "
    "to the native Ix-Tru2 product is unassigned."
)
U2OS_RUN_XML = "https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra&id=SRR19197940&rettype=full&retmode=xml"
U2OS_RUN_FILE_STEM = "PR10_XXL_801_S1_L001"
U2OS_DEPOSIT = DepositedReadLayout("SRR19197940", (("Read 1", 151), ("Read 2", 151)), U2OS_RUN_XML)
GAT_COMMON = "GTGAGTGATGGTTGAGGTAGTGTGGAG"
GAT_RANDOM_STOCK = Construct([Segment("Inherited GAT common handle", GAT_COMMON, inferred=True),
                              Segment("GAT-7N random tail", "N" * 7, placeholder=True)], name="GAT-7N")
GAT_COMMON_STOCK = Construct([Segment("Inherited GAT common handle", GAT_COMMON, inferred=True)],
                              name="GAT-COM")
S5_ARM = Segment("Nextera short 5′ S5 handle", S5, "r1", inferred=True)
S5_ME = Segment("Nextera transferred mosaic end", ME, "r1", inferred=True)
S5_PARTS = (S5_ARM, S5_ME)
S5_PRIMER = Construct([
    Segment("Nextera P5 flow-cell arm", P5, "p5", inferred=True),
    Segment("S5XX index", "N" * 8, "cbc", placeholder=True, inferred=True),
    S5_ARM,
], name="Compatible S5XX stock")
WELL='malbac_dt_well'
INNER=feature('malbac_inner','cell_barcode','unknown',group=WELL,part='inner RT3-An row/well barcode')
OUTER=feature('malbac_outer','cell_barcode','unknown',group=WELL,part='outer Tru2-Gn-RT column barcode; automated uses one member')
UMI=feature('malbac_umi','umi','degenerate',note='Published consensus(HBDV)5, excluding RT-Bn(VDBH)5 similarity; physical primer pattern/orientation unassigned')
I5=feature('malbac_kit_index','sample_index','unknown',note='Eight-base candidate S5XX family on the original plate; native TruePrep index on automated plate unassigned')
IX=feature('malbac_ix','sample_index','unknown',note='Original Ix-Tru2 index role inferred from WO2018222548 A1 Figure 3; selected member and acquired cycles unassigned')
UMI_LENGTH=len('HBDV'*5)


def identity_regions(outer=False):
    regions=[role('RT-An inner barcode; native position/width unassigned',inferred=True,molecular_feature=INNER),role('UMI; physical primer location unassigned',length_bp=UMI_LENGTH,inferred=True,molecular_feature=UMI)]
    if outer:regions.append(role('Tru2-associated outer barcode; native position unassigned',inferred=True,molecular_feature=OUTER))
    return regions


def original_identifier_side():
    # Figure 3 shows this from the Tru2-bearing strand; our displayed strand runs from the S5 end.
    inner, umi, outer = identity_regions(True)
    return (
        role("Local poly(A)/poly(dT) tract; native length open", inferred=True),
        umi, inner,
        role("RT3 interval; native order bases open", inferred=True),
        outer,
        role("Read 2 priming region; exact occupied contact open", inferred=True),
    )


def state(label,*,outer=False,rna=False,other=False,tagged=False,cdna_parts=None):
    sc=Scene()
    parts = cdna_parts
    if parts is None:
        parts = [role(label + ' native cDNA/handle assembly unassigned', inferred=True), *identity_regions(outer)]
        if tagged:
            parts.append(role('source-kit transferred end/gaps; native arrangement unassigned', inferred=True))
    sc.strand('cDNA',parts,label='INFERRED display order; identifier-bearing cDNA lineage')
    if rna:sc.strand('RNA',[role('independent RNA templates; hybrid geometry unassigned')])
    if other:sc.strand('other',[role('carried excess primers, Exo I hydrolysis products and non-target copies; no cleanup separates them, amounts not reported')])
    return sc


RT_DT_WINDOW = Segment("window into RT-An oligo(dT)", "TTTTTT")
RNA_A_WINDOW = Segment("window into RNA poly(A)", "AAAAAA")
ORIGINAL_RT_PARTS = (*identity_regions(), RT_DT_WINDOW)


def original_rt_hybrid():
    scene = Scene()
    rna_body = Segment("RNA transcript body", "XXX", placeholder=True)
    cdna_body = Segment("new first-strand cDNA", "xxx", placeholder=True)
    scene.strand("RNA", (rna_body, RNA_A_WINDOW), label="Polyadenylated RNA template")
    scene.anneal("cDNA", (*ORIGINAL_RT_PARTS, cdna_body),
                 to="RNA", pair=(RT_DT_WINDOW.name, RNA_A_WINDOW.name),
                 label="INFERRED display of first-strand hybrid")
    scene.strand("excess primers", (role("excess RT-An primers and other reaction components"),),
                 label="Separate reaction components")
    return scene


P7_CAP = Segment("P7-side flow-cell cap", P7_RC, "p7", inferred=True)


def final(name,auto=False):
    # Both termini are inferred. Original plate: complete P7 occurs in the U2OS archive reads and the
    # P5 arm follows the Nextera/S5XX family. Automated plate: the Vazyme TruePrep V2 library structure
    # (TD501 manual, Library Structure) ends in the standard P5 and P7 caps; the orientation of the
    # Tru2-bearing side relative to them is assumed from the original plate.
    left = (
        S5_PRIMER.segments[0],
        Segment("Nextera S5XX i5 window" if not auto else "TruePrep N5XX i5 window",
                "N" * 8, "cbc", placeholder=True, inferred=True, feature=I5),
        *S5_PARTS,
    )
    right = (*identity_regions(True), role("Native automated Tru2-side end", inferred=True, molecular_feature=IX),
             P7_CAP) if auto else (
        *original_identifier_side(),
        role("Ix-Tru2 sample-index region; selected member open", inferred=True, molecular_feature=IX),
        P7_CAP,
    )
    return Construct([*left, role("Transcribed endogenous insert"), *right], name=name)

ORIGINAL=final('original U2OS/HEK293T plate library')
AUTOMATED=final('automated K562 plate library',True)
FINAL_LIBRARY=ORIGINAL
SEQ_PRIMERS=()
FINAL_LIBRARIES=(('Original plate library',ORIGINAL,(),'INFERRED native regions — original Nextera/S5XX plus Ix-Tru2 route. The P7 cap is inferred from complete P7 in the archive reads. Internal order and full primer junctions unassigned.','The matched U2OS example is paired HiSeq 2500.'),('Automated plate library',AUTOMATED,(),'INFERRED native regions — distinct VazymeTruePrep route. Outer P5 and P7 caps follow the Vazyme TD501 library structure; the Tru2-side orientation is assumed from the original plate and the index words are unassigned.','Published NovaSeq paired2×150 with customRead2 primer; physical sites unassigned.'))
SEQUENCING_UNAVAILABLE='Native kit/read/index primer geometry remains unassigned; custom Read2 is source-positive for automated plate but no sequence is supplied to this model.'
READ_SPECS={name:tuple(sp.read_spec(read,150 if name=='Automated plate library' and read in ('Read 1','Read 2') else 'unassigned','Transcript signal' if read=='Read 1' else 'Tru2-side cell barcode/UMI signal; exact entry unassigned' if read=='Read 2' else 'Index acquisition/cycles unassigned','include' if read=='Read 1' and name=='Automated plate library' else 'extract' if read=='Read 2' and name=='Automated plate library' else 'undetermined') for read in ('Read 1','Read 2','Index 1 (i7)','Index 2 (i5)')) for name,*_ in FINAL_LIBRARIES}
READ_SPECS_NOTE='The matched original U2OS example is paired HiSeq 2500. The automated plate reports 2 × 150. Kit/index presence does not assign acquired index cycles or original-plate read configuration.'

def oligos():
    return (
        "Local RT-An oligo(dT); complete stock order open.",
        f"Inferred GAT-7N from the source-named predecessor — {GAT_RANDOM_STOCK.top()}",
        f"Inferred GAT-COM from the source-named predecessor — {GAT_COMMON_STOCK.top()}",
    )


def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE)
    cells=g.input('cells','sorted cells configured for original or automated plate experiment',MaterialKind.BIOLOGICAL,primary=True)
    original=g.product('original_cells','original U2OS/HEK293T experiment cells',MaterialKind.MOLECULAR)
    automated=g.product('automated_cells','automated K562 experiment cells',MaterialKind.MOLECULAR)
    g.react('source_routes','Represent separately configured published experiments',StepKind.SPLIT,((cells,InputRole.TEMPLATE),),(original,automated),changes_molecule=False)
    for key,sample,endpoint,heading in (('original',original,ORIGINAL,'Original plate library'),('automated',automated,AUTOMATED,'Automated plate library')):
        rt_primer=g.input(key+'_rt_primer','RT-An/RT3-An;8row members original,96well members automated; native species unassigned',MaterialKind.OLIGO,
                          state=Construct(ORIGINAL_RT_PARTS,
                                          name="RT-An local sequence") if key=='original' else None)
        rt=g.input(key+'_rt','SuperScriptIV;72°C3min beforeenzymeaddition,55°C10minRT' if key=='original' else 'source automatedRTmix; enzymeidentityunassigned,55°C10min',MaterialKind.CATALYST)
        rt_state = original_rt_hybrid() if key=='original' else state('first-strand',rna=True,other=True)
        cdna=g.product(key+'_cdna','actual first-strand cDNA/RNA reaction mixture',MaterialKind.MOLECULAR,state=rt_state)
        g.react(key+'_reverse_transcribe','INFERRED primer layout — reverse-transcribe original-plate RNA' if key=='original' else 'Reverse-transcribe source sorted-cell RNA',StepKind.REVERSE_TRANSCRIPTION,((sample,InputRole.TEMPLATE),(rt_primer,InputRole.STRUCTURAL),(rt,InputRole.CATALYST)),(cdna,))
        exo=g.input(key+'_exo','ExonucleaseI;37°C30min,80°C20min' if key=='original' else 'source automatedExomix; enzymeidentityunassigned,37°C30min/80°C20min',MaterialKind.CATALYST)
        bn=g.input(key+'_rt_bn','RT-Bn added in exonuclease mix; precise molecular role unassigned' if key=='original' else 'automatedExomix other components unassigned; original RT-Bn inheritance unproven',MaterialKind.OLIGO if key=='original' else MaterialKind.CONDITION)
        processed = state('first-strand',rna=True,other=True)
        if key=='original':
            processed = Scene()
            processed.strand("cDNA", (*ORIGINAL_RT_PARTS, role("first-strand cDNA")),
                             label="INFERRED display of retained first-strand cDNA")
            processed.strand("other", (role("RNA templates and Exo I hydrolysis products of unextended RT primers; carried into PCR without separation, amounts not reported"),),
                             label="Separate reaction components")
        digested=g.product(key+'_digested','cDNA plus carried RNA/primer hydrolysis products',MaterialKind.MOLECULAR,state=processed)
        g.react(key+'_exo_digest','Digest excess RT primers without a physical separation',StepKind.DIGESTION,((cdna,InputRole.TEMPLATE),(exo,InputRole.CATALYST),(bn,InputRole.STRUCTURAL if key=='original' else InputRole.CONDITION)),(digested,))
        original = key == "original"
        random = g.input(key + "_gat7n", "GAT-7N, inferred predecessor order" if original else
                         "Automated PCR mix first primer role", MaterialKind.OLIGO,
                         state=GAT_RANDOM_STOCK if original else None, inferred=original,
                         source=GAT_SOURCE if original else SOURCE)
        common = g.input(key + "_gatcom", "GAT-COM, inferred predecessor order" if original else
                         "Automated PCR mix opposite primer role", MaterialKind.OLIGO,
                         state=GAT_COMMON_STOCK if original else None, inferred=original,
                         source=GAT_SOURCE if original else SOURCE)
        pol=g.input(key+'_pol','DeepVentexo− in original; automated master mix source-delegated',MaterialKind.CATALYST)
        malbac_state = state('MALBAC-derived', rna=True, other=True)
        if key == 'original':
            looped_state = state('looping-cycle', rna=True, other=True)
            original_parts = processed.strands["cDNA"].segs
            for view in (looped_state, malbac_state):
                view.strand("GAT-initiated copy", (
                    Segment("GAT-COM handle present in GAT-7N", GAT_COMMON, inferred=True),
                    Segment("Random primer-derived copied boundary", "N" * 7, placeholder=True),
                    role("Transcript-derived sequence; founding site unassigned"),
                ), label="Inferred primer-derived handle on one copied cDNA class")
                view.strand("retained first strand candidate", original_parts,
                            label="INFERRED — original RT-An cDNA retains its local oligo(dT) window")
            looped=g.product('original_looped','source10loopingcycle product population; native loop/copy geometry unassigned',MaterialKind.MOLECULAR,state=looped_state)
            g.react('original_looping','Source10loopingcycles before PCR',StepKind.EXTENSION,((digested,InputRole.TEMPLATE),(random,InputRole.STRUCTURAL),(common,InputRole.STRUCTURAL),(pol,InputRole.CATALYST)),(looped,))
        else:
            looped = digested
        amp=g.product(key+'_malbac_product','MALBAC-style amplified cDNA population',
                      MaterialKind.MOLECULAR,state=malbac_state)
        g.react(key+'_malbac','Original subsequent PCR: printed Goto13 seventeen times' if key=='original' else 'Automated15PCRcycles',StepKind.PCR,((looped,InputRole.TEMPLATE),(random,InputRole.STRUCTURAL),(common,InputRole.STRUCTURAL),(pol,InputRole.CATALYST)),(amp,),geometry=PCRGeometry.unavailable(looped.state,reason='Actual incoming looping-cycle population (original) or Exomix-treated cDNA (automated). Native primer/copy/loop geometry unassigned; no completed duplex substituted.'))
        tru2=g.input(key+'_tru2','Tru2-Gn-RT12column members original; one Tru2-G-RT automated; native species unassigned',MaterialKind.OLIGO)
        finished_state = state(
            'Tru2-primer-derived', outer=True, rna=True, other=True,
            cdna_parts=(*reversed(original_identifier_side()), role("Transcribed endogenous insert"),
                        role("GAT-side amplification interval")) if original else None,
        )
        if key == 'original':
            gat_copy = amp.state.strands["GAT-initiated copy"]
            finished_state.strand(gat_copy.name, gat_copy.segs,
                                  label="Possible retained GAT-bearing copy after Tru2 PCR")
            retained = amp.state.strands["retained first strand candidate"]
            finished_state.strand(
                "retained first strand candidate", retained.segs,
                label="INFERRED — possible retained RT-An first strand after Tru2 PCR",
            )
        finished=g.product(key+'_finished','Tru2-completed cDNA population',MaterialKind.MOLECULAR,state=finished_state)
        g.react(key+'_tru2_pcr','Add source Tru2 primer and amplify5morecycles',StepKind.PCR,((amp,InputRole.TEMPLATE),(tru2,InputRole.STRUCTURAL),(common,InputRole.STRUCTURAL),(pol,InputRole.CATALYST)),(finished,),geometry=PCRGeometry.unavailable(amp.state,reason='Actual incoming MALBAC cDNA population retained. Native Tru2/GAT binding and first-copy assembly are unassigned; completed product is not the template.'))
        recovered = g.product(key + '_recovered', 'cDNA recovered for the source kit',
                              MaterialKind.MOLECULAR, state=finished.state, inferred=key == 'automated')
        if key == 'original':
            cold = g.input('original_storage_temperature', '−20 °C plate storage',
                           MaterialKind.CONDITION)
            stored = g.product('original_stored', 'Tru2-completed cDNA retained in the plate',
                               MaterialKind.MOLECULAR, state=finished.state)
            g.react('original_store', 'Store the amplified plate before preparing libraries',
                    StepKind.THERMAL_TREATMENT,
                    ((finished, InputRole.TEMPLATE), (cold, InputRole.CONDITION)),
                    (stored,), changes_molecule=False)
            g.declare_reviewed_scope(('original_storage_temperature', 'original_store'), SOURCE)
            contribution = g.product('original_well_contribution', 'One 1 µL original-plate well aliquot',
                                     MaterialKind.MOLECULAR, state=finished.state)
            remainder = g.product('original_well_remainder', 'Untransferred stock in the selected original well',
                                  MaterialKind.MOLECULAR, state=finished.state)
            g.react('original_pool_allocate', 'Allocate an aliquot from the original-plate well',
                    StepKind.SPLIT, ((stored, InputRole.TEMPLATE),), (contribution, remainder),
                    changes_molecule=False)
            g.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                                     'Well stock outside the transferred aliquot.'))
            peer_state = state('other original-plate wells with independent row and column assignments',
                               outer=True, rna=True, other=True)
            others = g.input('original_other_wells', 'The 1 µL contributions from the other original-plate wells',
                             MaterialKind.MOLECULAR, state=peer_state, source=SOURCE)
            pool = g.product('original_combined_wells', 'Combined original-plate cDNA aliquots',
                             MaterialKind.MOLECULAR, state=finished.state)
            g.react('original_pool', 'Pool the aliquots from the original plate',
                    StepKind.POOL, ((contribution, InputRole.TEMPLATE), (others, InputRole.TEMPLATE)),
                    (pool,), changes_molecule=False)
            beads = g.input('original_beads', '0.8× AMPure bead cleanup', MaterialKind.SELECTION)
            waste = g.product('original_bead_waste', 'Physically removed bead supernatant and washes',
                              MaterialKind.WASTE)
            g.react('original_pool_cleanup', 'Recover pooled original-plate cDNA after AMPure cleanup',
                    StepKind.CLEANUP, ((pool, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
                    (recovered, waste), changes_molecule=False)
            g.discard(waste, 'Source physical workup; class-specific recovery remains unassigned.')
        else:
            well = g.product('automated_well_contribution', 'Representative automated well contribution',
                             MaterialKind.MOLECULAR, state=finished.state, inferred=True)
            well_stock = g.product('automated_well_remainder', 'Untransferred automated well stock, if any',
                                   MaterialKind.MOLECULAR, state=finished.state, inferred=True)
            g.react('automated_pool_allocate', 'INFERRED — withdraw a contribution from the automated well',
                    StepKind.SPLIT, ((finished, InputRole.TEMPLATE),), (well, well_stock),
                    source=AUTOMATED_WORKUP_REFERENCE, changes_molecule=False)
            g.mark_terminal(Terminal(well_stock.id, Disposition.UNRESOLVED,
                                     'Well stock outside the represented contribution.'))
            peers = g.input('automated_other_wells', 'Contributions from other automated wells',
                            MaterialKind.MOLECULAR, inferred=True, source=AUTOMATED_WORKUP_REFERENCE)
            pool = g.product('automated_combined_wells', 'Combined automated well contributions',
                             MaterialKind.MOLECULAR, state=finished.state, inferred=True)
            g.react('automated_pool', 'INFERRED — pool automated well contributions', StepKind.POOL,
                    ((well, InputRole.TEMPLATE), (peers, InputRole.TEMPLATE)), (pool,),
                    source=AUTOMATED_WORKUP_REFERENCE, changes_molecule=False)
            cleanup_input = g.product('automated_cleanup_input', 'Selected part of the pool for bead recovery',
                                      MaterialKind.MOLECULAR, state=finished.state, inferred=True)
            pool_stock = g.product('automated_pool_remainder', 'Pool material outside cleanup allocation, if any',
                                   MaterialKind.MOLECULAR, state=pool.state, inferred=True)
            g.react('automated_cleanup_allocate', 'INFERRED — allocate pooled cDNA for bead purification',
                    StepKind.SPLIT, ((pool, InputRole.TEMPLATE),), (cleanup_input, pool_stock),
                    source=AUTOMATED_WORKUP_REFERENCE, changes_molecule=False)
            g.mark_terminal(Terminal(pool_stock.id, Disposition.UNRESOLVED,
                                     'Pool stock outside the represented purification.'))
            beads = g.input('automated_beads', '0.8× AMPure in the automated reference',
                            MaterialKind.SELECTION, inferred=True, source=AUTOMATED_WORKUP_REFERENCE)
            waste = g.product('automated_bead_waste', 'Separated supernatant and wash fractions',
                              MaterialKind.WASTE, inferred=True)
            g.react('automated_pool_cleanup', 'INFERRED — recover the automated cDNA by AMPure',
                    StepKind.CLEANUP,
                    ((cleanup_input, InputRole.TEMPLATE), (beads, InputRole.SELECTION)),
                    (recovered, waste), source=AUTOMATED_WORKUP_REFERENCE, changes_molecule=False)
            g.discard(waste, 'Outside the recovered DNA preparation in the reference workup.')
            g.declare_reviewed_scope((
                'automated_pool_allocate', 'automated_other_wells', 'automated_pool',
                'automated_cleanup_allocate', 'automated_beads', 'automated_pool_cleanup',
            ), AUTOMATED_WORKUP_REFERENCE)
        adapter_state = Construct(S5_PARTS, name="Inferred Nextera S5 transferred strand") if original else None
        adapter = g.input(key + "_transposome", "Original Nextera transposome" if original else
                          "Vazyme TruePrep transposome", MaterialKind.ADAPTER, state=adapter_state,
                          inferred=original, source=NEXTERA_SOURCE if original else SOURCE)
        tn5 = g.input(key + "_tn5", "Source-kit Tn5", MaterialKind.CATALYST)
        tagged_view = state(
            "source-kit tagged", outer=True, rna=True, other=True, tagged=True,
            cdna_parts=(
                *S5_PARTS, role("Transcribed endogenous insert"), *original_identifier_side(),
            ) if original else None,
        )
        tagged = g.product(key + "_tagged", "Pre-PCR tagged barcode-retaining cDNA classes",
                           MaterialKind.MOLECULAR, state=tagged_view)
        other = g.product(key + "_other_ends", "Internal or nonselected tagmentation classes",
                          MaterialKind.MOLECULAR)
        g.react(key + "_tagment", "Tagment cDNA from the source-specific pool",
                StepKind.TAGMENTATION if original else StepKind.FRAGMENTATION,
                ((recovered, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL),
                 (tn5, InputRole.CATALYST)), (tagged, other),
                reason="The original Nextera view assigns the S5 transfer on one retained strand. "
                       "The opposite strand, placement of the local gaps and other orientations remain open.")
        g.mark_terminal(Terminal(other.id, Disposition.UNRESOLVED,
                                 "Lack of Tru2 amplification compatibility leaves physical fate open."))
        forward = g.input(key + "_library_f", "Compatible Nextera S5XX primer" if original else
                          "Automated TruePrep forward primer", MaterialKind.OLIGO,
                          state=S5_PRIMER if original else None, inferred=original,
                          source=NEXTERA_SOURCE if original else SOURCE)
        reverse=g.input(key+'_library_r','nativeautomated Tru2-side kit/index completion primer unassigned' if key=='automated' else 'Ix-Tru2 replaces S7XX and anneals on the retained Tru2 side; native order and member open',MaterialKind.OLIGO,
                        inferred=original, source=TRU2_LAYOUT_SOURCE if original else SOURCE)
        pcr=g.input(key+'_library_pol','source-kit PCR polymerase/cycles unassigned',MaterialKind.CATALYST)
        pcr_template = tagged
        if original:
            pcr_template = g.product(
                "original_repaired", "Barcode-retaining cDNA after inferred tagmentation-gap repair",
                MaterialKind.MOLECULAR, state=tagged.state, inferred=True, source=ORIGINAL_FINISH_SOURCE,
            )
            g.react("original_repair_gap", "INFERRED — fill the tagmentation-side gap before index PCR",
                    StepKind.EXTENSION, ((tagged, InputRole.TEMPLATE), (pcr, InputRole.CATALYST)),
                    (pcr_template,), source=ORIGINAL_FINISH_SOURCE,
                    reason="The inventor's Figure 3 places repair before index-primer annealing. "
                           "The displayed strand tracks the retained S5 and cDNA intervals. "
                           "The copied local bases and exact gap placement remain open.")
        pcr_library_id = "original_prepared_library" if original else key + "_library"
        library=g.product(pcr_library_id,heading,MaterialKind.LIBRARY,state=endpoint,inferred=True)
        carried=g.product(key+'_carried_species','carried RNA/primer/nontarget populations after libraryPCR; native recoveryunassigned',MaterialKind.MOLECULAR,state=state('carried nonselected species',outer=True,rna=True,other=True))
        g.react(key+'_library_pcr',
                "Complete the S5XX and Ix-Tru2 ends by library PCR" if original else
                "Complete the automated library from its tagged cDNA",
                StepKind.PCR, ((pcr_template,InputRole.TEMPLATE),(forward,InputRole.STRUCTURAL),
                               (reverse,InputRole.STRUCTURAL),(pcr,InputRole.CATALYST)),
                (library,carried), geometry=PCRGeometry.unavailable(
                    pcr_template.state, reason="Figure 3 places gap repair on the transposed side before "
                    "the opposed S5XX and Read 2 index PCR. The U2OS library is inferred to retain "
                    "the earlier Tru2 priming region and gain the sample-index side during that PCR. "
                    "The reciprocal base register and repair settings remain open." if original else
                    "The native TruePrep duplex and primer contacts remain open."))
        if original:
            run_source = "Chapman et al. published MALBAC-DT Methods and matched NCBI run SRR19197940 (U2OS 210_1)."
            beads = g.input("original_post_pcr_beads", "Post-PCR bead recovery; stock and ratio open",
                            MaterialKind.SELECTION, source=ORIGINAL_FINISH_SOURCE)
            recovered = g.product("original_recovered_library", "Library retained after inferred post-PCR recovery",
                                  MaterialKind.LIBRARY, state=library.state, inferred=True,
                                  source=ORIGINAL_FINISH_SOURCE)
            waste = g.product("original_post_pcr_excluded", "Material outside the retained library fraction",
                              MaterialKind.WASTE, inferred=True)
            g.react("original_recover_library", "INFERRED — recover the completed library from the PCR mixture",
                    StepKind.CLEANUP, ((library, InputRole.TEMPLATE), (carried, InputRole.TEMPLATE),
                                       (beads, InputRole.SELECTION)), (recovered, waste),
                    source=ORIGINAL_FINISH_SOURCE,
                    reason="The inventor example and the Nextera guide recover the PCR library using "
                           "beads. The selected U2OS procedure leaves the bead stock, ratio and "
                           "exact distribution of other molecules open.")
            g.discard(waste, "Material outside the modeled retained fraction.")
            instrument = g.input("original_hiseq_2500", "Illumina HiSeq 2500 for U2OS 210_1",
                                 MaterialKind.CONDITION, source=run_source)
            loaded = g.product("original_library", "Original U2OS library at the sequencing handoff",
                               MaterialKind.LIBRARY, state=recovered.state, inferred=True, source=run_source)
            g.react("original_library_to_hiseq", "Carry the selected library to HiSeq 2500",
                    StepKind.GENERIC, ((recovered, InputRole.TEMPLATE), (instrument, InputRole.CONDITION)),
                    (loaded,), changes_molecule=False, source=run_source)
            g.declare_reviewed_scope(("original_repair_gap", pcr_template.id, beads.id,
                                      "original_recover_library", recovered.id, waste.id),
                                     ORIGINAL_FINISH_SOURCE)
            g.declare_reviewed_scope((instrument.id, "original_prepared_library", "original_library_to_hiseq"), run_source)
            library = loaded
        else:
            g.mark_terminal(Terminal(carried.id, Disposition.UNRESOLVED,
                                     "PCR does not remove carried RNA, primers or nonselected copies. "
                                     "The subsequent TruePrep recovery remains open."))
        primer = sp.SeqPrimer("Read 1", "Compatible Nextera Read 1", READ1_PRIMER)
        original_read2 = sp.read_spec("Read 2", None,
                                    "Inferred entry from the Tru2 side toward the column barcode, "
                                    "row barcode and UMI; native contact open", "extract")
        g.sequence(library, SequencingPlan(
            library=endpoint, primers=(primer,) if original else (), acquired_roles=("Read 1", "Read 2"),
            read_lengths={} if original else {"Read 1": 150, "Read 2": 150},
            deposited_reads=(U2OS_DEPOSIT,) if original else (),
            unplaced_reads=(original_read2,) if original else (),
            limitation=(U2OS_RUN + " The displayed S5 window and compatible Read 1 contact are inferred. "
                        "The inferred Tru2 order uses the inventor disclosure. Exact Read 2 contact, "
                        "Ix-Tru2 order, the junction between the index region and the inferred P7 cap, and instrument cycles remain open."
                        if original else SEQUENCING_UNAVAILABLE)))
    g.annotate(Highlight('original_malbac','Printed loop/PCR schedule remains source-qualified','Original program says Goto2 ten times and Goto13 seventeen times; the exact iteration interpretation is unresolved rather than silently choosing17or18PCRcycles. Automated15+5cycles is a distinct positive source statement.'))
    g.annotate(Highlight(
        'automated_pool', 'Published automated-protocol reference',
        'The PNAS Methods point to reference 33 for automated MALBAC-DT details. Reference 33 is '
        'Fischer et al. (2016), a study of cell-cycle target gene networks. The graph follows '
        'the PNAS paper’s own identification of TruePrep and leaves the delegated kit edition unresolved.',
    ))
    g.annotate(Highlight('automated_pool','Historical source boundary','The K562 methods identify the TruePrep route. A separate automated MALBAC-DT implementation supports this inferred pooling and bead recovery. The K562 transfer volumes and exact kit setup remain unresolved.'))
    g.declare_reviewed_scope(REVIEWED,SOURCE)
    return g.require_publishable()

REVIEWED=('cells','source_routes','original_rt_primer','original_rt','original_reverse_transcribe','original_exo','original_rt_bn','original_exo_digest','original_gat7n','original_gatcom','original_pol','original_looping','original_malbac','original_tru2','original_tru2_pcr','original_pool_allocate','original_other_wells','original_beads','original_pool','original_pool_cleanup','original_transposome','original_tn5','original_tagment','original_library_f','original_library_r','original_library_pol','original_library_pcr','original_library','automated_rt_primer','automated_rt','automated_reverse_transcribe','automated_exo','automated_rt_bn','automated_exo_digest','automated_gat7n','automated_gatcom','automated_pol','automated_malbac','automated_tru2','automated_tru2_pcr','automated_transposome','automated_tn5','automated_tagment','automated_library_f','automated_library_r','automated_library_pol','automated_library_pcr','automated_library')


PCR_PRIMER_EXCEPTIONS = {
    "original_tru2_pcr": "PNAS original-plate Methods names the column-specific Tru2-Gn-RT family. "
                        "Full order and native register remain open. The cited GAT-COM order is inferred.",
    "original_library_pcr": "PNAS original-plate Methods replaces Nextera S7XX with Ix-Tru2. "
                            "The compatible S5XX family is shown. Exact Ix-Tru2 order remains open.",
    "automated_malbac": "PNAS Automated MALBAC-DT names the PCR master mix. "
                        "The formulation and the role of the misdirected ref. 33 remain open.",
    "automated_tru2_pcr": "PNAS Automated MALBAC-DT names its Tru2 extension. "
                           "Its exact order and companion oligo remain open for the K562 preparation.",
    "automated_library_pcr": "PNAS identifies TruePrep and the custom Read 2 acquisition. "
                             "The historical kit edition and indexing primer orders remain open.",
}
