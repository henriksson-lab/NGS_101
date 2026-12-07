"""Published2022 MALBAC-DT: source-owned original and automated plate routes."""
from chemdraw import Construct,Scene,Segment,feature
from protocol_model import role
from protocol_graph import (ProtocolGraph,StepKind,MaterialKind,InputRole,SequencingPlan,
                            Terminal,Disposition,Highlight)
from pcr import PCRGeometry
import seqprimers as sp

TITLE='MALBAC-DT — high-detectability single-cell transcriptomics'
NOTES='01_malbac_dt.html'
SOURCE='<a href="https://doi.org/10.1073/pnas.2206938119">Chapman, Lee et al., PNAS2022, PMC9907105</a>, published Methods original/automated MALBAC-DT and Sequence Processing. The directory names the superseded preprint; it is not active recipe authority.'
SUMMARY='Barcoded poly(T) reverse transcription, excess-primer digestion and MALBAC-style amplification precede Tru2-primer completion and source-specific library preparation. Original Nextera and automated TruePrep routes remain distinct.'
CAVEAT='The original-plate RT panel shows a local poly(A)/oligo(dT) window, with complete tract and primer lengths unassigned. INFERRED region order — inspected published passages name primer species and barcode/UMI roles but their native strands, internal order, junctions and selected kit/index geometry remain unassigned. No full canonical Nextera shell,8nt index, P7 end or exact customRead2 primer is inferred from names. Published Sequence Processing gives a20nt consensus UMI pattern; this does not establish the physical primer region order. Relevant linked protocol identity remains unresolved; no missing-information claim is accepted.'

AUTOMATED_WORKUP_REFERENCE = (
    "Tan et al. 2021, DOI 10.1016/j.cell.2020.12.032, STAR Methods, MALBAC-DT; "
    "conditional reference from a separate automated preparation using TruePrep."
)

WELL='malbac_dt_well'
INNER=feature('malbac_inner','cell_barcode','unknown',group=WELL,part='inner RT3-An row/well barcode')
OUTER=feature('malbac_outer','cell_barcode','unknown',group=WELL,part='outer Tru2-Gn-RT column barcode; automated uses one member')
UMI=feature('malbac_umi','umi','degenerate',note='Published consensus(HBDV)5, excluding RT-Bn(VDBH)5 similarity; physical primer pattern/orientation unassigned')
I5=feature('malbac_kit_index','sample_index','unknown',note='Original S5XX named; automated TruePrep native index architecture unassigned')
IX=feature('malbac_ix','sample_index','unknown',note='Original Ix-Tru2 named; selected member/physical site unassigned')
UMI_LENGTH=len('HBDV'*5)


def identity_regions(outer=False):
    regions=[role('RT-An inner barcode; native position/width unassigned',inferred=True,molecular_feature=INNER),role('UMI; physical primer location unassigned',length_bp=UMI_LENGTH,inferred=True,molecular_feature=UMI)]
    if outer:regions.append(role('Tru2-associated outer barcode; native position unassigned',inferred=True,molecular_feature=OUTER))
    return regions


def state(label,*,outer=False,rna=False,other=False,tagged=False):
    sc=Scene()
    parts=[role(label+' native cDNA/handle assembly unassigned',inferred=True),*identity_regions(outer)]
    if tagged:parts.append(role('source-kit transferred end/gaps; native arrangement unassigned',inferred=True))
    sc.strand('cDNA',parts,label='INFERRED display order; identifier-bearing cDNA lineage')
    if rna:sc.strand('RNA',[role('independent RNA templates; hybrid geometry unassigned')])
    if other:sc.strand('other',[role('independent excess primers, hydrolysis products and non-target copies; partition unassigned')])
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


def final(name,auto=False):
    return Construct([role(('native TruePrep end region' if auto else 'native S5XX-associated Nextera end region')+'; full strand/index geometry unassigned',inferred=True,molecular_feature=I5),role('transcript-derived cDNA'),*identity_regions(True),role(('native automated Tru2-associated opposite end' if auto else 'native Ix-Tru2-associated opposite end')+'; selected primer/end geometry unassigned',inferred=True,molecular_feature=IX)],name=name)

ORIGINAL=final('original U2OS/HEK293T plate library')
AUTOMATED=final('automated K562 plate library',True)
FINAL_LIBRARY=ORIGINAL
SEQ_PRIMERS=()
FINAL_LIBRARIES=(('Original plate library',ORIGINAL,(),'INFERRED native regions — original Nextera/S5XX plus Ix-Tru2 route. Internal order and full primer junctions unassigned.','Original acquired run layout unassigned.'),('Automated plate library',AUTOMATED,(),'INFERRED native regions — distinct VazymeTruePrep route. Kit-end geometry is not inherited from original Nextera.','Published NovaSeq paired2×150 with customRead2 primer; physical sites unassigned.'))
SEQUENCING_UNAVAILABLE='Native kit/read/index primer geometry remains unassigned; custom Read2 is source-positive for automated plate but no sequence is supplied to this model.'
READ_SPECS={name:tuple(sp.read_spec(read,150 if name=='Automated plate library' and read in ('Read 1','Read 2') else 'unassigned','Transcript signal' if read=='Read 1' else 'Tru2-side cell barcode/UMI signal; exact entry unassigned' if read=='Read 2' else 'Index acquisition/cycles unassigned','include' if read=='Read 1' and name=='Automated plate library' else 'extract' if read=='Read 2' and name=='Automated plate library' else 'undetermined') for read in ('Read 1','Read 2','Index 1 (i7)','Index 2 (i5)')) for name,*_ in FINAL_LIBRARIES}
READ_SPECS_NOTE='Only automated plate2×150 is assigned. Kit/index presence does not assign acquired index cycles or original-plate read configuration.'

def oligos():
    return ("RT-An for the original plate: source-specified poly(dT) priming region; complete sequence and tract length unassigned.",)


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
            processed.strand("other", (role("RNA and primer digestion mixture; physical fates unassigned"),),
                             label="Separate reaction components")
        digested=g.product(key+'_digested','cDNA plus carried RNA/primer hydrolysis products',MaterialKind.MOLECULAR,state=processed)
        g.react(key+'_exo_digest','Digest excess RT primers without a physical separation',StepKind.DIGESTION,((cdna,InputRole.TEMPLATE),(exo,InputRole.CATALYST),(bn,InputRole.STRUCTURAL if key=='original' else InputRole.CONDITION)),(digested,))
        random=g.input(key+'_gat7n','GAT-7N random/common primer role; native species unassigned' if key=='original' else 'automatedPCRmix first primer role; speciesunassigned',MaterialKind.OLIGO)
        common=g.input(key+'_gatcom','GAT-COM common primer role; native species unassigned' if key=='original' else 'automatedPCRmix opposite primer role; speciesunassigned',MaterialKind.OLIGO)
        pol=g.input(key+'_pol','DeepVentexo− in original; automated master mix source-delegated',MaterialKind.CATALYST)
        malbac_state = state('MALBAC-derived', rna=True, other=True)
        if key == 'original':
            looped_state = state('looping-cycle', rna=True, other=True)
            original_parts = processed.strands["cDNA"].segs
            for view in (looped_state, malbac_state):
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
        finished_state = state('Tru2-primer-derived', outer=True, rna=True, other=True)
        if key == 'original':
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
            g.react('original_pool_allocate', 'Withdraw 1 µL from the original-plate well',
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
        adapter=g.input(key+'_transposome','VazymeTruePrep native loaded adapter' if key=='automated' else 'original Nextera native loaded adapter',MaterialKind.ADAPTER)
        tn5=g.input(key+'_tn5','source-kit Tn5',MaterialKind.CATALYST)
        tagged=g.product(key+'_tagged','native pre-PCR tagged barcode-retaining cDNA classes',MaterialKind.MOLECULAR,state=state('source-kit tagged',outer=True,rna=True,other=True,tagged=True))
        other=g.product(key+'_other_ends','internal/nonselected tagmentation classes',MaterialKind.MOLECULAR)
        g.react(key+'_tagment','Prepare source-specific tagged cDNA',StepKind.TAGMENTATION,((recovered,InputRole.TEMPLATE),(adapter,InputRole.STRUCTURAL),(tn5,InputRole.CATALYST)),(tagged,other))
        g.mark_terminal(Terminal(other.id,Disposition.UNRESOLVED,'Lacking Tru2 amplification compatibility does not physically discard molecules; later recovery is unassigned.'))
        forward=g.input(key+'_library_f','nativeTruePrep forward primer unassigned' if key=='automated' else 'NexteraS5XX; selected member/index width unassigned',MaterialKind.OLIGO)
        reverse=g.input(key+'_library_r','nativeautomated Tru2-side kit/index completion primer unassigned' if key=='automated' else 'Ix-Tru2 replacesS7XX; native strand/selected member unassigned',MaterialKind.OLIGO)
        pcr=g.input(key+'_library_pol','source-kit PCR polymerase/cycles unassigned',MaterialKind.CATALYST)
        library=g.product(key+'_library',heading,MaterialKind.LIBRARY,state=endpoint,inferred=True)
        carried=g.product(key+'_carried_species','carried RNA/primer/nontarget populations after libraryPCR; native recoveryunassigned',MaterialKind.MOLECULAR,state=state('carried nonselected species',outer=True,rna=True,other=True))
        g.react(key+'_library_pcr','Complete source-specific library from actual native input',StepKind.PCR,((tagged,InputRole.TEMPLATE),(forward,InputRole.STRUCTURAL),(reverse,InputRole.STRUCTURAL),(pcr,InputRole.CATALYST)),(library,carried),geometry=PCRGeometry.unavailable(tagged.state,reason='The original and automated library routes consume their own tagged cDNA preparations. Neither the published route-specific primer assignments nor the final library views locate the founding contacts on those retained strands.'))
        g.mark_terminal(Terminal(carried.id,Disposition.UNRESOLVED,'PCR does not itself physically remove carriedRNA, primers or nonselected copies. Subsequent kit recovery is not reconstructed from inspected source scope.'))
        g.sequence(library,SequencingPlan(library=endpoint,acquired_roles=('Read 1','Read 2') if key=='automated' else (),read_lengths={'Read 1':150,'Read 2':150} if key=='automated' else {},limitation=SEQUENCING_UNAVAILABLE))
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
