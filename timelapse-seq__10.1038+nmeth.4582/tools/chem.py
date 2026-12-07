"""Source-owned K562 total-RNA TimeLapse route with dated-kit scope explicit."""
from copy import deepcopy

from chemdraw import Construct, Scene, Segment, feature
from illumina import P5, P7_RC
from pcr import PCRGeometry
from protocol_graph import Disposition, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, StepKind, Terminal
from protocol_model import molecule, role
import seqprimers as sp

TITLE = 'TimeLapse-seq — K562 total-RNA recoding route'
NOTES = '01_timelapse_seq.html'
SOURCE = '<a href="https://doi.org/10.1038/nmeth.4582">Schofield et al., Nature Methods (2018)</a>; original Supplementary Protocol and Note; dated SMARTer Pico manual (112216) used only as a conditional kit implementation.'
SUMMARY = 'Pulse-labelled RNA contains 4sU. Periodate/TFEA chemistry creates a cytidine analogue C*, whose altered pairing produces apparent U-to-C transitions after RT and sequencing; C* is not ordinary RNA cytidine.'
CAVEAT = ('Published pulse discrepancy: original Supplementary Protocol step 2 prints 100 mM for the K562 four-hour pulse, while the original main article K562-mRNA section and Supplementary Note report 100 µM; the Note gives a successful 10 µM–1 mM range. This page follows the reported 100 µM experiment and leaves pulse concentration unassigned in the graph; the intended Protocol entry remains uncertain. '
          'This page represents the non-enriched K562 total-RNA route. Targeted Actb/Gapdh/MYC assays, MEF experiments and the MTS-biotin-enriched TT-TimeLapse branch are distinct source variants. '
          'INFERRED — kit stages below use the dated 2016 SMARTer Pico manual as a conditional implementation of the named kit. The study-specific revision, input-dependent fragmentation choice, exact RT/TSO/primer oligos and selected indexes remain unassigned. '
          'The PCR2 section carries intact and cut cDNA in the same reaction until physical recovery. Recoding and depletion yields remain unassigned.')
I5 = feature('kit_i5','sample_index','unknown')
I7 = feature('kit_i7','sample_index','unknown')
# Takara manual 112216 Figure 2 identifies the P5 and P7 ends on the
# PCR1 product. Only these invariant flow-cell segments use canonical bases.
FINAL_LIBRARY = Construct((Segment('conditional P5 flow-cell end', P5, 'p5', inferred=True),
    role('conditional kit i5 index; selected member/width unassigned',molecular_feature=I5,inferred=True),
    role('RNA-derived cDNA; sequence and length unassigned'),
    role('conditional kit i7 index; selected member/width unassigned',molecular_feature=I7,inferred=True),
    Segment('conditional P7 flow-cell end', P7_RC, 'p7', inferred=True)),
    name='INFERRED — dated SMARTer Pico implementation of TimeLapse library')
FINAL_CAPTION = 'INFERRED — canonical P5/P7 flow-cell end sequences for the dated kit (Figure 2), with the intervening adapter bases and study-selected indexes unassigned. Both unlabelled transcripts and transcripts with pulse-incorporated marks can contribute; recoding is a molecular mark rather than an affinity selection.'
SEQ_PRIMERS = ()
SEQUENCING_ENDING = 'The original K562 four-hour total-RNA experiment used paired-end 150-base sequencing on HiSeq 4000; separate MEF and targeted assays used other runs.'
SEQUENCING_UNAVAILABLE = 'Exact kit oligos, selected indexes and physically loaded run primers are unassigned. No complete sequencing-primer geometry is declared.'
READ_SPECS = (
    sp.read_spec('Read 1','150 in represented K562 experiment','transcript-derived sequence with possible apparent T-to-C conversions','include'),
    sp.read_spec('Read 2','150 in represented K562 experiment','paired transcript-derived sequence','include'),
    sp.read_spec('Index 1 (i7)','unassigned','sample index in conditional dated-kit implementation','demultiplex'),
    sp.read_spec('Index 2 (i5)','unassigned','sample index in conditional dated-kit implementation','demultiplex'),
)

def rna_pool(mark):
    """RNA classes distinguished by pulse incorporation, without a whole-transcript age claim."""
    sc=Scene()
    sc.strand('old',[role('RNA without a pulse-installed mark')],label='RNA without pulse-installed mark')
    sc.strand('new',[role('RNA flank; may predate pulse'),Segment(mark,mark,placeholder=True,length_bp=1),role('RNA flank after marked site')],label=('RNA with representative converted pulse-marked site' if mark=='C*' else 'RNA with representative pulse-labelled site'))
    sc.note('new','A labelled transcript may contain a pre-existing 5-prime tract; no complete labelling or conversion yield is claimed.')
    if mark=='C*':
        sc.strand('possible_unconverted',[role('possible pulse-labelled RNA retaining unconverted sites',inferred=True)],label='INFERRED — possible unconverted pulse-labelled RNA class')
    return sc


def protocol_graph():
    graph=ProtocolGraph(TITLE,authority='Original TimeLapse main K562 four-hour experiment; Supplementary Protocol/Note; conditional kit manual112216')
    cells=graph.input('cells','living K562 cells during pulse',MaterialKind.BIOLOGICAL,state=molecule('cells',(role('cellular RNA populations'),)),primary=True)
    label=graph.input('four_su','Culture medium with 4-thiouridine pulse',MaterialKind.CONDITION)
    polymerase=graph.input('cellular_rna_polymerase','cellular RNA polymerases',MaterialKind.CATALYST)
    labelled=graph.product('labelled_rna','K562 cells with pulse-labelled and unlabelled RNA',
                           MaterialKind.BIOLOGICAL,state=rna_pool('4sU'))
    graph.react('pulse_label','Pulse-label newly synthesized RNA',StepKind.TRANSCRIPTION,
        ((cells,InputRole.TEMPLATE),(label,InputRole.CONDITION),(polymerase,InputRole.CATALYST)),(labelled,))
    harvest=graph.input('harvest_conditions','Cold cell pelleting and PBS rinse',MaterialKind.CONDITION)
    pellet=graph.product('washed_cell_pellet','Washed K562 cell pellet',MaterialKind.BIOLOGICAL,
                         state=labelled.state)
    media=graph.product('removed_media','Aspirated culture medium and PBS rinse',MaterialKind.WASTE)
    graph.react('harvest_cells','Pellet and rinse the pulse-treated cells',StepKind.CLEANUP,
        ((labelled,InputRole.TEMPLATE),(harvest,InputRole.CONDITION)),(pellet,media),
        changes_molecule=False)
    graph.discard(media,'Aspirated during cell harvest before RNA isolation.')
    extraction=graph.input('rna_extraction','Modified RNeasy lysis with BME-supplemented RLT',MaterialKind.CONDITION)
    lysate=graph.product('cell_lysate','K562 lysate containing pulse-labelled and unlabelled RNA',
                         MaterialKind.MOLECULAR,state=labelled.state)
    graph.react('lyse_cells','Lyse the washed K562 cell pellet',StepKind.PERMEABILIZATION,
        ((pellet,InputRole.TEMPLATE),(extraction,InputRole.CONDITION)),(lysate,))
    column=graph.input('rneasy_column','RNeasy spin column with ethanol-assisted binding',MaterialKind.SELECTION)
    bound=graph.product('rna_on_column','RNA retained on the RNeasy membrane',
                        MaterialKind.MOLECULAR,state=lysate.state)
    flowthrough=graph.product('column_flowthrough','RNeasy column loading flow-through',MaterialKind.WASTE)
    graph.react('bind_rna','Bind total RNA to the spin column',StepKind.AFFINITY_CAPTURE,
        ((lysate,InputRole.TEMPLATE),(column,InputRole.SELECTION)),(bound,flowthrough),
        changes_molecule=False)
    graph.discard(flowthrough,'Removed after column loading; RNA recovery remains unquantified.')
    rinse=graph.input('rneasy_washes','RW1, BME-supplemented RPE and additional ethanol wash',
                      MaterialKind.CONDITION)
    dry=graph.product('rna_on_dry_column','RNA retained on the washed, dried membrane',
                      MaterialKind.MOLECULAR,state=bound.state)
    wash=graph.product('extraction_wash','RNeasy discarded wash fractions',MaterialKind.WASTE)
    graph.react('wash_rna_column','Wash the column and dry the membrane',StepKind.CLEANUP,
        ((bound,InputRole.TEMPLATE),(rinse,InputRole.CONDITION)),(dry,wash),changes_molecule=False)
    graph.discard(wash,'Removed during the source RNeasy washing and drying sequence.')
    water=graph.input('rneasy_elution_water','DEPC-treated water for column elution',MaterialKind.CONDITION)
    isolated=graph.product('isolated_rna','isolated total RNA',MaterialKind.MOLECULAR,state=dry.state)
    graph.react('extract_rna','Elute total RNA from the washed membrane',StepKind.EXTRACTION,
        ((dry,InputRole.TEMPLATE),(water,InputRole.CONDITION)),(isolated,),changes_molecule=False)
    chemistry=graph.input('recoding_chemistry','NaIO4 oxidation with TFEA nucleophilic substitution',MaterialKind.CONDITION)
    recoded=graph.product('recoded_rna','RNA pool after recoding; C* analogue is not canonical C',MaterialKind.MOLECULAR,state=rna_pool('C*'))
    graph.react('recode','Oxidize and recode 4sU sites to cytidine analogues',StepKind.CHEMICAL_CONVERSION,
        ((isolated,InputRole.TEMPLATE),(chemistry,InputRole.CONDITION)),(recoded,))
    beads=graph.input('rnaclean','source RNAClean bead cleanup reagent',MaterialKind.SELECTION)
    cleaned=graph.product('cleaned_recoded_rna','recoded RNA after first bead cleanup',MaterialKind.MOLECULAR,state=recoded.state)
    first_wash=graph.product('first_cleanup_wash','first cleanup supernatant/washes',MaterialKind.WASTE)
    graph.react('cleanup_recoding','RNAClean cleanup after recoding',StepKind.CLEANUP,
        ((recoded,InputRole.TEMPLATE),(beads,InputRole.SELECTION)),(cleaned,first_wash))
    graph.discard(first_wash,'Original Supplementary Protocol discards supernatant/washes before RNA elution.')
    dtt=graph.input('post_recoding_reduction','source post-recoding DTT reducing buffer',MaterialKind.CONDITION)
    reduced=graph.product('reduced_rna','RNA after post-recoding reducing treatment',MaterialKind.MOLECULAR,state=recoded.state)
    graph.react('reduce','Apply source post-recoding reducing treatment',StepKind.CHEMICAL_CONVERSION,
        ((cleaned,InputRole.TEMPLATE),(dtt,InputRole.CONDITION)),(reduced,))
    ready=graph.product('kit_input','recoded RNA prepared for named kit; main article uses 10 ng total RNA per library',MaterialKind.MOLECULAR,state=reduced.state)
    second_wash=graph.product('second_cleanup_wash','second cleanup supernatant/washes',MaterialKind.WASTE)
    graph.react('cleanup_reduction','RNAClean cleanup after reducing treatment',StepKind.CLEANUP,
        ((reduced,InputRole.TEMPLATE),(beads,InputRole.SELECTION)),(ready,second_wash))
    graph.discard(second_wash,'Original Supplementary Protocol repeats bead cleanup before kit entry.')
    aliquot=graph.product('kit_rna_aliquot','10 ng treated total RNA for library preparation',
                          MaterialKind.MOLECULAR,state=ready.state)
    reserve=graph.product('unallocated_recoded_rna','RNA outside the selected kit input, if any',
                           MaterialKind.MOLECULAR,state=ready.state)
    graph.react('allocate_kit_input','Select the total-RNA aliquot for library preparation',StepKind.SPLIT,
                ((ready,InputRole.TEMPLATE),),(aliquot,reserve),changes_molecule=False)
    graph.mark_terminal(Terminal(reserve.id,Disposition.UNRESOLVED,"Outside the traced kit input."))
    conditioning_source = "SMARTer Pico Input Mammalian manual 112216, §V.A options 1 and 2"
    primer=graph.input('random_primer','conditional dated-kit N6/random primer mix; exact oligo unassigned',
                       MaterialKind.OLIGO,inferred=True,source=conditioning_source)
    setup=graph.product('kit_oligo_setup','RNA and added SMART Pico Oligos Mix before heating',
                        MaterialKind.MOLECULAR,state=aliquot.state,inferred=True)
    loaded_primer = graph.product('loaded_random_primer','Random primer contribution in the oligo-loaded mixture',
                                  MaterialKind.OLIGO, state=primer.state, inferred=True, source=conditioning_source)
    graph.react('add_kit_oligos','INFERRED — add the oligo mix before either heating option',StepKind.GENERIC,
                ((aliquot,InputRole.TEMPLATE),(primer,InputRole.STRUCTURAL)),(setup,loaded_primer),
                changes_molecule=False,source=conditioning_source)
    graph.declare_reviewed_scope(('add_kit_oligos',), conditioning_source)
    heat_choice = graph.input('kit_conditioning_heat', 'Heat the oligo-loaded RNA, then cool',
                              MaterialKind.CONDITION, source=conditioning_source, inferred=True)
    conditioned=graph.product('conditioned_kit_input','Heat-conditioned RNA and oligos; fragmentation extent unassigned',
                              MaterialKind.MOLECULAR,state=setup.state,inferred=True)
    carried_primer = graph.product('carried_random_primer','The same random primer after heating and cooling',
                                   MaterialKind.OLIGO, state=loaded_primer.state,
                                   inferred=True, source=conditioning_source)
    graph.react('kit_input_conditioning','INFERRED — heat and cool the oligo-loaded RNA',
                StepKind.THERMAL_TREATMENT,
                ((setup,InputRole.TEMPLATE),(heat_choice,InputRole.CONDITION),
                 (loaded_primer,InputRole.STRUCTURAL)),(conditioned,carried_primer),
                source=conditioning_source,
                reason='Both dated-manual options heat and cool the same input mixture. The vendor '
                       'selects fragmentation by RNA integrity. The study revision, option and '
                       'fragmentation extent remain unassigned.')
    graph.declare_reviewed_scope((heat_choice.id,), conditioning_source)
    tso=graph.input('lnatso','conditional dated-kit LNA template-switch oligo mix; exact oligo unassigned',MaterialKind.OLIGO,inferred=True)
    rt=graph.input('rt','SMARTScribe RT in dated-kit implementation',MaterialKind.CATALYST,inferred=True)
    cdna=graph.product('cdna','INFERRED — random-primed/template-switched cDNA',MaterialKind.MOLECULAR,
        state=Construct((role('random-primer-derived end',inferred=True),role('RNA-derived cDNA; C* readout depends on RT',inferred=True),role('template-switch-derived end',inferred=True)),name='conditional kit cDNA'),inferred=True)
    graph.react('reverse_transcribe','INFERRED — dated-kit random priming and LNA template switching',StepKind.REVERSE_TRANSCRIPTION,
        ((conditioned,InputRole.TEMPLATE),(carried_primer,InputRole.STRUCTURAL),(tso,InputRole.STRUCTURAL),(rt,InputRole.CATALYST)),(cdna,))
    f1=graph.input('pcr1_forward','conditional kit indexed forward primer; exact sequence unassigned',MaterialKind.OLIGO,inferred=True)
    r1=graph.input('pcr1_reverse','conditional kit indexed reverse primer; exact sequence unassigned',MaterialKind.OLIGO,inferred=True)
    pol=graph.input('pcr_polymerase','dated-kit PCR enzyme mix',MaterialKind.CATALYST,inferred=True)
    indexed=graph.product('indexed_cdna','INFERRED — PCR1 indexed cDNA pool',MaterialKind.MOLECULAR,state=FINAL_LIBRARY,inferred=True)
    graph.react('pcr1','INFERRED — dated-kit PCR1 adds indexed adapters',StepKind.PCR,
        ((cdna,InputRole.TEMPLATE),(f1,InputRole.STRUCTURAL),(r1,InputRole.STRUCTURAL),(pol,InputRole.CATALYST)),(indexed,),
        geometry=PCRGeometry.unavailable(cdna.state,reason='Exact dated-kit primer/RT/TSO sequences and study-specific revision are not declared.'))
    kit_beads=graph.input('kit_cleanup_beads','dated-kit AMPure cleanup reagent',MaterialKind.SELECTION,inferred=True)
    indexed_clean=graph.product('indexed_clean','INFERRED — purified PCR1 cDNA',MaterialKind.MOLECULAR,state=FINAL_LIBRARY,inferred=True)
    kit_wash1=graph.product('kit_wash1','PCR1 cleanup wash material',MaterialKind.WASTE)
    graph.react('cleanup_pcr1','INFERRED — dated-kit cleanup after PCR1',StepKind.CLEANUP,
        ((indexed,InputRole.TEMPLATE),(kit_beads,InputRole.SELECTION)),(indexed_clean,kit_wash1))
    graph.discard(kit_wash1,'Dated manual removes PCR1 cleanup wash fractions; molecular recovery unquantified.')
    indexed_clean2=graph.product('indexed_clean2','INFERRED — PCR1 cDNA after second consecutive cleanup',MaterialKind.MOLECULAR,state=FINAL_LIBRARY,inferred=True)
    kit_wash1b=graph.product('kit_wash1b','second PCR1 cleanup wash material',MaterialKind.WASTE)
    graph.react('cleanup_pcr1_again','INFERRED — second dated-kit cleanup after PCR1',StepKind.CLEANUP,
        ((indexed_clean,InputRole.TEMPLATE),(kit_beads,InputRole.SELECTION)),(indexed_clean2,kit_wash1b))
    graph.discard(kit_wash1b,'Dated manual SectionV.C explicitly repeats AMPure cleanup before ZapR.')
    zap=graph.input('zapr','conditional dated-kit ZapR cleavage enzyme',MaterialKind.CATALYST,inferred=True)
    probes=graph.input('rprobes','conditional dated-kit mammalian R-Probes',MaterialKind.OLIGO,inferred=True)
    depleted_view = Scene()
    depleted_view.strand('intact library cDNA', list(indexed_clean2.state),
                         label='INFERRED — representative intact indexed cDNA')
    depleted_view.strand('cleaved rRNA cDNA',
                         [role('cleaved ribosomal cDNA fragments',inferred=True)],
                         label='INFERRED — cleavage fragments retained in the same tube')
    depleted = graph.product('zapr_mix','Intact and cleaved cDNA classes in the same ZapR tube',
                             MaterialKind.MOLECULAR,state=depleted_view,inferred=True)
    graph.react('deplete_rrna','INFERRED — dated-kit ribosomal cDNA cleavage',
        StepKind.FRAGMENTATION,((indexed_clean2,InputRole.TEMPLATE),(zap,InputRole.CATALYST),
                               (probes,InputRole.STRUCTURAL)),(depleted,))
    mix=graph.input('pcr2_master_mix','Fresh dated-kit PCR2 master mix added to the ZapR tube',
                    MaterialKind.MOLECULAR,inferred=True)
    f2=graph.product('pcr2_forward','Universal forward primer in the PCR2 Primer Mix',
                     MaterialKind.OLIGO,inferred=True)
    r2=graph.product('pcr2_reverse','Universal reverse primer in the PCR2 Primer Mix',
                     MaterialKind.OLIGO,inferred=True)
    pol2=graph.product('pcr2_polymerase','Fresh SeqAmp polymerase contribution to PCR2',
                       MaterialKind.CATALYST,inferred=True)
    pcr2_buffer=graph.product('pcr2_buffer','SeqAmp PCR Buffer in the added mix',
                             MaterialKind.CONDITION,inferred=True)
    pcr2_water=graph.product('pcr2_water','Nuclease-free water in the added mix',
                            MaterialKind.CONDITION,inferred=True)
    graph.react('pcr2_components','INFERRED — identify PCR2 components in the added mix',
                StepKind.GENERIC,((mix,InputRole.TEMPLATE),),(f2,r2,pol2,pcr2_buffer,pcr2_water),changes_molecule=False)
    intact = depleted.state.strands['intact library cDNA']
    selected_duplex = Scene.duplex(
        intact.segs, label='INFERRED — selected indexed PCR2 daughter duplex',
        unpaired=tuple(part.name + "'" for part in intact.segs if part.is_role_token()),
    )
    amplified_view = deepcopy(selected_duplex)
    amplified_view.strand('cleaved rRNA cDNA', depleted.state.strands['cleaved rRNA cDNA'].segs,
                          label='Cleavage products still in the mixture before final cleanup')
    library=graph.product('library','PCR2 reaction with amplified DNA and carried cleavage fragments',
                          MaterialKind.MOLECULAR,state=amplified_view,inferred=True)
    graph.react('pcr2','INFERRED — enrich intact indexed libraries in the ZapR tube',
        StepKind.PCR,((depleted,InputRole.TEMPLATE),(f2,InputRole.STRUCTURAL),(r2,InputRole.STRUCTURAL),
                      (pol2,InputRole.CATALYST),(pcr2_buffer,InputRole.CONDITION),
                      (pcr2_water,InputRole.CONDITION)),(library,),
        geometry=PCRGeometry.unavailable(depleted.state,
            reason='The dated vendor guide sends the full ZapR treatment mixture into PCR2. It contains '
                   'intact indexed cDNA and co-present cleavage fragments. The study guide edition, '
                   'universal primer orders and occupied contacts remain open.'))
    final_clean=graph.product('final_clean',FINAL_LIBRARY.name,MaterialKind.LIBRARY,
                              state=selected_duplex,inferred=True)
    kit_wash2=graph.product('kit_wash2','final library cleanup wash material',MaterialKind.WASTE)
    graph.react('cleanup_pcr2','INFERRED — dated-kit final cleanup after PCR2',StepKind.CLEANUP,
        ((library,InputRole.TEMPLATE),(kit_beads,InputRole.SELECTION)),(final_clean,kit_wash2),
        changes_molecule=False,source='SMARTer Pico Input Mammalian manual (112216), §V.F',
        reason='The recovered view follows the selected indexed duplex. Recovery of individual '
               'cleavage fragments remains unassigned.')
    graph.discard(kit_wash2,'Dated manual final purification removes wash fractions; exact discarded molecular species unassigned.')
    sequencer=graph.input('hiseq_context','Study Illumina HiSeq 4000 paired-end sequencing',
                          MaterialKind.CONDITION)
    loaded=graph.product('sequencing_handoff','Prepared library entering HiSeq acquisition',
                         MaterialKind.LIBRARY,state=final_clean.state,inferred=True)
    graph.react('transfer_to_hiseq','Hand off prepared library for HiSeq 4000 sequencing',StepKind.GENERIC,
                ((final_clean,InputRole.TEMPLATE),(sequencer,InputRole.CONDITION)),(loaded,),
                changes_molecule=False)
    graph.sequence(loaded,SequencingPlan(library=FINAL_LIBRARY,acquired_roles=("Read 1","Read 2"),
                        read_lengths={"Read 1":150,"Read 2":150},limitation=SEQUENCING_UNAVAILABLE))
    graph.declare_reviewed_scope(('cells','four_su','cellular_rna_polymerase','pulse_label',
        'harvest_conditions','harvest_cells','rna_extraction',
        'lyse_cells','rneasy_column','bind_rna','rneasy_washes','wash_rna_column','rneasy_elution_water','extract_rna',
        'recoding_chemistry','recode','rnaclean','cleanup_recoding','post_recoding_reduction','reduce','cleanup_reduction',
        'allocate_kit_input','kit_input_conditioning','random_primer','lnatso','rt','reverse_transcribe','pcr1_forward','pcr1_reverse','pcr_polymerase',
        'pcr1','zapr','rprobes','deplete_rrna','pcr2_master_mix','pcr2_components','pcr2','library','kit_cleanup_beads','cleanup_pcr1','cleanup_pcr1_again','cleanup_pcr2','hiseq_context','transfer_to_hiseq','sequencing_handoff'),graph.authority)
    return graph.require_publishable()
