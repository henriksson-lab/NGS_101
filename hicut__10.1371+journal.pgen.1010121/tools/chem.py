"""Source-qualified HiCuT contact generation and directed tagmentation."""
from pathlib import Path
import sys,re
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'lib'))
from chemdraw import Scene,Segment,feature,revcomp
from illumina import P5,P7
from nextera import S5,S7,ME
from pcr import PCRGeometry
from protocol_graph import DetailView,SourceClaim,SourceDiscrepancy,ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,Terminal,Disposition,SequencingPlan,SourceCoverage,SourceItem
from protocol_model import role
from restriction import DPNII
AUTHORITY='PublishedPMC8979432main143/147/151/153/157; publishedS4Tableactualp1. Closed2originals.'
PCR_HOLD_SOURCE = ('HiCuT published Library amplification; matching fill-in and extension holds '
                   'in the EpiCypher CUT&Tag Protocol v1.4 (10 June 2020), §VI step 38a–b.')
I5='TAGATCGC'
I7=('TCGCCTTA','CTAGTACG','TTCTGCCT','GCTCAGGA','AGGAGTCC','CATGCCTA','GTAGAGAG','CCTCTCTG','AGCGTAGC','CAGCCTCG','TGCCTCTT','TCCTCTAC')
SOURCE_OLIGO_EXCEPTIONS={'universal_i5':'ActualpublishedS4p1 universal i5 Sequencecell wraps after55nt; GTGTAT remains same Sequencecell. Whole61nt sourcefixture checked and actualoriginalrender inspected. Generic scraper keeps55nt only; no sourcebody/chemistry waiver, no sharedparser change.'}
def primer_scene(which='i5',index=None):
    if which not in ('i5','i7'):raise ValueError('Select sourcei5/i7')
    if index is not None and(index not in I7 or which!='i7'):raise ValueError('Select a source-listed i7 index')
    sc=Scene();sc.strand('primer',[Segment('flowcellarm',P5 if which=='i5'else P7),Segment('sampleindex',I5 if which=='i5'else(index or'NNNNNNNN'),placeholder=which=='i7'and index is None,feature=feature('hicut.'+which,'sample_index','fixed'if which=='i5'else'unknown')),Segment('primerentry',S5 if which=='i5'else S7),Segment('MEpartial',ME[:10]if which=='i5'else ME[:7])]);return sc
def seq(scene):return ''.join(s.top for st in scene.strands.values()for s in st.segs)
def inferred_pcr_contacts():
    """Show inferred local template complements for the two S4 primer ends."""
    scene = Scene()
    for arm in ('i5', 'i7'):
        primer = primer_scene(arm).strands['primer'].segs
        binding_length = len(primer[-1].top)
        template = Segment('local template', revcomp(primer[-1].top), inferred=True)
        scene.strand(arm, [template], label=f'INFERRED {arm} template interval')
        scene.anneal(
            arm + '_primer', primer, to=arm, pair=('MEpartial', 'local template'),
            unpaired=tuple(segment.name for segment in primer[:-1]),
            label=f'{arm} primer, terminal {binding_length} bases shown paired',
        )
    scene.blank('i7')
    return scene

def cutana_adapter_reference():
    """Vendor lot 20142001-C1 (15-1117), not a HiCuT lot assignment."""
    scene = Scene()
    for arm, prefix in (('A', 'GCTCTTCCGGCAGCGTCA'), ('B', S7)):
        strand = f'Tn5ME-{arm}'
        scene.strand(strand, [Segment('vendor arm', prefix, inferred=True),
                              Segment('mosaic end', ME, inferred=True)],
                     label=f'INFERRED {strand} vendor-lot reference')
        scene.anneal(strand + '_reverse',
                     [Segment('mosaic-end reverse', revcomp(ME), inferred=True)],
                     to=strand, pair=('mosaic-end reverse', 'mosaic end'),
                     label='Vendor-lot reverse oligo', mod5='P')
        if arm == 'B':
            scene.blank(strand)
    return scene

def protocol_graph():
    g=ProtocolGraph('HiCuT selected CTCF contact/tagmentation preparation',authority=AUTHORITY,representation='published_instance')
    x=g.input('cells','Source100000cells; selectedCTCFpreparation, exactcell/genomeunassigned',K.BIOLOGICAL,primary=True)
    def inp(k,label,kind=K.CONDITION,role=R.CONDITION,**kw):return g.input(k,label,kind,**kw),role
    def op(k,label,ports=(),*,kind,product='Actualsourceheterogeneousmixture; wholeproducts/ends/occupancy/yieldsunassembled',state=None,**kw):
        nonlocal x
        y=g.product(k+'_product',product,K.MOLECULAR,state=state)
        if kind==S.GENERIC:kw['changes_molecule']=False
        g.react(k,label,kind,((x,R.TEMPLATE),)+tuple(ports),(y,),**kw);x=y
    def clean(k,label,ports=(),*,source=None):
        nonlocal x
        y=g.product(k+'_kept','Actualretainedproductionfraction; recovery/carryoverunassigned',K.MOLECULAR,state=x.state);w=g.product(k+'_removed','Actualremovedworkupfraction',K.WASTE)
        g.react(k,label,S.CLEANUP,((x,R.TEMPLATE),inp(k+'_conditions',label))+tuple(ports),(y,w),source=source);g.discard(w,'Actualremovedphysicalfraction; noperfectspecificityclaim');x=y
    def components(k,label,spec):
        st=g.input(k,label,K.MOLECULAR);outs=[];ports=[]
        for suffix,kind,role,text in spec:
            m=g.product(k+'_'+suffix,text,kind);outs.append(m);ports.append((m,role))
        g.react(k+'_components','CopresentcomponentsofONEactualsourcepreparedstock; nofreshduplicateadditions',S.GENERIC,((st,R.TEMPLATE),),tuple(outs),changes_molecule=False);return tuple(ports)
    def allocate(k,label,qc=False):
        nonlocal x
        u=g.product(k+'_used',label,K.QC if qc else K.MOLECULAR);r=g.product(k+'_rest','Actualremainingstock; amount/fateunassigned',K.MOLECULAR)
        g.react(k,label,S.SPLIT,((x,R.TEMPLATE),),(u,r));g.mark_terminal(Terminal(u.id if qc else r.id,Disposition.QC if qc else Disposition.UNRESOLVED,label if qc else'Untransferredstocknotautomaticallydiscarded'));x=r if qc else u
    fixation_source = 'Published HiCuT Methods, Cells fixation and nuclei preparation'
    for key, reagent, quench, wash_key, wash_bsa in (
        ('formaldehyde','0.5 mL freshly prepared 1% formaldehyde, 10 minutes at room temperature',
         '200 mM glycine, then 5 minutes at room temperature and 15 minutes on ice',
         'first_wash','first_bsa'),
        ('dsg','3 mM DSG in 500 µL PBS, 40 minutes with rotation',
         '0.4 M glycine for 5 minutes','second_wash','second_bsa'),
    ):
        op(key,f'Fix the preparation with {reagent}',(inp(key+'_crosslinker',reagent),),
           kind=S.CROSS_LINKING,product='Crosslinked cell preparation',source=fixation_source)
        op(key+'_quench','Quench the crosslinking reagent with glycine',
           (inp(key+'_glycine',quench),),kind=S.QUENCHING,
           product='Quenched crosslinked cell preparation',source=fixation_source)
        g.declare_reviewed_scope((key,key+'_crosslinker',key+'_quench',key+'_glycine'),fixation_source)
        clean(wash_key,'Wash once with 0.05% BSA in PBS and recover the pellet',
              (inp(wash_bsa,'BSA carrier in the wash',K.MOLECULAR,R.STRUCTURAL),))
    clean('nuclei','SourceHiClysis30minice/2500g5min/NEBuffer3.1wash')
    contact_source = 'Published HiCuT Methods, In situ contact generation'
    op('permeabilize','Permeabilize nuclei in SDS at 65 °C, then chill on ice',
       (inp('permeabilization_sds','NEBuffer 3.1 plus 19 µL of 1% SDS'),),
       kind=S.PERMEABILIZATION,product='SDS-permeabilized nuclei',source=contact_source)
    op('quench_permeabilization','Quench SDS with Triton X-100 at 37 °C',
       (inp('quench_sds_triton','21.5 µL of 10% Triton X-100'),),
       kind=S.QUENCHING,product='Quenched permeabilized nuclei for restriction digestion',source=contact_source)
    g.declare_reviewed_scope(('permeabilization_sds','permeabilize','quench_sds_triton',
                              'quench_permeabilization'),contact_source)
    op('digest','Digest chromatin with DdeI and DpnII at 37 °C',
       (inp('ddei','Actual 200 U DdeI',K.CATALYST,R.CATALYST),
        inp('dpnii','Actual 200 U DpnII',K.CATALYST,R.CATALYST),
        inp('digest_conditions','NEBuffer 3.1; 3 hours or overnight, with intermittent shaking')),
       kind=S.DIGESTION,
       product='Restriction-digested chromatin; occupied cut sites and fragment classes unresolved')
    op('inactivate_digest','Heat-inactivate the restriction enzymes at 65 °C for 20 minutes',
       (inp('digest_heat','Published 65 °C hold without shaking'),),kind=S.THERMAL_TREATMENT,
       product='Restriction digest after heat inactivation, ready for overhang fill-in')
    fill=components('fill_master','Actual35ulendfillingmaster; printedlistedamountsnotnormalized',[
        ('polymerase',K.CATALYST,R.CATALYST,'Actual5ulDNApolymeraseI'),('nts',K.MOLECULAR,R.STRUCTURAL,'Actual18.75ul.4mMPLAINdATP andprinted.75ul dTTP/dGTP/dCTP10mMeach; wording/balanceunassigned; nobiotin'),('other',K.CONDITION,R.CONDITION,'Actualmastermixremainingcomposition/volumebalanceunassigned')])
    filled_end = Scene.duplex([
        Segment('DpnII end', DPNII.site, inferred=True),
        Segment('adjacent DNA', 'XXX...XXX', placeholder=True),
    ], label='Representative filled DpnII end')
    op('fill', 'INFERRED — fill restriction overhangs with unmodified dNTPs',
       fill, kind=S.EXTENSION, state=filled_end,
       product='Restriction digest after fill-in, with a representative blunt DpnII end',
       source='HiCuT, In situ contact generation; Hi-C 3.0, Basic Protocol steps 13–17')
    lig=components('ligation_master','ONEactual332.5ulligationmaster:60buffer/50Triton/6BSA/2.5ligase/214water',[
        ('ligase',K.CATALYST,R.CATALYST,'Actual2.5ul400UulT4DNAligase'),('bsa',K.MOLECULAR,R.STRUCTURAL,'Actual6ul10mgmlBSAcopresentcarrier'),('conditions',K.CONDITION,R.CONDITION,'Actual60ul10xbuffer/50ul10percentTriton/214ulwater')])
    op('contact_ligate','Proximity-ligate the filled ends inside nuclei with T4 DNA ligase',lig,
       kind=S.PROXIMITY_LIGATION,product='Nuclei containing proximity-ligated restriction fragments; '
       'the selected full contact junction remains open',source=contact_source)
    clean('collect_ligated_nuclei', 'Pellet the proximity-ligated nuclei and remove the supernatant')
    clean('wash_ligated_nuclei', 'Wash the retained nuclei once in exchange buffer')
    op('exchange', 'Resuspend the washed nuclei in exchange buffer',
       (inp('exchange_buffer', 'Fresh exchange buffer for resuspension'),),
       kind=S.GENERIC, changes_molecule=False,
       product='Resuspended proximity-ligated nuclei for allocation')
    u=g.product('nuclei_25','Actual25ulof100ulexchangenuclei',K.MOLECULAR);r=g.product('nuclei_75','Actualremaining75ulexchangenuclei',K.MOLECULAR)
    g.react('nuclei_allocation','Actual100ulstock→25ulproduction/75ulremainder',S.SPLIT,((x,R.TEMPLATE),),(u,r));g.mark_terminal(Terminal(r.id,Disposition.UNRESOLVED,'Remaining75ulnotautomaticallyused/discarded'));x=u
    op('cona_bind','Source10ulConAbeadswashed2x100activationbuffer/resuspend100ul/addto25ulnuclei/RT10min',(inp('cona','ActualactivatedConAbeads; nucleiattachmentnotantibodyIP',K.SELECTION,R.SELECTION),),kind=S.BINDING)
    clean('cona_supernatant','Sourcemagnet/removeConAloadingsupernatant; retainattachednuclei')
    op('primary','Source50ulantibodybuffer/1ugCTCFprimary2hRTorovernight4C',(inp('primary_ab','Actual1ugCTCFantibody',K.MOLECULAR,R.STRUCTURAL),),kind=S.BINDING)
    clean('primary_supernatant','Sourcemagnet/removeprimary-incubationsupernatant')
    op('secondary','Source50ullowsaltdigitonin/.25ugsecondaryRT30min',(inp('secondary_ab','Actual.25ugappropriateanti-primarysecondary; selectedidentityunassigned',K.MOLECULAR,R.STRUCTURAL),),kind=S.BINDING)
    clean('secondary_wash','Source2x200ullowsaltdigitoninwash')
    loaded=components('pag_loaded','Actual2.5ul20xCUTANApAG-Tn5LOADEDcomplex; exactoligosunassembled',[
        ('enzyme',K.CATALYST,R.CATALYST,'ActualpAG-Tn5catalystclassofloadedstock'),('oligos',K.OLIGO,R.STRUCTURAL,'Actualloadedoligoclasses; wholebodies/ends/modsunassembled, no vendorconstructorinheritance')])
    op('target_pag','Source50ulhighsaltdigitonin+2.5ulloadedstockRT1h',loaded,kind=S.BINDING)
    clean('pag_wash','Source2x200ulhighsaltdigitoninwash')
    tagged_dna = Scene.duplex([Segment('Native genomic interval', 'N' * 24, placeholder=True)],
                              label='Representative tagged fragment interior')
    tagged_dna.note('top', 'Tagmentation tags remain on the selected DNA population. '
                           'The native tag sequence and occupied ends are outside this view.')
    op('tagment', 'Tagment with the retained pAG–Tn5 after the high-salt washes',
       (*loaded, inp('tagment_conditions', 'Source Mg²⁺ tagmentation buffer and incubation')),
       kind=S.TAGMENTATION, state=tagged_dna,
       product='Tag-bearing DNA in the retained preparation, with other DNA and reaction material',
       reason='The bound stock comes from the earlier targeting step. The actual retained adapter '
              'strand orders and occupied DNA ends remain open.')
    g.annotate(DetailView(
        'tagment', 'INFERRED — period CUTANA loaded adapter reference',
        'The supplier data sheet for catalog 15-1117, lot 20142001-C1, lists both '
        'long strands and the phosphorylated mosaic-end reverse strand. HiCuT names '
        'the preloaded 20× product family without a lot. This comparison checks the '
        'vendor duplexes and leaves the study adapter lot and occupied fragment ends open.',
        cutana_adapter_reference()))
    clean('tagment_supernatant','SourceREMOVEactualposttagmentationsupernatant; RETAINmaterialforrelease')
    op('release','Release tagged DNA with Proteinase K and Release Buffer at 58 °C for 1 hour, then 68 °C for 2 hours',
       (inp('release_pk','1 µL of 10 mg/mL Proteinase K in the step-by-step reference',K.CATALYST,R.CATALYST),
        inp('release_buffer','50 µL of step-by-step Release Buffer, 10 mM TAPS pH 8.5, 0.5% SDS and 22.5 mM EDTA')),
       kind=S.DEPROTEINIZATION, state=x.state,
       product='Tagged DNA in the post-Proteinase K release mixture with other tissue and reagent components')
    g.annotate(SourceDiscrepancy(
        'release', 'Release Buffer differs between the article and the step-by-step protocol',
        (SourceClaim('Published HiCuT directed tagmentation Methods, PMC8979432 line 153',
                     'The release paragraph lists both 0.2 and 22.5 mM EDTA and specifies '
                     '1 µL of 20 mg/mL Proteinase K.'),
         SourceClaim('Step by step HiCuT Protocol, Release Buffer',
                     'The buffer recipe lists 22.5 mM EDTA once and specifies '
                     '1 µL of 10 mg/mL Proteinase K.')),
        'The model uses the step-by-step Release Buffer recipe for this reaction.',
        'That recipe lists each component once, and its release step uses the same incubation and supernatant collection.',
        'The EDTA and Proteinase K concentrations actually used for the selected run remain unassigned.',
    ))
    released=g.product('release_supernatant','Collected DNA-containing release supernatant',K.MOLECULAR,state=x.state)
    pellet=g.product('release_pellet','Residual material after release',K.MOLECULAR)
    g.react('collect_release','Collect the new supernatant after DNA release',S.SPLIT,
            ((x,R.TEMPLATE),),(released,pellet),changes_molecule=False)
    g.mark_terminal(Terminal(pellet.id,Disposition.UNRESOLVED,
                             'Residual material outside the collected supernatant; subsequent fate unassigned.'))
    x=released
    cleanup_source = ('HiCuT, directed tagmentation Methods; Zymo D5209/D5210 manual '
                      'section 5, adapted to the study’s reported 21 µL eluate')
    clean('bind_release_dna', 'Bind released DNA to the Zymo-Spin IC column and discard flow-through',
          (inp('chip_dna_binding_buffer', 'ChIP DNA Binding Buffer'),), source=cleanup_source)
    clean('wash_bound_dna', 'Wash the DNA-loaded column twice',
          (inp('chip_dna_wash_buffer', 'DNA Wash Buffer'),), source=cleanup_source)
    clean('dna_clean', 'Elute the PCR-ready DNA in the study-reported 21 µL volume',
          (inp('chip_dna_elution_buffer', 'DNA Elution Buffer'),), source=cleanup_source)
    g.annotate(SourceDiscrepancy(
        'bind_release_dna', 'Zymo purification kit name and catalogue number',
        (SourceClaim('HiCuT Methods and Step by step HiCuT Protocol, DNA recovery',
                     'Both name ChIP DNA Clean & Concentrator and give catalogue number D5210.'),
         SourceClaim('Zymo D5209/D5210 manual §5 and D5201/D5205 product guide',
                     'D5210 designates the Zymo-Spin ChIP Kit. The separate ChIP DNA Clean & '
                     'Concentrator kit uses D5201/D5205.')),
        'Use the DNA purification steps in D5210 §5 and the study’s 21 µL elution.',
        'The catalogue number identifies the manual. Both manuals describe column DNA cleanup.',
        'The study kit package and lot remain unassigned.',
    ))
    g.declare_reviewed_scope(('bind_release_dna', 'wash_bound_dna', 'dna_clean'), cleanup_source)
    f=g.input('universal_i5','Actual2ulsourceuniversal i5',K.OLIGO,state=primer_scene('i5'));i=g.input('indexed_i7','Actualsource10uMi7primer, VOLUMEunassigned/notassumed2ul; studyindexunassigned',K.OLIGO,state=primer_scene('i7'))
    pm=components('pcr_master','ONEactual25ulCUTANAHighFidelity2xPCRMasterMix',[
        ('polymerase',K.CATALYST,R.CATALYST,'ActualPCRpolymeraseclasscopresentinsame25ulstock'),('nts',K.MOLECULAR,R.STRUCTURAL,'ActualPCRnucleotideclasscopresentinsame25ulstock'),('conditions',K.CONDITION,R.CONDITION,'ActualPCRbufferco-componentsinsame25ulstock')])
    prepared = Scene.duplex(
        x.state.strands['top'].segs,
        label='Representative genomic interval retained after the initial fill-in',
    )
    prepared.note('top', 'The native tag sequence and post-fill adapter boundaries remain open.')
    primers = ((f,R.STRUCTURAL),(i,R.STRUCTURAL))
    for primer in (f, i):
        prepared.strand(primer.id, primer.state.strands['primer'].segs,
                        label=primer.label + '; co-present in the same PCR mixture')
    filled = g.product('pcr_fill_product', 'DNA after the initial fill-in and extension holds',
                       K.MOLECULAR, state=prepared)
    carried = []
    for supply, port_role in primers + pm:
        component = g.product('after_fill_' + supply.id, supply.label + ' retained in the same PCR mix',
                              supply.kind, state=supply.state)
        carried.append((component, port_role))
    g.react('pcr_fill', 'Fill in and extend before cycling: 58°C for 5 min, then 72°C for 5 min',
            S.EXTENSION, ((x, R.TEMPLATE),) + primers + pm,
            (filled, *(component for component, _ in carried)), source=PCR_HOLD_SOURCE)
    x = filled
    op('pcr', 'Amplify in the same mixture: 98°C 45 s, then 18 cycles at 98°C 15 s, '
              '60°C 10 s and 72°C 1 min',
       tuple(carried), kind=S.PCR,
       state=Scene.duplex(
           [
               *f.state.strands['primer'].segs,
               Segment('Unassigned primer-to-genomic span', 'XXXXXXXX', placeholder=True),
               *filled.state.strands['top'].segs,
           ],
           label='INFERRED — Table S4 universal i5-derived arm and amplified genomic interval',
       ),
       geometry=PCRGeometry.unavailable(
           filled.state, reason='The primer arms and their possible local contacts are shown separately. '
                            'The actual post-fill strand ends and both occupied contact sites remain unresolved.'))
    g.annotate(DetailView(
        'pcr', 'INFERRED — two local mosaic-end primer references',
        'Table S4 supplies the 3′ primer ends. The reference checks each terminal interval '
        'separately. Their occurrence on the same HiCuT fragment remains open.',
        inferred_pcr_contacts()))
    g.declare_reviewed_scope(('pcr_fill',), PCR_HOLD_SOURCE)
    g.declare_reviewed_scope(
        (f.id, i.id, 'after_fill_' + f.id, 'after_fill_' + i.id),
        'Published HiCuT Library amplification (PMC8979432, line 157) and original S4 Table p. 1. '
        'Primer stocks persist into cycling; displayed sequences do not establish which '
        'index was selected or either occupied contact on the actual precursor.')
    clean('size_select',
          'Size-select the amplified library with source-reported AMPure XP; ratio and cutoff unresolved',
          source='Published HiCuT Library amplification, JATS line 157; Beckman Coulter AMPure XP '
                 'size-selection FAQ distinguishes cleanup from its separate SPRIselect method.')
    elution = g.input('selected_library_elution_buffer', '15 µL Qiagen elution buffer', K.CONDITION)
    eluate = g.product('selected_library_eluate', 'Recovered production DNA in the elution buffer',
                       K.MOLECULAR, state=x.state)
    residual = g.product('selection_beads_residual', 'Used AMPure beads with possible retained DNA',
                         K.WASTE)
    g.react('elute_selected_library', 'Recover the selected DNA in the 15 µL eluate',
            S.EXTRACTION, ((x, R.TEMPLATE), (elution, R.CONDITION)), (eluate, residual))
    g.discard(residual, 'Excluded bead matrix after library recovery.')
    g.declare_reviewed_scope(('selected_library_elution_buffer','elute_selected_library'),
                             'Published PMC8979432 JATS Methods line 157')
    assay_source = 'Published PMC8979432 JATS Methods line 157, Library amplification'
    qubit = g.product('qubit_fraction', 'Library portion for Qubit fluorometry', K.MOLECULAR, state=eluate.state)
    qpcr = g.product('qpcr_fraction', 'Library portion for qPCR', K.MOLECULAR, state=eluate.state)
    lib = g.product('library_after_qc', 'HiCuT library retained for paired-end NextSeq acquisition', K.LIBRARY, state=eluate.state)
    g.react('allocate_library_qc', 'Allocate Qubit and qPCR portions from recovered indexed DNA',
            S.SPLIT, ((eluate, R.TEMPLATE),), (qubit, qpcr, lib),
            changes_molecule=False, source=assay_source)
    qubit_used = g.product('qubit_qc_used', 'Qubit analytical material', K.QC)
    g.react('measure_qubit', 'Measure library concentration by Qubit fluorometry',
            S.GENERIC, ((qubit, R.TEMPLATE),), (qubit_used,),
            changes_molecule=False, source=assay_source)
    g.mark_terminal(Terminal(qubit_used.id, Disposition.QC, 'Assay volume and reagent formulation unresolved.'))
    assay_primers = g.input('quantification_primers', 'Reported Illumina qPCR primer stock',
                            K.MOLECULAR, source=assay_source)
    assay_forward = g.product('quantification_forward', 'Analytical forward primer role', K.OLIGO)
    assay_reverse = g.product('quantification_reverse', 'Analytical reverse primer role', K.OLIGO)
    g.react('quantification_primer_roles', 'Identify the two analytical primer roles',
            S.GENERIC, ((assay_primers, R.TEMPLATE),), (assay_forward, assay_reverse),
            changes_molecule=False, source=assay_source)
    assay_polymerase = g.input('quantification_polymerase', 'qPCR polymerase; formulation unassigned',
                               K.CATALYST, source=assay_source)
    qpcr_used = g.product('qpcr_qc_used', 'qPCR analytical material', K.QC)
    g.react('measure_qpcr', 'Quantify the library aliquot by qPCR against Illumina primers',
            S.PCR, ((qpcr, R.TEMPLATE), (assay_forward, R.STRUCTURAL),
                    (assay_reverse, R.STRUCTURAL), (assay_polymerase, R.CATALYST)), (qpcr_used,),
            geometry=PCRGeometry.unavailable(
                qpcr.state, reason='The assay consumes a post-amplification aliquot. The report names '
                                   'Illumina qPCR primers without orders or occupied sites.'),
            source=assay_source)
    g.mark_terminal(Terminal(qpcr_used.id, Disposition.QC,
        'Assay volume, physical primer contacts and detailed reaction remain unresolved.'))
    g.declare_reviewed_scope(('allocate_library_qc', 'measure_qubit', 'quantification_primers',
                              'quantification_primer_roles', 'quantification_polymerase',
                              'measure_qpcr', lib.id), assay_source)
    run_source = 'Published PMC8979432, HiCuT library preparation, line 157'
    instrument = g.input('nextseq', 'Illumina NextSeq, paired-end acquisition',
                         K.CONDITION, source=run_source)
    submitted = g.product('library', 'HiCuT library at acquisition', K.LIBRARY, state=lib.state)
    g.react('load', 'Submit the retained HiCuT library to the NextSeq',
            S.GENERIC, ((lib, R.TEMPLATE), (instrument, R.CONDITION)), (submitted,),
            changes_molecule=False, source=run_source)
    g.declare_reviewed_scope((instrument.id, 'load', submitted.id), run_source)
    g.sequence(submitted,SequencingPlan(acquired_roles=('Read 1', 'Read 2'),
        read_lengths={'Read 1': 75, 'Read 2': 75},
        limitation='The published library method uses NextSeq paired-end 75-base reads. '
                   'Matching GM12878 CTCF deposits SRR16356490 and SRR16356489 '
                   'also specify NextSeq 500 paired reads, averaging 149 and 150 deposited bases '
                   'per spot respectively. Exact loaded Tn5 strands, primer placement, '
                   'loading allocation and index cycles remain open.'))
    g.add_source_item(SourceItem(
        'release_edta', 'Published Methods and step-by-step Release Buffer recipes',
        'The model follows the single EDTA entry and Proteinase K stock in the step-by-step recipe.'))
    g.cover_source_item(SourceCoverage('release_edta', 'modelled', 'release'))
    g.add_source_item(SourceItem('universal_wrap','OriginalS4p1universali5Sequencecell55nt+GTGTATwrap=61nt; i7_11/12rowsrepeatidentically.','Samecellwrapnotbarcodecolumn/error.12uniquei7; canonicaldecompositiondoesnotestablishloadedvendoroligos.'))
    g.cover_source_item(SourceCoverage('universal_wrap', 'modelled', 'universal_i5'))
    g.declare_reviewed_scope(
        ('cells', 'nuclei', 'nuclei_conditions', 'first_bsa', 'first_wash',
         'first_wash_conditions', 'second_bsa', 'second_wash', 'second_wash_conditions'),
        'Published PMC8979432 Methods lines 139–143, host input and nuclei fixation workup')
    g.declare_reviewed_scope(
        ('digest', 'ddei', 'dpnii', 'digest_conditions', 'inactivate_digest',
         'digest_heat', 'fill_master', 'fill_master_components', 'fill', 'ligation_master',
         'ligation_master_components', 'contact_ligate', 'collect_ligated_nuclei',
         'collect_ligated_nuclei_conditions', 'wash_ligated_nuclei',
         'wash_ligated_nuclei_conditions', 'exchange', 'exchange_buffer', 'nuclei_allocation'),
        'Published PMC8979432 Methods line 147, restriction, fill, ligation and nuclei workup')
    g.declare_reviewed_scope(
        ('cona_bind', 'cona', 'cona_supernatant', 'cona_supernatant_conditions'),
        'Published PMC8979432 Methods line 151, ConA immobilization')
    g.declare_reviewed_scope(
        ('primary', 'primary_ab', 'primary_supernatant', 'primary_supernatant_conditions',
         'secondary', 'secondary_ab', 'secondary_wash', 'secondary_wash_conditions',
         'pag_loaded', 'pag_loaded_components', 'target_pag', 'pag_wash', 'pag_wash_conditions',
         'tagment', 'tagment_conditions', 'tagment_supernatant', 'tagment_supernatant_conditions',
         'release', 'release_pk', 'release_buffer', 'collect_release'),
        'Published PMC8979432 Methods line 153, selected chromatin cleavage and release; '
        'Release Buffer follows the separately published step-by-step recipe. Actual '
        'study buffer concentrations, loaded adapters and occupied contacts remain open.')
    g.declare_reviewed_scope(
        ('chip_dna_binding_buffer', 'chip_dna_wash_buffer', 'chip_dna_elution_buffer',
         'bind_release_dna_conditions', 'wash_bound_dna_conditions', 'dna_clean_conditions'),
        cleanup_source)
    g.declare_reviewed_scope(
        ('pcr', 'pcr_master', 'pcr_master_components', 'size_select', 'size_select_conditions'),
        'Published PMC8979432 Methods line 157, library amplification and size selection')
    return g

PAGE_FILE = 'hicut.html'


def render_page():
    from chemdraw import panel, protocol_graph_panels
    from page import head, info
    from protocol_graph import AnnotationSlot
    from protocol_views import assemble_page
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    plan = graph.sequencing['library']
    readout = read_spec_table(tuple(
        read_spec(role, plan.read_lengths[role],
                  'Genomic mate aligned independently to hg19 for contact calling', 'include')
        for role in plan.acquired_roles
    ), plan.limitation)
    return assemble_page(graph, (
        head('HiCuT'),
        '<main class="wrap" data-protocol-complete="true"><h1>HiCuT</h1>',
        '<p class="research-notes"><a href="01_hicut.html">Research notes</a></p>',
        info('Source: <a href="https://doi.org/10.1371/journal.pgen.1010121">published '
             'HiCuT Methods and Supplementary Table S4</a>. Selected CTCF-directed branch.'),
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>Both 75-base mates are genomic. Their independent alignments identify '
        'the two contact loci in the CTCF-directed library. Table S4 supplies a '
        'universal i5 primer and a family of barcoded i7 primers. The selected i7 '
        'member and index acquisition remain open.</p>',
        panel(graph.materials["library"].state.rows(),
              caption="INFERRED regional library view. The printed universal i5 arm is "
                      "shown beside a retained genomic interval. The joining span, "
                      "opposing library arm and occupied primer sites remain open."),
        '<details><summary>Acquisition and deposited read lengths</summary>',
        readout,
        '</details>',
        '<h2>From the ligated chromatin contact to the indexed library</h2>',
        '<p>Restriction ends are filled and ligated in nuclei. Antibody-directed '
        'pAG–Tn5 tags the CTCF-associated chromatin. The retained material enters '
        'DNA release, and the newly collected release supernatant supplies PCR. '
        'The same indexing primer stocks remain present through fill-in and cycling.</p>',
        AnnotationSlot.INTRO,
        protocol_graph_panels(graph, collapse_precursors=True, first_view=(
            ("contact_ligate_product", "inactivate_digest_product"),
            ("tagment_product", "pag_wash_kept"),
            ("release_supernatant", "tagment_supernatant_kept"),
            ("pcr_product", "dna_clean_kept"),
            ("selected_library_eluate", "pcr_product"),
        )),
        '<details><summary>Supporting adapter and primer diagrams</summary>',
        AnnotationSlot.AFTER_WORKFLOW, '</details></main>',
    ))


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph();p=sources_root()/HERE.parent.name/'journal.pgen.1010121_supp_pgen.1010121.s010.pdf.txt'
    if have(c,Source(p,'https://doi.org/10.1371/journal.pgen.1010121')):
        t=p.read_text();whole=seq(primer_scene());c('Wholewrappeduniversalfixture',bool(re.search(re.escape(whole[:55])+r'\s+i5\s+'+re.escape(whole[55:]),t)),True)
        for n,index in enumerate(I7,1):c('WholeS4i7ordering '+str(n),seq(primer_scene('i7',index))in t,True)
        c('Printedduplicatei7_11retained',t.count(seq(primer_scene('i7',I7[10]))),2)
        c('Printedduplicatei7_12retained',t.count(seq(primer_scene('i7',I7[11]))),2)
    m=p.parent/'journal.pgen.1010121_PMC8979432.xml.txt'
    if have(c,Source(m,'https://doi.org/10.1371/journal.pgen.1010121')):
        t=m.read_text();c('SourceplaindATP','18.75 μL of 0.4 mM dATP'in t,True);c('BothEDTAdescriptors','0.2 mM EDTA 0.5% SDS, 22.5mM EDTA'in t,True)
    try:primer_scene('i7','AAAAAAAA');bad=False
    except ValueError:bad=True
    c('Rejectunlistedindex',bad,True)
    c('Unassignedindexplaceholder',primer_scene('i7').strands['primer'].segs[1].placeholder,True)
    c('Indexsamplemeaning',primer_scene('i7').strands['primer'].segs[1].feature.role,'sample_index')
    c('Nucleiremainderunresolved',g.terminals['nuclei_75'].disposition,Disposition.UNRESOLVED)
    c('ConAuses25ulallocation',g.steps['cona_bind'].inputs[0].material,'nuclei_25')
    c('Releaseusesretainedposttagmentmaterial',g.steps['release'].inputs[0].material,'tagment_supernatant_kept')
    c('Column capture uses the release supernatant',
      g.steps['bind_release_dna'].inputs[0].material, 'release_supernatant')
    c('PCR fill-in uses the column eluate', g.steps['pcr_fill'].inputs[0].material, 'dna_clean_kept')
    c('Removedtagmentfractiondiscarded',g.terminals['tagment_supernatant_removed'].disposition,Disposition.DISCARD)
    c('PCRNTsfromsame25ulmaster',g.producer_of('pcr_master_nts').id,'pcr_master_components')
    c('FillNTsfromsameactualmaster',g.producer_of('fill_master_nts').id,'fill_master_components')
    c('LigaseBSAcopresent',g.producer_of('ligation_master_bsa').id,'ligation_master_components')
    c('Qubitnotsequenced',g.terminals['qubit_qc_used'].disposition,Disposition.QC)
    c('qPCRnotsequenced',g.terminals['qpcr_qc_used'].disposition,Disposition.QC)
    c('Whole library sequence remains unassembled', g.sequencing['library'].library, None)
    c('Production library keeps the recovered eluate state',
      g.materials['library'].state is g.materials['selected_library_eluate'].state, True)
    c('Publication graph requirements', g.publication_problems(), [])
    c.report()
if __name__=='__main__':selftest()
