"""Private Nm-Mut-seq selected Extended-protocol polyA-RNA downstream preparation."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, complement_segments,
                      feature, panel, revcomp, workflow_from_protocol_graph, workflow_panel)
from protocol_model import role
from illumina import P7, TRUSEQ_READ2, TRUSEQ_SMALL_RNA_RA5
from protocol_graph import DepositedReadLayout,ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
PAGE_FILE = 'nm-mut-seq.html'
TITLE='Nm-Mut-seq: restrictive/permissive Extended-protocol pair'
AUTHORITY='Published SI2 Extended protocols originalPDFp35–38/printed24–27, libraryMethods4197–4254. Supplementary Table S11 supplies SR-RT and SR primer orders. Main/reagents not automatically inherited from modern NEB kits.'
A3_FIXED='TTAGGC'+revcomp(TRUSEQ_READ2)[:21]
A5_FIXED=TRUSEQ_SMALL_RNA_RA5.replace('T','U')
SOURCE_ORDERINGS={'adapter3':'5rApp-'+'N'*5+A3_FIXED+'-3biotin','adapter5':A5_FIXED+'N'*5}
# Supplementary Table S11 prints an asterisk in the SR PCR order.
# Preserve the original ordering notation.
SR_RT = 'AGACGTGTGCTCTTCCGATCT'
SR_PCR_ORDER = 'AATGATACGGCGACCACCGAGATCTACACGTTCAGAGTTCTACAGTCCG*A'
SR_PCR = SR_PCR_ORDER.replace('*', '')
HELA_RUNS = {
    'permissive': DepositedReadLayout('SRR14562314', (('Read 1', 83),),
                                     'https://www.ncbi.nlm.nih.gov/sra/SRR14562314'),
    'restrictive': DepositedReadLayout('SRR14562317', (('Read 1', 83),),
                                      'https://www.ncbi.nlm.nih.gov/sra/SRR14562317'),
}


def selected_template_parts(*, five_prime=False):
    binding = revcomp(SR_RT)
    if not A3_FIXED.endswith(binding):
        raise ValueError('Supplementary Table S11 SR-RT primer does not match the Extended protocol adapter')
    parts = [
        role('biological RNA', inferred=True),
        Segment('3′ adapter random window', 'NNNNN', placeholder=True),
        Segment('3′ adapter prefix', A3_FIXED[:-len(binding)]),
        Segment('3′ adapter SR-RT site', binding),
    ]
    if five_prime:
        parts[:0] = [
            Segment('5′ adapter fixed RNA', A5_FIXED),
            Segment('5′ adapter random window', 'NNNNN', placeholder=True),
        ]
    return parts


def ligated_reference(*, five_prime=False, primer=False):
    scene = Scene()
    scene.strand('template', selected_template_parts(five_prime=five_prime),
                 label='Selected ligated RNA', mod3='biotin')
    scene.junction('template', 'biological RNA', '3′ adapter random window', '3′ adapter join')
    if five_prime:
        scene.junction('template', '5′ adapter random window', 'biological RNA', '5′ adapter join')
    if primer:
        scene.anneal('primer', (Segment('SR-RT primer', SR_RT),), to='template',
                     pair=('SR-RT primer', '3′ adapter SR-RT site'), label='Source SR-RT primer')
    return scene


def copied_reference(template, arm):
    copied_site, *parts = complement_segments(template.strands['template'].segs)
    retained_primer, = template.strands['primer'].segs
    if retained_primer.top != copied_site.top:
        raise ValueError('The retained primer must match the copied end of the selected 3′ adapter.')
    scene = Scene()
    scene.strand('cdna', (retained_primer, *parts), label='Selected full-length cDNA')
    scene.note('cdna', 'The copied RNA interval may contain a modification-associated dA.'
               if arm == 'restrictive' else 'The copied RNA interval supplies the permissive background.')
    return scene



def sr_pcr_extension_view(copied):
    return PrimerExtension(
        Construct(copied.strands['cdna'].segs, name='Representative full-length first copy'),
        Construct((Segment('Source SR PCR primer', SR_PCR),)),
        anneal_nt=21,
        statement='The 3′ end of the Table S11 SR primer is complementary to the copied 5′ adapter.')

def conditional_indexed_contact(first_copy):
    """Vendor-family reference on the RT-primer region after an SR copy."""
    sc = Scene()
    copied_site = first_copy.top()[-len(SR_RT):]
    if copied_site != revcomp(SR_RT):
        raise ValueError('The selected SR copy must reach the original SR-RT site.')
    site = Segment('copied SR-RT site', copied_site, inferred=True)
    sc.strand('SR-derived DNA', (
        role('previously copied cDNA; extent unassigned'),
        site,
    ), label="Selected first PCR copy if SR extension reaches the RT-primer end")
    tail = Segment('vendor P7 arm', P7)
    index = Segment('unassigned vendor-family index', 'N' * 6, placeholder=True,
                    feature=feature('nmmut.reference.index', 'sample_index', 'unknown'))
    upstream = Segment('unpaired constant arm', TRUSEQ_READ2[:-len(SR_RT)])
    footprint = Segment('indexed primer 3′ footprint', TRUSEQ_READ2[-len(SR_RT):],
                        note='Vendor guide marks a terminal phosphorothioate bond')
    sc.anneal('reference index primer', (tail, index, upstream, footprint), to='SR-derived DNA',
              pair=(footprint.name, site.name),
              unpaired=(tail.name, index.name, upstream.name))
    return sc


def adapter(which):
    s=Scene();parts=([Segment('random5','N'*5,placeholder=True),Segment('fixed',A3_FIXED)]if which==3 else[Segment('fixed',A5_FIXED),Segment('random5','N'*5,placeholder=True)])
    s.strand('adapter',parts,mod5='rApp'if which==3 else'',mod3='biotin'if which==3 else'');return s

def ends(which):
    s=adapter(which);s.strand('substrate',[Segment('substrate','[RNA fragment; whole geometry unassembled]',placeholder=True)],mod3='OH'if which==3 else'',mod5='P'if which==5 else'')
    s.ligation_end('adapter','random5'if which==3 else'fixed',through='fixed'if which==3 else'random5',kind='single-strand',polarity='5-prime'if which==3 else'3-prime',owner='adapter',text='Source preadenylated5end/biotin3block'if which==3 else'Source unmodified RNA3end')
    s.ligation_end('substrate','substrate',kind='single-strand',polarity='3-prime'if which==3 else'5-prime',owner='substrate',text='Source PNK repaired RNA; whole sealed junction unassembled');return s

def unknown():
    s=Scene();s.strand('unknown',[Segment('unassembled','[unassembled]',placeholder=True)]);return s

def protocol_graph():
    g=ProtocolGraph(TITLE,authority=AUTHORITY,representation='published_instance');x=g.input('polya_rna','Source1ug polyA RNA at ExtendedDay2 boundary; upstream purification not assembled',K.MOLECULAR,primary=True)
    def inp(k,label,kind=K.CATALYST,role=R.CATALYST,**kw):return(g.input(k,label,kind,**kw),role)
    def cond(k,label):return inp(k,label,K.CONDITION,R.CONDITION)
    def nt(k,label):return inp(k,label,K.MOLECULAR,R.STRUCTURAL)
    def op(k,label,kind,ins=(),geometry=None,product='Sourcecopresent molecular/reagent mixture, residual classes retained until workup',state=None):
        nonlocal x
        y=g.product(k+'_product',product,K.MOLECULAR,state=state);kw={}
        if geometry is not None:kw['geometry']=geometry
        if kind==S.MAGIC:kw['reason']='Source operation positive; whole stock identity/product geometry unassembled, not confirmed absent.'
        if kind==S.GENERIC:kw['changes_molecule']=False
        g.react(k,label,kind,((x,R.TEMPLATE),)+tuple(ins),(y,),**kw);x=y
    def clean(k,label,*,state=None):
        nonlocal x
        y=g.product(k+'_kept','Source retained fraction; recovery/carryover unassigned',K.MOLECULAR,state=state);w=g.product(k+'_waste','Source separated workup fractions',K.WASTE);g.react(k,label,S.CLEANUP,((x,R.TEMPLATE),cond(k+'_condition',label)),(y,w));g.discard(w,'Physical workup, not perfect molecular selection.');x=y
    op('fragment','Source45ulRNA+5ul1McarbonatepH9.2,95C8min/ice1min',S.CHEMICAL_CONVERSION,(cond('fragment_buffer','SourceNa2CO3/NaHCO3buffer/heat'),))
    clean('fragment_clean','SourceOCCelute40ul')
    op('pnk1','Source40ulRNA+5ulbuffer+1ulPNK37C30min',S.DEPHOSPHORYLATION,(inp('pnk1_enzyme','SourcePNK'),))
    op('pnk2','Sourceadd5ul10mMATP+1uladditionalPNK37C30min/65C10min',S.PHOSPHORYLATION,(inp('pnk2_enzyme','SourceadditionalPNK'),nt('pnk_atp','SourceATPphosphate donor')))
    clean('pnk_clean','SourceOCC;eluteappropriatevolume>100ng/6ul')
    rna_view = Scene()
    rna_view.strand('fragment', (role('end-prepared poly(A)-selected RNA fragment'),),
                    mod5='P', mod3='OH')
    a=g.product('rna3ul','Source3ulRNA selected for ligation',K.MOLECULAR,state=rna_view);r=g.product('rna_stock_remainder','Untransferred PNKRNA stock, volume/fate unassigned',K.MOLECULAR);g.react('rna_aliquot','Source3ulselected aliquot',S.SPLIT,((x,R.TEMPLATE),),(a,r));g.mark_terminal(Terminal(r.id,Disposition.UNRESOLVED,'Untransferred stock.'));x=a
    ad=g.input('adapter3','Source0.5ul12uM '+SOURCE_ORDERINGS['adapter3'],K.ADAPTER,state=adapter(3),chemical_state={'source_ordering':SOURCE_ORDERINGS['adapter3'],'five_prime':'rApp','three_prime':'biotin'})
    op('anneal3','Source70C2min/ice with3adapter',S.HYBRIDIZATION,((ad,R.STRUCTURAL),))
    t=g.product('rna_component','Same-tube RNA component',K.MOLECULAR);ad=g.product('retained_adapter3','Same-tube retained3adapter',K.ADAPTER,state=adapter(3));g.react('components3','Represent same-tube components,notphysicalfractions',S.GENERIC,((x,R.TEMPLATE),),(t,ad),changes_molecule=False);x=t
    op('ligate3','INFERRED — attach the 3′ adapter',S.LIGATION,((ad,R.STRUCTURAL),inp('ligase3','Source 1.5 µL kit 3′ ligation enzyme'),cond('ligate3_conditions','5 µL 3′ ligation buffer, 25 °C for 2 h')),AdapterLigationGeometry.known('single-strand',ends(3),statement='Source adapter 5′ rApp and selected RNA 3′ OH.'),state=ligated_reference())
    primer=g.input('sr_rt_primer','Source 0.5 µL SR-RT primer diluted to 2.75 µL',K.OLIGO,
                   state=Construct([Segment('SR-RT primer', SR_RT)]),chemical_state={'source_ordering':SR_RT})
    op('anneal_rt','INFERRED — SR-RT primer pairs with the ligated 3′ adapter',
       S.HYBRIDIZATION,((primer,R.STRUCTURAL),cond('rt_primer_annealing','Source 75 °C 5 min, 37 °C 15 min and 25 °C 15 min')),
       state=ligated_reference(primer=True))
    ad=g.input('adapter5','Source1ul12uM RNA5adapter separately70C2min/ice '+SOURCE_ORDERINGS['adapter5'],K.ADAPTER,state=adapter(5),chemical_state={'source_ordering':SOURCE_ORDERINGS['adapter5'],'sugar':'RNA'})
    op('ligate5','INFERRED — attach the 5′ adapter',S.LIGATION,((ad,R.STRUCTURAL),inp('ligase5','Source 1.25 µL kit 5′ ligation enzyme'),cond('ligate5_conditions','0.5 µL 5′ ligation buffer, 25 °C for 2 h or overnight')),AdapterLigationGeometry.known('single-strand',x.state,ends(5),statement='The local 5′ contact projects the selected PNK-treated RNA from the retained 3′-adapter and RT-primer complex.'),
       state=ligated_reference(five_prime=True,primer=True))
    clean('ligated_clean','SourceOCCelute21ul; RTprimer occupancy/recovery unassigned',state=x.state)
    arms={a:g.product(a+'_rna','Source10ulRNA preparation for'+a+'RT; actual table10ul versus equal-halves wording retained',K.MOLECULAR,state=x.state)for a in('permissive','restrictive')};rem=g.product('rt_rna_remainder','Nominal1ul from21ul after two10ul transfers; equal-halves wording reconciliation unassigned',K.MOLECULAR);g.react('rt_split','Source table two10ul aliquots; text says equal halves of21ul, not silently corrected',S.SPLIT,((x,R.TEMPLATE),),(*arms.values(),rem));g.mark_terminal(Terminal(rem.id,Disposition.UNRESOLVED,'Source allocation wording unresolved.'))
    g.declare_reviewed_scope(
        ('polya_rna', 'fragment', 'fragment_buffer', 'fragment_clean',
         'fragment_clean_condition', 'pnk1', 'pnk1_enzyme', 'pnk2', 'pnk2_enzyme',
         'pnk_atp', 'pnk_clean', 'pnk_clean_condition', 'rna_aliquot', 'adapter3',
         'anneal3', 'components3', 'ligase3', 'ligate3_conditions', 'ligate3',
         'sr_rt_primer', 'rt_primer_annealing', 'anneal_rt', 'adapter5', 'ligase5',
         'ligate5_conditions', 'ligate5', 'ligated_clean', 'ligated_clean_condition', 'rt_split'),
        'Published MOESM2 Extended Protocol, Day 2 §§1–3, steps through adapter ligation, '
        'cleanup and the documented split. Table S11 supports the local oligo references.',
    )
    for arm,start in arms.items():
        x=start
        t=g.product(arm+'_template','Same-tube ligatedRNA component; primer occupancy remains conditional',K.MOLECULAR,state=x.state);p=g.product(arm+'_retained_primer','Previously added SRRTprimer component; occupancy/recovery unassigned, no new stock',K.OLIGO,
                    state=Construct([Segment('SR-RT primer', SR_RT)]));g.react(arm+'_components','Same-tube components from anneal_rt provenance; no physicalfractionation',S.GENERIC,((x,R.TEMPLATE),),(t,p),changes_molecule=False);x=t
        ins=[(p,R.STRUCTURAL),inp(arm+'_rt_enzyme','Source2ul10uM evolvedRT41B4'),nt(arm+'_dntp','Source2ul10mMdNTP'if arm=='permissive'else'Source2ul20uMdNTP; source mixture dilution convention retained'),cond(arm+'_rt_buffer','Source 4 µL 5× RT buffer and 0.5 µL RNase inhibitor; 37 °C for 1 h, 80 °C for 10 min')]
        if arm=='restrictive':ins.append(nt(arm+'_datp','Sourceadditional2ul10mMdATP'))
        op(arm+'_rt','INFERRED — selected full-length cDNA with '+arm+' nucleotides',
           S.REVERSE_TRANSCRIPTION,ins,state=copied_reference(x.state, arm))
        qc_source = 'Published Nm-Mut-seq Extended Protocol MOESM2, Day 3 §2'
        aliquot = g.product(arm + '_qc_input', '1 µL cDNA for analytical qPCR',
                            K.MOLECULAR, state=x.state)
        pc = g.product(arm+'_pcr_input','Source 10 µL cDNA for production PCR',
                       K.MOLECULAR,state=x.state,inferred=True)
        rem = g.product(arm+'_cdna_remainder','Untransferred RT stock remainder',K.MOLECULAR,state=x.state)
        g.react(arm + '_cdna_split','Separate the QC and production aliquots',S.SPLIT,
                ((x,R.TEMPLATE),),(aliquot,pc,rem),source=qc_source)
        g.mark_terminal(Terminal(rem.id,Disposition.UNRESOLVED,'Untransferred stock.'))
        forward = g.input(arm + '_qc_forward', 'SR forward primer for qPCR', K.OLIGO,
                          state=Construct((Segment('SR PCR forward primer', SR_PCR,
                                                   note='Printed terminal phosphorothioate bond'),)),
                          source=qc_source)
        reverse = g.input(arm + '_qc_reverse', 'Indexed primer for qPCR; specific index unresolved',
                          K.OLIGO,source=qc_source)
        mix = g.input(arm + '_qc_master','Roche FastStart SYBR Master Mix',K.CATALYST,source=qc_source)
        water = g.input(arm + '_qc_water', '7 µL water added to the qPCR', K.CONDITION,
                        source=qc_source)
        measured = g.product(arm + '_qc','Analytical qPCR products and library quality assessment',K.QC)
        cycle_choice = g.product(arm + '_cycle_choice', 'Source qPCR-based production cycle choice',
                                 K.CONDITION)
        g.react(arm + '_measure_qpcr','Inspect the library with analytical qPCR and the melt program',
                S.PCR, ((aliquot,R.TEMPLATE),(forward,R.STRUCTURAL),(reverse,R.STRUCTURAL),
                        (mix,R.CATALYST),(water,R.CONDITION)),(measured,cycle_choice),source=qc_source,
                geometry=StrandPCRGeometry(
                    aliquot.state, (PCRStrandContact('cdna', forward.id, forward.state, 21),),
                    'The Table S11 SR primer contacts the copied 5′ adapter on the selected '
                    'full-length first strand. The indexed site and complete assay product remain open.'))
        g.mark_terminal(Terminal(measured.id,Disposition.QC,'Separate analytical material.'))
        g.declare_reviewed_scope((forward.id,reverse.id,mix.id,water.id,arm + '_measure_qpcr'),qc_source)
        x = pc
        pcr_source = 'Published Nm-Mut-seq Extended Protocol MOESM2, Day 3 §3'
        longamp = g.input(arm + '_longamp', '12.5 µL 2× LongAmp Taq', K.MOLECULAR,
                          source=pcr_source)
        sr = g.input(arm + '_sr', '0.625 µL SR forward primer', K.OLIGO,
                     state=Construct((Segment('SR PCR forward primer', SR_PCR,
                                              note='Printed terminal phosphorothioate bond'),)),
                     source=pcr_source)
        water = g.input(arm + '_pcr_water', '1.25 µL water for the PCR mix',
                        K.CONDITION, source=pcr_source)
        mix = g.product(arm + '_prepared_pcr_mix','Prepared PCR mix, nominally 14.38 µL',
                        K.MOLECULAR)
        g.react(arm + '_prepare_pcr_mix','Prepare the LongAmp PCR mix with SR primer and water',
                S.GENERIC, ((longamp,R.TEMPLATE),(sr,R.STRUCTURAL),(water,R.CONDITION)),
                (mix,), changes_molecule=False, source=pcr_source)
        e = g.product(arm + '_pcr_enzyme','Polymerase supplied by the PCR mix',K.CATALYST)
        n = g.product(arm + '_pcr_nt','Nucleotides supplied by the PCR mix',K.MOLECULAR)
        b = g.product(arm + '_pcr_buffer','Buffer in the PCR mix',K.CONDITION)
        carried_sr = g.product(arm + '_pcr_sr','SR primer carried in the PCR mix',K.OLIGO,
                               state=sr.state, chemical_state=sr.chemical_state)
        g.react(arm + '_pcr_components','Identify the components of the prepared PCR mix',
                S.GENERIC, ((mix,R.TEMPLATE),), (e,n,b,carried_sr),
                changes_molecule=False, source=pcr_source)
        first_copy = sr_pcr_extension_view(x.state).product('Conditional SR-derived first copy')
        copied_duplex = Scene.duplex(
            first_copy.segments, label='INFERRED — paired interval from the selected SR copy',
            unpaired=tuple(part.name + "'" for part in first_copy if part.is_role_token()),
        )
        op(arm+'_pcr','Add the prepared SR-containing PCR mix and 0.625 µL indexed primer',S.PCR,((e,R.CATALYST),(n,R.STRUCTURAL),(b,R.CONDITION),(carried_sr,R.STRUCTURAL),inp(arm+'_index','Sourceindexedprimer,wholeordering/indexunassigned',K.OLIGO,R.STRUCTURAL),
            (cycle_choice,R.CONDITION)), StrandPCRGeometry(
                x.state, (PCRStrandContact('cdna', carried_sr.id, carried_sr.state, 21),),
                'Table S11 SR primer contact on the selected full-length cDNA entering production PCR. '
                'RT truncation, the indexed contact and precise amplicon remain unresolved.'),
            state=copied_duplex)
        clean(arm+'_gel','Source2.5percentlowmeltagarose90V90min/select160–200bp/MinElute13ul', state=x.state)
        q = g.product(arm + '_qubit', 'Final Qubit aliquot', K.QC)
        retained = g.product(arm + '_retained_library', 'Library retained after final Qubit allocation',
                             K.MOLECULAR, state=x.state)
        g.react(arm + '_final_split', 'Reserve the source final Qubit aliquot', S.SPLIT,
                ((x,R.TEMPLATE),), (q,retained))
        g.mark_terminal(Terminal(q.id, Disposition.QC, 'The analytical aliquot is not returned.'))
        library = g.product(arm + '_library', 'Separate Nm-Mut-seq preparation for NextSeq 550',
                            K.LIBRARY, state=retained.state)
        run_source = 'Published Supplementary Information Extended library protocol, line 4254'
        instrument = g.input(arm + '_nextseq', 'Illumina NextSeq 550', K.CONDITION,
                             source=run_source)
        g.react(arm + '_load', 'Submit this library to NextSeq 550', S.GENERIC,
                ((retained, R.TEMPLATE), (instrument, R.CONDITION)), (library,),
                changes_molecule=False, source=run_source)
        g.declare_reviewed_scope((instrument.id, arm + '_load', library.id), run_source)
        g.declare_reviewed_scope(
            (arm + suffix for suffix in (
                '_components', '_rt', '_rt_enzyme', '_dntp', '_rt_buffer', '_cdna_split',
            )),
            'Published MOESM2 Extended Protocol, Day 3 §§1–2, paired RT conditions '
            'and distinct cDNA aliquots for qPCR and PCR.',
        )
        if arm == 'restrictive':
            g.declare_reviewed_scope((arm + '_datp',),
                                     'Published MOESM2 Extended Protocol, Day 3 §1 RT table.')
        g.declare_reviewed_scope(
            (arm + suffix for suffix in (
                '_longamp', '_sr', '_pcr_water', '_prepare_pcr_mix', '_pcr_components',
                '_pcr', '_index', '_gel', '_gel_condition', '_final_split',
            )),
            'Published MOESM2 Extended Protocol, Day 3 §3, library amplification, '
            'size selection and assessment. Exact index choice and the cycle discrepancy remain open.',
        )
        g.sequence(library, SequencingPlan(acquired_roles=('Read 1',), read_lengths={'Read 1':75},
            deposited_reads=(HELA_RUNS[arm],),
            limitation='Exact library primer landing and the function of both N5 windows remain unassigned.'))
    g.add_source_item(SourceItem('pending','SelectedExtendedDay2/3only. SIshortMethodsstart50ug→100ugintermediate differs fromExtended50ug; not imported upstream. Actual21ul/equal-halves/table10ul and PCR15/21vs12–15wordings retained.','No confirmedabsence or complete source review.'));return g

def render_page():
    from page import head
    from protocol_views import deposited_read_layouts
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    plan = graph.sequencing['restrictive_library']
    sr_extension = sr_pcr_extension_view(graph.materials['permissive_pcr_input'].state)
    retained = Workflow(MolecularState(
        'End-prepared fragment of poly(A)-selected RNA',
        tuple(graph.materials['rna3ul'].state.rows())), track_graph=False)
    for key, action, caption in (
        ('ligate3_product', 'Attach the 3′ adapter',
         'The selected RNA gains the fixed reverse-transcription primer site and an adjacent '
         'five-base random region.'),
        ('ligate5_product', 'Add the 5′ adapter to the primed RNA',
         'The 5′ adapter adds the sequence whose copy supplies the forward PCR contact. '
         'It also carries a separate five-base random region.'),
        ('restrictive_rt_product', 'Copy the RNA in the restrictive arm',
         'The retained primer extends into the RNA-derived interval. A modified Am, Cm or '
         'Gm can be recorded through dA misincorporation in the copying strand. '
         'This representative molecule leaves the exact outcome open.'),
        ('restrictive_library', 'Enrich the selected full-length cDNA for sequencing',
         'The modeled copy retains both adapter-derived landmarks. The occupied native index-primer '
         'site and the use of the two random regions remain open.'),
    ):
        state = graph.materials[key].state
        retained.react(action, state.rows(), name=action, note=caption)

    return '\n'.join((
        head(TITLE), '<main class="wrap"><h1>' + TITLE + '</h1>',
        '<p>Nm-Mut-seq compares base calls from two separate cDNA libraries prepared from '
        'the same poly(A)-selected RNA. The restrictive arm reports a modification-associated '
        'mismatch and the permissive arm supplies the background.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table((
            read_spec('Read 1', plan.read_lengths['Read 1'],
                      'RNA-derived cDNA in each arm, compared for modification-associated mismatches', 'include'),
        ), 'Published poly(A)+ Methods: single-end sequencing on NextSeq 550.'),
        '<p>Aligned T substitutions in the restrictive library can support a candidate '
        '2′-O-methylated A, C or G site relative to the permissive library. The methyl group '
        'is on the RNA. The cDNA records a copying outcome. The matched HeLa input and treated '
        'archives name NovaSeq 6000 and each store one 83-base read. The paper describes a '
        '75-base NextSeq read. Native primer placement and index acquisition remain open.</p>',
        '<h2>From the RNA fragment to the selected restrictive-arm library</h2>',
        workflow_panel(retained),
        '<details><summary>Full restrictive-arm preparation and source discrepancies</summary>',
        '<p>The RT table specifies two 10 µL aliquots from a 21 µL eluate described as equal halves. '
        'The PCR prose gives 15 and 21 cycles and the nearby chart gives 12–15.</p>',
        workflow_panel(workflow_from_protocol_graph(graph, 'restrictive_library')),
        '</details>',
        '<details><summary>Separate permissive-arm library</summary>',
        workflow_panel(workflow_from_protocol_graph(
            graph, 'permissive_library', stop_steps={'rt_split'})), '</details>',
        '<details><summary>Analytical qPCR for the two arms</summary>',
        *(workflow_panel(workflow_from_protocol_graph(
            graph, arm + '_qc', stop_steps={arm + '_cdna_split'}), reference=True)
          for arm in ('permissive', 'restrictive')),
        '</details>',
        '<details><summary>Conditional PCR contacts</summary>',
        panel(sr_extension.rows(),
              caption='INFERRED — SR forward primer on the copied 5′ adapter of a representative full-length cDNA'),
        panel(conditional_indexed_contact(sr_extension.product()).rows(),
              caption='INFERRED — conditional indexed-primer contact on an SR PCR copy'),
        '</details>',
        '<details><summary>Matched stored HeLa read lengths</summary>',
        *(deposited_read_layouts(graph.sequencing[arm + '_library'])
          for arm in ('permissive', 'restrictive')),
        '</details>',
        '<p><a href="01_chem.html">Research notes and remaining source review</a></p></main>',
    ))


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph();c('RNA5adapterliteralUretained','U'in ''.join(x.top for x in adapter(5).strands['adapter'].segs),True)
    c('RTprimerisretainednotnewstock',all(g.producer_of(p.material)is not None for p in g.steps['restrictive_rt'].inputs if p.role==R.STRUCTURAL and p.material.endswith('retained_primer')),True)
    c('The two cDNA arms retain the annealed SR-RT primer',
      tuple(g.materials[arm + '_rt_product'].state.strands['cdna'].segs[0]
            is g.materials[arm + '_template'].state.strands['primer'].segs[0]
            for arm in ('permissive', 'restrictive')), (True, True))
    c('RestrictivedATPismolecular',g.materials['restrictive_datp'].kind,K.MOLECULAR)
    c('PNKsecondadditionexplicit',any(p.material=='pnk2_enzyme'for p in g.steps['pnk2'].inputs),True)
    c('SourceRNAremainderexplicit',g.terminals['rt_rna_remainder'].disposition,Disposition.UNRESOLVED)
    c('QCnotsequencing',g.terminals['restrictive_qc'].disposition,Disposition.QC)
    path=sources_root()/Path(__file__).resolve().parents[1].name/'s41422-023-00836-w_41422_2023_836_MOESM2_ESM.pdf.txt'
    if have(c,Source(path,'https://doi.org/10.1038/s41422-023-00836-w')):
        text=path.read_text();c('Originalwhole3adapter','5’rApp-NN NNN TTA GGC AG ATC GGA AGA GCA CAC GTC T-3’biotin'in text,True);c('Originalwhole5adapter','5’-GU UCA GAG UUC UAC AGU CCG ACG AUC NNN NN-3’'in text,True)
        c('Modeledwhole3ordering','N'*5+A3_FIXED,'NNNNNTTAGGCAGATCGGAAGAGCACACGTCT');c('Modeledwhole5ordering',A5_FIXED+'N'*5,'GUUCAGAGUUCUACAGUCCGACGAUCNNNNN')
    c('Privateincompletegraph',bool(g.publication_problems()),True);c.report()
if __name__=='__main__':selftest()
