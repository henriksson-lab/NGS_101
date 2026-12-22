"""Nm-Mut-seq selected Extended-protocol polyA-RNA downstream preparation."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, complement_segments,
                      feature, panel, revcomp, workflow_from_protocol_graph, workflow_panel)
from protocol_model import role
from illumina import P5, P7, TRUSEQ_READ2, TRUSEQ_SMALL_RNA_RA5
from protocol_graph import (DepositedReadLayout,ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,
                            SourceItem,SequencingPlan,Terminal,Disposition,SourceCoverage,SourceDiscrepancy,
                            SourceClaim)
import seqprimers as sp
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
# Supplementary Table S11 SR-RT and SR orders match the NEBNext E7300 kit orders letter
# for letter. The Extended protocol names that kit and an unspecified "indexed primer";
# the index-primer family below is the standard kit order with its index window open.
KIT_REFERENCE = ('NEBNext Multiplex Small RNA Library Prep Set for Illumina (E7300) manual, '
                 'adaptor and primer table; standard kit-family reference, revision not study-specific')
INDEX_PCR_PRIMER = Construct((
    Segment('P7', P7, 'p7', inferred=True),
    Segment('i7 sample-index window', 'N' * 6, 'cbc', placeholder=True, inferred=True,
            feature=feature('nmmut.nebnext.sample_index', 'sample_index', 'fixed')),
    Segment('Index primer arm', TRUSEQ_READ2, 'r2', inferred=True,
            note='The kit order marks a terminal phosphorothioate bond.'),
), name='NEBNext index primer family (inferred)')
READ_PRIMER = sp.custom('Read 1', 'Inferred 5′ SR adapter read contact', TRUSEQ_SMALL_RNA_RA5,
                        KIT_REFERENCE, 'The loaded Read 1 primer order is not stated by the study.')
CYCLE_WORDING = ('Published wording: 15 cycles permissive or 21 cycles restrictive in the prose; '
                 'the adjacent program prints 12–15 cycles')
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


def final_library():
    """Inferred amplified library from the selected full-length cDNA."""
    if not SR_PCR.startswith(P5) or not TRUSEQ_SMALL_RNA_RA5.startswith(SR_PCR[len(P5):]):
        raise ValueError('Table S11 SR primer must be P5 followed by the 5′ adapter start')
    rt_site = revcomp(SR_RT)
    if A3_FIXED[-len(rt_site):] != rt_site or not revcomp(TRUSEQ_READ2).startswith(rt_site):
        raise ValueError('The index-primer arm must extend the 3′ adapter RT-primer site')
    parts = (
        Segment('P5', P5, 'p5', inferred=True),
        Segment('5′ adapter copy', TRUSEQ_SMALL_RNA_RA5, 'r1'),
        Segment('5′ random window copy', 'NNNNN', placeholder=True),
        role('RNA-derived insert', inferred=True),
        Segment('3′ random window copy', 'NNNNN', placeholder=True),
        Segment('3′ adapter fixed prefix', A3_FIXED[:-len(rt_site)]),
        *complement_segments(INDEX_PCR_PRIMER.segments),
    )
    return Construct(parts, name='Inferred Nm-Mut-seq library (NEBNext E7300 index-primer family)')


def library_duplex():
    lib = final_library()
    return Scene.duplex(lib.segments, label='INFERRED — amplified library duplex',
                        unpaired=tuple(part.name + "'" for part in lib if part.is_role_token()))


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
    def clean(k,label,condition,*,state=None):
        nonlocal x
        y=g.product(k+'_kept','Source retained fraction; recovery/carryover unassigned',K.MOLECULAR,state=state);w=g.product(k+'_waste','Source separated workup fractions',K.WASTE);g.react(k,label,S.CLEANUP,((x,R.TEMPLATE),cond(k+'_condition',condition)),(y,w));g.discard(w,'Physical workup, not perfect molecular selection.');x=y
    op('fragment','Fragment the poly(A)+ RNA with alkaline heat',S.CHEMICAL_CONVERSION,(cond('fragment_buffer','1 µg RNA in 45 µL plus 5 µL 1 M Na2CO3/NaHCO3 pH 9.2; 95 °C 8 min, ice 1 min'),))
    clean('fragment_clean','Recover the RNA fragments on a column','Oligo Clean & Concentrator; elute 40 µL')
    op('pnk1','Remove 3′ phosphates with PNK',S.DEPHOSPHORYLATION,(inp('pnk1_enzyme','T4 PNK'),cond('pnk1_conditions','40 µL RNA, 5 µL PNK buffer, 1 µL enzyme; 37 °C 30 min')))
    op('pnk2','Phosphorylate 5′ ends with PNK and ATP',S.PHOSPHORYLATION,(inp('pnk2_enzyme','Additional T4 PNK'),nt('pnk_atp','ATP phosphate donor'),cond('pnk2_conditions','5 µL 10 mM ATP and 1 µL PNK; 37 °C 30 min, then 65 °C 10 min')))
    clean('pnk_clean','Recover the end-repaired RNA on a column','Oligo Clean & Concentrator; elute to over 100 ng per 6 µL')
    rna_view = Scene()
    rna_view.strand('fragment', (role('end-prepared poly(A)-selected RNA fragment'),),
                    mod5='P', mod3='OH')
    a=g.product('rna3ul','Source3ulRNA selected for ligation',K.MOLECULAR,state=rna_view);r=g.product('rna_stock_remainder','Untransferred PNKRNA stock, volume/fate unassigned',K.MOLECULAR);g.react('rna_aliquot','Take an RNA aliquot for adapter ligation',S.SPLIT,((x,R.TEMPLATE),),(a,r));g.mark_terminal(Terminal(r.id,Disposition.UNRESOLVED,'Untransferred stock.'));x=a
    ad=g.input('adapter3','Source0.5ul12uM '+SOURCE_ORDERINGS['adapter3'],K.ADAPTER,state=adapter(3),chemical_state={'source_ordering':SOURCE_ORDERINGS['adapter3'],'five_prime':'rApp','three_prime':'biotin'})
    op('anneal3','Denature the RNA with the 3′ adapter',S.HYBRIDIZATION,((ad,R.STRUCTURAL),cond('anneal3_conditions','3 µL RNA with 0.5 µL adapter; 70 °C 2 min, then ice')))
    t=g.product('rna_component','Same-tube RNA component',K.MOLECULAR);ad=g.product('retained_adapter3','Same-tube retained3adapter',K.ADAPTER,state=adapter(3));g.react('components3','Same-tube RNA and 3′ adapter components',S.GENERIC,((x,R.TEMPLATE),),(t,ad),changes_molecule=False);x=t
    op('ligate3','INFERRED — attach the 3′ adapter',S.LIGATION,((ad,R.STRUCTURAL),inp('ligase3','Source 1.5 µL kit 3′ ligation enzyme'),cond('ligate3_conditions','5 µL 3′ ligation buffer, 25 °C for 2 h')),AdapterLigationGeometry.known('single-strand',ends(3),statement='Source adapter 5′ rApp and selected RNA 3′ OH.'),state=ligated_reference())
    primer=g.input('sr_rt_primer','Source 0.5 µL SR-RT primer diluted to 2.75 µL',K.OLIGO,
                   state=Construct([Segment('SR-RT primer', SR_RT)]),chemical_state={'source_ordering':SR_RT})
    op('anneal_rt','INFERRED — SR-RT primer pairs with the ligated 3′ adapter',
       S.HYBRIDIZATION,((primer,R.STRUCTURAL),cond('rt_primer_annealing','Source 75 °C 5 min, 37 °C 15 min and 25 °C 15 min')),
       state=ligated_reference(primer=True))
    ad=g.input('adapter5','Source1ul12uM RNA5adapter separately70C2min/ice '+SOURCE_ORDERINGS['adapter5'],K.ADAPTER,state=adapter(5),chemical_state={'source_ordering':SOURCE_ORDERINGS['adapter5'],'sugar':'RNA'})
    op('ligate5','INFERRED — attach the 5′ adapter',S.LIGATION,((ad,R.STRUCTURAL),inp('ligase5','Source 1.25 µL kit 5′ ligation enzyme'),cond('ligate5_conditions','0.5 µL 5′ ligation buffer, 25 °C for 2 h or overnight')),AdapterLigationGeometry.known('single-strand',x.state,ends(5),statement='The local 5′ contact projects the selected PNK-treated RNA from the retained 3′-adapter and RT-primer complex.'),
       state=ligated_reference(five_prime=True,primer=True))
    clean('ligated_clean','Recover the doubly ligated RNA on a column','Oligo Clean & Concentrator; elute 21 µL',state=x.state)
    arms={a:g.product(a+'_rna','Source10ulRNA preparation for'+a+'RT; actual table10ul versus equal-halves wording retained',K.MOLECULAR,state=x.state)for a in('permissive','restrictive')};rem=g.product('rt_rna_remainder','Nominal1ul from21ul after two10ul transfers; equal-halves wording reconciliation unassigned',K.MOLECULAR);g.react('rt_split','Divide the ligated RNA between the two RT arms',S.SPLIT,((x,R.TEMPLATE),),(*arms.values(),rem));g.mark_terminal(Terminal(rem.id,Disposition.UNRESOLVED,'Source allocation wording unresolved.'))
    g.declare_reviewed_scope(
        ('polya_rna', 'fragment', 'fragment_buffer', 'fragment_clean',
         'fragment_clean_condition', 'pnk1', 'pnk1_enzyme', 'pnk1_conditions', 'pnk2', 'pnk2_enzyme', 'pnk2_conditions', 'anneal3_conditions',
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
                    state=Construct([Segment('SR-RT primer', SR_RT)]));g.react(arm+'_components','Same-tube ligated RNA and retained SR-RT primer',S.GENERIC,((x,R.TEMPLATE),),(t,p),changes_molecule=False);x=t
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
        reverse = g.input(arm + '_qc_reverse', 'Indexed primer for qPCR (NEBNext index-primer family; index unassigned)',
                          K.OLIGO,state=INDEX_PCR_PRIMER,source=qc_source)
        mix = g.input(arm + '_qc_master','Roche FastStart SYBR Master Mix',K.CATALYST,source=qc_source)
        water = g.input(arm + '_qc_water', '7 µL water added to the qPCR', K.CONDITION,
                        source=qc_source)
        measured = g.product(arm + '_qc','Analytical qPCR products and library quality assessment',K.QC)
        cycle_choice = g.product(arm + '_cycle_choice', 'Source qPCR-based production cycle choice',
                                 K.CONDITION)
        g.react(arm + '_measure_qpcr','Measure library amplification by analytical qPCR',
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
        index_primer = g.input(arm + '_index', 'Indexed primer (NEBNext index-primer family; index unassigned)',
                               K.OLIGO, state=INDEX_PCR_PRIMER, source=pcr_source)
        index_amount = g.input(arm + '_index_amount', '0.625 µL indexed primer', K.CONDITION,
                               source=pcr_source)
        cycles = g.input(arm + '_pcr_program', CYCLE_WORDING, K.CONDITION, source=pcr_source)
        op(arm+'_pcr','INFERRED — amplify the full-length cDNA and add P7 with a sample index',S.PCR,((e,R.CATALYST),(n,R.STRUCTURAL),(b,R.CONDITION),(carried_sr,R.STRUCTURAL),(index_primer,R.STRUCTURAL),
            (index_amount,R.CONDITION),(cycles,R.CONDITION),(cycle_choice,R.CONDITION)), StrandPCRGeometry(
                x.state, (PCRStrandContact('cdna', carried_sr.id, carried_sr.state, 21),),
                'Table S11 SR primer contact on the selected full-length cDNA entering production PCR. '
                'The SR-primer daughter supplies the RT-primer-site complement that the inferred '
                'kit index primer pairs with; RT truncation products are not amplified by this pair.'),
            state=library_duplex())
        clean(arm+'_gel','Select the 160–200 bp library by gel extraction','2.5% low-melt agarose, 90 V 90 min; MinElute, elute 13 µL', state=x.state)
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
                '_pcr', '_index', '_index_amount', '_pcr_program', '_gel', '_gel_condition', '_final_split',
            )),
            'Published MOESM2 Extended Protocol, Day 3 §3, library amplification, '
            'size selection and assessment. Exact index choice and the cycle discrepancy remain open.',
        )
        g.sequence(library, SequencingPlan(library=final_library(), primers=(READ_PRIMER,),
            acquired_roles=('Read 1',), read_lengths={'Read 1':75},
            read_uses={'Read 1': 'include'},
            deposited_reads=(HELA_RUNS[arm],),
            limitation='Single-end 75-base NextSeq 550 reads are reported. The Read 1 contact is the '
                       'inferred NEBNext 5′ SR adapter site; the loaded primer order, sample index '
                       'and any index read are not stated. The role of both N5 windows is not stated.'))
    si = 'Published Supplementary Information (MOESM2)'
    g.annotate(SourceDiscrepancy(
        'polya_rna', 'Total-RNA amounts before poly(A) enrichment differ',
        (SourceClaim(si + ', Materials and Methods, PolyA+ RNA library preparation (printed p. 10)',
                     '~50 µg total RNA as starting material; two rounds of poly(A)+ enrichment with '
                     '100 µg of the resulting RNA'),
         SourceClaim(si + ', Extended protocols, Day 1 §§1 and 3 (printed p. 23)',
                     '80–100 µg total RNA DNase-treated; 50 µg of the cleaned RNA processed in two '
                     'rounds of mRNA purification')),
        'The schematic starts at the Extended protocol Day 2 input of 1 µg poly(A)+ RNA and '
        'does not draw either upstream amount.',
        'Both values are printed in the same published supplement; the short Methods cannot '
        'yield 100 µg from a ~50 µg start.',
        'Which amount was used for the deposited libraries is not stated. The difference is '
        'upstream of every drawn molecular change.'))
    g.annotate(SourceDiscrepancy(
        'rt_split', 'Ligated-RNA elution and RT allocation wording differ',
        (SourceClaim(si + ', Extended protocols, Day 2 §3.3d and Day 3 §1 (printed pp. 25)',
                     'elute with 21 µL; split the RNA into equal halves; the RT table uses 10 µL RNA'),
         SourceClaim(si + ', Materials and Methods, PolyA+ RNA library preparation (printed p. 11)',
                     'elute with 40 µL after ligation; two RT reactions each with 10 µL RNA')),
        'Use the Extended protocol: two 10 µL aliquots from the 21 µL eluate, with the '
        'untransferred remainder kept as an unresolved material.',
        'The Extended protocol is the step-by-step procedure the Methods cite for biological '
        'libraries; both texts agree on 10 µL per RT reaction.',
        'Whether the remainder was used or discarded is not stated.'))
    g.annotate(SourceDiscrepancy(
        'restrictive_rt', 'The published restrictive RT dNTP concentration differs',
        (SourceClaim('Published article (Cell Research 33:727–730), main text, RT development paragraph (p. 727)',
                     '“restrictive RT condition” of 10 µM dNTP and 1 mM dATP; permissive 1 mM dNTP; '
                     'then “the optimized NGS conditions” build the pipeline'),
         SourceClaim(si + ', Materials and Methods (printed p. 10) and Extended protocols Day 3 §1 (printed p. 25)',
                     '2 µM dNTP + 1 mM dATP (2 µL 20 µM dNTP + 2 µL 10 mM dATP in the 20 µL RT); '
                     'permissive 2 µL 10 mM dNTP')),
        'The restrictive RT uses the supplement’s library recipe (2 µM dNTP + 1 mM dATP).',
        'The main-text value is reported with the fluorescence screen (Fig. 1d, e); the '
        'supplement gives the step-by-step biological-library recipe.',
        'The main text does not state whether its 10 µM screening value was changed for the '
        'NGS libraries or whether the two figures refer to different conventions. Neither '
        'value changes the drawn molecules.'))
    g.annotate(SourceDiscrepancy(
        'restrictive_pcr', 'Production PCR cycle numbers differ',
        (SourceClaim(si + ', Extended protocols, Day 3 §3 prose (printed p. 26)',
                     '15 cycles for the permissive and 21 cycles for the restrictive condition, '
                     'based on the qPCR results'),
         SourceClaim(si + ', Extended protocols, Day 3 §3 thermocycling program (printed p. 26)',
                     '12~15 cycles')),
        'The PCR keeps both published wordings as its condition and draws no cycle-dependent '
        'product difference.',
        'Both are printed together; the prose ties the number to each arm’s qPCR result.',
        'The cycle numbers used for the deposited libraries are not stated.'))
    g.annotate(SourceDiscrepancy(
        'restrictive_load', 'Published sequencing setting and deposited runs differ',
        (SourceClaim(si + ', Materials and Methods, PolyA+ RNA library preparation (printed p. 11)',
                     'Illumina NextSeq 550, single-end 75 bp'),
         SourceClaim('GEO GSE174518 / SRA SRX10905644 and SRX10905647 (HeLa poly(A)+ samples 4 and 7)',
                     'NovaSeq 6000, single-end, one stored 83-base read')),
        'The read table uses the published 75-base NextSeq 550 setting; the deposited 83-base '
        'reads are shown separately.',
        'The published Methods take precedence for the described run; the archive records '
        'report what was deposited.',
        'The archive does not explain the platform or length difference.'))
    g.add_source_item(SourceItem('pending','SelectedExtendedDay2/3only. SIshortMethodsstart50ug→100ugintermediate differs fromExtended50ug; not imported upstream. Actual21ul/equal-halves/table10ul and PCR15/21vs12–15wordings retained.','No confirmedabsence or complete source review.'))
    g.cover_source_item(SourceCoverage(
        'pending', 'modelled', 'restrictive_library',
        '2026-12-21 review of the published article PDF (Cell Research 33:727–730; main text, '
        'figure legend and Data availability; its Methods are in the supplement) and the '
        'published supplement (Materials and Methods pp. 9–11; '
        'Extended protocols Days 1–3, pp. 23–27), Table S11 and the NEBNext E7300 kit '
        'manual. Day 2/3 is the drawn route from the named 1 µg poly(A)+ RNA input; Day 1 '
        'enrichment is upstream of that boundary. The three internal wording conflicts and '
        'the platform difference are declared as published discrepancies. The indexed '
        'primer and Read 1 contact are standard NEBNext small-RNA kit chemistry drawn as '
        'inferred (2026-12-20 rule).'))
    return g

def render_page():
    from page import head
    from protocol_views import (AnnotationSlot, SequencingReadout, SourceRead, assemble_page,
                                deposited_read_layouts)

    graph = protocol_graph().require_publishable()
    sr_extension = sr_pcr_extension_view(graph.materials['permissive_pcr_input'].state)
    retained = Workflow(MolecularState(
        'End-prepared fragment of poly(A)-selected RNA',
        tuple(graph.materials['rna3ul'].state.rows())), track_graph=False)
    for key, action, caption in (
        ('ligate3_product', 'Attach the 3′ adapter',
         'The selected RNA gains the fixed reverse-transcription primer site and an adjacent '
         'five-base random region.'),
        ('anneal_rt_product', 'Pair the SR-RT primer with the 3′ adapter',
         'The primer is added before the 5′ ligation and stays on the adapter.'),
        ('ligate5_product', 'Add the 5′ adapter to the primed RNA',
         'The 5′ adapter adds the sequence whose copy supplies the forward PCR contact. '
         'It also carries a separate five-base random region.'),
        ('restrictive_rt_product', 'Copy the RNA in the restrictive arm',
         'The retained primer extends into the RNA-derived interval. A modified Am, Cm or '
         'Gm can be recorded through dA misincorporation in the copying strand. '
         'This representative molecule leaves the exact outcome open.'),
        ('restrictive_pcr_product', 'INFERRED — amplify the full-length copy and add P7 with a sample index',
         'The Table S11 SR primer adds P5 on the copied 5′ adapter. The inferred NEBNext index '
         'primer pairs with the RT-primer site and adds an i7 index and P7. Only copies that '
         'reach the 5′ adapter carry both primer sites.'),
    ):
        state = graph.materials[key].state
        retained.react(action, state.rows(), name=action, note=caption)

    return assemble_page(graph, (
        head(TITLE),
        '<main class="wrap" data-protocol-complete="true"><h1>' + TITLE + '</h1>',
        '<p>Nm-Mut-seq compares base calls from two separate cDNA libraries prepared from '
        'the same poly(A)-selected RNA. The restrictive arm reports a modification-associated '
        'mismatch and the permissive arm supplies the background. '
        '<a href="https://doi.org/10.1038/s41422-023-00836-w">Chen et al. (2023)</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        '<p>The drawing follows the published Extended protocol from poly(A)+ RNA. '
        'The study’s adapters and SR primers come from the supplement; the indexed PCR primer '
        'and Read 1 contact are inferred from the NEBNext Multiplex Small RNA kit the protocol names. '
        'The supplement prints conflicting upstream RNA amounts, RT allocation wording and PCR '
        'cycle numbers, the main text gives a different restrictive dNTP concentration, and the '
        'published sequencing setting differs from the deposited runs; see the '
        '<a href="#published-discrepancies">published source discrepancies</a>.</p>',
        '<h2>From the RNA fragment to the selected restrictive-arm library</h2>',
        workflow_panel(retained),
        '<details id="published-discrepancies"><summary>Published source discrepancies</summary>',
        AnnotationSlot.INTRO, '</details>',
        '<details><summary>Full restrictive-arm preparation and material outcomes</summary>',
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
        '<details><summary>SR and index primer contacts</summary>',
        panel(sr_extension.rows(),
              caption='INFERRED — SR forward primer on the copied 5′ adapter of a representative full-length cDNA'),
        panel(conditional_indexed_contact(sr_extension.product()).rows(),
              caption='INFERRED — NEBNext index-primer contact on an SR PCR copy'),
        '</details>',
        SequencingReadout(
            'restrictive_library',
            caption='INFERRED — restrictive-arm library with the NEBNext Read 1 contact',
            note='Read 1 starts in the 5′ random window and continues into the RNA-derived cDNA. '
                 'Aligned T substitutions in the restrictive library, relative to the permissive '
                 'library, can support a candidate 2′-O-methylated A, C or G. The permissive '
                 'library has the same structure. The sample index is carried by the molecule; '
                 'no index read is reported.',
            reads=(SourceRead('Read 1', 75,
                              'RNA-derived cDNA after the 5′ random window; compared between arms',
                              'include'),),
        ),
        '<details><summary>Matched stored HeLa read lengths</summary>',
        *(deposited_read_layouts(graph.sequencing[arm + '_library'])
          for arm in ('permissive', 'restrictive')),
        '</details>',
        '<p class="research-notes"><a href="01_chem.html">Research notes</a></p></main>',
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
    c('Publication gate passes',g.publication_problems(),[])
    c('Read 1 contact enters the 5′ random window',sp.locate(final_library(),READ_PRIMER).reads_from,'5′ random window copy')
    c('Table S11 SR-RT and SR primers equal the NEBNext E7300 orders',(SR_RT,SR_PCR_ORDER),('AGACGTGTGCTCTTCCGATCT','AATGATACGGCGACCACCGAGATCTACACGTTCAGAGTTCTACAGTCCG*A'))
    if have(c,Source(path,'https://doi.org/10.1038/s41422-023-00836-w')):
        text=' '.join(path.read_text().split())
        for label,needle in [('Source equal-halves wording','Split the resulting RNA into equal halves'),('Source 21 µL elution','Elute RNA with 21 μL of RNA water'),('Source cycle prose','15 cycles for “Permissive condition” and 21 cycles for “Restrictive'),('Source Extended Day 1 50 µg','Process 50 μg of the RNA sample'),('Source short Methods 100 µg','enrichment with 100 μg of the resulting RNA')]:c(label,needle in text,True)
    c.report()
if __name__=='__main__':selftest()
