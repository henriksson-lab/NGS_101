"""Source-owned private partial five/six-letter natural epigenetic sequencing.

One protocol, two explicit preparation branches. No MASD constructor inheritance.
"""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, complement_segments,
                      feature, panel, revcomp, workflow_from_protocol_graph, workflow_panel)
from page import head, info
from illumina import P5, P7, TRUSEQ_READ1, TRUSEQ_READ2, NEBNEXT_ARM_READ2
from protocol_graph import (DepositedReadLayout, Disposition, InputRole as R, MaterialKind as K,
                            ProtocolGraph, SequencingPlan, SourceItem, StepKind as S, Terminal)
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry, PCRPrimer
from endprep import EndPreparedDuplex, dA_tailed_scene

TITLE='Five- and six-letter epigenetic sequencing'
AUTHORITY='Published PMC10567558 main121/123/177–195/203; published SI Figure7 original p8/control and Tables1–3 identities; two originals. Selected80ng genomicDNA route; cfDNA/comparator preparations separate.'
ADAPTER1='ATGACGATGCGTTCGAGCATCGUCAUT'
Y_TOP=TRUSEQ_READ1
Y_BOTTOM=NEBNEXT_ARM_READ2+'A'
UDI_GUIDE='https://abclonal-us.oss-us-east-1.aliyuncs.com/abclonal/Datasheet/NGS/RK21624.pdf'
UDI_FAMILIES = {'i5': (P5, TRUSEQ_READ1), 'i7': (P7, TRUSEQ_READ2)}


def udi_primer_segments(index, *, inferred=False):
    platform_arm, foot = UDI_FAMILIES[index]
    return [
        Segment(index+' platform arm', platform_arm, inferred=inferred),
        Segment(index+' ordered window', 'N'*8, placeholder=True, inferred=inferred,
                feature=feature('five_six_letter.'+index, 'sample_index', 'unknown')),
        Segment(index+' priming foot', foot, inferred=inferred),
    ]


def udi_primer_scene(index):
    scene = Scene()
    scene.strand(index, udi_primer_segments(index))
    return scene


def indexing_geometry():
    """Conditional Y-armed PCR precursor with an unresolved converted interior."""
    precursor = Construct([
        Segment('i5-side Y strand', Y_TOP, inferred=True),
        Segment('converted original, hairpin and copy', '[interior unassembled]', placeholder=True, inferred=True),
        Segment('i7-side Y strand', Y_BOTTOM, inferred=True),
    ], 'INFERRED converted library end classes')
    forward = PCRPrimer('RK21624 i5 primer family',
                        ''.join(part.top for part in udi_primer_segments('i5')),
                        anneal_nt=len(Y_TOP))
    return PCRGeometry.regional(
        precursor, forward, reverse_pool='RK21624 i7 primer family',
        reverse_region='i7-side Y strand',
        statement='INFERRED terminal geometry. The i5 foot matches the entire printed Y top. '
                  'The printed Y bottom corresponds to an internal tract of the i7 foot. '
                  'The junction and complete i7 footprint remain unassembled.',
    )


def unknown_scene():
    sc=Scene();sc.strand('unassembled',[Segment('unassembled','[source whole molecule/end geometry unassembled]',placeholder=True)]);return sc
def methylation(seq):return tuple((i,'5mC')for i,b in enumerate(seq)if b=='C')
def hairpin_fold():
    n=10;left=ADAPTER1[:n];right=ADAPTER1[16:26]
    if left!=revcomp(right.replace('U','T')):raise ValueError('Source adapter1 stem cannot pair')
    return {'source_ordering':ADAPTER1,'polymer':'DNA','modified_bases':methylation(ADAPTER1)+tuple((i,'deoxyU')for i,b in enumerate(ADAPTER1)if b=='U'),'stem_length':n,'loop':ADAPTER1[10:16],'three_prime_overhang':ADAPTER1[26:],'U_positions':tuple(i for i,b in enumerate(ADAPTER1)if b=='U'),'five_prime':'unassigned','inferred_fold':True}
def hairpin_scene(*,inferred=True):
    f=hairpin_fold();sc=Scene();sc.strand('left',[Segment('stem5',ADAPTER1[:10],inferred=inferred)])
    sc.anneal('right',[Segment('stem3',ADAPTER1[16:26],inferred=inferred),Segment('three prime T',ADAPTER1[26:],inferred=inferred)],to='left',pair=('stem3','stem5'))
    sc.overhang('right','three prime T',polarity='3-prime',owner='adapter',text='Computed source adapter1 3prime T interface')
    sc.note('left','INFERRED candidate fold of one covalent oligo: GTTCGA loop joins source arms. U sites lie in the paired stem, not the loop; post-USER junction/end paths unassembled. Full raw ordering/modifications retained in chemical state.');return sc
def y_scene():
    n=12
    if Y_TOP[-n-1:-1]!=revcomp(Y_BOTTOM[:n]):raise ValueError('Source Y terminal stem cannot pair')
    sc=Scene();sc.strand('top',[Segment('Y top fork',Y_TOP[:-n-1]),Segment('Y top stem',Y_TOP[-n-1:-1]),Segment('Y three prime T',Y_TOP[-1:])])
    sc.anneal('bottom',[Segment('Y bottom stem',Y_BOTTOM[:n]),Segment('Y bottom fork',Y_BOTTOM[n:])],to='top',pair=('Y bottom stem','Y top stem'),unpaired=('Y bottom fork',))
    sc.overhang('top','Y three prime T',polarity='3-prime',owner='adapter',text='Computed source adapter2 3prime T interface');return sc
def local_geometry(adapter, substrate=None):
    sc=hairpin_scene()if adapter==1 else y_scene()
    statement = ("The inferred hairpin has a 3′ dT compatible with the genomic 3′ dA. "
                 "The inventory does not establish a full sealed product." if adapter == 1 else
                 "The adapter has a 3′ dT. The retained local duplex leaves the receiving ends open.")
    return AdapterLigationGeometry.known(
        'cohesive', sc, substrate if substrate is not None else unknown_scene(), statement=statement)

def graph_for_letters(letters=5):
    if letters not in(5,6):raise ValueError('Select source five- or six-letter branch')
    g=ProtocolGraph(f'{TITLE}: {letters}-letter80nggDNA branch',authority=AUTHORITY,representation='published_instance')
    x=g.input('input','Selected 80 ng of endogenous human NA12878 genomic DNA',K.MOLECULAR,primary=True)
    def stock(key,label,kind=K.CATALYST,role=R.CATALYST,chem=None,state=None):return(g.input(key,label,kind,chemical_state=chem,state=state),role)
    def op(key,label,kind,inputs=(),product='Source reaction mixture, residual substrates/free reagents/off-products retained until workup',geometry=None, *, state=None, inferred=False):
        nonlocal x
        kw={}
        if kind==S.GENERIC:kw['changes_molecule']=False
        if kind==S.MAGIC:kw['reason']='Source-specific physical transition/bookkeeping remains unassembled in this selected model.'
        if geometry is not None:kw['geometry']=geometry
        y=g.product(key+'_product',product,K.MOLECULAR,state=state,inferred=inferred);g.react(key,label,kind,((x,R.TEMPLATE),)+tuple(inputs),(y,),**kw);x=y
    def cond(key,label):return stock(key,label,K.CONDITION,R.CONDITION)
    def clean(key,label):
        nonlocal x
        c=g.input(key+'_condition',label,K.CONDITION);a=g.product(key+'_kept','Source physically recovered DNA; recovery/carryover unassigned',K.MOLECULAR,state=x.state,inferred=x.inferred);w=g.product(key+'_waste','Source separated SPRI/workup fractions',K.WASTE)
        g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(c,R.CONDITION)),(a,w));g.discard(w,'Physical source workup; no complete purity/recovery inferred.');x=a
    def split(key,label,rest,disp=Disposition.UNRESOLVED):
        nonlocal x
        a=g.product(key+'_used',label,K.MOLECULAR,state=x.state,inferred=x.inferred);b=g.product(key+'_rest',rest,K.QC if disp==Disposition.QC else K.MOLECULAR);g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(a,b));g.mark_terminal(Terminal(b.id,disp,rest));x=a
    op('sonicate','Source sonicate extractedgDNA to~250bp; cfDNA unfragmented route separate',S.FRAGMENTATION,(cond('sonicate_condition','Source mechanical sonication'),))
    spike=stock('spike_stock','Source1ul0.5ngul ground-truth spike stock for>=80ng input; selected composition/proportions of controls unassigned',K.MOLECULAR,R.SPIKE_IN,{'scope':'Source185–193 describes synthetic5hmC/pUC19/lambda controls; no all-controls-in-every-sample assertion'})
    op('spike','Source add ground-truth spike before endprep',S.GENERIC,(spike,))
    genomic = Construct([Segment('Selected sheared genomic DNA', 'XXXXXXXX', placeholder=True)])
    first_ligation_input = dA_tailed_scene(
        EndPreparedDuplex(genomic, five_prime_phosphates=(None, None), overhang_inferred=True),
        label='Representative end-repaired DNA with opposed 3′ dA ends')
    op('endprep', 'INFERRED — draw the end-repaired and dA-tailed genomic substrate',
       S.END_REPAIR, (stock('endprep_enz', 'NEB End Prep Enzyme Mix, E7647'),
                      cond('endprep_condition', 'End repair and A-tailing reported in Methods')),
       state=first_ligation_input, inferred=True)
    hp=stock('adapter1','Source3.75ul adapter1 hairpin stock; allC5mC and deoxyU',K.ADAPTER,R.STRUCTURAL,hairpin_fold(),hairpin_scene())
    op('ligate1','Source3.75ul adapter1+0.5ulenhancer+15ulligationmastermix E7647,20C15min',S.LIGATION,(hp,stock('ligase1','Source first fresh E7647 ligation master mix'),cond('ligation1_condition','Source enhancer/ligation temperature')),geometry=local_geometry(1, x.state))
    clean('ligate1_clean','Source SPRI after first ligation; elute23.75ul')
    op('user','Source23.75ulDNA+3ul10xrCutSmart+3.25ulUSER37C30min; source deoxyU in paired stem, not generic loop-opening recipe',S.DIGESTION,(stock('user_enzyme','Source USER'),cond('user_condition','Source rCutSmart buffer')),product='Source USER-processed hairpin-linked DNA classes and cleavage fragments; exact strand separation/new end/genomic junction paths unassembled, not assumed ideal full opening')
    clean('user_clean','Source SPRI after USER; elute12ul')
    copying=[stock('klenow','Source2ul Klenow exo-minus'),stock('pnk','Source2ul T4PNK'),stock('copy_nts','Source2ul10mM each dNTP',K.MOLECULAR,R.STRUCTURAL),cond('copy_condition','Source12ulDNA+2ul10xNEBbuffer4,37C30min; source3prime-end copying relation unassembled, no external primer addition')]
    if letters==6:copying.extend([stock('early_bgt','Source extra1ulT4BGT added in same PNK/Klenow reaction'),stock('early_udp','Source extra2.5ulUDPglucose in same reaction',K.MOLECULAR,R.STRUCTURAL)])
    insert = Segment('Unassigned template and copy interval', 'XXXXXXXX', placeholder=True)
    copied_view = Scene.duplex([insert], label='Selected original and newly copied DNA interval')
    copied_view.note('top', 'The hairpin connection and outer ends are outside this local view.')
    op('copy','Source simultaneous PNK/Klenow'+('/earlyBGT'if letters==6 else '')+' treatment; original plus newly synthesized unmodified copy linked by hairpin',S.EXTENSION,copying,product='Source original/template-copy linked DNA classes; no perfect copy completion/sequence/ligation topology imposed', state=copied_view, inferred=True)
    denatured_view = Scene()
    denatured_view.strand('original', x.state.strands['top'].segs,
                          label='Selected original DNA interval')
    denatured_view.strand('copy', x.state.strands['bottom'].segs,
                          label='Selected newly synthesized DNA interval')
    denatured_view.note('copy', 'The hairpin connection remains outside this local view.')
    op('denature_before_reanneal', 'Denature the copied preparation for 2 min at 95 °C',
       S.THERMAL_TREATMENT, (cond('reanneal_heat', '95 °C for 2 min'),),
       product='Denatured template and copy preparation', state=denatured_view)
    paired = Scene()
    paired.strand('top', x.state.strands['original'].segs, label='Reannealed original')
    paired.anneal('bottom', x.state.strands['copy'].segs, to='top',
                  pair=(insert.name + "'", insert.name), label='Reannealed copy')
    paired.note('top', 'The hairpin connection and outer ends are outside the paired interval.')
    op('reanneal', 'INFERRED — reanneal paired intervals during controlled cooling', S.FOLDING,
       (cond('cool_condition', 'Cool at 0.1 °C per second'),),
       product='Reannealed template and copy preparation', state=paired, inferred=True)
    ya=stock('adapter2','Source2.5ul TOTAL ready Y-adapter stock; not2.5ul of each free strand',K.ADAPTER,R.STRUCTURAL,{'source_top':Y_TOP,'source_bottom':Y_BOTTOM,'top_modified_bases':methylation(Y_TOP),'bottom_modified_bases':methylation(Y_BOTTOM),'top_phosphorothioate_after':(len(Y_TOP)-2,),'five_prime':'unassigned'},y_scene())
    adapted_interval = Scene.duplex(x.state.strands['top'].segs,
                                     label='Selected paired interior after Y-adapter ligation')
    adapted_interval.note('top', 'The newly attached outer adapter and sealed termini are outside this view.')
    def copy_intervals(*, conversion=False):
        view = Scene()
        for name, description in (('top', 'Original DNA interval'), ('bottom', 'Newly copied DNA interval')):
            view.strand(name, adapted_interval.strands[name].segs, label=description)
        view.note('top', 'Local strand intervals. Hairpin connectivity and outer junctions are outside the view.')
        if conversion:
            view.note('bottom', 'Represented as separate intervals. Converted bases and pairing are unassigned.')
        return view

    op('ligate2','Source2.5ul ready adapter2+0.5ulenhancer+15ulligationmix+12ulwater20C15min',S.LIGATION,(ya,stock('ligase2','Source fresh second ligation master mix'),cond('ligation2_condition','Source stated ligation programme')),geometry=local_geometry(2, x.state), state=adapted_interval, inferred=True)
    clean('ligate2_clean','Source SPRI after second ligation; five-letter elute30ul; six-letter source uses15ulDNA forDNMT5')
    if letters==6:
        split('dnmt_aliquot','Source15ulDNA into DNMT5 reaction','Untransferred second-ligation eluate; exact amount/fate unassigned')
        op('dnmt5','Source15ulDNA+3.95water+0.75ul100mMATP+1.5ul100mMMgCl2+0.4ulSAM+6ul5xbuffer+2.4ulDNMT5,37C3h',S.CHEMICAL_CONVERSION,(stock('dnmt5_enzyme','Source DNMT5'),stock('dnmt5_sam','Source SAM methyl donor',K.MOLECULAR,R.STRUCTURAL),cond('dnmt5_condition','Source5xbuffer250mMTris8/10mMDTT and ATP/Mg')),product='Source DNMT5 methyl-copying mixture after early5hmC glucosylation; unconverted species/free reagents retained', state=adapted_interval, inferred=True)
        op('dnmt_bridge','Source post-DNMT5 preparation to30ul protection input; transfer/cleanup bookkeeping unassembled, no invented SPRI or perfect enzyme removal',S.MAGIC, state=x.state, inferred=True)
    op('protect','Source30ulDNA+10ulTET2 5xsupplement+1ulUDPglucose+1ulT4BGT+1ul100mMDTT+2ulTET2+5ulfresh1:1250dilution500mMFeSO4,37C60min',S.CHEMICAL_CONVERSION,(stock('tet2','Source TET2'),stock('protect_bgt','Source fresh protection-stage T4BGT'),stock('protect_udp','Source protection-stage UDPglucose',K.MOLECULAR,R.STRUCTURAL),cond('protection_condition','Source5xsupplement10mMalphaKG/0.25MTris8/10mMATP; fresh iron dilution retained literally')),product='Source oxidized/glucosylated protected cytosine derivatives and residual substrates; no complete protection yield assumed', state=copy_intervals(), inferred=True)
    clean('protect_clean','Source SPRI after protection; elute31ul')
    op('deaminate','Source31ulDNA+12.75water+17.5ul4xbuffer+1.75ul100mMATP+3.5ul100mMMgCl2+2ulA3A+2.5ulUvrD,37C1.5h',S.CHEMICAL_CONVERSION,(stock('apobec','Source APOBEC-A3A'),stock('uvrd','Source UvrD helicase'),cond('deam_condition','Source4xbuffer200mMBisTris6.1/0.4percentTween stock')),product='Source C-to-U and protected original/copy strand classes with residual unprocessed DNA; chemicalU is distinct from PCR-reportedT', state=copy_intervals(conversion=True), inferred=True)
    clean('deam_clean','Source SPRI after deamination; elute20ul')
    pair=g.input('udi_pair','Source 5 µl ABclonal RK21624 Set A UDI primer pair; selected member unassigned',K.OLIGO,chemical_state={'identifier_role':'unique dual sample indexes','sequence_status':'Vendor-documented family bodies with unassigned 8-base study indexes'})
    forward=g.product('udi_forward','i5 primer component of the supplied pair',K.OLIGO,state=udi_primer_scene('i5'));reverse=g.product('udi_reverse','i7 primer component of the supplied pair',K.OLIGO,state=udi_primer_scene('i7'))
    g.react('udi_components','Represent two co-supplied primer components of ONE stock, no physical split or extra additions',S.GENERIC,((pair,R.TEMPLATE),),(forward,reverse),changes_molecule=False)
    indexed_view = Scene.duplex([
        *udi_primer_segments('i5', inferred=True),
        Segment('Original and copy in the sequenced fragment', 'XXXXXXXX', placeholder=True),
        *complement_segments(udi_primer_segments('i7', inferred=True)),
    ], label='INFERRED — possible primer-derived library arms')
    indexed_view.note('top', 'The primer-derived arms bound an unassigned insert. '
                      'The reference assigns neither actual study indexes nor both precursor junctions.')
    op('pcr','INFERRED — index PCR. Source20ulDNA+5ulUDIprimerpair+25ul2xKAPAHiFiU+KK2802;98C30s,6x98C10s/62C30s/65C60s,65C5min for80nggDNA',S.PCR,((forward,R.STRUCTURAL),(reverse,R.STRUCTURAL),stock('pcr_kapa','Source KAPA HiFi UracilPlus master mix')),product='Source amplified original/copy-encoded products and off-products; source six-cycle80ng route, cfDNA7/8cycles separate',geometry=indexing_geometry(), state=indexed_view, inferred=True)
    clean('pcr_clean','Source SPRI after PCR; elute15ul10mMTris8')
    split('tapestation','Production library retained','Source TapeStationD5000 QC aliquot, allocation unassigned',Disposition.QC)
    op('dilute','Source dilute library1.2–1.8nM forNovaSeqS4; pool allocation unassigned',S.GENERIC,(cond('loading_condition','Source NovaSeqS4 loading preparation'),),
       state=x.state, inferred=True)
    phix = g.input('phix_stock', 'Illumina FC-110-3001 PhiX loading control', K.LIBRARY, primary=True)
    lib = g.product('library', 'Diluted converted NovaSeq S4 library with PhiX control', K.LIBRARY, state=x.state, inferred=True)
    g.react('phix', 'Combine the diluted converted library with 8% PhiX', S.POOL,
            ((x,R.TEMPLATE),(phix,R.TEMPLATE)),(lib,))
    sequencing_source = 'Published PMC10567558 Methods, Sequencing, line 203'
    instrument = g.input('novaseq_s4', 'Illumina NovaSeq, S4 Standard workflow',
                         K.CONDITION, source=sequencing_source)
    submitted = g.product('submitted_library', 'Library and PhiX at sequencing submission',
                           K.LIBRARY, state=lib.state, inferred=lib.inferred)
    g.react('submit_library', 'Submit the library and PhiX to the NovaSeq S4',
            S.GENERIC, ((lib, R.TEMPLATE), (instrument, R.CONDITION)), (submitted,),
            changes_molecule=False, source=sequencing_source)
    g.declare_reviewed_scope(('loading_condition', 'dilute', phix.id, 'phix',
                              instrument.id, 'submit_library', submitted.id), sequencing_source)
    figure_one = 'Published PMC10567558 Fig. 1d–f and Laboratory processing Methods'
    g.declare_reviewed_scope(
        ('input', 'sonicate', 'sonicate_condition', 'spike', 'spike_stock',
         'endprep', 'endprep_enz', 'endprep_condition', 'adapter1', 'ligase1',
         'ligation1_condition', 'ligate1', 'ligate1_clean', 'ligate1_clean_condition'),
        figure_one + '; sample, named controls and first ligation input inventory',
    )
    g.declare_reviewed_scope(
        ('user', 'user_enzyme', 'user_condition', 'user_clean', 'user_clean_condition',
         'copy', 'copy_condition', 'copy_nts', 'klenow', 'pnk',
         'denature_before_reanneal', 'reanneal_heat', 'reanneal', 'cool_condition',
         'adapter2', 'ligase2', 'ligation2_condition', 'ligate2',
         'ligate2_clean', 'ligate2_clean_condition'),
        figure_one + '; regional copy and Y-adapter handoff only; exact junctions remain open',
    )
    g.declare_reviewed_scope(
        ('protect', 'tet2', 'protect_bgt', 'protect_udp', 'protection_condition',
         'protect_clean', 'protect_clean_condition', 'deaminate', 'apobec', 'uvrd',
         'deam_condition', 'deam_clean', 'deam_clean_condition', 'udi_pair',
         'udi_components', 'pcr', 'pcr_kapa', 'pcr_clean', 'pcr_clean_condition',
         'tapestation'),
        figure_one + '; named protection, conversion, amplification and library preparation roles',
    )
    deposited = tuple(
        DepositedReadLayout(run, (('Read 1', 151), ('Read 2', 151)),
                            'https://www.ncbi.nlm.nih.gov/sra/' + run)
        for run in ('SRR23360431', 'SRR23360433')
    ) if letters == 5 else ()
    g.sequence(submitted,SequencingPlan(acquired_roles=('Read 1', 'Index 1', 'Index 2', 'Read 2'),
        read_lengths={'Index 1': 8, 'Index 2': 8},
        deposited_reads=deposited,
        read_uses={'Read 1': 'P7-primed read of the original strand.',
                   'Read 2': 'P5-primed read of its complementary copy.'},
        limitation='Study-wide 111/8/8/111 or 151/8/8/151 alternatives. The Methods identify '
                   'PE151 five-letter data trimmed to PE111 for comparison. Native primer '
                   'contacts, actual study index members and exact run programming remain open.'))
    g.add_source_item(SourceItem('pending','Full postUSER/copy/junction/read geometry, selected study UDI members, complete i7 landing and six-letter postDNMT5 transfer bookkeeping unassembled.','Source-positive selected80ng route only; no accepted missing-information or full linked-source audit.'))
    return g
def protocol_graph():return graph_for_letters(5)



PAGE_FILE = 'five-six-letter-epigenetic-sequencing.html'


def render_page():
    from protocol_views import deposited_read_layouts
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    plan = graph.sequencing['submitted_library']
    states = graph.materials
    precursor = states['copy_product']
    retained = Workflow(MolecularState('Linked original DNA and representative copy interval',
                                       tuple(precursor.state.rows())), track_graph=False)
    for key, action, note in (
        ('ligate2_product', 'Add the outside Y-adapter ends',
         'The original strand and its complementary copy remain connected by the hairpin.'),
        ('deaminate_product', 'Convert unprotected cytosines',
         'Uracil at a converted position can be reported as T after amplification.'),
        ('submitted_library', 'Copy and recover the paired-read library',
         'The pictured index-primer arms remain representative and the native sites unassembled.'),
    ):
        material = states[key]
        retained.react(action, material.state.rows(), name=material.label, note=note)
    return "\n".join((
        head('Five-letter epigenetic sequencing'), '<main class="wrap"><h1>Five-letter epigenetic sequencing</h1>',
        '<p class="research-notes"><a href="01_five-six-letter.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>Read 1 enters from the P7 side and reports the original DNA strand. '
        'Read 2 enters from the P5 side and reports its complementary copy. '
        'At a five-letter cytosine call, T/G represents an unmodified C and '
        'C/G represents 5mC or 5hmC. The copy supplies the underlying genetic base.</p>',
        panel(states['submitted_library'].state.rows(), cls='long',
              caption='INFERRED — regional sequencing-library arms of the native NA12878 preparation'),
        '<p>Both NA12878 five-letter replicates have a verified SRA run with '
        'paired 151-base deposits. The study trimmed five-letter PE151 reads '
        'to PE111 for comparison. Eight-base i7 and i5 reads supply sample '
        'identity. The exact study index members and instrument program remain open.</p>',
        '<h2>From the copied fragment to the reported base pair</h2>',
        workflow_panel(retained, cls='long'),
        '<details><summary>Mate assignments, cycle configurations and archive scope</summary>',
        read_spec_table((
            read_spec('Read 1', None, plan.read_uses['Read 1'], 'include'),
            read_spec('Index 1 (i7)', 8, 'Sample index', 'demultiplex'),
            read_spec('Index 2 (i5)', 8, 'Sample index', 'demultiplex'),
            read_spec('Read 2', None, plan.read_uses['Read 2'], 'include'),
        ), plan.limitation),
        deposited_read_layouts(plan),
        '<p><a href="https://www.ncbi.nlm.nih.gov/geo/query/acc.cgi?acc=GSE208549">GSE208549</a> '
        'links replicate 1 (GSM6348303) to SRX16351681 and replicate 2 (GSM6348304) '
        'to SRX16351682. The linked SRA records distinguish two reads per spot. '
        'The ENA run summary labels the same runs SINGLE and reports 302 bases per spot.</p>',
        '</details>',
        '<details><summary>Complete five-letter preparation and source-qualified intermediates</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'submitted_library')), '</details>',
        "</main>",
    ))


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();a=graph_for_letters(5);b=graph_for_letters(6);f=hairpin_fold()
    c('USER sites are in paired source stem',all(16<=p<26 for p in f['U_positions']),True)
    c('Candidate hairpin overhang3primeT',f['three_prime_overhang'],'T')
    c('No imposed study-sample M.SssI',any('msss'in key for key in a.materials),False)
    c('USER consumes physically cleaned ligation',a.steps['user'].inputs[0].material,'ligate1_clean_kept')
    c('Copy consumes physically cleaned USER DNA',a.steps['copy'].inputs[0].material,'user_clean_kept')
    c('No external copy primer or SELF_PRIMER',[p.material for p in a.steps['copy'].inputs if p.role in{R.STRUCTURAL,R.SELF_PRIMER}],['copy_nts'])
    c('Five-letter lacks early BGT','early_bgt'in a.materials,False)
    c('Six-letter earlyBGT in samecopyreaction',[p.material for p in b.steps['copy'].inputs if p.role==R.CATALYST],['klenow','pnk','early_bgt'])
    c('Six-letter DNMT after second ligation cleanup',b.steps['dnmt_aliquot'].inputs[0].material,'ligate2_clean_kept')
    c('Unassembled DNMT transfer precedes protection',b.steps['protect'].inputs[0].material,'dnmt_bridge_product')
    c('Ready Y stock consumed once',sum(p.material=='adapter2'for st in b.steps.values()for p in st.inputs),1)
    c('Ready Y retains both full strands',(b.materials['adapter2'].chemical_state['source_top'],b.materials['adapter2'].chemical_state['source_bottom']),(Y_TOP,Y_BOTTOM))
    c('Top terminal PS retained',b.materials['adapter2'].chemical_state['top_phosphorothioate_after'],(len(Y_TOP)-2,))
    c('Protection BGT is separate fresh addition',[(st.id,p.material)for st in b.steps.values()for p in st.inputs if p.material in{'early_bgt','protect_bgt'}],[('copy','early_bgt'),('protect','protect_bgt')])
    c('Reference i5 site uses the entire printed Y arm',indexing_geometry().forward_hit.end-indexing_geometry().forward_hit.start,len(Y_TOP))
    c('The printed Y bottom accounts for the i7 internal tract',revcomp(Y_BOTTOM),TRUSEQ_READ2[1:-1])
    c('Physical clean before PCR',b.steps['pcr'].inputs[0].material,'deam_clean_kept')
    c('PCR consumes same-stock produced UDI components',[p.material for p in b.steps['pcr'].inputs if p.role==R.STRUCTURAL],['udi_forward','udi_reverse'])
    c('PhiX added after source loading dilution',a.steps['phix'].inputs[0].material,'dilute_product')
    path=sources_root()/Path(__file__).resolve().parents[1].name/'s41587-022-01652-0_PMC10567558.xml.txt'
    if have(c,Source(path,'https://doi.org/10.1038/s41587-022-01652-0')):
        compact=''.join(path.read_text().split())
        c('Whole source adapter1 ordering',ADAPTER1 in compact,True)
        c('Whole source Y top with terminalPS',Y_TOP[:-1]+'*'+Y_TOP[-1]in compact,True)
        c('Whole source Y bottom ordering',Y_BOTTOM in compact,True)
    guide=path.with_name('abclonal_RK21624_N16F09v6.0.pdf.txt')
    if have(c,Source(guide,UDI_GUIDE)):
        guide_text=''.join(guide.read_text().split())
        for index,(arm,foot) in UDI_FAMILIES.items():
            c(f'Vendor section 6 {index} constant arms',f"5'-{arm}[{index}index]{foot}-3'" in guide_text,True)
    c('Both branch graphs stay private/incomplete',all(g.publication_problems()for g in(a,b)),True)
    c.report()
if __name__=='__main__':selftest()
