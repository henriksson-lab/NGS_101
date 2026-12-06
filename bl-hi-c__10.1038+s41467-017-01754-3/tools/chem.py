"""Protocol-owned source-qualified incomplete graph; no publication marker."""
from dataclasses import dataclass, replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, Scene, Segment, workflow_from_protocol_graph, workflow_panel
from page import head, info
from endprep import EndPreparedDuplex, dA_tailed_scene
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition,DetailView
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry

def scene(label):
    sc=Scene();sc.strand('preparation',[Segment('population','['+label+']',placeholder=True)]);return sc

def op(g,key,x,label,kind=S.MAGIC,*,reagent='source reagents; geometry unassembled',product=None,state=None,catalyst=False,inferred=False):
    stock=g.input(key+'_stock',reagent,K.CATALYST if catalyst else K.CONDITION)
    out=g.product(key+'_product',product or label+'; molecular mixture/remnants unassembled',K.MOLECULAR,state=state,inferred=inferred)
    kw={'reason':'Source operation established; exact molecular ends, companion species and geometry unassembled.'} if kind in {S.MAGIC,S.GENERIC} else {}
    g.react(key,label,kind,((x,R.TEMPLATE),(stock,R.CATALYST if catalyst else R.CONDITION)),(out,),**kw);return out

def cleanup(g,key,x,label,*,state=None):
    stock=g.input(key+'_condition',label,K.CONDITION)
    out=g.product(key+'_kept','Source recovered preparation; recovery and carryover unquantified',K.MOLECULAR,state=state,inferred=x.inferred if state is not None else False)
    waste=g.product(key+'_waste','Actual source-separated workup fractions',K.WASTE)
    g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(stock,R.CONDITION)),(out,waste));g.discard(waste,'Source physical cleanup, no perfect partition implied.');return out

def measure_library(graph, stock):
    source = "Published BL-Hi-C Supplementary Methods §11, Sequencing"
    retained = graph.product("qc_retained", "Library stock retained after QC sampling", K.MOLECULAR, state=stock.state)
    concentration = graph.product("qubit_sample", "Library sample for Qubit concentration", K.QC, state=stock.state)
    sizing = graph.product("bioanalyzer_sample", "Library sample for Bioanalyzer sizing", K.QC, state=stock.state)
    graph.react("qc", "Sample the recovered library for concentration and sizing", S.SPLIT,
                ((stock, R.TEMPLATE),), (retained, concentration, sizing),
                changes_molecule=False, source=source)
    graph.mark_terminal(Terminal(concentration.id, Disposition.QC, "Independent Qubit assay."))
    graph.mark_terminal(Terminal(sizing.id, Disposition.QC, "Independent Agilent 2100 assay."))
    graph.declare_reviewed_scope(("qc",), source)
    return retained


def unknown_pcr(g,key,x,label,reagent):
    f=g.input(key+'_f','Sourceforwardindexingprimerfamily; memberandfullbodyunreviewed',K.OLIGO);r=g.input(key+'_r','Sourcereverseindexingprimerfamily; memberandfullbodyunreviewed',K.OLIGO);cat=g.input(key+'_enzyme',reagent,K.CATALYST);y=g.product(key+'_product','SourcePCRcopiesplusoriginaltemplates/unextendedprimersandreactionremnants; exactbackbonesunassembled',K.MOLECULAR)
    g.react(key,label,S.PCR,((x,R.TEMPLATE),(f,R.STRUCTURAL),(r,R.STRUCTURAL),(cat,R.CATALYST)),(y,),geometry=PCRGeometry.unavailable(scene('Sourcefulladapter/primer/endgeometryunassembled'),reason='KnownPCRoperationdoesnotestablishcompletefirstcopyorfinalstrandgeometry.'));return y


from chemdraw import revcomp,feature
from illumina import P5,P7,TRUSEQ_READ1,TRUSEQ_READ2,INDEX1_PRIMER
SOURCE='Published2017PMC5696378Methods90–106;publishedMOESM1standardHaeIII/two-stepligationprotocol734–957,originaloligosp10–11/fixationp12rendered. Wholejunction/readgeometryunassembled.'
@dataclass(frozen=True)
class BiotinBridge:
    sequence:str='CGCGATATCTTATCTGACT'
    biotin_t:int=9
    five_prime:str='P'
    def __post_init__(self):
        if self.sequence!='CGCGATATCTTATCTGACT' or self.biotin_t!=9 or self.sequence[self.biotin_t]!='T' or self.five_prime!='P':raise ValueError('SelectedsourceS2-Factualinternalbiotin-dTand5Pmustbepreserved')
    def partner(self):return 'GTCAGATAAGATATCGCGT'
    def scene(self):
        sc=Scene();sc.strand('s2_f',[Segment('f_core',self.sequence[:-1]),Segment('f_t',self.sequence[-1])],mod5='P',label='S2-F; internalbiotin-dT10 retained as nucleotide')
        sc.anneal('s2_r',[Segment('r_core',self.partner()[:-1]),Segment('r_t',self.partner()[-1])],to='s2_f',pair=('r_core','f_core'),mod5='P');return sc

def s2_end_geometry(bridge):
    """Check the two terminal registers without assigning a genomic fragment."""
    sc = bridge.scene()
    for arm in ('f', 'r'):
        bridge_strand = 's2_' + arm
        bridge_tip = arm + '_t'
        fragment = arm + ' genomic end'
        tail = arm + ' dA tail'
        sc.anneal(fragment, [Segment(arm + ' genomic flank', '[genomic DNA]', placeholder=True),
                             Segment(tail, 'A', inferred=True)],
                  to=bridge_strand, pair=(tail, bridge_tip), mod3='OH',
                  label='INFERRED representative dA-tailed genomic end')
        sc.ligation_end(bridge_strand, bridge_tip, kind='cohesive',
                        polarity='3-prime', owner='adapter')
        sc.ligation_end(fragment, tail, kind='cohesive',
                        polarity='3-prime', owner='substrate')
    return AdapterLigationGeometry.known(
        'cohesive', sc, statement='Published S2 duplex has opposing 3′ dT tips. '
        'Both local registers are checked against representative dA-tailed genomic ends. '
        'Contact partner identity and occupancy remain unassigned.')


def oligo_state(name):
    seq={'y_f':INDEX1_PRIMER,'y_r':'T'+TRUSEQ_READ1,'universal':P5+TRUSEQ_READ1[4:20],'ntr_f':P5[:20],'ntr_r':P7[:20]}
    sc=Scene()
    if name=='index':sc.strand('index',[Segment('p7',P7),Segment('source_window','CGTGATGT',feature=feature('bl_source_index','sample_index','fixed')),Segment('tail','GACTGGAGTTCAGACGTGT')]);return sc
    if name not in seq:raise ValueError('Actualsourceoligorequired')
    sc.strand(name,[Segment(name,seq[name])],mod5='P' if name=='y_f' else '');return sc


def sequencing_adapter_end():
    """Derive the forked adapter's local end from the published Y-F and Y-R."""
    forward = oligo_state('y_f').strands['y_f'].segs[0].top
    reverse = oligo_state('y_r').strands['y_r'].segs[0].top
    stem_nt = max(n for n in range(1, len(forward)) if forward[:n] == revcomp(reverse[-n-1:-1]))
    sc = Scene()
    sc.strand('Y-F', [Segment('forward stem', forward[:stem_nt]), Segment('forward arm', forward[stem_nt:])],
              mod5='P')
    sc.anneal('Y-R', [Segment('reverse arm', reverse[:-stem_nt-1]),
                      Segment('reverse stem', reverse[-stem_nt-1:-1]), Segment('Y-R terminal dT', reverse[-1:])],
              to='Y-F', pair=('reverse stem', 'forward stem'), unpaired=('reverse arm', 'Y-R terminal dT'))
    sc.ligation_end('Y-R', 'Y-R terminal dT', kind='cohesive', owner='adapter', polarity='3-prime')
    return sc


def sequencing_ligation_geometry(substrate=None):
    sc = sequencing_adapter_end()
    sc.anneal('selected DNA end', [Segment('Contact DNA flank', '[contact DNA]', placeholder=True),
                                    Segment('Selected 3′ dA tail', 'A', inferred=True)],
              to='Y-R', pair=('Selected 3′ dA tail', 'Y-R terminal dT'))
    sc.ligation_end('selected DNA end', 'Selected 3′ dA tail', kind='cohesive',
                    owner='substrate', polarity='3-prime')
    views = (substrate, sc) if substrate is not None else (sc,)
    return AdapterLigationGeometry.known(
        'cohesive', *views, statement='Published Y-F and Y-R form a 12-base stem and a 3′ dT. '
        'The local reference checks pairing to the second A-tailing product. Full contact DNA remains unassigned.')

def split(g,key,x,label,storage=False):
    a=g.product(key+'_used','Source selected production aliquot',K.MOLECULAR,state=x.state);b=g.product(key+'_remainder','Independent source remainder',K.MOLECULAR,state=x.state);g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(a,b));g.mark_terminal(Terminal(b.id,Disposition.STORED if storage else Disposition.UNRESOLVED,'Source explicitly −20Cstored bead aliquots.' if storage else 'Unassigned fraction fate, no implicit discard.'));return a

def end_preparation_views(interval):
    insert = Segment(interval, 'XXXXXXXX', placeholder=True)
    blunt = Scene.duplex([insert], label='Selected blunt duplex')
    tailed = dA_tailed_scene(EndPreparedDuplex(Construct([insert]), five_prime_phosphate=None,
                                             overhang_inferred=True),
                             label='Selected dA-tailed duplex')
    return blunt, tailed

def protocol_graph():
    g=ProtocolGraph('BL-Hi-C — source standard HaeIII/two-stepS2 route',authority=SOURCE,representation='published_instance')
    x=g.input('cells','Source cells; native genomic sequence/unbounded contact partners not assigned',K.MOLECULAR,primary=True)
    x = op(g, 'fix', x, 'Fix chromatin with formaldehyde', S.CROSS_LINKING,
           reagent='§2b prints 278 µl of 37% formaldehyde and 1% final in 1 ml medium; values disagree',
           product='Fixed cellular material with fixation reagents')
    x = op(g, 'fix_quench', x, 'Quench fixation with glycine', S.QUENCHING,
           reagent='§2c prints 894 µl of 2.5 M glycine and 0.2 M final; values disagree',
           product='Quenched fixation mixture containing fixed cellular material')
    x=cleanup(g,'cell_wash',x,'Source300g5min4C/PBSwash2')
    x=cleanup(g,'lysis',x,'Source0.1%SDSlysis/pellet800g twice,1%SDS/pellet3000g,0.1%SDSwash; actual pellet retained')
    x = op(g, 'open', x, 'Incubate the retained pellet in SDS', S.THERMAL_TREATMENT,
           reagent='Supplementary Methods §4a, heated SDS suspension',
           product='SDS-treated nuclear preparation with its companions')
    x = op(g, 'open_quench', x, 'Quench SDS with Triton X-100', S.QUENCHING,
           reagent='Supplementary Methods §4b, water and Triton X-100',
           product='Triton-quenched nuclear preparation for digestion')
    blunt, tailed = end_preparation_views('Genomic fragment')
    x=op(g,'haeiii',x,'SourceHaeIII100U37C2–16h',S.DIGESTION,reagent='SourceHaeIII/buffer',catalyst=True,product='Source blunt genomic fragments plus uncut/crosslinked DNA and enzyme retained',state=blunt)
    x=op(g,'a_tail',x,'INFERRED — opposing 3′ dA ends after Klenow tailing',S.TAILING,reagent='dATP and Klenow exo−, 37 °C for 40 min',catalyst=True,product='Selected3A-tailed genomic ends plus unprocessed blunt DNA and companions',state=tailed,inferred=True)
    bridge=BiotinBridge()
    linker=g.input('s2_bridge','SourceS2 duplex; both 5′ P and internal biotin-dT',
                   K.ADAPTER,state=bridge.scene(),chemical_state=bridge)
    cat=g.input('s2_ligase','Source T4 DNA ligase',K.CATALYST)
    fragment_end = x.state.strands['top'].segs
    linker_end = linker.state.strands['s2_f'].segs
    sealed = Scene()
    sealed.strand('local joined strand', (*fragment_end, *linker_end),
                  label='INFERRED — selected genomic DNA–S2 strand')
    sealed.junction('local joined strand', fragment_end[-1].name, linker_end[0].name,
                    'Fragment 3′ hydroxyl to S2 5′ phosphate')
    y=g.product('ligated','Contact preparation containing a selected local S2 seal',
                K.MOLECULAR,state=sealed,inferred=True)
    s2_geometry = s2_end_geometry(bridge)
    g.react('s2_ligate','Source continuous S2/T4 ligation',S.LIGATION,
            ((x,R.TEMPLATE),(linker,R.STRUCTURAL),(cat,R.CATALYST)),(y,),
            geometry=AdapterLigationGeometry.known(
                s2_geometry.kind, x.state, *s2_geometry.scenes, statement=s2_geometry.statement))
    x=cleanup(g,'postligation_pellet',y,'Source centrifugation and pellet retention',state=y.state)
    x=op(g,'exo',x,'Sourcelambdaexonuclease/ExoI37C1h',S.DIGESTION,reagent='Sourcelambdaexonuclease/ExoI',catalyst=True,product='ContactDNA plus unprocessedDNA and free-linker digestion debris; no debris disappears before extraction')
    x=op(g,'proteinase',x,'SourcePK/SDS55Catleast2h;NaCl68C2h',S.DEPROTEINIZATION,reagent='SourceProteinaseK/SDS/NaCl',catalyst=True,product='DNA and proteolytic fragments/crosslink remnants until physical extraction')
    x=cleanup(g,'partition_pci',x,'Separate and retain the aqueous phase after phenol–chloroform–isoamyl alcohol in the MaXtract tube')
    x=op(g,'precipitation_incubation',x,'Incubate the precipitation mixture at −80 °C for 1 hour',
         S.THERMAL_TREATMENT,reagent='GlycoBlue, sodium acetate and isopropanol added to retained aqueous phase',
         product='Precipitation mixture before centrifugation; recovery and carryover unassigned')
    x=cleanup(g,'extract',x,'Centrifuge, remove the supernatant, wash the DNA pellet twice in 75% ethanol and resuspend in 130 µL EB')
    x=op(g,'shear',x,'SourceCovaris400bptarget',S.FRAGMENTATION,product='Biotin-linker-bearing and untagged genomic fragments; no immediate capture selection')
    beads=g.input('beads','SourceM280streptavidin beads',K.MOLECULAR);beads=cleanup(g,'bead_wash',beads,'SourceB&Wwash2/I-Block45minRT/B&Wwash2')
    block=g.input('salmon_dna','Source1ugSalmonSpermDNA blocking stock; independent DNA remains possible carryover',K.MOLECULAR);b=g.product('blocked','Blocked beads plus blocking DNA; no covalent genomic linkage asserted',K.MOLECULAR);g.react('block','SourceSalmonSpermDNA30minRT',S.BINDING,((beads,R.TEMPLATE),(block,R.STRUCTURAL)),(b,));b=cleanup(g,'block_wash',b,'SourceB&Wwash2 after DNA blocking; recovery/carryover not quantified')
    mix=g.product('capture_mix','BeadboundbiotinDNA and freeDNA/blocker/other companions',K.MOLECULAR);g.react('capture','Source45minRTstreptavidin capture',S.BINDING,((x,R.TEMPLATE),(b,R.STRUCTURAL)),(mix,));x=cleanup(g,'capture_wash',mix,'Source5xSSC/SDSwash,2xB&W,EB; beadassociatedDNA retained, blocker recovery unassigned')
    blunt, tailed = end_preparation_views('Contact DNA fragment')
    x=op(g,'repair',x,'INFERRED — blunt ends after on-bead repair',S.END_REPAIR,reagent='PNK, T4 DNA polymerase and Klenow, 37 °C for 30 min',catalyst=True,product='Selected repaired genomic ends plus possible blockingDNA/enzymes/remnants',state=blunt,inferred=True)
    x=cleanup(g,'repair_wash',x,'Source2xTWB55C2min',state=x.state)
    x=op(g,'second_a',x,'INFERRED — opposing 3′ dA ends after on-bead tailing',S.TAILING,reagent='Klenow exo− and dATP, 37 °C for 30 min',catalyst=True,product='Selected3Aends plus unprocessedDNA/possibleblockingDNA and remnants',state=tailed,inferred=True)
    x=cleanup(g,'a_wash',x,'Source2xTWB/Quickligationbufferwash',state=x.state)
    yf=g.input('y_f','Source5P Y-adapter-F',K.OLIGO,state=oligo_state('y_f'));yr=g.input('y_r','SourceY-adapter-R;5P not asserted',K.OLIGO,state=oligo_state('y_r'));ya=g.product('y_adapter','Source annealed Y adapter with 3′ dT',K.ADAPTER,state=sequencing_adapter_end());temp=g.input('anneal_temperature','SourceTNE/95C2min then programmed cooling',K.CONDITION);g.react('anneal_y','SourceYadapter annealing',S.HYBRIDIZATION,((yf,R.TEMPLATE),(yr,R.STRUCTURAL),(temp,R.CONDITION)),(ya,))
    insert_end, dA = x.state.strands['top'].segs
    y_forward = ya.state.strands['Y-F'].segs
    junction = Scene()
    junction.strand('joined DNA', [insert_end, dA, *y_forward],
                    label='INFERRED — one locally ligated Y-F strand')
    junction.junction('joined DNA', dA.name, y_forward[0].name,
                      'Selected fragment 3′ hydroxyl to Y-F 5′ phosphate')
    junction.note('joined DNA', 'The opposite strand seal and native contact classes remain open.')
    lig=g.input('quick_ligase','SourceQuickDNA ligase',K.CATALYST)
    y=g.product('adapter_ligated','SourceYadaptedselectedDNA plus possible blockerDNA/freeadapters/reagents untilwash',
                K.MOLECULAR,state=junction,inferred=True)
    g.react('y_ligate','SourceQuickligationRT15min',S.LIGATION,((x,R.TEMPLATE),(ya,R.STRUCTURAL),(lig,R.CATALYST)),
            (y,),geometry=sequencing_ligation_geometry(x.state))
    x=cleanup(g,'ligate_wash',y,'Source2xTWB/EB',state=y.state)
    x=split(g,'pcr_allocate',x,'Source60ulEBdivided20ulaliquots;selectone20ul,othersstored−20C',True)
    inputs=[(x,R.TEMPLATE)]
    for name in ('universal','index','ntr_f','ntr_r'):
        primer=g.input('primer_'+name,'Sourcefour-primerQ5 '+name,K.OLIGO,state=oligo_state(name));inputs.append((primer,R.STRUCTURAL))
    cat = g.input('q5', 'Source Q5 Hot Start High-Fidelity polymerase', K.CATALYST)
    inputs.append((cat, R.CATALYST))
    amplified = Scene.duplex([
        Segment('Amplified junction fragment and unassigned primer-derived ends',
                'XXXXXXXX', placeholder=True),
    ], label='Selected duplex within PCR mixture')
    y = g.product('pcr_product', 'Amplified duplexes and reaction companions',
                  K.MOLECULAR, state=amplified)
    g.react('pcr', 'Source four-primer Q5 PCR', S.PCR, inputs, (y,),
            geometry=PCRGeometry.unavailable(
                x.state, reason='The local index-primer register is shown separately. '
                'Native two-strand template assignment and the remaining contacts are unresolved.'))
    # Compare the documented index-primer suffix with the retained Y-F arm.
    index = oligo_state('index').strands['index'].segs
    suffix = index[-1]
    forward = x.state.strands['joined DNA'].segs[-1]
    footprint = revcomp(suffix.top)
    offset = forward.top.index(footprint)
    paired_arm = Segment('Index Primer 1.0 footprint on Y-F', footprint, inferred=True)
    view = Scene()
    view.strand('retained Y-F arm', [
        *([Segment('Y-F upstream flank', forward.top[:offset], inferred=True)] if offset else []),
        paired_arm,
        Segment('Y-F terminal flank', forward.top[offset + len(footprint):], inferred=True),
    ], label='INFERRED — locally retained Y-F arm')
    view.anneal('Index Primer 1.0', index, to='retained Y-F arm',
                pair=(suffix.name, paired_arm.name),
                unpaired=tuple(seg.name for seg in index[:-1]))
    g.annotate(DetailView('pcr', 'INFERRED — local Index Primer 1.0 contact',
                          'Supplementary Methods §§1 and 10 identify the ordered oligos. The '
                          'primer suffix matches the retained Y-F arm. This local view omits '
                          'the other strand and does not assign template occupancy or first copies.', view))
    x=cleanup(g,'remove_dynabeads',y,'SourcePCRproduct transferred withoutDynabeads',state=y.state)
    x=cleanup(g,'ampure_large',x,'Source0.6xAMPure: retainSUPERNATANT/removebeads',state=x.state)
    x=cleanup(g,'ampure_small',x,'Sourceadditional7.5ul/cumulative0.75xAMPure: retainBEADS/removeSUPERNATANT;80%EtOHwash2/elute20ulwater',state=x.state)
    x=measure_library(g,x)
    lib=g.product('library','SourceBL-Hi-C DNAsequencinglibrary; fullstrand/primer/readgeometryunassembled',K.LIBRARY,state=x.state);g.react('identity','Sourcephysicalfinal library',S.GENERIC,((x,R.TEMPLATE),),(lib,),changes_molecule=False)
    g.declare_reviewed_scope(('remove_dynabeads_condition', 'remove_dynabeads',
                              'ampure_large_condition', 'ampure_large',
                              'ampure_small_condition', 'ampure_small', 'identity', lib.id),
                             'Published BL-Hi-C Supplementary Methods §§10–11')
    g.sequence(lib, SequencingPlan(
        acquired_roles=('Read 1', 'Read 2'),
        limitation='The published Methods describe HiSeq X Ten paired-end acquisition. '
                   'The deposited five-million-cell HaeIII/two-step replicate BL01 '
                   '(GSM2465022) names HiSeq 2500 in its instrument field. '
                   'The sample-to-run read mask remains open. The printed eight-base '
                   'index window remains distinct from instrument index cycles.'))
    g.add_source_item(SourceItem('pending','Fixationnumericformulation/fulljunction/end/readgeometry and unreviewed sourcealternatives','PublishedSIp12values internally incompatible aswritten; no silentvolume repair. Sourceone-stepS1/overhangenzymevariants outside selectedHaeIII/two-stepS2 route; privateincomplete.'))
    return g

PAGE_FILE = 'bl-hi-c.html'


def render_page():
    graph = protocol_graph()
    return '\n'.join((
        head('BL-Hi-C'), '<main class="wrap"><h1>BL-Hi-C</h1>',
        '<p><a href="01_chemistry.html">Research notes</a></p>',
        info('Private schematic. ' + 'This depicts the HaeIII and two-step S2 bridge route. Inferred pairing is local to the labeled junction. The source fixation amounts conflict, and terminal sequencing adapters and primer contacts remain open.'),
        workflow_panel(workflow_from_protocol_graph(graph, 'library')),
        '</main>',
    ))


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();a=BiotinBridge();c('InternalbiotinoccupiesactualT',(a.sequence[a.biotin_t],len(a.sequence),len(a.partner())),('T',19,19));a.scene()
    try:BiotinBridge(biotin_t=8);bad=False
    except ValueError:bad=True
    c('BiotinmarkcannotmigrateoffsourceT',bad,True)
    g=protocol_graph();c('Linkerdebrisretaineduntilphysicalextraction',g.steps['proteinase'].inputs[0].material,'exo_product')
    c('BlockerDNAhasindependentphysicalinput',g.steps['block'].inputs[1].material,'salmon_dna')
    c('PCRusesonlyallocatedbeadaliquot',g.steps['pcr'].inputs[0].material,'pcr_allocate_used')
    c('Actualaliquotremainderstored',g.terminals['pcr_allocate_remainder'].disposition,Disposition.STORED)
    c('FirstAMPurestageretainssupernatant','retainSUPERNATANT' in g.steps['ampure_large'].label,True)
    c('Analyticalmaterialdoesnotfeedlibrary',g.steps['identity'].inputs[0].material,'qc_retained')
    c('Unreviewedgeometrypreventspromotion',bool(g.publication_problems()),True)
    src=Source(sources_root()/'bl-hi-c__10.1038+s41467-017-01754-3'/'s41467-017-01754-3_supp_41467_2017_1754_MOESM1_ESM.pdf.txt','get_sources --slugs bl-hi-c__10.1038+s41467-017-01754-3')
    if have(c,src,label='publishedSIoligos'):
        text=src.path.read_text();c('SourceS2fullmodifiedstrand','CGCGATATC/iBIOdT/TATCTGACT' in text,True);c('Sourceindexwindowpreserved','/CGTGATGT/' in text,True)
    c.report()
if __name__=='__main__':selftest()
