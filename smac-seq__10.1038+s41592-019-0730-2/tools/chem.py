"""Source-qualified SMAC-seq operations; private incomplete declaration."""
from dataclasses import dataclass
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from adapter_ligation import AdapterLigationGeometry, reported_adapter_end
from chemdraw import Construct, MolecularState, Scene, Segment, Workflow, panel
from endprep import dA_tailed_scene, repair_and_dA_tail
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceCoverage,SourceItem,SequencingPlan
import nanopore_library as ont
from chemdraw import complement_segments

LSK108 = ont.ligation_adapter('SQK-LSK108')


def adapted_duplex(prepared, genomic, variant):
    """Both dA-tailed strands carry an LSK108 adapter top strand at their 5′ end."""
    top_genomic = list(prepared.strands['top'].segs)
    bottom_genomic = list(prepared.strands['bottom'].segs)
    left = ont.adapter_top_segments(LSK108, prefix='left adapter')
    right = ont.adapter_top_segments(LSK108, prefix='right adapter')
    sc = Scene()
    sc.strand('top', [*left, *top_genomic], mod5=ont.MOTOR_NOT_PUBLISHED,
              label='INFERRED — LSK108 adapter sealed to the genomic 5′ end')
    *_, last_left = left
    sc.anneal('bottom', [*right, *bottom_genomic], to='top',
              pair=(bottom_genomic[0].name, top_genomic[-2].name),
              unpaired=tuple(seg.name for seg in right[:-1]), mod5=ont.MOTOR_NOT_PUBLISHED,
              label='INFERRED — second LSK108 adapter on the opposite strand')
    sc.anneal('left partner', ont.adapter_bottom_segments(LSK108, prefix='left adapter'), to='top',
              pair=ont.adapter_pair_names('left adapter'))
    sc.same_line('bottom', 'left partner', inner_ends=False)
    sc.anneal('right partner', ont.adapter_bottom_segments(LSK108, prefix='right adapter'), to='bottom',
              pair=ont.adapter_pair_names('right adapter'), above=True)
    sc.same_line('top', 'right partner', inner_ends=False)
    sc.junction('top', last_left.name, top_genomic[0].name, 'Adapter dT to genomic 5′ end')
    sc.junction('bottom', right[-1].name, bottom_genomic[0].name, 'Adapter dT to genomic 5′ end')
    if variant == 'human_eco':
        sc.mark('top', genomic[1].name, 'Retained native m6A')
    return sc


AMX_COMPARATOR = 'Oxford Nanopore Technologies US11085078B2, native genomic 1D example and AMX 1D end description'
AMX_REFERENCE_URL = 'https://patents.google.com/patent/US11085078B2/en'

@dataclass(frozen=True)
class SelectedModifiedStrand:
    """Caller-selected modifications, not an accessibility/enzyme predictor."""
    dna:str
    adenine_m6:tuple=()
    cytosine_m5:tuple=()
    inferred:bool=True
    def __post_init__(self):
        if not self.dna or set(self.dna)-set('ACGT'):raise ValueError('Concrete DNA required')
        for positions,base in ((self.adenine_m6,'A'),(self.cytosine_m5,'C')):
            if len(set(positions))!=len(positions) or any(type(i)is not int or not 0<=i<len(self.dna) or self.dna[i]!=base for i in positions):raise ValueError('Explicit unique positions on the correct substrate base required')


def protocol_graph_for(variant='yeast_combined'):
    if variant not in {'yeast_combined','human_eco'}:raise ValueError('Source variant required')
    source = "Shipony et al., Nature Methods version of record, Methods, DOI 10.1038/s41592-019-0730-2"
    g=ProtocolGraph('SMAC-seq '+variant,authority=source,representation='published_instance')
    x=g.input('cells','BY4741 yeast cells' if variant=='yeast_combined' else 'GM12878 human cells',K.BIOLOGICAL,primary=True)
    def op(key,label,kind,reagent,product,*,state=None,inferred=False):
        nonlocal x
        is_enzyme=kind in {S.CHEMICAL_CONVERSION,S.END_REPAIR}
        c=g.input(key+'_conditions',reagent,K.CATALYST if is_enzyme else K.CONDITION);y=g.product(key+'_product',product,K.MOLECULAR,state=state,inferred=inferred)
        kw={'reason':'Actual source component; full molecular geometry unassembled.'} if kind==S.MAGIC else {}
        g.react(key,label,kind,((x,R.TEMPLATE),(c,R.CATALYST if is_enzyme else R.CONDITION)),(y,),**kw);x=y
    def clean(key,label,*,state=None):
        nonlocal x
        c=g.input(key+'_conditions',label,K.CONDITION);y=g.product(key+'_kept','Recovered source preparation; carryover and recovery unquantified',K.MOLECULAR,state=state);w=g.product(key+'_removed','Physical source separated fractions',K.WASTE)
        g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(c,R.CONDITION)),(y,w));g.discard(w,'Source separation; no ideal molecular partition claimed.');x=y
    if variant=='yeast_combined':
        clean('cell_wash','Source pellet/sorbitol wash')
        op('spheroplast','Source yeast spheroplasting30C5min',S.PERMEABILIZATION,'200ul sorbitolbuffer/10mMDTT/0.5mgml100TZymolase','Spheroplast preparation plus cell-wall debris/reagents')
        clean('spheroplast_wash','Source pellet/sorbitol wash')
    else:
        clean('human_cell_wash', 'Wash the GM12878 cells with PBS')
    op('lysis','Source ice-cold nuclei lysis10min',S.PERMEABILIZATION,'Source NP40 nuclei lysis buffer','Nuclei and source lysis mixture')
    if variant == 'human_eco':
        clean('human_lysis_spin', 'Pellet the nuclei after lysis')
        clean('nuclei_wash', 'Resuspend nuclei in cold wash buffer, then pellet them again')
        reaction_buffer = g.input('human_reaction_buffer', 'CutSmart buffer with sucrose',
                                  K.CONDITION, source=source)
        genomic = (
            Segment('Genomic flank toward 5′', 'XXXX', placeholder=True),
            Segment('Illustrative accessible adenine', 'A'),
            Segment('Genomic flank toward 3′', 'XXXX', placeholder=True),
        )
        nucleus_view = Scene.duplex(genomic, label='Native GM12878 chromatin interval')
        ready = g.product('human_reaction_nuclei', 'Washed nuclei resuspended for EcoGII treatment',
                          K.MOLECULAR, state=nucleus_view)
        g.react('resuspend_human_nuclei', 'Resuspend washed nuclei in reaction buffer',
                S.GENERIC, ((x, R.TEMPLATE), (reaction_buffer, R.CONDITION)), (ready,),
                changes_molecule=False, source=source)
        x = ready
    else:
        clean('nuclei_wash','Source nuclei pelleting/wash then resuspension in source reactionbuffer')
    if variant=='yeast_combined':
        genomic = (Segment('Native genomic duplex interval', 'XXXX', placeholder=True),)
        op('gc_a','Source initial M.CviPI/EcoGII exposure30C7.5min',S.CHEMICAL_CONVERSION,'200U M.CviPI plus200U EcoGII/SAM0.6mM/sucrose300mM','Chromatin with possible source5mC/m6A addition; original DNA/native modifications and reagents retained; no complete marking asserted')
        op('replenish','Source replenishment30C7.5min',S.CHEMICAL_CONVERSION,'128pmolSAM and another100U of enzymes; division between enzymes unassigned','Further exposed chromatin plus original/replenished enzymes and reaction remnants')
        op('cpg','Source subsequent M.SssI30C7.5min',S.CHEMICAL_CONVERSION,'60U M.SssI/128pmolSAM/10mMMgCl2','Combinedm6A/5mC source preparation; existing marks retained, no base-coordinate assignment or replacement')
        op('stop','Source equal-volume stop-buffer addition',S.QUENCHING,'20mMTrisHClpH8.5/600mMNaCl/1percentSDS/10mMEDTA stock','Stopped source preparation; no physical fragment loss or conversion to reported base')
    else:
        marked = (genomic[0], Segment(genomic[1].name, 'A', note='Physical N6-methyladenine'), genomic[2])
        labelled = Scene.duplex(marked, label='Illustrative EcoGII-marked native interval')
        labelled.mark('top', marked[1].name, 'm6A: EcoGII mark at an illustrative accessible A')
        genomic = marked
        op('a_only', 'Label accessible adenines in native GM12878 chromatin', S.CHEMICAL_CONVERSION,
           'Source EcoGII and SAM in CutSmart and sucrose',
           'EcoGII-exposed chromatin with possible m6A additions and endogenous cytosine marks',
           state=labelled)
        op('stop', 'Stop the marking reaction with SDS', S.QUENCHING, 'Source 0.2% SDS',
           'Stopped preparation retaining DNA, modifications and reaction remnants', state=x.state)
    recovered_native = Scene.duplex(genomic, label='Recovered native genomic DNA')
    if variant == 'human_eco':
        recovered_native.mark('top', genomic[1].name, 'Retained m6A')
    clean('hmw', 'Recover HMW DNA with MagAttract kit 67563',
          state=recovered_native)
    native = Construct(x.state.strands['top'].segs, name='SMAC-seq genomic DNA')
    prepared = dA_tailed_scene(repair_and_dA_tail(native, inferred=True),
                               label='INFERRED historical SQK-LSK108 end-prepared duplex')
    if variant == 'human_eco':
        prepared.mark('top', genomic[1].name, 'Retained m6A')
    op('kit_end_prep','INFERRED — end repair and 3′ dA tailing for historical SQK-LSK108',
       S.END_REPAIR,'historical ONT kit end-prep reference; exact genomic guide revision unassigned',
       'Representative ligation-ready native DNA; interior modification identities remain native',
       state=prepared,inferred=True)
    guide = "SQK-LSK108 control guide CDE_9001_v108_revV_18Oct2016, pp. 3–4"
    end_prep_beads = g.input("kit_end_prep_beads", "AMPure XP beads in the Lambda control",
                            K.SELECTION, inferred=True, source=guide)
    recovered_ends = g.product("kit_end_prep_eluate", "Recovered end-prepared DNA in the control route",
                               K.MOLECULAR, state=x.state, inferred=True)
    end_prep_removed = g.product("kit_end_prep_removed", "Removed end-preparation workup fractions",
                                  K.WASTE)
    g.react("kit_end_prep_cleanup", "INFERRED — purify end-prepared DNA and transfer the eluate",
            S.CLEANUP, ((x, R.TEMPLATE), (end_prep_beads, R.SELECTION)),
            (recovered_ends, end_prep_removed), changes_molecule=False, source=guide)
    g.discard(end_prep_removed, "Separated fractions in the Lambda control workup.")
    g.declare_reviewed_scope(("kit_end_prep_beads", "kit_end_prep_cleanup"), guide)
    x = recovered_ends
    amx = reported_adapter_end(
        'Same-kit AMX 1D reference', kind='cohesive', polarity='3-prime',
        terminal_sequence='T', inferred=True,
        statement='The named kit has a documented AMX dT end that can pair with this dA-tailed duplex.',
    )
    stock, = amx.scenes
    donor, = stock.overhangs
    recipient = next(end for end in x.state.overhangs if end.strand == 'top')
    adapter = g.input("kit_adapter", "Reference ONT Adapter Mix 1D", K.ADAPTER,
                      state=stock, source=AMX_COMPARATOR, inferred=True)
    ligase = g.input("kit_ligase", "Reference Blunt/TA Ligation Master Mix", K.CATALYST,
                     source=guide, inferred=True)
    adapted_state = adapted_duplex(x.state, genomic, variant)
    adapted = g.product("kit_product", "Inferred adapter-bearing native genomic DNA",
                        K.MOLECULAR, state=adapted_state, inferred=True, source=guide)
    g.react("kit", "INFERRED — attach the SQK-LSK108 adapter", S.LIGATION,
            ((x, R.TEMPLATE), (adapter, R.STRUCTURAL), (ligase, R.CATALYST)),
            (adapted,), geometry=AdapterLigationGeometry.known(
                'cohesive', x.state, stock, contact_pairs=((donor, recipient),),
                statement='INFERRED — same-kit AMX dT is compatible with either represented DNA dA '
                          'end. This local reference does not assign an occupied native junction.'),
            source=guide + '; ' + AMX_COMPARATOR)
    x = adapted
    beads = g.input('kit_recovery_beads', 'Reference AMPure XP beads', K.SELECTION,
                    inferred=True, source=guide)
    bound = g.product('kit_recovery_bound', 'Adapter-bearing DNA retained on reference cleanup beads',
                      K.MOLECULAR, state=adapted.state, inferred=True)
    excluded = g.product('kit_recovery_excluded', 'Separated prewash supernatant', K.WASTE)
    g.react('kit_recovery_bind', 'INFERRED — bind adapted DNA and remove the supernatant', S.CLEANUP,
            ((x, R.TEMPLATE), (beads, R.SELECTION)), (bound, excluded), source=guide)
    g.discard(excluded, 'Separated in the same-kit control procedure.')
    wash = g.input('kit_abb', 'Reference ABB buffer for two washes', K.CONDITION,
                   inferred=True, source=guide)
    washed = g.product('kit_washed', 'Washed bead fraction retaining adapted DNA', K.MOLECULAR,
                       state=bound.state, inferred=True)
    washes = g.product('kit_wash_removed', 'Separated ABB wash fractions', K.WASTE)
    g.react('kit_recovery_wash', 'INFERRED — wash the retained beads twice with ABB', S.CLEANUP,
            ((bound, R.TEMPLATE), (wash, R.CONDITION)), (washed, washes), source=guide)
    g.discard(washes, 'Outside the retained reference bead fraction.')
    eluent = g.input('kit_elb', 'Reference ELB elution buffer', K.CONDITION,
                     inferred=True, source=guide)
    lib = g.product('library', 'Recovered native DNA library; full adapter geometry open', K.LIBRARY,
                    state=washed.state, inferred=True)
    spent = g.product('kit_recovery_spent', 'Reference bead pellet after library elution', K.WASTE)
    g.react('kit_recovery_elute', 'INFERRED — recover the clear ELB eluate for sequencing', S.CLEANUP,
            ((washed, R.TEMPLATE), (eluent, R.CONDITION)), (lib, spent), source=guide)
    g.discard(spent, 'Separated bead pellet outside the eluate.')
    g.declare_reviewed_scope(('kit_recovery_beads', 'kit_recovery_bind', 'kit_abb',
                              'kit_recovery_wash', 'kit_elb', 'kit_recovery_elute', 'library'), guide)
    acquisition = source + ", Nanopore sequencing"
    flowcell = g.input('minion_flowcell', 'MinION R9.4 flowcell', K.CONDITION,
                       source=acquisition)
    loading = g.product('minion_library', 'Recovered native DNA library submitted to MinION',
                        K.LIBRARY, state=lib.state, inferred=lib.inferred)
    g.react('load_minion', 'Submit recovered native DNA to MinION acquisition', S.GENERIC,
            ((lib, R.TEMPLATE), (flowcell, R.CONDITION)), (loading,),
            changes_molecule=False, source=acquisition)
    g.declare_reviewed_scope(('minion_flowcell', 'load_minion', 'minion_library'), acquisition)
    lib = loading
    if variant == 'yeast_combined':
        interpretation = ('Basecall with Albacore 2.3.3, align the nanopore signal to sacCer3 '
                          'with Tombo 1.3, and call base modifications with its de novo model.')
    else:
        interpretation = ('A native GM12878 read supplies genomic sequence and modification signal. '
                          'The study uses EcoGII-associated m6A to profile accessibility and reports '
                          'endogenous CpG methylation from the same dataset. The human reference build '
                          'and occupied adapter junction remain unassigned.')
    g.sequence(lib, SequencingPlan(
        acquired_roles=('Read 1',),
        read_uses={'Read 1': interpretation},
        limitation=('R9.4 MinION native DNA acquisition with a variable-length read. '
                    + ('Published Supplementary Table 1 reports a mean read length of '
                       '5,106 bases for the GM12878 dataset.' if variant == 'human_eco' else
                       'The Tombo and Albacore stages interpret the signal computationally.')),
    ))
    if variant == 'yeast_combined':
        g.declare_reviewed_scope(
            ('cells', 'cell_wash_conditions', 'cell_wash', 'spheroplast_conditions',
             'spheroplast', 'spheroplast_wash_conditions', 'spheroplast_wash',
             'lysis_conditions', 'lysis', 'nuclei_wash_conditions', 'nuclei_wash',
             'gc_a_conditions', 'gc_a', 'replenish_conditions', 'replenish',
             'cpg_conditions', 'cpg', 'stop_conditions', 'stop'),
            'PMC7968351 Methods, yeast SMAC-seq, JATS lines 140–146; cell preparation, '
            'separate treatment additions and stop. Molecular occupancy remains open.')
    else:
        g.declare_reviewed_scope(
            ('cells', 'human_cell_wash_conditions', 'human_cell_wash', 'lysis_conditions', 'lysis',
             'human_lysis_spin_conditions', 'human_lysis_spin', 'nuclei_wash_conditions', 'nuclei_wash',
             'human_reaction_buffer', 'resuspend_human_nuclei',
             'a_only_conditions', 'a_only', 'stop_conditions', 'stop'),
            source + ', GM12878 experiments; native human preparation.')
    g.declare_reviewed_scope(('hmw_conditions', 'hmw', 'kit'),
        source + ', High molecular weight DNA isolation and Nanopore sequencing; '
        'named MagAttract and SQK-LSK108 preparation boundaries.')
    g.declare_reviewed_scope(
        ('kit_end_prep_conditions', 'kit_end_prep', 'kit_adapter', 'kit_ligase'),
        guide + '; read as a same-kit comparison for end preparation and AMX addition. '
        'The exact native genomic procedure remains unresolved.')
    g.add_source_item(SourceItem(
        'native_hmw_and_ligation_sources', 'Applied MagAttract extraction and SQK-LSK108 genomic library guide',
        'The study names MagAttract 67563. QIAGEN HB-1523-005 (October 2017) describes distinct '
        'pretreatments, without identifying the treatment used for the stopped nuclei. The vendor '
        'genomic SQK-LSK108 guide and occupied AMX ligation junction remain unresolved.'))
    g.cover_source_item(SourceCoverage(
        'native_hmw_and_ligation_sources', 'modelled', 'minion_library',
        reason='Reviewed 2026-12-21: Methods (PMC7968351 lines 150 and 168) isolate HMW DNA with '
               'MagAttract 67563 and build libraries with SQK-LSK108 "following the manufacturer’s '
               'instructions". The MagAttract handbook HB-1523-005 pretreatment choice does not change '
               'the recovered native duplex drawn here. Under the 2026-12-20 vendor-chemistry rule the '
               'ONT ligation chemistry needs no exact genomic-guide revision: the same-kit SQK-LSK108 '
               'guide CDE_9001_v108_revV gives end-prep and AMX ligation, and the adapter strands are '
               'drawn as inferred from ONT Dorado LSK109 templates (R9 generation). The motor protein, '
               'leader and the partner strand 3′ continuation are not published by ONT and stay labelled.'))
    return g

def protocol_graph():
    return protocol_graph_for('human_eco')
PAGE_FILE = 'smac-seq.html'


def render_page():
    from chemdraw import workflow_from_protocol_graph, workflow_panel
    from page import head, info
    from protocol_views import assemble_page
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph().require_publishable()
    states = graph.materials
    plan = graph.sequencing['minion_library']
    marking = Workflow(MolecularState('Native GM12878 chromatin interval before marking',
                                      tuple(states['human_reaction_nuclei'].state.rows())),
                       track_graph=False)
    marking.react('Mark accessible chromatin adenines with EcoGII',
                  states['a_only_product'].state.rows(), name='Illustrative m6A-marked DNA')
    marking.react('Recover the marked native duplex',
                  states['hmw_kept'].state.rows(), name='Isolated high-molecular-weight DNA')
    marking.react('Prepare the ends for adapter ligation',
                  states['kit_end_prep_product'].state.rows(), name='INFERRED — dA-tailed native DNA')
    start = states['kit_end_prep_eluate']
    route = Workflow(MolecularState('End-prepared, m6A-marked native GM12878 DNA',
                                    tuple(start.state.rows())), track_graph=False)
    route.react('INFERRED — ligate the SQK-LSK108 adapter to both dA-tailed ends',
                states['kit_product'].state.rows(), name='INFERRED — motor adapter on each strand',
                note='Each adapter dT pairs with a genomic dA and seals to the genomic 5′ end. The '
                     'motor-bearing adapter leads its strand into the pore; the m6A mark is retained.')
    route.react('Recover the adapted DNA for loading',
                states['minion_library'].state.rows(), name='Native DNA library loaded on MinION',
                note='No amplification: the native m6A and endogenous 5mC reach the pore.')
    return assemble_page(graph, (
        head('SMAC-seq native human DNA library'),
        '<main class="wrap" data-protocol-complete="true"><h1>SMAC-seq native human DNA library</h1>',
        '<p>SMAC-seq marks accessible chromatin adenines with the EcoGII methyltransferase, then reads '
        'the native, unamplified DNA on a nanopore so that accessibility and endogenous CpG '
        'methylation are measured on the same single molecule. '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        '<p><a href="https://doi.org/10.1038/s41592-019-0730-2">Shipony et al. 2020, Nature Methods</a></p>',
        info('INFERRED — the study names SQK-LSK108. Its adapter strands are drawn from ONT read-trimming '
             'templates for the R9 ligation adapter; ONT does not publish the motor protein or leader.'),
        '<details><summary>Chromatin marking, DNA recovery and end preparation</summary>',
        workflow_panel(marking), '</details>',
        '<h2>From end-prepared native DNA to the nanopore library</h2>',
        workflow_panel(route),
        '<section id="sequencing-readout" class="sequencing-run"><h2>Sequencing readout</h2>',
        panel(states['minion_library'].state.rows(),
              caption='INFERRED — adapted native DNA. The marked adenine reports accessibility; '
                      'endogenous CpG methylation is called from the same signal.'),
        read_spec_table((read_spec('Sequencing output', 'Variable', 'Genomic sequence '
                                   'and native modification signal from one strand', 'include'),),
                        plan.limitation),
        info(plan.read_uses['Read 1']),
        '</section>',
        '<details><summary>Full GM12878 preparation and same-kit reference</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'minion_library')),
        info(f'<a href="{AMX_REFERENCE_URL}">Same-kit AMX terminal contact source</a>.'),
        '</details>',
        '<details><summary>GM12878 archive</summary>',
        '<p>The <a href="https://zoharshiponh.s3.amazonaws.com/NMETH_2020/index.html">'
        'author index</a> names the human archive 2019_05_18_GM12878.tar.gz. The linked SRA '
        'BioProject records are labelled as yeast.</p>',
        '</details>', '<p class="research-notes"><a href="01_chem.html">Research notes</a></p></main>',
    ))


def selftest():
    from checks import Check
    c=Check();r=SelectedModifiedStrand('ACGATC',(0,3),(1,5));c('Modifications preserve DNA letters',r.dna,'ACGATC');c('Inference default retained',r.inferred,True)
    for args in [('AC',(1,),()),('AC',(),(0,)),('AC',(0,0),())]:
        try:SelectedModifiedStrand(*args);bad=False
        except ValueError:bad=True
        c('Wrong substrate or duplicate coordinate rejected '+str(args),bad,True)
    a=protocol_graph_for('yeast_combined');b=protocol_graph();c('Source replenishment feeds subsequent methyltransferase',a.steps['cpg'].inputs[0].material,'replenish_product');c('Human route has no imposed CpG treatment','cpg' in b.steps,False);c('Nuclei not amplified for native readout',any(s.kind==S.PCR for s in b.steps.values()),False);c('Human route is publishable',b.publication_problems(),[])
    c('Human route carries the native interval from labeling to basecalling input',
      b.materials['minion_library'].state.strands['top'].segs[4],
      b.materials['a_only_product'].state.strands['top'].segs[1])
    c('Same-kit candidate AMX end matches the DNA overhang',
      b.steps['kit'].geometry.cohesive_end_compatibility(), True)
    c.report()
if __name__=='__main__':selftest()
