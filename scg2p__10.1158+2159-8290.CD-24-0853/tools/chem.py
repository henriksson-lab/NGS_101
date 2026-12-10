from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import (MolecularState, Scene, Segment, Workflow, panel, revcomp,
                      workflow_from_protocol_graph, workflow_panel)
from page import head, info
from seqprimers import read_spec, read_spec_table
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceCoverage,SourceItem,SequencingPlan,Terminal,Disposition

def unknown_scene(label='Unassembled whole molecular product'):
    sc=Scene();sc.strand('unassembled',[Segment('unassembled','[unassembled]',placeholder=True)]);return sc

def add(g,key,label,kind=K.MOLECULAR,role=R.STRUCTURAL,**kw):
    return (g.input(key,label,kind,**kw),role)
def condition(g,key,label):return add(g,key,label,K.CONDITION,R.CONDITION)
def opaque(g,key,label,x,ins=(),kind=S.MAGIC,*,state=None):
    y=g.product(key+'_product',label+'; whole molecular identities/junctions unassembled',K.MOLECULAR,state=state)
    kw={'reason':'Source-positive operation; whole kit composition, substrate context or product geometry unassembled, not publication absence.'} if kind==S.MAGIC else {}
    g.react(key,label,kind,((x,R.TEMPLATE),)+tuple(ins),(y,),**kw);return y
def cleanup(g,key,label,x):
    y=g.product(key+'_kept','Source retained preparation; recovery/carryover unassigned',K.MOLECULAR,state=x.state);w=g.product(key+'_removed','Source workup fraction',K.WASTE)
    g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),condition(g,key+'_condition',label)),(y,w));g.discard(w,'Physical workup, not perfect molecular selectivity.');return y
def aliquot(g,key,label,x,remainder_label='Untransferred source stock; later fate unassigned'):
    y=g.product(key+'_chosen',label,K.MOLECULAR);r=g.product(key+'_remainder',remainder_label,K.MOLECULAR)
    g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(y,r));g.mark_terminal(Terminal(r.id,Disposition.UNRESOLVED,remainder_label));return y
def qc(g,key,label,x):
    a=g.product(key+'_analytical',label,K.MOLECULAR);k=g.product(key+'_kept','Retained production stock',K.MOLECULAR)
    g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(a,k));g.mark_terminal(Terminal(a.id,Disposition.QC,'Analytical aliquot not returned; amount unassigned.'));return k
PAGE_FILE = 'scg2p.html'
TITLE='scG2P: associated-manuscript targeted RNA and DNA co-capture'
AUTHORITY='Associated NIHMS2135808/PMC12874418.1 Methods189–217 and Results97/105. Not verified equivalent to final published body; one original. No modern Tapestri constructor inherited.'
FORWARD_HANDLE='GTACTCGCAGTAGTC'
REVERSE_HANDLE='GTGATACACGACTATGAGCGCTA'
CAPTURE='/5BioTinTEG/'+REVERSE_HANDLE+'/3C6/'
def capture_oligo():
    sc=Scene();sc.strand('capture',[Segment('rna_amplicon_handle_probe',REVERSE_HANDLE)],mod5='BioTinTEG',mod3='C6');return sc
def rna_amplicon():
    """Local primer-bounded interval, excluding outer ends of the reported product."""
    return Scene.duplex(
        [Segment('forward handle', FORWARD_HANDLE),
         Segment('target-specific amplicon', 'N' * 24, placeholder=True),
         Segment('handle_complement', revcomp(REVERSE_HANDLE), inferred=True)],
        label='RNA-derived DNA interval; outer ends and barcode placement open')


def capture_pair(amplicon=None):
    if amplicon is None:
        amplicon = rna_amplicon()
    sc = Scene()
    sc.strand('rna_derived_amplicon', amplicon.strands['top'].segs,
              label='Selected denatured RNA-derived DNA strand')
    sc.anneal('capture', [Segment('rna_amplicon_handle_probe', REVERSE_HANDLE)],
              to='rna_derived_amplicon', pair=('rna_amplicon_handle_probe', 'handle_complement'),
              mod5='BioTinTEG', mod3='C6')
    return sc


def protocol_graph():
    g=ProtocolGraph(TITLE,authority=AUTHORITY,representation='published_instance')
    stock=g.input('cell_stock','Source cells/nuclei in wash buffer already containing1percentBSA,1xDPBS,ProtectorRNaseinhibitor and1mMDTT;1000–3000perul,min35ul; sample unassigned',K.BIOLOGICAL,primary=True,chemical_state={'stock_BSA':'Source1percentBSA co-present in original cell/nucleus wash stock; no new addition','source_analytes':'Cells/nuclei carry RNA and genomicDNA; whole construct unassembled'})
    x=opaque(g,'emulsion_rt','Source first Tapestri v2 encapsulation; lysis and targeted RT50C60min/80C10min',stock,(add(g,'rna_reverse_pool','Source14.6uM RNA reverse-primer pool, each5prime '+REVERSE_HANDLE+' plus target-specific3prime arm; whole pool/orderings unassembled',K.OLIGO),add(g,'ssiv','Source10U/ul SuperScriptIV',K.CATALYST,R.CATALYST),add(g,'rt_nt','Source0.5mM EACH dNTP',K.MOLECULAR,R.NUCLEOTIDES),add(g,'proteinase','Source0.04mg/ml ProteinaseK,added immediately before loading; concurrent proteolysis/RT compatibility not proven here',K.CATALYST,R.CATALYST),condition(g,'rt_buffer','Source DTT/buffer/RNaseinhibitor/1percentNP40 and encapsulation oil; excess oil removal part of compound boundary')))
    x=opaque(g,'second_emulsion','Source second encapsulation,293.8ul BarcodingMasterMixv2 and UVrelease of bead-bound barcoded forward primers; repeated description205/207 is one operation',x,(add(g,'barcoding_stock','Source barcoding master mix, DNA forward0.21uM/reverse2.1uM,RNA forward0.42uM and barcode beads; whole components/barcodes unassembled'),condition(g,'barcoding_oil','Source barcoding oil/excess oil removed')))
    x=opaque(g,'target_pcr','Source targeted PCR:10 cycles72/61C regime then12 cycles72/51C regime; same-emulsion primer/enzyme/nucleotide components retained',x,state=rna_amplicon())
    x=cleanup(g,'break_emulsion','Source15ul extraction agent then cleanup buffer/enzyme37C60min350rpm',x);x=cleanup(g,'ampure1','Source0.72xAMPureXP first cleanup',x);x=cleanup(g,'ampure2','Source0.72xAMPureXP second cleanup',x)
    probe=add(g,'biotin_capture_oligo','Source0.7uM RNA Biotin Oligo; complete modified ordering '+CAPTURE,K.OLIGO,R.STRUCTURAL,state=capture_oligo())
    paired = g.product('capture_hybridize_product',
                       'Mixed amplicons with a representative probe-bound RNA-derived DNA',
                       K.MOLECULAR, state=capture_pair(x.state))
    g.react('capture_hybridize', 'INFERRED — Capture probe pairs to the copied RNA primer handle',
            S.HYBRIDIZATION, ((x, R.TEMPLATE), probe), (paired,))
    x = paired
    bound = g.product('rna_amplicon_bound',
                      'Bead-bound fraction enriched for RNA-derived DNA amplicons',
                      K.MOLECULAR, state=paired.state)
    sup = g.product('dna_amplicon_supernatant',
                    'Supernatant enriched for genomic DNA amplicons', K.MOLECULAR)
    g.react('magnetic_capture','Source M270streptavidin RT30min then magnetic separation; RNA and DNA refer to amplicon origins, not RNA versus DNA polymers',S.AFFINITY_CAPTURE,((x,R.TEMPLATE),add(g,'m270','Source M270streptavidin beads',K.SELECTION,R.SELECTION),condition(g,'capture_buffer','Source printed10MTris-HCl/1mMEDTA/2MNaCl; literal10M retained, concentration not repaired')),(bound,sup))
    sup=cleanup(g,'dna_cleanup','Source0.72xAMPureXP DNA fraction cleanup',sup)
    for label, part, index_label in (
        ('dna', sup, 'Mission Bio kit indexes'),
        ('rna', bound, 'Custom RNA-library index primers'),
    ):
        library_mix = add(g, label+'_library_mix', 'Mission Bio Library Mix', K.CATALYST, R.CATALYST)
        indexes = add(g, label+'_index_stock', index_label, K.OLIGO, R.STRUCTURAL)
        amplified = opaque(g, label+'_index_pcr',
                           'Amplify the entire '+label+'-origin fraction (15 cycles)',
                           part, (library_mix, indexes),
                           state=rna_amplicon() if label == 'rna' else None)
        run_source = 'Associated author manuscript PMC12874418 line 217, Multiplex PCR and sequencing'
        instrument = g.input(label + '_novaseq', 'NovaSeq 6000 at Weill Cornell Medicine Genomics Core',
                             K.CONDITION, source=run_source)
        library = g.product(label + '_library', label + '-origin amplicon library submitted for sequencing',
                            K.LIBRARY, state=amplified.state)
        g.react(label + '_load', 'Submit the ' + label + '-origin library for sequencing', S.GENERIC,
                ((amplified, R.TEMPLATE), (instrument, R.CONDITION)), (library,),
                changes_molecule=False, source=run_source)
        g.declare_reviewed_scope((instrument.id, label + '_load', library.id), run_source)
        g.sequence(library, SequencingPlan(
            acquired_roles=('Read 1', 'Read 2'),
            read_lengths={'Read 1': 150, 'Read 2': 150},
            limitation='Associated author manuscript NovaSeq 6000 paired-end sequencing. '
            'Complete index primers, sample indices and read landing sites remain unassigned.'))
    g.declare_reviewed_scope(
        ('cell_stock', 'rna_reverse_pool', 'ssiv', 'rt_nt', 'proteinase', 'rt_buffer',
         'emulsion_rt', 'barcoding_stock', 'barcoding_oil', 'second_emulsion',
         'target_pcr', 'break_emulsion', 'break_emulsion_condition', 'ampure1',
         'ampure1_condition', 'ampure2', 'ampure2_condition', 'biotin_capture_oligo',
         'capture_hybridize', 'm270', 'capture_buffer', 'magnetic_capture', 'dna_cleanup',
         'dna_cleanup_condition', 'rna_index_pcr', 'rna_index_stock', 'rna_library_mix',
         'dna_index_pcr', 'dna_index_stock', 'dna_library_mix'),
        'Associated author manuscript PMC12874418, Methods: RNA panel design and scG2P RNA+DNA protocol, lines 191–217.')
    g.add_source_item(SourceItem(
        'rna_pair_handling',
        'Associated manuscript, RNA Sequencing Reads Filtering and Patient Samples Data Processing.',
        'Either acquired RNA mate may supply exon–exon junction evidence during computational '
        'counting. This analysis does not select molecules entering the sequencer.',
    ))
    g.cover_source_item(SourceCoverage(
        'rna_pair_handling', 'excluded',
        reason='The rule assigns evidence from sequenced reads to transcript alignments. '
               'It belongs in the sequencing readout and does not change library material.',
    ))
    g.add_source_item(SourceItem('unassembled','Recovered NIHMS workbook establishes targeted panel coordinates and metadata. Exact native custom orders, occupied contacts, historical Tapestri v2 components and full final-version equivalence remain unresolved.','No absence/full-source review.'));return g

def render_page():
    graph = protocol_graph()
    start = graph.materials['ampure2_kept']
    route = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for endpoint, action, explanation in (
        ('capture_hybridize_product', 'Expose and bind the copied RNA handle',
         'The biotin probe pairs to the copied reverse handle within one DNA strand. '
         'The displayed contact and the primer-bounded interval are inferred from the printed handles.'),
        ('rna_amplicon_bound', 'Retain the probe-bound DNA by magnetic capture',
         'The selected fraction is enriched for RNA-derived DNA. The independent supernatant '
         'enriched for genomic DNA goes to its own library.'),
        ('rna_library', 'Amplify the RNA-derived fraction into its sequencing library',
         'The copied target interval is retained. The barcoded forward primers contribute cell '
         'identity before targeted amplification. The individual barcode and study indexing-primer locations '
         'are open in this view.'),
    ):
        route.react(action, graph.materials[endpoint].state.rows(), name=action, note=explanation)

    return "\n".join([
        head("scG2P"), '<main class="wrap"><h1>scG2P</h1>',
        '<p><a href="01_scg2p.html">Research notes</a></p>',
        '<p>scG2P separates RNA-derived and genomic DNA amplicons into two libraries. '
        'The preview follows the RNA-derived fraction of the manuscript cell-line mix.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table((
            read_spec('Read 1', 150, 'RNA-derived target; either mate can support a splice junction', 'include'),
            read_spec('Read 2', 150, 'RNA-derived target; either mate can support a splice junction', 'include'),
        ), 'Paired-end 150 bp on NovaSeq 6000 in the associated manuscript. The paired genomic library '
           'supplies genotype data. Native index acquisitions, cell-barcode register and read landing sites are open.'),
        panel(graph.materials['rna_library'].state.rows(), cls='long',
              caption='INFERRED — retained RNA-derived amplicon interval between the reported handles'),
        '<p>The recovered Supplementary Tables 1 and 3 give panel coordinates. Complete '
        'custom indexing primers and native read contacts remain open.</p>',
        '<h2>From the recovered mixed amplicons to the RNA-derived library</h2>',
        workflow_panel(route),
        '<details><summary>RNA-derived amplicon preparation and capture</summary>',
        info(AUTHORITY), workflow_panel(workflow_from_protocol_graph(graph, 'rna_library')),
        '</details>',
        '<details><summary>Independent genomic DNA library</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'dna_library')),
        '</details></main>',
    ])


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph();c('Two source-origin library endpoints',len(g.sequencing),2)
    c('Second encapsulation recorded once',sum(s.id=='second_emulsion'for s in g.steps.values()),1)
    c('Explicit RT nucleotide contribution',any(p.material=='rt_nt'and p.role==R.NUCLEOTIDES for p in g.steps['emulsion_rt'].inputs),True)
    c('Post-PCR capture operates on mixed DNA products',list(g.steps).index('target_pcr')<list(g.steps).index('magnetic_capture'),True)
    c('Capture pair candidate remains inferred',capture_pair().strands['rna_derived_amplicon'].segs[-1].inferred,True)
    c('Probe scene retains the recovered amplicon strand',
      g.materials['capture_hybridize_product'].state.strands['rna_derived_amplicon'].segs,
      g.materials['ampure2_kept'].state.strands['top'].segs)
    c('Selected RNA library retains the copied reverse handle interval',
      g.materials['rna_library'].state.strands['top'].segs[-1].top, revcomp(REVERSE_HANDLE))
    p=sources_root()/Path(__file__).resolve().parents[1].name/'2159-8290.CD-24-0853_PMC12874418.xml.txt'
    if have(c,Source(p,'https://doi.org/10.1158/2159-8290.CD-24-0853')):
        t=p.read_text()
        for name,seq in [('forward handle',FORWARD_HANDLE),('reverse handle',REVERSE_HANDLE),('whole modified biotin probe',CAPTURE)]:c('Original '+name,seq in t,True)
    c('Private graph remains incomplete',bool(g.publication_problems()),True);c.report()
if __name__=='__main__':selftest()
