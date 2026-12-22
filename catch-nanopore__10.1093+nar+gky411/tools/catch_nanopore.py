"""Source-qualified historical nanopore endpoint on a neutral example."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct,Scene,Segment,Row,protocol_graph_panels
from assembly_geometry import DuplexPartition
from adapter_ligation import AdapterLigationGeometry
from protocol_graph import ProtocolGraph,Disposition,Terminal,SequencingPlan,MaterialKind as K,InputRole as R,StepKind as S,MolecularRelation as M
from protocol_model import Drawing
from protocol_views import SequencingReadout, SourceRead, assemble_page
from page import head,info
PAGE_FILE='catch_nanopore.html'
TITLE='CATCH nanopore — illustrative native-DNA branch (2018)'
SOURCE='Gabrieli et al.2018 doi10.1093/nar/gky411; Methods Cas9 digestion, Separation by PFGE and Nanopore sequencing; Figure1. Source unamplified branch only; the neutral example does not model the human library.'
EXAMPLE='Invented short neutral reference window; not a complete source chromosome, published genomic target, guide design, functional construct or validated library. Flank intervals account for reference bases without predicting detached chromosome topology.'
NATIVE_MEDIAN_BP = 7_424  # Published Results, native E. coli region, across repeated experiments.

def dna(name,bases):return Construct((Segment(name,bases,inferred=True),),name)
def duplex(con):return Scene.duplex(tuple(con),label=con.name)
def limitation(text):return Drawing((Row(chunks=[(text,None,False)]),))

def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE,representation='illustrative_example',example_description=EXAMPLE)
    return build_graph(g)

def build_graph(g):
    target=dna('neutral target','ACGTCAGTACGATCGTGACTACGAGATCTATCGATGACTAGCATCGTACGATGCTAGTCA')
    parent=dna('neutral parent','GCTAGATC'+target.top()+'CTAGTCAG')
    source=g.input('parent','invented reference in gel context',K.MOLECULAR,primary=True,state=duplex(parent),inferred=True,source=EXAMPLE)
    guides=g.input('guides','source guide pair; example sequences and PAMs unassigned',K.OLIGO)
    nuclease=g.input('nuclease','source Cas9 nuclease',K.CATALYST)
    geom=DuplexPartition('parent',parent,(('left',0,8),('target',8,8+len(target)),('right',8+len(target),len(parent))),'Chosen reference boundaries; physical cut offsets, terminal groups and guide recognition remain unassigned.')
    cuts=[g.product(i,'INFERRED — '+i+' reference',K.MOLECULAR,state=duplex(con)) for i,con in geom.products()]
    g.react('cut','INFERRED — source delimitation; chosen reference boundaries',S.DIGESTION,[(source,R.TEMPLATE),(guides,R.STRUCTURAL),(nuclease,R.CATALYST)],cuts,geometry=geom,relations=(M.DUPLEX_PARTITION,))
    proteinase=g.input('proteinase','source post-cleavage proteinase K',K.CATALYST)
    treated=g.product('treated','INFERRED — target after deproteinization',K.MOLECULAR,state=duplex(target),chemical_state=target)
    treated_flanks=[g.product(i+'_treated','INFERRED — '+i+' after deproteinization',K.MOLECULAR,state=duplex(con),chemical_state=con) for i,con in geom.products() if i!='target']
    other_protein=g.product('protein_products','unexpanded protein/reagent products',K.MOLECULAR,state=limitation('Protein digestion products remain unexpanded.'))
    g.react('deproteinize','Remove bound/excess protein from the whole digest before separation',S.DEPROTEINIZATION,[(m,R.TEMPLATE) for m in cuts]+[(proteinase,R.CATALYST)],[treated,*treated_flanks,other_protein])
    g.mark_terminal(Terminal(other_protein.id,Disposition.UNRESOLVED,'Protein/reagent fates remain unexpanded.'))
    selection=g.input('pfge','source PFGE and target-band excision',K.SELECTION)
    band=g.product('band','INFERRED — selected reference',K.MOLECULAR,state=duplex(target),chemical_state=target)
    background=g.product('background','non-selected gel material',K.WASTE)
    g.react('isolate','PFGE and excise target-band branch',S.SELECTION,[(m,R.TEMPLATE) for m in (treated,*treated_flanks)]+[(selection,R.SELECTION)],[band,background],reason='Reference tracking does not predict migration, co-migration, purity or recovery.')
    g.discard(background,'Non-excised gel is physically left behind; complete background removal is not established.')
    agarase = g.input('agarase', 'Source agarase', K.CATALYST)
    melt = g.input('agarose_conditions', 'Source TE washes and low-melting agarose dissolution',
                   K.CONDITION)
    digest = g.product('agarose_digest', 'Reference DNA in the agarose digest',
                       K.MOLECULAR, state=duplex(target), chemical_state=target)
    g.react('digest_agarose', 'Digest the dissolved gel matrix with agarase', S.DIGESTION,
            ((band, R.TEMPLATE), (agarase, R.CATALYST), (melt, R.CONDITION)), (digest,))
    recovery = g.input('recovery', 'Source sodium acetate and isopropanol precipitation',
                       K.SELECTION)
    ethanol = g.input('ethanol_wash', 'Source ethanol pellet wash', K.CONDITION)
    water = g.input('resuspension_water', 'Source RNase-free water', K.CONDITION)
    native = g.product('native', 'INFERRED — recovered native reference',
                       K.MOLECULAR, state=duplex(target), chemical_state=target)
    removed = g.product('recovery_waste', 'Removed precipitation supernatant and pellet wash',
                        K.WASTE)
    g.react('recover', 'Wash the precipitated DNA pellet and recover it in water', S.CLEANUP,
            ((digest, R.TEMPLATE), (recovery, R.SELECTION), (ethanol, R.CONDITION),
             (water, R.CONDITION)), (native, removed))
    g.discard(removed, 'The source discards both liquid fractions. Recovery and purity remain open.')
    return finish_graph(g,native)

def finish_graph(g,native):
    loading_source = 'Published PMC6101500 JATS Methods line 64, Nanopore sequencing, native bacterial DNA.'
    selected = g.product('kit_input_allocation', '125 ng recovered native DNA for the historical kit',
                         K.MOLECULAR, state=native.state)
    rest = g.product('gel_recovery_remainder', 'Untransferred recovered DNA, if any',
                     K.MOLECULAR, state=native.state)
    g.react('allocate_kit_input', 'Select the reported 125 ng from the recovered native DNA',
            S.SPLIT, ((native, R.TEMPLATE),), (selected, rest),
            changes_molecule=False, source=loading_source)
    g.mark_terminal(Terminal(rest.id, Disposition.UNRESOLVED,
                             'The source does not assign an amount or fate to any remainder.'))
    g.declare_reviewed_scope(('allocate_kit_input',), loading_source)
    kit=g.input('kit','source low input expansion pack plus SQK-MAP007 R9',K.ADAPTER)
    unknown=AdapterLigationGeometry.unavailable('The article identifies SQK-MAP007 R9 plus a low input expansion pack. The applicable historical kit instructions and adapter-end geometry remain unresolved.')
    library=g.product('kit_library','historical-kit library boundary',K.LIBRARY,state=limitation('Recovered native DNA → SQK-MAP007 R9 library, both physical ends unassigned.'),inferred=True,source=SOURCE)
    other=g.product('kit_other','unresolved kit products and residual substrates',K.MOLECULAR,state=limitation('Adapter excess, losses and alternative products are unexpanded.'))
    g.react('prepare','Historical kit preparation boundary; source branch is unamplified',S.MAGIC,[(selected,R.TEMPLATE),(kit,R.STRUCTURAL)],[library,other],geometry=unknown,reason='Kit identity and sequencing endpoint are source-established. Historical kit chemistry remains unresolved; no end-prep, ligase, motor or hairpin geometry is inferred.')
    g.mark_terminal(Terminal(other.id,Disposition.UNRESOLVED,'Historical-kit byproducts and complete conversion remain unassigned.'))
    flow_cell = g.input('native_r94_flow_cell', 'Oxford Nanopore R9.4 flow cell', K.CONDITION)
    loaded = g.product('library', 'Native-DNA library loaded onto the R9.4 flow cell',
                       K.LIBRARY, state=library.state)
    g.react('load_native_library', 'Load the native-DNA preparation onto the R9.4 flow cell',
            S.GENERIC, ((library, R.TEMPLATE), (flow_cell, R.CONDITION)),
            (loaded,), changes_molecule=False, source=loading_source)
    g.declare_reviewed_scope((flow_cell.id, 'load_native_library', loaded.id), loading_source)
    g.sequence(loaded,SequencingPlan(
        limitation='The published branch used R9.4 flow cells for 48 h. Both physical library ends, '
                   'the occupied pore-entry contact, and the published native basecalling and '
                   'filtering settings remain unresolved.',
        acquired_roles=('Sequencing output',),read_uses={'Sequencing output':'include'}))
    g.declare_reviewed_scope(('parent','guides','nuclease','cut','proteinase','deproteinize','pfge','isolate','agarase','agarose_conditions','digest_agarose','recovery','ethanol_wash','resuspension_water','recover','kit','prepare','kit_library'),SOURCE+' Example DNA and boundaries are invented; historical kit protocol is deferred, not claimed absent.')
    return g.require_publishable()

def render_page():
    graph = protocol_graph()
    return assemble_page(graph, (
        head(TITLE), '<div class="wrap" data-protocol-complete="true"><h1>'+TITLE+'</h1>',
        '<p class="research-notes"><a href="01_catch_nanopore.html">Research notes</a> · '
        '<a href="#sequencing-readout">Sequencing readout</a></p>',
        info('<a href="https://doi.org/10.1093/nar/gky411">Gabrieli et al. (2018)</a>. '
             'The illustrated library follows the unamplified native-DNA branch.'),
        '<h2>From the selected DNA to the native library</h2>',
        info("INFERRED — the upstream drawing uses neutral reference DNA. The selected native DNA "
             "enters the historical library kit and its product is loaded on an R9.4 flow cell."),
        protocol_graph_panels(graph, first_view=(("kit_library", "band"), ("library", "kit_library"))),
        SequencingReadout(
            "library",
            caption="Final R9.4 library with both physical ends unresolved",
            reads=(SourceRead("Sequencing output", "Variable",
                              "Nanopore reads of native DNA used for mapped coverage", "include"),),
            after_html=f"<p>The native reads had a reported median length of {NATIVE_MEDIAN_BP:,} bp "
                       "across repeated experiments. Figure 2 shows the mapped nanopore coverage in "
                       "the outer ring and independent optical mapping in the inner ring.</p>",
        ),
        '</div>',
    ))

def selftest():
    from checks import Check
    from chemistry_validation import check_graph,Status
    c=Check();c('no contradictory reference claims',[x for x in check_graph(protocol_graph()) if x.status is Status.CONTRADICTORY],[]);c.report()
