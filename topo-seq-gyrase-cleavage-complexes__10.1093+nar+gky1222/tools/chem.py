"""Private source-owned Topo-seq; publishedmain+correction+FigS1, threeoriginals."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import (
    MolecularState, Scene, Segment, Workflow, complement_segments, panel,
    workflow_from_protocol_graph, workflow_panel,
)
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition
from adapter_ligation import AdapterLigationGeometry
from page import head, info

PAGE_FILE = "topo-seq.html"
ARTICLE = "https://doi.org/10.1093/nar/gky1222"
SOURCE = "Published Topo-Seq Methods and Supplementary Figure S1C–F"


def selected_fragment(*, tailed=False, copied=False, annealed=False, ligated=False):
    """Represent the strand class with a free 5′ end in Figure S1C–E."""
    insert = Segment("Selected genomic DNA", "N" * 10, placeholder=True)
    tail = Segment("G tail", "G", placeholder=True)
    adapter1 = Segment("Adapter 1 flank", "N" * 5, placeholder=True)
    adapter2 = Segment("Adapter 2", "N" * 6, placeholder=True)
    top = ([adapter2] if ligated else []) + [insert] + ([tail] if tailed else [])
    scene = Scene()
    scene.strand("fragment", top, label="Original strand", mod5="" if ligated else "free")
    scene.mark("fragment", insert.name, "Genomic interval, length open")
    if tailed:
        scene.mark("fragment", tail.name, "G tail, length open")
    if copied:
        bottom = [adapter1, *complement_segments(top)]
        scene.anneal("copy", bottom, to="fragment", pair=(insert.name + "'", insert.name),
                     label="Adapter 1 and complementary copy", unpaired=(adapter1.name,))
    elif annealed:
        bottom = [adapter1, *complement_segments([tail])]
        scene.anneal("primer", bottom, to="fragment", pair=(tail.name + "'", tail.name),
                     label="Adapter 1 C tract", unpaired=(adapter1.name,))
    if copied and not ligated:
        scene.ligation_end("fragment", insert.name, kind="blunt", polarity="5-prime",
                           owner="substrate", text="Free blunt end")
    if ligated:
        scene.junction("fragment", adapter2.name, insert.name, "Adapter 2 entry side in Fig. S1E")
    return scene
class B:
    def __init__(self,title,authority,start):
        self.g=ProtocolGraph(title,authority=authority,representation='published_instance');self.x=self.g.input('source',start,K.MOLECULAR,primary=True)
    def stock(self,key,label,kind=K.CATALYST,role=R.CATALYST,**kw):return(self.g.input(key,label,kind,**kw),role)
    def cond(self,key,label):return self.stock(key,label,K.CONDITION,R.CONDITION)
    def op(self,key,label,kind,inputs=(),geometry=None,product='Source copresent reaction mixture; incomplete/unreacted classes and carryover unassigned', *, state=None):
        y=self.g.product(key+'_product',product,K.MOLECULAR,state=state);kw={}
        if kind==S.MAGIC:kw['reason']='Positive source operation; historical component formulation/whole molecular products unassembled, not source absence.'
        if kind==S.GENERIC:kw['changes_molecule']=False
        if geometry is not None:kw['geometry']=geometry
        self.g.react(key,label,kind,((self.x,R.TEMPLATE),)+tuple(inputs),(y,),**kw);self.x=y;return y
    def split(self,key,label,branches):
        yy=tuple(self.g.product(key+'_'+name,txt,K.MOLECULAR,state=self.x.state)for name,txt,disp in branches);self.g.react(key,label,S.SPLIT,((self.x,R.TEMPLATE),),yy)
        for y,(_,txt,disp)in zip(yy,branches):
            if disp is not None:self.g.mark_terminal(Terminal(y.id,disp,txt))
        self.x=yy[0];return yy
    def clean(self,key,label):
        y=self.g.product(key+'_kept','Source retained physical fraction; recovery/carryover unassigned',K.MOLECULAR);w=self.g.product(key+'_waste','Actual separated wash/workup fraction',K.WASTE);self.g.react(key,label,S.CLEANUP,((self.x,R.TEMPLATE),self.cond(key+'_condition',label)),(y,w));self.g.discard(w,'Source separated workup; no perfect specificity/yield.');self.x=y
    def capture(self,key,label,inputs):
        y=self.g.product(key+'_bound','Source bead/membrane bound mixture; purity unassigned',K.MOLECULAR);u=self.g.product(key+'_unbound','Unretained physical capture fraction',K.MOLECULAR);self.g.react(key,label,S.AFFINITY_CAPTURE,((self.x,R.TEMPLATE),)+tuple(inputs),(y,u));self.g.mark_terminal(Terminal(u.id,Disposition.UNRESOLVED,'No later recovery assigned.'));self.x=y
    def finish(self,limitation):
        self.split('loading_split','Source library aliquot for loading/pooling; amounts unassembled',[('aliquot','Selected library loading aliquot',None),('remainder','Untransferred library stock',Disposition.UNRESOLVED)])
        library = self.g.product(
            'library', 'Selected sequencing library aliquot', K.LIBRARY, state=self.x.state,
        )
        self.g.react('loading_boundary', 'Select source sequencing aliquot', S.GENERIC,
                     ((self.x, R.TEMPLATE),), (library,), changes_molecule=False)
        self.g.sequence(library, SequencingPlan(
            acquired_roles=('Read 1', 'Read 2'),
            read_lengths={'Read 1': 150, 'Read 2': 150},
            read_uses={
                'Read 1': 'Genomic fragment sequence for alignment.',
                'Read 2': 'Sequence from the other end of the paired-end fragment.',
            },
            limitation=limitation,
        ))
        self.g.add_source_item(SourceItem(
            'pending', 'Whole molecular products, historical kit internals and read landing',
            'Selected bounded source review.',
        ))
        return self.g

def blunt_adapter_end():
    adapter = Segment("Adapter 2 duplex", "N" * 6, placeholder=True)
    scene = Scene.duplex([adapter], label="Adapter 2")
    scene.ligation_end("top", adapter.name, kind="blunt", polarity="3-prime",
                       owner="adapter", text="Blunt adapter end")
    return scene
def protocol_graph():
    b=B('Topo-seq gyrase cleavage complexes','PublishedPMC6379681main70–78/50,128; FigS1originalp2. Actualgky1312correctionchangesref98only. Historicalkitwholeoligosunassembled.','Source100mlmidlogGyrA-SPAEcoli culture, notgenericnoncovalentChIP');g=b.g
    b.split('culture_split','Sourcebisection into treated/control',[('treated','Source50mldrugtreatedhalf',None),('untreated','Sourceuntreatedhalf; subsequentcontrolpreparationnotassembled',Disposition.UNRESOLVED)])
    b.op('trap','Sourceciprofloxacin/oxolinicacid/microcinB17 sourcechoiceunassigned15min37C',S.CHEMICAL_CONVERSION,(b.cond('poison','Sourcepoisonstock; sourceallowedconcentrationsinnotes, cohortunassigned'),),product='Sourcepoison-stabilizedgyrasecomplexes plusother/untrappedcellularDNA; noquantitativeperfecttrapping')
    b.clean('wash_cells','Source4500g10C/TESwashrepeatedtwice/resuspend1mlTESS')
    b.op('rna_digest','SourceRNaseAinTESS/proteaseinhibitors',S.DIGESTION,(b.stock('rnase','SourceRNaseA'),b.cond('tess','Source10mMTris7.5/1mMEDTA/250mMNaCl/.02percentSDS/.2percentTween20/proteaseinhibitors')))
    b.op('sonicate','Source200–700bpSONOPULS24x10son20soff65percentpower',S.FRAGMENTATION,(b.cond('sonicator','SourceSONOPULSHD3100'),))
    # Source names100ulmocklysate aftersonication, but positionrelativeTESdilution isunassigned.
    b.split('mock_split','Source100ulsonicatedlysate mock; relationtofollowingTESdilutionunassigned',[('production','Remainingcapturelysate; volumeunassigned',None),('mock','Source100ulmockaliquot, independentdeproteinization/extractionbelow',None)])
    production=b.x;mock=g.materials['mock_split_mock'];b.x=mock
    b.op('mock_pk','Source mockdeproteinizedasabove; exactreplicateamountunassembled',S.DEPROTEINIZATION,(b.stock('mock_proteinase','SourceProteinaseKmockreaction'),))
    b.clean('mock_extract','Sourcephenolchloroform/ethanolmockextraction');g.mark_terminal(Terminal(b.x.id,Disposition.UNRESOLVED,'ActualmockDNAcontrol retained; completesequencedmocklibraryunassembled.'));b.x=production
    b.op('dilute','Sourceaddition1mlTES',S.GENERIC,(b.cond('tes_dilution','SourceTES'),))
    b.capture('flag','Source100ulantiFLAGM2affinitygel1.5–2hRTmixing',(b.stock('flag_resin','SourceantiFLAGM2gel',K.SELECTION,R.SELECTION),))
    b.clean('wash_flag','Source2x1mlTESS/1x1mlTES/1x1mlTEretaingel')
    b.op('proteinase','Sourcebringgelto200ulTES/PK.5mgml55C≥3h',S.DEPROTEINIZATION,(b.stock('pk','SourceProteinaseK'),b.cond('pk_buffer','SourceTESproteolysisconditions')))
    sup=g.product('proteinase_supernatant','Sourcecollectedsupernatant',K.MOLECULAR);res=g.product('proteinase_pellet','Source2000g2minresidualgel/pellet',K.MOLECULAR);g.react('clarify','Source2000g2minRT; collectsupernatant',S.CLEANUP,((b.x,R.TEMPLATE),b.cond('centrifuge','Sourcecentrifugation')),(sup,res));g.mark_terminal(Terminal(res.id,Disposition.UNRESOLVED,'Residualgelnotassumedperfectlydepleted'));b.x=sup
    b.clean('extract','Sourcephenol/chloroformextractionandethanolprecipitation')
    b.op('melt','Separate the extracted strands',S.THERMAL_TREATMENT,
         (b.cond('melt_conditions','Reported Accel-NGS denaturation'),),
         product='Selected strand with a free 5′ end, alongside free and peptide-linked strands',
         state=selected_fragment())
    st=g.input('library_preparation','One sourcehistoricalAccelNGS1Spreparedreactionstocks, fullallocation/compositionunassembled',K.MOLECULAR)
    td=g.product('tdt','SourceTdTcatalystcomponent',K.CATALYST);dg=g.product('dgtp','SourceGtailingnucleotidecomponent; amountunassembled',K.MOLECULAR);kl=g.product('klenow','SourceKlenowcomponent',K.CATALYST);nts=g.product('extension_nt','Sourceextensionnucleotidecomponent, historicalsupplyunassembled',K.MOLECULAR);a1=g.product('adapter1','SourceAdapter1oligoChybridizingcomponent, wholeordering/tail-lengthunassembled',K.OLIGO);a2=g.product('adapter2','SourceAdapter2dsbluntcomponent, wholeorderingunassembled',K.ADAPTER,state=blunt_adapter_end());lig=g.product('ligase','SourceAdapter2ligationcatalystcomponent, identityunassembled',K.CATALYST)
    g.react('kit_components','Representonesourcepreparedkitboundary, notnewindependentstocks',S.GENERIC,((st,R.TEMPLATE),),(td,dg,kl,nts,a1,a2,lig),changes_molecule=False)
    b.op('g_tail','Add G at the free 3′ end',S.TAILING,((td,R.CATALYST),(dg,R.STRUCTURAL)),
         product='Selected G-tailed DNA',state=selected_fragment(tailed=True))
    annealed = b.op('anneal1','The Adapter 1 C tract pairs with the G tail',S.HYBRIDIZATION,
                    ((a1,R.STRUCTURAL),),product='Selected Adapter 1 contact',
                    state=selected_fragment(tailed=True, annealed=True))
    t=g.product('retained_template','Same-tube G-tailed DNA template component',K.MOLECULAR,state=annealed.state);p=g.product('retained_adapter1','Same-tube Adapter 1 component',K.OLIGO);g.react('annealed_components','Track the components of the annealed state',S.GENERIC,((b.x,R.TEMPLATE),),(t,p),changes_molecule=False);b.x=t
    filled = b.op('fill','Extension copies the selected strand toward its free 5′ end',
                  S.EXTENSION,((p,R.STRUCTURAL),(kl,R.CATALYST),(nts,R.NUCLEOTIDES)),
                  product='Selected duplex with a free blunt end',
                  state=selected_fragment(tailed=True, copied=True))
    joined = b.op('ligate2','Adapter 2 joins the free blunt end',S.LIGATION,
                  ((a2,R.STRUCTURAL),(lig,R.CATALYST)),
                  AdapterLigationGeometry.known(
                      'blunt',blunt_adapter_end(),filled.state,
                      statement='Figure S1D shows a free blunt end. Peptide-blocked chains remain physically present.'),
                  product='Selected dual-adapter precursor',
                  state=selected_fragment(tailed=True, copied=True, ligated=True))
    b.op('kit_finish','Historical Accel-NGS finish and library recovery',S.MAGIC,
         (b.stock('finish_stock','Historical kit finishing stocks',K.MOLECULAR,R.STRUCTURAL),),
         product='Library with selected precursor regions represented',state=joined.state)
    graph = b.finish("The Methods report paired-end 150 bp on NextSeq. Figure S1E shows entry "
                     "from the Adapter 2 side. Exact sequencing-primer landings and index reads remain open.")
    graph.declare_reviewed_scope(
        ("melt", "melt_conditions", "library_preparation", "kit_components", "g_tail",
         "anneal1", "annealed_components", "fill", "ligate2"),
        SOURCE,
    )
    return graph


def render_page():
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    plan = graph.sequencing["library"]
    start = graph.materials["melt_product"]
    route = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for step_id in ("g_tail", "anneal1", "fill", "ligate2"):
        step = graph.steps[step_id]
        material = graph.materials[step.outputs[0]]
        route.react(step.label, material.state.rows(), name=material.label)
    return "\n".join([
        head("Topo-Seq"), '<main class="wrap"><h1>Topo-Seq</h1>',
        '<p><a href="' + ARTICLE + '">Published article</a> · '
        '<a href="01_topo-seq.html">Research notes</a></p>',
        '<p>Topo-Seq maps gyrase-associated DNA ends. This view follows one recoverable '
        'strand class from an analytical laboratory-strain preparation.</p>',
        '<h2>Sequencing readout</h2>',
        info("The paired reads locate the library fragment by genomic alignment. "
             "The analysis counts aligned 3′ ends and compares them with matched controls "
             "to call the characteristic staggered cleavage signal."),
        read_spec_table(tuple(read_spec(read, plan.read_lengths[read], plan.read_uses[read], "include")
                              for read in plan.acquired_roles), plan.limitation),
        panel(graph.materials["ligate2_product"].state.rows(),
              caption="Figure S1 interpretation of the sequenced precursor, with symbolic ends"),
        '<h2>From the recovered DNA strand to the library precursor</h2>',
        info("The workflow follows the article’s Figure S1. The 2015 Accel-NGS 1S Plus "
             "manufacturer manual describes a combined first-end reaction. "
             "The exact study kit revision and first adapter interface remain open."),
        workflow_panel(route),
        '<details><summary>Affinity preparation and kit handoff</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, "library")), '</details>',
        '<details><summary>Independent input DNA control</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, "mock_extract_kept",
                                                    stop_steps={"mock_split"}), reference=True),
        '</details>', '</main>',
    ])
def selftest():
    from checks import Check

    check = Check()
    graph = protocol_graph()
    check("Library capture excludes the separate mock aliquot",
          graph.steps["dilute"].inputs[0].material, "mock_split_production")
    check("Mock DNA has a physical endpoint", graph.terminals["mock_extract_kept"].disposition,
          Disposition.UNRESOLVED)
    check("Proteinase treatment precedes the supernatant recovery",
          graph.steps["clarify"].inputs[0].material, "proteinase_product")
    check("Source route contains no TDP2 treatment",
          any("tdp2" in key.lower() for key in graph.steps), False)
    check("The G tail is present before primer annealing",
          graph.steps["anneal1"].inputs[0].material, "g_tail_product")
    check("Extension uses the already supplied adapter",
          any(port.material == "retained_adapter1" and port.role == R.STRUCTURAL
              for port in graph.steps["fill"].inputs), True)
    check("Extension nucleotides come from the same kit boundary",
          graph.producer_of("extension_nt").id, "kit_components")
    check("Adapter 2 has a blunt ligation geometry", graph.steps["ligate2"].geometry.kind, "blunt")
    check("Ligation does not create a physical discard",
          len(graph.steps["ligate2"].outputs), 1)
    check("The readout view reuses the selected ligated material",
          graph.materials["library"].state is graph.materials["ligate2_product"].state, True)
    check("The two reported NextSeq reads each have 150 bases",
          dict(graph.sequencing["library"].read_lengths), {"Read 1": 150, "Read 2": 150})
    check("Unresolved library details keep publication open", bool(graph.publication_problems()), True)
    check.report()


if __name__ == "__main__":
    selftest()
