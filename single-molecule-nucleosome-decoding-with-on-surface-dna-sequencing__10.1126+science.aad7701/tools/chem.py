from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Scene, Segment, complement_segments, workflow_from_protocol_graph, workflow_panel
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry
class B:
    def __init__(self,title,authority,start,kind=K.BIOLOGICAL):
        self.g=ProtocolGraph(title,authority=authority,representation='published_instance');self.x=self.g.input('source',start,kind,primary=True)
    def stock(self,key,label,kind=K.CATALYST,role=R.CATALYST,**kw):return(self.g.input(key,label,kind,**kw),role)
    def cond(self,key,label):return self.stock(key,label,K.CONDITION,R.CONDITION)
    def op(self,key,label,kind,inputs=(),geometry=None,product='Source mixture including incomplete/unreacted/off-target classes; occupancy/recovery unassigned',reason=None,state=None):
        y=self.g.product(key+'_product',product,K.MOLECULAR,state=state);kw={}
        if kind==S.MAGIC:kw['reason']=reason or 'Positive source operation; complete occupied molecular inputs/products and historical formulation unassembled, not a missing-information conclusion.'
        if kind==S.GENERIC:kw['changes_molecule']=False
        if geometry is not None:kw['geometry']=geometry
        self.g.react(key,label,kind,((self.x,R.TEMPLATE),)+tuple(inputs),(y,),**kw);self.x=y;return y
    def clean(self,key,label,extra=()):
        y=self.g.product(key+'_kept','Actual source retained physical fraction; yield/carryover unassigned',K.MOLECULAR);w=self.g.product(key+'_waste','Actual separated source workup fraction',K.WASTE)
        self.g.react(key,label,S.CLEANUP,((self.x,R.TEMPLATE),self.cond(key+'_condition',label))+tuple(extra),(y,w));self.g.discard(w,'Actual workup fraction excluded; no perfect specificity or molecular yield claim.');self.x=y
    def split(self,key,label,selected,remainder):
        y=self.g.product(key+'_selected',selected,K.MOLECULAR);r=self.g.product(key+'_remainder',remainder,K.MOLECULAR)
        self.g.react(key,label,S.SPLIT,((self.x,R.TEMPLATE),),(y,r));self.g.mark_terminal(Terminal(r.id,Disposition.UNRESOLVED,remainder));self.x=y;return y

def unknown_scene():
    s=Scene();s.strand('unassembled',[Segment('source products unassembled','[unassembled]',placeholder=True)]);return s

AUTHORITY = ('Associated author manuscript NIHMS791916/PMC4904710, Results lines 35–59, '
             'Figure 1A caption at line 211 and Figure 4A caption at line 229. '
             'The original Materials and Methods supplement remains unresolved.')
def adapter_scene():
    s=Scene();s.strand('biotinylated',[Segment('Source biotinylated adapter strand, wholebody/endpositions unassembled','[biotinylated adapter strand]',placeholder=True)]);s.note('biotinylated','Source biotin and Alexa555 adaptor fluorophore present; exact covalent positions/strand assignment of dye unassembled')
    s.strand('non_biotinylated',[Segment('Source non-biotinylated adapter strand containing uracils','[dU-containing adapter strand]',placeholder=True)],at=0);s.note('non_biotinylated','Source dU resides in this non-biotinylated strand; positions and pairing context unassembled')
    return s


def surface_dna_view(stage):
    """Regional arrangement from Fig. 4A, with no ordered adapter assigned."""
    scene = Scene()
    insert = Segment('native DNA duplex', 'XXXXXX', placeholder=True)
    site = Segment('adapter priming interval', 'XXXXXX', placeholder=True)
    scene.strand('retained template', [insert, site],
                 label='INFERRED — regional view of DNA retained on the slide')
    partners = complement_segments([insert, site] if stage == 'intact' else [insert])
    scene.anneal('nucleosomal complementary strand', partners, to='retained template',
                 pair=(partners[-1].name, insert.name),
                 label='Original DNA complement')
    if stage == 'primed':
        primer, = complement_segments([site])
        scene.anneal('sequencing primer', [primer], to='retained template',
                     pair=(primer.name, site.name), label='Annealed complementary primer')
    scene.note('retained template', 'Primer-site and duplex widths are schematic. '
               'The surface tether is retained; its attachment position is unassigned.')
    return scene

def protocol_graph():
    b=B('Single-molecule nucleosome decoding followed by same-surface DNA sequencing',AUTHORITY,'Actual ESC preparation selectedforH3K27me3/H3K4me3 surfaceDNAsequencing; othercell/drug/peptidebranchesoutsidegraph');g=b.g
    nucleosomal_dna = Scene.duplex(
        [Segment('Nucleosomal DNA interval', 'XXXXXX', placeholder=True)],
        label='Selected DNA duplex in the nucleosome fraction',
    )
    nucleosomal_dna.note('top', 'The duplex interior is shown. Neither ligation-facing end is assigned.')
    b.op('mnase', 'Digest chromatin with micrococcal nuclease', S.DIGESTION,
         (b.stock('mnase_stock', 'Source MNase; dose unassigned'),
          b.cond('mnase_conditions', 'Source digestion conditions unassigned')),
         product='Nucleosomal DNA fragments before adapter ligation; native end geometry and '
                 'fragment distributions unassigned', state=nucleosomal_dna)
    adapter=g.input('adapter_stock','Actual fluorescent biotinylated adaptor preparation with dU-containing non-biotinylated strand; wholeendgeometryunassembled',K.MOLECULAR,state=adapter_scene(),chemical_state={'biotin':'Present on biotinylated adapterstrand, exactpositionunassigned','uracil':'Present on NON-biotinylated adapterstrand, exactpositionsunassigned','fluorophore':'SourceAlexa555 adapterlabel; exactcovalentstrand/position/linkageunassigned','whole_pairing':'Unassembled; two sourcecomponentclasses drawnwithoutinventedduplexregistration'})
    b.op('ligate','Source ligate fluorescent/biotin adaptors to free nucleosomal DNA ends',
         S.LIGATION,((adapter,R.STRUCTURAL),b.stock('ligation_mix','Actualsourceadapterligationpreparation; catalyst/nucleotide/buffercompositionunassembled',K.MOLECULAR,R.STRUCTURAL)),
         geometry=AdapterLigationGeometry.unavailable(
             'The MNase-released nucleosomal DNA receives fluorescent, biotinylated adapters. '
             'Complete substrate ends, donor registers and sealed junctions remain open.',
             b.x.state,adapter.state))
    keep=g.product('gradient_mono','Actualglycerol-gradient selected adaptor-ligated mononucleosome fraction',K.MOLECULAR);rest=g.product('gradient_other','Actualotherglycerolgradientfractions; fatesunassigned',K.MOLECULAR)
    g.react('gradient','Sourceglycerolgradientpurifiesadapter-ligatedmononucleosomes',S.CLEANUP,((b.x,R.TEMPLATE),b.cond('gradient_conditions','Sourceglycerolgradient; composition/rotor/fractionnumbersunassembled')),(keep,rest));g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'Actualunselectedgradientfractions notsame-surfaceproduction.'));b.x=keep
    surface=g.product('captured_surface','ActualPEG-streptavidinboundnucleosomes, captureoccupancy/purityunassigned',K.MOLECULAR);flow=g.product('capture_other','Actualnoncapturedloadingfraction',K.MOLECULAR)
    g.react('surface_capture','SourcePEG-streptavidin-coatedslidecapture',S.AFFINITY_CAPTURE,((b.x,R.TEMPLATE),b.stock('surface_stock','ActualPEG-streptavidinslide, notmagneticbeads',K.SELECTION,R.SELECTION)),(surface,flow));g.mark_terminal(Terminal(flow.id,Disposition.UNRESOLVED,'Noncapturedfractionnotimplicitlyloaded/returned.'));b.x=surface
    b.op('position_image','SourceTIRF recordsadaptor-labellednucleosome positions',S.GENERIC,(b.cond('position_imaging','Sourceinitialadapterfluorophorelocalization; noDNAsequencebarcodecreated'),))
    dye_source = 'Associated Shema et al. manuscript PMC4904710, Figure 1A panel 4 and caption'
    undyed = g.product('cleave_adapter_dye_product', 'Surface-bound nucleosomes after adapter dye cleavage',
                       K.MOLECULAR, source=dye_source)
    dye_fragment = g.product('cleaved_adapter_dye', 'Cleaved adapter fluorophore material',
                             K.MOLECULAR, source=dye_source)
    g.react('cleave_adapter_dye', 'Chemically cleave the adapter dye after position imaging',
            S.CHEMICAL_CONVERSION,
            ((b.x, R.TEMPLATE),
             b.stock('dye_cleavage', 'Source fluorophore-cleavage preparation; composition unresolved',
                     K.MOLECULAR, R.STRUCTURAL),
             b.cond('dye_cleavage_conditions', 'Source dye-cleavage conditions unresolved')),
            (undyed, dye_fragment), source=dye_source)
    g.mark_terminal(Terminal(dye_fragment.id, Disposition.UNRESOLVED,
                             'The cleaved material has no assigned recovery or later fate.'))
    g.declare_reviewed_scope(('dye_cleavage', 'dye_cleavage_conditions',
                              'cleave_adapter_dye'), dye_source)
    b.x = undyed
    b.op('antibodies','ActualfluorescentH3K27me3/H3K4me3 probesbind/dissociaterepeatedly',S.BINDING,(b.stock('antibody_stocks','Actualsourcefluorescenthistoneantibodypreparations; Alexa647/Alexa555 probes/preciselabelpositionsunassembled',K.MOLECULAR,R.STRUCTURAL),b.cond('antibody_conditions','Sourceprobes/timecourseconditionsunassembled; no permanentcovalentDNAbarcodeclaim')))
    b.op('modification_image','SourceTIRFrecordsbindingeventsatcapturednucleosomepositions',S.GENERIC,(b.cond('modification_imaging','Modificationcalls integrate repeatedbindingevents computationally; no idealizedperfectspecificity'),))
    dna=g.product('retained_surface_dna','Actualsurface-retained double-strandednucleosomalDNA afterhistoneeviction',K.MOLECULAR,state=surface_dna_view('intact'));histones=g.product('evicted_histones','Actualsalt-evictedhistonecomponents; laterfatesunassigned',K.MOLECULAR)
    g.react('histone_evict', 'Raise the salt concentration to displace histones',
            S.DEPROTEINIZATION,
            ((b.x, R.TEMPLATE), b.cond('eviction_conditions', 'Increased salt; exact programme unresolved')),
            (dna, histones))
    g.mark_terminal(Terminal(histones.id, Disposition.UNRESOLVED,
                             'Histones leave the surface-bound DNA; their later handling is unresolved.'))
    b.x = dna
    user_ref = 'NEB USER enzyme M5505 mechanism, conditional comparator'
    enzyme_stock = g.input('user_stock', 'Source USER enzyme preparation', K.MOLECULAR)
    udg = g.product('user_udg', 'Uracil-DNA glycosylase activity of the same stock', K.CATALYST,
                    inferred=True, source=user_ref)
    lyase = g.product('user_lyase', 'Endonuclease VIII activity of the same stock', K.CATALYST,
                      inferred=True, source=user_ref)
    g.react('user_inventory', 'Represent the two catalytic roles of a single USER stock',
            S.GENERIC, ((enzyme_stock, R.TEMPLATE),), (udg, lyase), changes_molecule=False,
            source=user_ref)
    b.op('user', 'Digest the dU-containing, non-biotinylated adapter strand',
         S.DIGESTION, ((udg, R.CATALYST), (lyase, R.CATALYST)),
         product='Surface-tethered DNA with an exposed primer site, with digestion products of unresolved fate',
         state=surface_dna_view('exposed'))
    g.declare_reviewed_scope(('user_stock', 'user_inventory', 'user'), user_ref)
    primer=g.input('sequencing_primer','Actualsourcecomplementarysequencingprimer; wholebases/endlabelpositionsunassembled',K.MOLECULAR,chemical_state={'source_label':'Fig4A primerAlexa555 inbindingimage, covalentpositionunassigned'})
    b.op('primer_hybridize','SourceprimerannealstotheUSER-exposedadaptor site',S.HYBRIDIZATION,((primer,R.STRUCTURAL),b.cond('primer_conditions','Wholebindinggeometry/thermalprogrammeunassembled')),
         state=surface_dna_view('primed'))
    imaging_source = 'Associated Shema et al. manuscript PMC4904710, Figure 4A panel 3 and caption'
    b.op('image_primer_binding', 'Image the bound sequencing primer on the same surface before SBS',
         S.GENERIC, (b.cond('primer_binding_imaging',
                            'Two optical channels distinguish Alexa647-marked DNA and Alexa555-marked primer'),),
         product='Same-surface primed DNA after the primer-binding image', state=b.x.state)
    g.declare_reviewed_scope(('primer_binding_imaging', 'image_primer_binding'), imaging_source)
    library=g.product('surface_library','Actualsame-surfaceDNApreparation fordirectsinglemoleculeSBS; nosolubleIlluminalibraryinvented',K.LIBRARY,state=b.x.state)
    g.react('sequencing_ready','Source directsame-surface singlemolecule sequencing substrate',S.GENERIC,((b.x,R.TEMPLATE),),(library,),changes_molecule=False)
    g.sequence(library, SequencingPlan(
        acquired_roles=('Read 1',),
        read_uses={'Read 1': 'Align the DNA sequence to the genome and link each molecule '
                               'to its antibody images by surface coordinate.'},
        limitation='Direct same-surface single-molecule SBS with TIRF imaging. Figure 4A '
                   'illustrates one thymine incorporation, removal of its fluorophore and '
                   'terminator, and a subsequent cytosine incorporation. These are illustrated '
                   'observations. The acquisition length, full primer and exact reagent '
                   'inventory remain unresolved. Surface coordinates link the microscopy '
                   'and sequencing records.',
    ))
    g.declare_reviewed_scope((
        'mnase', 'mnase_stock', 'mnase_conditions', 'adapter_stock', 'ligate', 'ligation_mix',
        'gradient', 'gradient_conditions', 'surface_capture', 'surface_stock',
        'position_image', 'position_imaging', 'antibodies', 'antibody_stocks', 'antibody_conditions',
        'modification_image', 'modification_imaging',
    ), 'Associated Shema et al. manuscript PMC4904710, Results and Figure 1A; component identities only.')
    g.declare_reviewed_scope((
        'source', 'histone_evict', 'eviction_conditions', 'sequencing_primer', 'primer_conditions',
        'primer_hybridize', 'surface_library', 'sequencing_ready',
    ), 'Associated Shema et al. manuscript PMC4904710, lines 55–57 and Figure 4A caption.')
    g.add_source_item(SourceItem(
        'strand_fates', 'Native surface adapter geometry and acquisition chemistry',
        'The original Materials and Methods supplement or evidence specific to this native library '
        'is needed for complete adapter strands, tether and priming positions, and SBS acquisition.',
    ))
    return g


PAGE_FILE = 'nucleosome-decoding.html'


def render_page():
    from page import head, info
    from protocol_views import PlanLimitationSection

    graph = protocol_graph()
    preparation = workflow_from_protocol_graph(graph, 'retained_surface_dna')
    sequencing = workflow_from_protocol_graph(
        graph, 'surface_library', stop_steps=frozenset(('histone_evict',)),
    )
    return '\n'.join((
        head(graph.name), '<main class="wrap"><h1>Single-molecule nucleosome decoding</h1>',
        '<p><a href="01_single-molecule-nucleosome-decoding-with-on-surface-dna-sequencing.html">'
        'Research notes</a></p>',
        '<h2>Sequencing readout</h2>',
        '<p>Read 1 extends the primer bound at the exposed adapter site into the tethered nucleosomal DNA. '
        'Each read is matched to the H3K27me3 and H3K4me3 images at the same slide coordinate.</p>',
        PlanLimitationSection('surface_library').render(graph),
        info('The exposed adapter interval and primer contact are schematic. The Materials '
             'and Methods supplement remains necessary for the complete adapter and readout.'),
        '<h2>From the surface-bound DNA to the sequencing substrate</h2>',
        workflow_panel(sequencing),
        '<details><summary>Nucleosome preparation and antibody imaging on the slide</summary>',
        workflow_panel(preparation), '</details>',
        '</main>',
    ))

def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph();c('Gradient selects ligatednucleosomes',g.steps['gradient'].inputs[0].material,'ligate_product');c('Dye cleavage afterpositionimage',g.steps['cleave_adapter_dye'].inputs[0].material,'position_image_product');c('Antibodies afterdye removal',g.steps['antibodies'].inputs[0].material,'cleave_adapter_dye_product');c('USERconsumesretainedDNA',g.steps['user'].inputs[0].material,'retained_surface_dna');c('Histonesexcludedfromsequencing',g.terminals['evicted_histones'].disposition,Disposition.UNRESOLVED);c('SequencingprimerafterUSER',g.steps['primer_hybridize'].inputs[0].material,'user_product');c('OneactualsurfaceNGSclass',set(g.sequencing),{'surface_library'});c('NoinventedPCR',all(x.kind!=S.PCR for x in g.steps.values()),True)
    p=sources_root()/Path(__file__).resolve().parents[1].name/'science.aad7701_PMC4904710.xml.txt'
    c('Adapter dye cleavage separates its molecular product before antibody imaging',
      (g.steps['cleave_adapter_dye'].outputs, g.terminals['cleaved_adapter_dye'].disposition),
      (('cleave_adapter_dye_product', 'cleaved_adapter_dye'), Disposition.UNRESOLVED))
    if have(c,Source(p,'https://doi.org/10.1126/science.aad7701')):
        t=p.read_text();c('OriginalUSERnonbiotinstrand','non-biotinylated adaptor strand'in t,True);c('OriginalhistoneevictionretainsDNA','leaving behind double-stranded nucleosomal DNA'in t,True)
    c('Partialnotpublicready',bool(g.publication_problems()),True);c.report()
if __name__=='__main__':selftest()
