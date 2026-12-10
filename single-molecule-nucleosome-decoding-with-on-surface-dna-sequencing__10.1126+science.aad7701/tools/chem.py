from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import (MolecularState, Scene, Segment, Workflow, complement_segments,
                      revcomp, workflow_from_protocol_graph, workflow_panel)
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
FIGURE_4_SOURCE = 'Issued patent US11479805B2, Figure 4 and Fluorescent, Biotinylated Adaptors, SEQ IDs 4–6'
FIGURE_4_TEMPLATE = 'TTAACCGATCACTTCTACGATACCAAAGTATCT'
FIGURE_4_PRIMER = Segment('Figure 4 SBS primer', 'AGATACTTTGGTATCGTAGAAGTGATCGGTTA', inferred=True)


def adapter_scene():
    s=Scene();s.strand('biotinylated',[Segment('Source biotinylated adapter strand, wholebody/endpositions unassembled','[biotinylated adapter strand]',placeholder=True)]);s.note('biotinylated','Source biotin and Alexa555 adaptor fluorophore present; exact covalent positions/strand assignment of dye unassembled')
    s.strand('non_biotinylated',[Segment('Source non-biotinylated adapter strand containing uracils','[uracil-bearing adapter strand]',placeholder=True)],at=0);s.note('non_biotinylated','Uracil occurs in this strand. The native sugar identity and full pairing context remain open.')
    return s


def surface_dna_view(stage, insert):
    """Track the same inferred tethered strand across primer-site exposure."""
    scene = Scene()
    edge = Segment('Adapter base outside the primer contact', FIGURE_4_TEMPLATE[0], inferred=True)
    site = Segment('Adapter priming interval', FIGURE_4_TEMPLATE[1:], inferred=True)
    scene.strand('retained template', (insert, edge, site), mod3='biotin',
                 label='INFERRED — Figure 4 tethered strand from the authors’ patent')
    partners = complement_segments([insert])
    if stage in {'ligated', 'intact'}:
        covered = Segment('Uracil-bearing adapter span', 'N' * len(FIGURE_4_TEMPLATE),
                          placeholder=True, inferred=True,
                          note='The native uracil residues and their sugar identity remain open.')
        partners.insert(0, covered)
    scene.anneal('nucleosomal complementary strand', partners, to='retained template',
                 pair=(partners[-1].name, insert.name),
                 label='Original DNA complement')
    if stage == 'primed':
        scene.anneal('sequencing primer', [FIGURE_4_PRIMER], to='retained template',
                     pair=(FIGURE_4_PRIMER.name, site.name), label='Annealed Figure 4 SBS primer')
    note = 'Genomic interval width is schematic. The native ligation junction remains open.'
    scene.note('retained template', note)
    return scene

def protocol_graph():
    b=B('Single-molecule nucleosome decoding followed by same-surface DNA sequencing',AUTHORITY,'Actual ESC preparation selectedforH3K27me3/H3K4me3 surfaceDNAsequencing; othercell/drug/peptidebranchesoutsidegraph');g=b.g
    genomic = Segment('Nucleosomal DNA interval', 'XXXXXX', placeholder=True)
    nucleosomal_dna = Scene.duplex(
        [genomic],
        label='Selected DNA duplex in the nucleosome fraction',
    )
    nucleosomal_dna.note('top', 'The duplex interior is shown. Neither ligation-facing end is assigned.')
    b.op('mnase', 'Digest chromatin with micrococcal nuclease', S.DIGESTION,
         (b.stock('mnase_stock', 'Source MNase; dose unassigned'),
          b.cond('mnase_conditions', 'Source digestion conditions unassigned')),
         product='Nucleosomal DNA fragments before adapter ligation; native end geometry and '
                 'fragment distributions unassigned', state=nucleosomal_dna)
    adapter=g.input('adapter_stock','Fluorescent biotinylated adapter preparation with a uracil-bearing non-biotinylated strand',K.MOLECULAR,state=adapter_scene(),chemical_state={'biotin':'Present on biotinylated adapterstrand','uracil':'Present on non-biotinylated adapter strand, native sugar identity unresolved','fluorophore':'Native covalent attachment remains unassigned','whole_pairing':'Unassembled; source components shown separately'})
    b.op('ligate','Source ligate fluorescent/biotin adaptors to free nucleosomal DNA ends',
         S.LIGATION,((adapter,R.STRUCTURAL),b.stock('ligation_mix','Actualsourceadapterligationpreparation; catalyst/nucleotide/buffercompositionunassembled',K.MOLECULAR,R.STRUCTURAL)),
         state=surface_dna_view('ligated', genomic),
         geometry=AdapterLigationGeometry.unavailable(
             'The MNase-released nucleosomal DNA receives fluorescent, biotinylated adapters. '
             'Complete substrate ends, donor registers and sealed junctions remain open.',
             b.x.state,adapter.state))
    keep=g.product('gradient_mono','Actualglycerol-gradient selected adaptor-ligated mononucleosome fraction',K.MOLECULAR,state=b.x.state);rest=g.product('gradient_other','Actualotherglycerolgradientfractions; fatesunassigned',K.MOLECULAR)
    g.react('gradient','Sourceglycerolgradientpurifiesadapter-ligatedmononucleosomes',S.CLEANUP,((b.x,R.TEMPLATE),b.cond('gradient_conditions','Sourceglycerolgradient; composition/rotor/fractionnumbersunassembled')),(keep,rest));g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'Actualunselectedgradientfractions notsame-surfaceproduction.'));b.x=keep
    surface=g.product('captured_surface','ActualPEG-streptavidinboundnucleosomes, captureoccupancy/purityunassigned',K.MOLECULAR,state=surface_dna_view('intact', genomic));flow=g.product('capture_other','Actualnoncapturedloadingfraction',K.MOLECULAR)
    g.react('surface_capture','SourcePEG-streptavidin-coatedslidecapture',S.AFFINITY_CAPTURE,((b.x,R.TEMPLATE),b.stock('surface_stock','ActualPEG-streptavidinslide, notmagneticbeads',K.SELECTION,R.SELECTION)),(surface,flow));g.mark_terminal(Terminal(flow.id,Disposition.UNRESOLVED,'Noncapturedfractionnotimplicitlyloaded/returned.'));b.x=surface
    b.op('position_image','SourceTIRF recordsadaptor-labellednucleosome positions',S.GENERIC,(b.cond('position_imaging','Sourceinitialadapterfluorophorelocalization; noDNAsequencebarcodecreated'),),state=b.x.state)
    dye_source = 'Associated Shema et al. manuscript PMC4904710, Figure 1A panel 4 and caption'
    undyed = g.product('cleave_adapter_dye_product', 'Surface-bound nucleosomes after adapter dye cleavage',
                       K.MOLECULAR, state=b.x.state, source=dye_source)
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
    b.op('antibodies','ActualfluorescentH3K27me3/H3K4me3 probesbind/dissociaterepeatedly',S.BINDING,(b.stock('antibody_stocks','Actualsourcefluorescenthistoneantibodypreparations; Alexa647/Alexa555 probes/preciselabelpositionsunassembled',K.MOLECULAR,R.STRUCTURAL),b.cond('antibody_conditions','Sourceprobes/timecourseconditionsunassembled; no permanentcovalentDNAbarcodeclaim')),state=b.x.state)
    b.op('modification_image','SourceTIRFrecordsbindingeventsatcapturednucleosomepositions',S.GENERIC,(b.cond('modification_imaging','Modificationcalls integrate repeatedbindingevents computationally; no idealizedperfectspecificity'),),state=b.x.state)
    dna=g.product('retained_surface_dna','Actualsurface-retained double-strandednucleosomalDNA afterhistoneeviction',K.MOLECULAR,state=b.x.state);histones=g.product('evicted_histones','Actualsalt-evictedhistonecomponents; laterfatesunassigned',K.MOLECULAR)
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
    exposed = g.product('user_product', 'Surface-tethered DNA with an exposed primer site',
                        K.MOLECULAR, state=surface_dna_view('exposed', genomic))
    cleaved_adapter = g.product('cleaved_adapter_strand', 'Cleaved uracil-bearing adapter fragments',
                                K.MOLECULAR)
    g.react('user', 'Digest the uracil-bearing, non-biotinylated adapter strand', S.DIGESTION,
            ((dna, R.TEMPLATE), (udg, R.CATALYST), (lyase, R.CATALYST)),
            (exposed, cleaved_adapter))
    g.mark_terminal(Terminal(cleaved_adapter.id, Disposition.UNRESOLVED,
                             'The cleaved material leaves the selected priming site. Recovery and fragment boundaries remain open.'))
    b.x = exposed
    g.declare_reviewed_scope(('user_stock', 'user_inventory', 'user'), user_ref)
    primer_scene = Scene()
    primer_scene.strand('SBS primer', [FIGURE_4_PRIMER])
    primer = g.input('sequencing_primer', 'Complementary SBS primer inferred for journal Figure 4',
                     K.MOLECULAR, state=primer_scene, inferred=True, source=FIGURE_4_SOURCE,
                     chemical_state={'source_label': 'Figure 4A shows Alexa555; the covalent dye position stays open.'})
    b.op('primer_hybridize','SourceprimerannealstotheUSER-exposedadaptor site',S.HYBRIDIZATION,((primer,R.STRUCTURAL),b.cond('primer_conditions','Wholebindinggeometry/thermalprogrammeunassembled')),
         state=surface_dna_view('primed', genomic))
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
                   'observations. The acquisition length and exact reagent '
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
        'is needed for native uracil chemistry, ligation and tether geometry, and SBS acquisition.',
    ))
    return g


PAGE_FILE = 'nucleosome-decoding.html'


def render_page():
    from page import head
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    captured = graph.materials['captured_surface']
    route = Workflow(MolecularState('DNA of the captured mouse ESC nucleosome', tuple(captured.state.rows())),
                     track_graph=False)
    for key, title, caption in (
        ('modification_image_product', 'Record histone marks at the slide coordinate',
         'Antibody images identify the modification signal for the captured DNA.'),
        ('retained_surface_dna', 'Displace histones while retaining the tethered DNA',
         'The genomic duplex remains in place for sequencing.'),
        ('user_product', 'Expose the adapter priming site',
         'Cleavage removes material from the complementary adapter strand and exposes the same tethered sequence for the primer.'),
        ('surface_library', 'Bind the sequencing primer on the same slide',
         'Extension reads into the genomic DNA from the exposed adapter side.'),
    ):
        output = graph.materials[key]
        route.react(title, output.state.rows(), name=title, note=caption)
    return '\n'.join((
        head(graph.name), '<main class="wrap"><h1>Single-molecule nucleosome decoding</h1>',
        '<p><a href="01_single-molecule-nucleosome-decoding-with-on-surface-dna-sequencing.html">'
        'Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table((
            read_spec('Read 1', 'Unresolved', 'Genomic sequence read directly on the slide. '
                      'The surface coordinate links each molecule to the antibody images.', 'include'),
        ), 'Figure 4A shows two example incorporation images. The acquired read length remains open.'),
        '<h2>From the surface-bound DNA to the sequencing substrate</h2>',
        workflow_panel(route),
        '<p>The fixed tethered adapter sequence and Figure 4 primer contact are inferred '
        'from the authors’ patent. The native uracil sugar identity and ligation junction remain open.</p>',
        '<details><summary>Evidence for the Figure 4 primer contact</summary>',
        '<p>The authors’ issued patent explicitly assigns SEQ IDs 4–6 to its Figure 4 sequencing '
        'experiment. The corresponding journal panel supports transferring the 32-base primer contact '
        'as an inference. One adapter base remains upstream of the contact. The patent uses '
        'rU notation on the opposite strand, and the article reports USER cleavage of that strand. '
        '<a href="https://patents.google.com/patent/US11479805B2/en">US11479805B2</a></p></details>',
        '<details><summary>Full nucleosome preparation and sequencing handoff</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'surface_library')), '</details>',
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
    c('The original genomic segment remains through surface capture, cleavage and priming',
      tuple(g.materials[key].state.strands['retained template'].segs[0]
            for key in ('captured_surface', 'retained_surface_dna', 'user_product', 'surface_library')),
      (g.materials['mnase_product'].state.strands['top'].segs[0],) * 4)
    precleavage = g.materials['retained_surface_dna'].state.strands
    postcleavage = g.materials['user_product'].state.strands
    c('Site exposure preserves the same tethered strand and removes the opposing adapter span',
      (postcleavage['retained template'].segs,
       tuple(part.name for part in precleavage['nucleosomal complementary strand'].segs[:1]),
       postcleavage['nucleosomal complementary strand'].segs,
       g.terminals['cleaved_adapter_strand'].disposition),
      (precleavage['retained template'].segs, ('Uracil-bearing adapter span',),
       precleavage['nucleosomal complementary strand'].segs[1:], Disposition.UNRESOLVED))
    c('Figure 4 primer pairs to the adapter 3′ interval, leaving one 5′ base',
      (len(FIGURE_4_TEMPLATE), revcomp(FIGURE_4_PRIMER.top)),
      (33, FIGURE_4_TEMPLATE[1:]))
    if have(c,Source(p,'https://doi.org/10.1126/science.aad7701')):
        t=p.read_text();c('OriginalUSERnonbiotinstrand','non-biotinylated adaptor strand'in t,True);c('OriginalhistoneevictionretainsDNA','leaving behind double-stranded nucleosomal DNA'in t,True)
    c('Partialnotpublicready',bool(g.publication_problems()),True);c.report()
if __name__=='__main__':selftest()
