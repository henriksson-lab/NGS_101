"""Associated-source H4S47C mapping; incomplete, no public page marker."""
from dataclasses import dataclass
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from pcr import PCRGeometry
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition
from chemdraw import Construct,Scene,Segment,complement_segments,workflow_from_protocol_graph,workflow_panel
from endprep import blunt_duplex_scene
from page import head,info
from adapter_ligation import AdapterLigationGeometry
@dataclass(frozen=True)
class SelectedCleavage:
    dna:str
    cuts:tuple
    inferred:bool=True
    def __post_init__(self):
        if not self.dna or set(self.dna)-set('ACGT') or tuple(sorted(set(self.cuts)))!=self.cuts or any(type(i)is not int or not 0<i<len(self.dna) for i in self.cuts):raise ValueError('Explicit distinct sorted internal cuts required; not histone-position predictor')
    def fragments(self):
        ends=(0,)+self.cuts+(len(self.dna),);return tuple(self.dna[a:b] for a,b in zip(ends,ends[1:]))
def _adapter_stock(label):
    scene = Scene()
    scene.strand(label, [Segment("unresolved stock", "[oligo strands unresolved]", placeholder=True)])
    return scene



SOLID_REFERENCE = "Applied Biosystems SOLiD 4 System Library Preparation Guide PN 4445673B, Chapter 2 (period kit reference)"


def _blunt_adapter_end(label):
    body = Segment("Paired adapter end", "X" * 8, placeholder=True, inferred=True)
    view = Scene.duplex((body,), label=label)
    view.ligation_end("top", body.name, kind="blunt", owner="adapter",
                      text="Blunt ligating interface")
    return view


def _ligated_blunt_boundary(adapter_label="Attached SOLiD adapter region"):
    insert = Segment("Mapped genomic insert", "X" * 18, placeholder=True)
    adapter = Segment(adapter_label, "X" * 8, placeholder=True, inferred=True)
    view = Scene()
    view.strand("joined", (adapter, insert), label="Representative joined strand at one genomic end")
    view.junction("joined", adapter.name, insert.name, "Inferred adapter-to-genomic bond")
    view.footer("The opposing strand seal and historical adapter orders remain unresolved.", "joined")
    return view

def _shortened_end():
    core = Segment("mapped genomic core", "X" * 18, placeholder=True)
    overhang = Segment("MmeI overhang", "XX", placeholder=True)
    scene = Scene()
    scene.strand("top", (core, overhang), label="Representative MmeI-generated end")
    scene.anneal("bottom", complement_segments((core,)), to="top",
                 pair=("mapped genomic core'", "mapped genomic core"))
    scene.overhang("top", overhang.name, polarity="3-prime", owner="substrate",
                   text="Two-base 3′ overhang; bases unresolved")
    return scene


def protocol_graph_for(high_mw=False):
    if type(high_mw)is not bool:raise ValueError('Explicit observed gel-band route required')
    g=ProtocolGraph('H4S47C chemical mapping '+('higherMW followup' if high_mw else 'shortest band'),authority='AssociatedmainPMC3786739 Results30–40/Methods75–77; publishedSI MOESM262 sections1–4 lines24–112 controls preparation. Final main and linked protocol scope remain open.',representation='published_instance')
    x=g.input('yeast','Source BY4741 H4S47C strain;HHF1S47C andHHF2deletion established input, no cloning recipe inferred',K.BIOLOGICAL,primary=True)
    def op(key,label,kind,reagent,product,*,state=None):
        nonlocal x
        incorporated=key=='label';binding=kind==S.BINDING;enzyme=key in {'rnase','klenow','terminator'}
        c=g.input(key+'_stock',reagent,K.MOLECULAR if incorporated else K.CATALYST if enzyme else K.SELECTION if binding else K.CONDITION);y=g.product(key+'_product',product,K.MOLECULAR,state=state)
        kw={'reason':'Actual source component; internal geometry unassembled.'} if kind==S.MAGIC else {}
        inputs=[(x,R.TEMPLATE),(c,R.STRUCTURAL if incorporated else R.CATALYST if enzyme else R.SELECTION if binding else R.CONDITION)]
        if incorporated:inputs.append((g.input(key+'_buffer','Source labelingbuffer/DMSO and light-sensitive incubation',K.CONDITION),R.CONDITION))
        g.react(key,label,kind,inputs,(y,),**kw);x=y
    def clean(key,label):
        nonlocal x
        c=g.input(key+'_condition',label,K.CONDITION);y=g.product(key+'_kept','Source recovered preparation; full carryover/recovery unquantified',K.MOLECULAR);w=g.product(key+'_removed','Source physically separated fractions',K.WASTE)
        g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(c,R.CONDITION)),(y,w));g.discard(w,'Physical source separation; no perfect partition assumed.');x=y
    clean('harvest','Source harvest and1Msorbitol wash')
    op('permeabilize','Source immediate permeabilizationRT5min',S.PERMEABILIZATION,'5ml1Msorbitol/5mMBME/0.5mglyticase','Permeabilized source cells, debris and reagents; no formaldehyde crosslinking')
    clean('permeabilized_wash','Source2x5ml1Msorbitol/0.1percentNP40 wash;resuspend2ml labelingbuffer')
    op('label','Source light-sensitive cysteine labelingRT2h then4Covernight',S.CHEMICAL_CONVERSION,'N(1,10phenanthroline-5yl)iodoacetamide1.4mM/20percentDMSO','Covalently labeled histoneCys/protein-containing chromatin plus free label/remnants; no nucleotide label or fixed DNA cut assigned')
    clean('label_wash','Source2x10ml sorbitol/NP40wash;resuspend1.5mlmappingbuffer')
    op('cu','Source copper loading5min',S.BINDING,'CuCl2 final150uM','Copper-loaded labeled chromatin plus free copper/reagents')
    clean('cu_wash','Source2x10mlmappingbuffer wash;resuspend1.5ml')
    op('reduce','Source MPA treatment5min',S.CHEMICAL_CONVERSION,'Beta-mercaptopropionic acid final6mM','Reduced copper source preparation; no DNA loss assumed')
    op('cleave','Source peroxide-initiated chemical mapping20min',S.FRAGMENTATION,'Hydrogenperoxide final6mM','Hydroxyl-radical DNA fragments plus uncut DNA/proteins/reagents; all daughters retained; neither restriction motif nor fixed dyad cut predicted')
    op('quench','Source Neocuprine quench',S.QUENCHING,'Neocuprine final2.8mM','Quenched DNA/chromatin mixture')
    clean('pellet','Source spin/resuspend1ml1mMTrisHClpH7.5/0.1mMEDTA')
    op('disrupt','Source histone-DNA contact disruption1h',S.DEPROTEINIZATION,'SDS2percent/NaCl2M','Source disrupted chromatin mixture; protein and DNA remain until extraction')
    clean('extract','Source phenol-chloroform extraction and ethanol precipitation')
    op('rnase','Source RNase1mgml42Covernight',S.DIGESTION,'Source RNase identity beyond RNase unassigned','DNA plus RNA digest products/reagents; no invented intervening cleanup')
    c=g.input('gel_condition','Source2percentagarose gel and extraction',K.SELECTION);keep=g.product('gel_kept','Source200–500bp higherMW fraction' if high_mw else 'Source shortest DNA band; source nominal~150–200bp mainMethods versus~125–200bp Results',K.MOLECULAR);w=g.product('gel_rest','Other physical gel fractions',K.WASTE);g.react('gel','Source gel-band selection',S.SELECTION,((x,R.TEMPLATE),(c,R.SELECTION)),(keep,w));g.discard(w,'Source physical band choice, not computational nucleosome call.');x=keep
    mapped_end = Construct([Segment("mapped genomic insert", "XXXXXX", placeholder=True)])
    klenow_duplex = blunt_duplex_scene(
        mapped_end, label="Blunted class after Klenow; some residual overhangs may remain",
    )
    op('klenow', 'Remove 3′ protrusions and fill 5′ overhangs with Klenow large fragment',
       S.END_REPAIR, 'NEB Klenow large fragment M0210L',
       'Blunted DNA plus possible residual overhanging DNA and reaction reagents', state=klenow_duplex)
    phosphorylated = blunt_duplex_scene(
        mapped_end, five_prime_phosphates=(True, True),
        label="Blunt mapped DNA with 5′ phosphate after DNATerminator",
    )
    op('terminator', 'Blunt residual overhangs and phosphorylate the 5′ ends',
       S.END_REPAIR, 'Lucigen DNATerminator 40035-2',
       'Blunted and phosphorylated DNA with reaction companions', state=phosphorylated)
    if high_mw:
        first_adapter = g.input('shortening_adapter', 'Biotinylated adapter with an MmeI site', K.ADAPTER,
                                state=_blunt_adapter_end('biotinylated MmeI adapter ligating end'))
        first_ligase = g.input('shortening_ligase', 'Source blunt-end ligation catalyst', K.CATALYST)
        tagged = g.product('tagged_mapped_end', 'Mapped-end DNA joined to the biotinylated adapter',
                           K.MOLECULAR, state=_ligated_blunt_boundary('Attached biotinylated adapter region'),
                           inferred=True)
        g.react('tag_shortening', 'Ligate the biotinylated adapter at the blunted mapped end',
                S.LIGATION, ((x, R.TEMPLATE), (first_adapter, R.STRUCTURAL), (first_ligase, R.CATALYST)),
                (tagged,), geometry=AdapterLigationGeometry.known(
                    'blunt', x.state, first_adapter.state,
                    statement='The defining supplement specifies a blunt adapter junction on phosphorylated mapped DNA. '
                              'Ordered biotinylated adapter strands and opposing seal remain open.'))
        affinity = g.input('biotin_selection', 'Source biotin-dependent pull-down', K.SELECTION)
        bound = g.product('captured_mapped_end', 'Biotin-enriched mapped-end DNA',
                          K.MOLECULAR, state=tagged.state)
        rejected = g.product('capture_remainder', 'Source nonretained pull-down fraction', K.WASTE)
        g.react('capture_mapped_end', 'Recover mapped-end DNA through the biotinylated adapter',
                S.AFFINITY_CAPTURE, ((tagged, R.TEMPLATE), (affinity, R.SELECTION)), (bound, rejected))
        g.discard(rejected, 'The protocol carries forward the enriched mapped-end fraction.')
        mmei = g.input('mmei', 'Source MmeI restriction enzyme', K.CATALYST)
        shortened = g.product('shortened_mapped_end',
                              'Mapped-end fragment with 18–20 genomic bases and a two-base overhang',
                              K.MOLECULAR, state=_shortened_end())
        distal = g.product('distal_mmei_products', 'DNA distal to the MmeI cut', K.MOLECULAR)
        g.react('capture_shortening', 'Cut downstream of the mapped end with MmeI',
                S.DIGESTION, ((bound, R.TEMPLATE), (mmei, R.CATALYST)), (shortened, distal))
        g.mark_terminal(Terminal(distal.id, Disposition.UNRESOLVED,
                                 'The supplement does not specify the distal products’ workup.'))
        second_adapter = g.input('shortened_adapter', 'Second source sequencing adapter', K.ADAPTER,
                                 state=_adapter_stock('second sequencing adapter stock'))
        second_ligase = g.input('shortened_ligase', 'Source second adapter ligation catalyst', K.CATALYST)
        x = g.product('shortened_library_precursor', 'Shortened DNA carrying both sequencing adapters',
                      K.MOLECULAR)
        g.react('finish_shortened', 'Ligate the second adapter at the MmeI-generated end',
                S.LIGATION, ((shortened, R.TEMPLATE), (second_adapter, R.STRUCTURAL),
                             (second_ligase, R.CATALYST)),
                (x,), geometry=AdapterLigationGeometry.unavailable(
                    'The MmeI-generated DNA end has a two-base 3′ overhang. Its bases and the second adapter remain open.',
                    shortened.state, second_adapter.state))
    else:
        adapter = g.input(
            'solid_adapter', 'ABI SOLiD adapter preparation; representative blunt ligating end',
            K.ADAPTER, state=_blunt_adapter_end('SOLiD fragment adaptor end'),
            source=SOLID_REFERENCE, inferred=True)
        ligase = g.input('ligase', 'Historical ABI ligation catalytic component', K.CATALYST)
        tagged = g.product('adapter_product', 'Adapter-ligated DNA and residual reaction components',
                           K.MOLECULAR, state=_ligated_blunt_boundary(),
                           source=SOLID_REFERENCE, inferred=True)
        g.react('adapter', 'INFERRED — ligate at the blunt SOLiD adapter boundary', S.LIGATION,
                ((x, R.TEMPLATE), (adapter, R.STRUCTURAL), (ligase, R.CATALYST)),
                (tagged,), source=SOLID_REFERENCE, geometry=AdapterLigationGeometry.known(
                    'blunt', x.state, adapter.state,
                    statement='The study ligates ABI adapters to further repaired blunt, phosphorylated '
                              'DNA. The SOLiD 4 guide supports a blunt duplex interface at kit-reference '
                              'scope; the historical adapter strands and complete seals remain open.'))
        x = tagged
    finish_reference = 'Applied Biosystems SOLiD 4 guide PN 4445673B, Chapter 2, Fig. 4 (p. 15) and p. 33'
    primer1 = g.input('solid_pcr_primer1', 'Library PCR Primer 1', K.OLIGO,
                      source=finish_reference, inferred=True)
    primer2 = g.input('solid_pcr_primer2', 'Library PCR Primer 2', K.OLIGO,
                      source=finish_reference, inferred=True)
    mix = g.input('solid_pcr_mix', 'Platinum PCR Amplification Mix', K.CATALYST,
                  source=finish_reference, inferred=True)
    precursor = Scene.duplex([
        Segment('P1 region', 'XXXX', placeholder=True),
        Segment('mapped genomic DNA', 'XXXXXXXX', placeholder=True),
        Segment('P2 region', 'XXXX', placeholder=True),
    ], label='INFERRED — nick-translated P1/P2 fragment in the SOLiD 4 guide')
    precursor.note('top', 'Figure 4 shows PCR Primer 1 and PCR Primer 2 facing inward '
                          'from the P1 and P2 arms of the reference duplex. Widths here '
                          'are symbolic, and the historical study reagent revision is unassigned.')
    translated = g.product('nick_translation_product', 'Nick-translated library mixture',
                           K.MOLECULAR, state=precursor, inferred=True)
    carried_primer1 = g.product('translated_primer1', 'Co-present Library PCR Primer 1 from the same reaction',
                                K.OLIGO, inferred=True)
    carried_primer2 = g.product('translated_primer2', 'Co-present Library PCR Primer 2 from the same reaction',
                                K.OLIGO, inferred=True)
    carried_mix = g.product('translated_pcr_mix', 'Co-present reaction catalyst from the original mix',
                            K.CATALYST, inferred=True)
    g.react('nick_translation', 'INFERRED — nick-translate the ligated library', S.EXTENSION,
            ((x, R.TEMPLATE), (mix, R.CATALYST), (primer1, R.STRUCTURAL),
             (primer2, R.STRUCTURAL)),
            (translated, carried_primer1, carried_primer2, carried_mix), source=finish_reference)
    copied = Scene.duplex(
        list(translated.state.strands['top'].segs),
        label='INFERRED — copied P1/genomic DNA/P2 interval in the SOLiD reference',
    )
    copied.note('top', 'The copied region represents the reference topology. Historical arm orders '
                'and occupancy in the study remain unassigned.')
    copied.strand('other species', [Segment('PCR companions',
                  '[original template, unused primers and reaction companions]', placeholder=True)])
    amplified = g.product('pcr_product', 'Amplified library and reaction companions',
                          K.MOLECULAR, state=copied, inferred=True)
    g.react('pcr', 'INFERRED — amplify the translated library in the same reaction mix', S.PCR,
            ((translated, R.TEMPLATE), (carried_primer1, R.STRUCTURAL),
             (carried_primer2, R.STRUCTURAL), (carried_mix, R.CATALYST)), (amplified,),
            geometry=PCRGeometry.unavailable(
                precursor, reason='Native adapter orders and actual primer registers remain open.'),
            source=finish_reference)
    cleanup_reference = 'Applied Biosystems SOLiD 4 guide PN 4445673B, Chapter 2, post-PCR column purification'
    column = g.input('post_pcr_column', 'SOLiD Library Column Purification Kit comparator',
                     K.SELECTION, inferred=True, source=cleanup_reference)
    x = g.product('post_pcr_eluate', 'Recovered amplified interval in the conditional SOLiD reference',
                  K.MOLECULAR, state=copied, inferred=True)
    column_remainder = g.product('post_pcr_column_remainder', 'Separated column workup fractions',
                                 K.WASTE, inferred=True)
    g.react('post_pcr_cleanup', 'INFERRED — recover the amplified library by column purification',
            S.CLEANUP, ((amplified, R.TEMPLATE), (column, R.SELECTION)),
            (x, column_remainder), changes_molecule=False, source=cleanup_reference)
    g.discard(column_remainder, 'Conditional reference workup; native recovery and carryover are unassigned.')
    g.declare_reviewed_scope((column.id, 'post_pcr_cleanup'), cleanup_reference)
    run_source = 'Published Supplementary Information §4' if high_mw else 'Published Supplementary Information §3'
    sequencer = g.input('abi_solid', 'ABI SOLiD', K.CONDITION, source=run_source)
    lib = g.product('library', 'Library at SOLiD submission; exact molecular geometry unassigned',
                    K.LIBRARY, state=x.state, inferred=x.inferred)
    g.react('identity', 'Submit the recovered library to ABI SOLiD', S.GENERIC,
            ((x, R.TEMPLATE), (sequencer, R.CONDITION)), (lib,), changes_molecule=False,
            source=run_source)
    g.declare_reviewed_scope((sequencer.id, 'identity', lib.id), run_source)
    g.sequence(lib,SequencingPlan(limitation='Actual source ABI SOLiD. Shortest-band experiments fourSE/twoPE; higherMW followupSE. No Illumina adapter/read primer assumed. Cleavage profiles/nucleosome deconvolution are computational; library cut sites not predicted from dyad positions.'))
    g.add_source_item(SourceItem('pending','Final published original/SI, historical ABI Fragment Preparation protocol and full local shortening oligos','Associated-source selected chemistry only; source versions/linked predecessors and kit geometry remain open.'))
    return g

def protocol_graph():return protocol_graph_for()
def selftest():
    from checks import Check
    c=Check();a=SelectedCleavage('ACGTACGT',(2,5));c('All cleavage daughters conserve template',''.join(a.fragments()),a.dna);c('Coordinate choices inferred by default',a.inferred,True)
    for cuts in ((0,),(8,),(3,2),(2,2)):
        try:SelectedCleavage('ACGTACGT',cuts);bad=False
        except ValueError:bad=True
        c('Invalid cut coordinates rejected '+str(cuts),bad,True)
    g=protocol_graph();h=protocol_graph_for(True);c('Source extra copper washed before reduction',g.steps['reduce'].inputs[0].material,'cu_wash_kept');c('No cleanup invented after RNase',g.steps['gel'].inputs[0].material,'rnase_product');c('Repair order retained',g.steps['terminator'].inputs[0].material,'klenow_product');c('HigherMW shortening distinct from ordinary adapter route',('capture_shortening' in h.steps,'adapter' in h.steps),(True,False));c('Unknown historical geometry prevents promotion',bool(g.publication_problems()),True);c.report()
if __name__=='__main__':selftest()


PAGE_FILE = 'histone-h4s47c-chemical-mapping.html'


def render_page():
    parts = [
        head('Histone H4S47C chemical mapping'),
        '<main class="wrap"><h1>Histone H4S47C chemical mapping</h1>',
        '<p><a href="01_chem.html">Research notes</a></p>',
        info('Private yeast library finishing schematic. INFERRED — SOLiD guide topology shows the '
             'copied region. The ordered historical primers, exact junctions and run assignment remain open.'),
    ]
    for high_mw, label in ((False, 'Shortest gel band'), (True, 'Shortened high-molecular-weight DNA')):
        graph = protocol_graph_for(high_mw)
        start = 'finish_shortened' if high_mw else 'adapter'
        parts.extend((f'<h2>{label}</h2>', workflow_panel(workflow_from_protocol_graph(
            graph, 'library', stop_steps=frozenset({start})))))
    return '\n'.join((*parts, '</main>'))
