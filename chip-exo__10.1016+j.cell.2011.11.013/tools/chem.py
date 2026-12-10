"""Protocol-owned source-qualified incomplete graph; no publication marker."""
from dataclasses import dataclass, replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, complement_segments, panel,
                      revcomp, workflow_from_protocol_graph, workflow_panel)
from page import head, info
from protocol_graph import AnnotationSlot, DetailView, ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition
from adapter_ligation import AdapterLigationGeometry
from protocol_views import render_annotations
from pcr import PCRGeometry

def scene(label):
    sc=Scene();sc.strand('preparation',[Segment('population','['+label+']',placeholder=True)]);return sc

def op(g,key,x,label,kind=S.MAGIC,*,reagent='source reagents; geometry unassembled',product=None,state=None,catalyst=False):
    stock=g.input(key+'_stock',reagent,K.CATALYST if catalyst else K.CONDITION)
    out=g.product(key+'_product',product or label+'; molecular mixture/remnants unassembled',K.MOLECULAR,state=state)
    kw={'reason':'Source operation established; exact molecular ends, companion species and geometry unassembled.'} if kind in {S.MAGIC,S.GENERIC} else {}
    g.react(key,label,kind,((x,R.TEMPLATE),(stock,R.CATALYST if catalyst else R.CONDITION)),(out,),**kw);return out

def cleanup(g,key,x,label,*,state=None):
    stock=g.input(key+'_condition',label,K.CONDITION)
    out=g.product(key+'_kept','Source recovered preparation; recovery and carryover unquantified',K.MOLECULAR,state=state)
    waste=g.product(key+'_waste','Actual source-separated workup fractions',K.WASTE)
    g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(stock,R.CONDITION)),(out,waste));g.discard(waste,'Source physical cleanup, no perfect partition implied.');return out

REB1_MOTIF = Segment('Native Reb1 recognition site', 'TTACCCG',
                     note='Representative native Reb1 example from Figure 1B')
NATIVE_SI = 'Rhee and Pugh 2011, NIHMS338311-supplement-01.doc, Experimental Procedures steps 2–15'
P2_SHORT = 'AGAGAATGAGG'
P2_LONG = 'AACTGCCCCGGGTTCCTCATTCTCT'
P2_EXTENSION = 'CTGCCCCGGGTTCCTCATTCTCT'
P1_SHORT = 'TCTCTATGGGCAGTCGGTGAT'
P1_LONG = 'ATCACCGACTGCCCATAGAGAGG'
P1_PCR = 'CCACTACGCCTCCGCTTTCC' + P1_SHORT
P2_PCR = 'CTGCCCCGGGTTCCTCATTCT'


def solid_adapter_stock(*, p2):
    scene = Scene()
    short, long = (P2_SHORT, P2_LONG) if p2 else (P1_SHORT, P1_LONG)
    if p2:
        body = Segment('Unpaired P2 5′ interval', long[:-len(short)])
        stem = Segment('Paired P2 stem', long[-len(short):])
        scene.strand('Long adapter strand', (body, stem), mod5='p')
    else:
        stem = Segment('Paired P1 stem', long[:len(short)])
        body = Segment('Unpaired P1 3′ end', long[len(short):])
        scene.strand('Long adapter strand', (stem, body), mod5='OH')
    member = Segment('Short adapter strand', short)
    scene.anneal('Short adapter strand', (member,), to='Long adapter strand',
                 pair=(member.name, stem.name), mod5='OH')
    return scene


def p2_retained_segments():
    return (
        Segment('Unassigned distance to strand boundary', 'NNNN', placeholder=True),
        REB1_MOTIF,
        Segment('Unassigned distance to opposing boundary', 'NNNN', placeholder=True),
        Segment('Retained genomic span', 'N' * 12, placeholder=True,
                note='Schematic width; fragment bases unassigned'),
        Segment('Native P2 primer contact', revcomp(P2_LONG)[:-2], inferred=True),
        Segment('P2 template beyond the primer footprint', revcomp(P2_LONG)[-2:],
                inferred=True),
    )


def resection_reference(*, include_digest_products=True, crosslinked=True):
    """Regional class with opposite 5′ borders and retained P2-bearing ends."""
    parts = p2_retained_segments()
    paired = parts[:3]
    reverse_paired = complement_segments(paired)
    view = Scene()
    view.strand('top', parts, label='INFERRED — first resected 5′ border')
    view.anneal('bottom', (*reverse_paired, *parts[3:]), to='top',
                pair=(reverse_paired[1].name, REB1_MOTIF.name),
                label='INFERRED — opposing P2-bearing strand')
    view.note('top', 'The two 5′ ends mark opposing resection boundaries. '
              'The distance from either end to the native Reb1 motif remains unassigned.')
    if crosslinked:
        view.note('bottom', 'Crosslinked protein remains associated in this material. '
                  'The exact attachment nucleotide is unassigned.')
    if include_digest_products:
        view.strand('digestion products', [
            Segment('Released DNA digestion products', '[digestion products]', placeholder=True)
        ])
    view.note('top', 'Flank widths are schematic. The P2 contact follows the reported nick repair '
                      'and printed extension primer; the exact resin-stage seal remains open.')
    return view


def denatured_p2_precursor():
    sc = Scene()
    sc.strand('retained', p2_retained_segments(),
              label='Selected P2-bearing single-stranded template')
    return sc


def p2_copy_scene():
    sc = Scene()
    parts = p2_retained_segments()
    daughter = complement_segments(parts[:-2])
    primer = Segment('Native P2 extension primer', P2_EXTENSION)
    sc.strand('parent', parts, label='Retained P2-bearing template')
    sc.anneal('daughter', (primer, *daughter), to='parent',
              pair=(primer.name, parts[-2].name),
              label='INFERRED — P2-primed daughter')
    sc.note('daughter', 'The printed extension primer pairs across 23 bases of the inferred '
            'adapter-derived template after nick repair.')
    return sc


def p1_ligation_product(extended):
    sc = Scene()
    copied = extended.strands['daughter'].segs[1:]
    retained = extended.strands['parent'].segs[:-2]
    regions = [
        extended.strands['daughter'].segs[0],
        *copied,
        Segment('P1 side', '[P1 adaptor region]', placeholder=True),
    ]
    sc.strand('regional library path', regions, label='Representative regional library path')
    sc.anneal('retained genomic template', retained, to='regional library path',
              pair=(retained[0].name, copied[-1].name),
              label='Opposite genomic strand of the selected library precursor')
    sc.junction('regional library path', copied[-1].name, 'P1 side',
                'P1 side at the copied λ-defined boundary')
    return sc


def qc(g,key,x,label):
    keep=g.product(key+'_retained','Sourceproductionremainder; analyticalaliquotamountnotinvented',K.MOLECULAR);test=g.product(key+'_assay','Separateanalyticalaliquotforthe sourceassay',K.QC)
    g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(keep,test));g.mark_terminal(Terminal(test.id,Disposition.QC,'Analyticalmaterialdoesnotbecomethepreparativesequencingtemplate.'));return keep

def unknown_pcr(g,key,x,label,reagent):
    f = g.input(key + '_f', 'Printed P1 PCR primer', K.OLIGO,
                state=Construct([Segment('P1 PCR primer', P1_PCR)]), source=NATIVE_SI)
    r = g.input(key + '_r', 'Printed P2 PCR primer', K.OLIGO,
                state=Construct([Segment('P2 PCR primer', P2_PCR)]), source=NATIVE_SI)
    cat = g.input(key + '_enzyme', reagent, K.CATALYST)
    copied = tuple(x.state.strands['regional library path'].segs[1:-1])
    amplified = Scene()
    amplified.strand('PCR daughter', (Segment('P2-derived arm', '[P2 end]', placeholder=True),
                                     *copied,
                                     Segment('P1-derived arm', '[P1 end]', placeholder=True)),
                      label='Representative amplified P1/P2 library')
    partner = complement_segments(copied)
    amplified.anneal('paired PCR core', partner, to='PCR daughter',
                     pair=(partner[0].name, copied[-1].name))
    amplified.strand('original P1/P2 template', x.state.strands['regional library path'].segs,
                     label='Possible original template in the PCR mixture')
    y = g.product(key + '_product', 'Amplified DNA and unresolved reaction companions',
                  K.MOLECULAR, state=amplified)
    g.react(key, label, S.PCR,
            ((x, R.TEMPLATE), (f, R.STRUCTURAL), (r, R.STRUCTURAL), (cat, R.CATALYST)),
            (y,), geometry=PCRGeometry.unavailable(
                x.state, reason='The production PCR receives P1-ligated DNA. The earlier '
                'P2-primed daughter is carried through P1 ligation; its earlier P2 contact does not establish a productive '
                'PCR contact or the order of the library primers.'))
    return y

SOURCE=('Rhee and Pugh 2011, DOI 10.1016/j.cell.2011.11.013, Cell pp. 1409 and 1417, '
        'and exact NIHMS338311 Supplement Experimental Procedures. Selected yeast SOLiD scope.')
@dataclass(frozen=True)
class SelectedResection:
    remaining:str
    removed:str
    original:str
    inferred:bool=True
    def __post_init__(self):
        if self.removed+self.remaining!=self.original:raise ValueError('ResectionmustretainwholeoriginalDNAinventory')
    def selected_complement_copy(self):return revcomp(self.remaining)
def selected_5prime_resection(sequence,stop):
    if not sequence or set(sequence)-set('ACGT') or type(stop)is not int or not 0<=stop<len(sequence):raise ValueError('Explicitsingle-strandDNAandcallerselectedphysicalstoprequired')
    return SelectedResection(sequence[stop:],sequence[:stop],sequence)
def protocol_graph():
    g=ProtocolGraph('ChIP-exo — associated2011SOLiDmain-methodscope',authority=SOURCE,representation='published_instance')
    chip_method = ('Venters and Pugh 2009, Genome Research p. 368, Chromatin '
                   'immunoprecipitation; delegated by Rhee and Pugh 2011 Experimental Procedures')
    chromatin = g.input('crosslinked_chromatin', 'Crosslinked yeast chromatin pellet after lysis',
                        K.BIOLOGICAL, primary=True, source=chip_method)
    wash_source = 'Zanton and Pugh 2004, ChIP-Chip and Microarray Expression Assays, via Venters and Pugh 2009.'
    washed = cleanup(g, 'wash_chromatin_pellet', chromatin,
                     'Wash the recovered yeast chromatin pellet before sonication',
                     state=chromatin.state)
    g.declare_reviewed_scope(('wash_chromatin_pellet', 'wash_chromatin_pellet_condition'),
                             wash_source)
    sonication = g.input('chip_sonication', 'Predecessor chromatin sonication', K.CONDITION)
    sheared = g.product('sheared_chromatin', 'Sheared crosslinked yeast chromatin', K.MOLECULAR)
    g.react('shear_chromatin', 'Sonicate the recovered yeast chromatin pellet',
            S.FRAGMENTATION, ((washed, R.TEMPLATE), (sonication, R.CONDITION)),
            (sheared,), source=chip_method)
    resin = g.input('chip_resin', 'Antibody capture on Sepharose; exact selected reagent open',
                    K.SELECTION)
    x = g.product('chip', 'Immunoprecipitated crosslinked chromatin still on Sepharose',
                  K.MOLECULAR)
    nonretained = g.product('chip_nonretained', 'Chromatin outside the affinity-captured fraction',
                            K.MOLECULAR)
    g.react('capture_chromatin', 'Immunoprecipitate the sheared chromatin and retain resin',
            S.AFFINITY_CAPTURE, ((sheared, R.TEMPLATE), (resin, R.SELECTION)),
            (x, nonretained), source=chip_method)
    g.mark_terminal(Terminal(
        nonretained.id, Disposition.UNRESOLVED,
        'Outside the on-resin ChIP-exo library route. Exact workup and fate remain open.'))
    g.declare_reviewed_scope(
        ('crosslinked_chromatin', 'chip_sonication', 'shear_chromatin',
         'chip_resin', 'capture_chromatin'), chip_method)
    x=op(g,'polish',x,'Sourceon-resinDNApolishing',S.END_REPAIR,reagent='ExactchemistrySIenzyme/endsunreviewed',catalyst=True, state=scene('Polished DNA retained on immunoprecipitation resin; exact ligating ends unassigned'))
    ligation_source = NATIVE_SI
    a=g.input('p2_adapter','Original SOLiD P2 adapter stock',K.ADAPTER,
              state=solid_adapter_stock(p2=True),source=ligation_source)
    cat=g.input('p2_ligase','T4 DNA ligase for native P2 attachment',K.CATALYST)
    ligated_view = Scene.duplex(
        [Segment('Resin-bound DNA flank', 'XXXX', placeholder=True), REB1_MOTIF,
         Segment('Opposing DNA flank', 'XXXX', placeholder=True)],
        label='Representative duplex within the P2-ligated preparation')
    ligated_view.note('top', 'The P2 attachments are outside this regional view. Exact ends and adapter occupancy remain open.')
    y = g.product('p2_product', 'P2-bearing chromatin DNA and co-present unligated material',
                  K.MOLECULAR, state=ligated_view)
    g.react('p2_ligate','Sourceon-resinP2adapterligation',S.LIGATION,
            ((x,R.TEMPLATE),(a,R.STRUCTURAL),(cat,R.CATALYST)),(y,),source=ligation_source,
            geometry=AdapterLigationGeometry.unavailable(
                'The exact printed stem and 5′ phosphate are known. The attachment register of P2 at the native polished end remains open.',
                x.state,a.state))
    nick_repaired=op(g,'nick_repair',y,'Repair nicks after on-resin P2 attachment',S.EXTENSION,
                     reagent='Phi29 DNA polymerase for the reported nick repair',
                     catalyst=True,state=y.state)
    x=op(g,'lambda',nick_repaired,'INFERRED — λ exonuclease resects opposing 5′ strands toward crosslink barriers',S.DIGESTION,reagent='Sourcelambdaexonuclease;stopdistribution/yieldnotpredicted',catalyst=True,product='Selected resected DNA plus digestion products, unresected DNA and reaction companions',
         state=resection_reference())
    x=op(g,'recjf',x,'Digest accessible single-stranded DNA with RecJf after λ resection',
         S.DIGESTION,reagent='RecJf exonuclease',catalyst=True,state=x.state)
    x=cleanup(g,'elute',x,'Recover the tagged yeast ChIP DNA by TEV release from resin',
              state=resection_reference(include_digest_products=False))
    resected = resection_reference(include_digest_products=False, crosslinked=False)
    x=op(g,'pk',x,'Sourcecrosslinkreversal/proteinaseK65C',S.DEPROTEINIZATION,reagent='SourcePK/65C;detailedconditionsunreviewed',catalyst=True,product='DNAincludingselectedresectionproductsplusprotein/peptideremnantsandreagentsuntilprecipitation',state=resected)
    x=cleanup(g,'ethanol',x,'Recover DNA by organic extraction and ethanol precipitation', state=resected)
    g.declare_reviewed_scope(
        ('polish', 'polish_stock', a.id, 'p2_ligase', 'p2_ligate', 'nick_repair', 'nick_repair_stock',
         'lambda', 'lambda_stock', 'recjf', 'recjf_stock',
         'elute', 'elute_condition', 'pk', 'pk_stock', 'ethanol', 'ethanol_condition'),
        ligation_source + ', on-resin and post-elution operation order. '
        'Exact adapter chemistry and delegated workup details remain open.')
    heat = g.input('denature_stock', 'Source 95 °C denaturation', K.CONDITION)
    denatured = denatured_p2_precursor()
    denatured.strand('companion', [Segment('Co-present DNA strands', '[unassigned]', placeholder=True)],
                     label='Other separated strands in the same denatured material')
    selected_strand = g.product('denature_p2_strand', 'Selected P2-bearing strand',
                                K.MOLECULAR, state=denatured_p2_precursor())
    companion = g.product('denature_companions', 'Co-present separated strands', K.MOLECULAR)
    g.react('denature', 'Denature the recovered DNA at 95 °C', S.STRAND_SEPARATION,
            ((x, R.TEMPLATE), (heat, R.CONDITION)), (selected_strand, companion))
    retained = g.product('denature_p2', 'Denatured DNA mixture containing the selected P2-bearing strand',
                         K.MOLECULAR, state=denatured)
    g.react('view_denatured_p2_stock', 'Identify the denatured strands present in the same reaction',
            S.GENERIC, ((selected_strand, R.TEMPLATE), (companion, R.TEMPLATE)), (retained,),
            changes_molecule=False, source=g.authority)
    g.declare_reviewed_scope((heat.id, 'denature', 'view_denatured_p2_stock'), ligation_source)
    primer = g.input('p2_primer', 'Native SOLiD P2 extension primer', K.OLIGO,
                     state=Construct([Segment('P2 extension primer order', P2_EXTENSION)]),
                     source=NATIVE_SI)
    enzyme = g.input('extension_enzyme', 'Phi29 DNA polymerase', K.CATALYST, source=NATIVE_SI)
    y = g.product('extended', 'Selected duplex after P2-primed copying', K.MOLECULAR,
                  state=p2_copy_scene(), inferred=True)
    source_extension = NATIVE_SI + ', step 10'
    nt = g.input('p2_extension_nt', 'Primer-extension DNA nucleotides', K.MOLECULAR,
                 source=source_extension)
    conditions = g.input('p2_extension_buffer', 'Phi29 reaction buffer', K.CONDITION,
                         source=source_extension)
    g.react('p2_extend', 'Extend the native P2 primer on denatured DNA',
            S.EXTENSION, ((retained,R.TEMPLATE), (primer,R.STRUCTURAL),
                          (enzyme,R.CATALYST), (nt,R.NUCLEOTIDES), (conditions,R.CONDITION)),
            (y,), source=source_extension)
    g.declare_reviewed_scope((enzyme.id, nt.id, conditions.id, 'p2_extend'), source_extension)
    g.declare_reviewed_scope((primer.id,), ligation_source + ', P2 priming after strand separation.')
    p2_reference_source = ('Rhee and Pugh 2012, PMC3813302, SOLiD 2.0 library-construction '
                           'oligonucleotide table and primer-extension procedure')
    p2_order = 'CTGCCCCGGGTTCCTCATTCT'
    p2_adapter_order = 'AGAGAATGAGGAACCCGGGGCAGTT'
    paired = revcomp(p2_order)
    index = p2_adapter_order.index(paired)
    reference = Scene()
    footprint = Segment('SOLiD 2.0 P2 binding interval', p2_adapter_order[index:index + len(paired)],
                        inferred=True)
    reference.strand('adapter reference', [
        Segment('P2 bases before contact', p2_adapter_order[:index], inferred=True),
        footprint,
        Segment('P2 bases after contact', p2_adapter_order[index + len(paired):], inferred=True),
    ])
    reference.anneal('P2 primer reference', [Segment('Published P2 primer', p2_order, inferred=True)],
                     to='adapter reference', pair=('Published P2 primer', footprint.name))
    g.annotate(DetailView('p2_extend', 'INFERRED — P2 primer contact on the SOLiD 2.0 reference',
                          p2_reference_source + '. The original 2011 supplement specifies a different, longer native extension primer.',
                          reference))
    a=g.input('p1_adapter','Original SOLiD P1 adapter stock',K.ADAPTER,
              state=solid_adapter_stock(p2=False),source=ligation_source)
    cat=g.input('p1_ligase','T4 DNA ligase for native P1 attachment',K.CATALYST)
    x=g.product('p1_product','SourceP1/P2libraryclassesplusunligatedtemplates/adapters/remnants;fulllibraryunassembled',K.MOLECULAR,state=p1_ligation_product(y.state))
    g.react('p1_ligate','SourceP1adapterligationatlambda-definedend',S.LIGATION,
            ((y,R.TEMPLATE),(a,R.STRUCTURAL),(cat,R.CATALYST)),(x,),source=ligation_source,
            geometry=AdapterLigationGeometry.unavailable(
                'P1 joins at the reported exonuclease-defined boundary after P2-primed copying. '
                'The exact native end chemistry and strand pairing remain open.',y.state,a.state))
    x=cleanup(g, 'clean_p1', x, 'Recover the P1-ligated DNA with AMPure', state=x.state)
    x=unknown_pcr(g,'pcr',x,'Amplify with the printed P1 and P2 PCR primers','Taq DNA polymerase and PfuTurbo')
    source = NATIVE_SI
    g.declare_reviewed_scope(('p1_adapter', 'p1_ligase', 'p1_ligate', 'clean_p1', 'clean_p1_condition',
                              'pcr_f', 'pcr_r', 'pcr_enzyme', 'pcr'), source)
    gel = g.input('gel_selection', 'Select 120–160 bp PCR products from agarose',
                  K.SELECTION, source=source)
    selected = g.product('selected_gel_fraction', 'Gel fraction containing amplified library',
                         K.MOLECULAR, state=x.state, source=source)
    off_band = g.product('gel_nonretained', 'Material outside the retained library fraction',
                          K.WASTE, source=source)
    g.react('gel', 'Select the amplified SOLiD library fraction on a gel', S.SELECTION,
            ((x, R.TEMPLATE), (gel, R.SELECTION)), (selected, off_band), source=source)
    g.discard(off_band, 'Outside the source-selected gel-purified library fraction.')
    lib = g.product('library', 'Library recovered from the gel for SOLiD acquisition',
                    K.LIBRARY, state=selected.state, source=source)
    recovery = g.input('gel_recovery_condition', 'Published gel purification; extraction method unassigned',
                       K.CONDITION, source=source)
    g.react('recover_library', 'Recover the selected library for SOLiD sequencing',
            S.EXTRACTION, ((selected, R.TEMPLATE), (recovery, R.CONDITION)), (lib,),
            changes_molecule=False,
            reason='The main article specifies gel purification but gives no recovery recipe.',
            source=source)
    platform = g.input('solid_platform', 'Applied Biosystems SOLiD genome sequencer',
                       K.CONDITION, source=source)
    submitted = g.product('submitted_solid_library', 'Recovered ChIP-exo library submitted for sequencing',
                          K.LIBRARY, state=lib.state, source=source)
    g.react('submit_solid_library', 'Submit the gel-purified ChIP-exo library for sequencing',
            S.GENERIC, ((lib, R.TEMPLATE), (platform, R.CONDITION)),
            (submitted,), changes_molecule=False, source=source)
    g.declare_reviewed_scope((gel.id, 'gel', recovery.id, 'recover_library', platform.id,
                              'submit_solid_library', submitted.id), source)
    g.sequence(submitted, SequencingPlan(
        acquisition="unspecified",
        limitation="Published Experimental Procedures report an Applied Biosystems SOLiD genome "
                   "sequencer and report archive submission SRA044886. The later MACE paper separately "
                   "analyzes the original Reb1 data and describes an Illumina P5 adapter for its "
                   "own libraries. Original read roles, cycle counts and primer placement remain "
                   "unassigned. Reported strand-specific peak positions are calculated after acquisition."))
    g.add_source_item(SourceItem(
        'native_solid_library_sources', 'Native SOLiD sealing, PCR contacts and instrument preparation',
        'The exact 2011 supplement gives the P2/P1 and PCR orders. Full occupied seals and PCR '
        'contacts, study SOLiD run-preparation instructions and programmed cycles remain open.'))
    return g
PAGE_FILE = 'chip-exo.html'


def render_page():
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    terminal = 'submitted_solid_library'
    states = graph.materials
    route = Workflow(MolecularState('Selected resin-bound yeast ChIP DNA after polishing and P2 ligation',
                                   tuple(states['p2_product'].state.rows())), track_graph=False)
    route.react('Resect the accessible 5′ strands toward the crosslink barrier',
                states['lambda_product'].state.rows(), name='INFERRED — opposing λ exonuclease boundaries')
    route.react('Release the DNA, remove protein and copy the P2-bearing strand',
                states['extended'].state.rows(), name='INFERRED — P2-primed copy',
                note='After λ and RecJf treatment, the retained genomic interval is copied from '
                     'a checked 23-base native P2 primer contact.')
    route.react('Add P1 at the copied λ boundary', states['p1_product'].state.rows(),
                name='Representative P1/P2 library precursor')
    route.react('Amplify the ligated material and recover the gel-selected library',
                states[terminal].state.rows(), name='Selected material for SOLiD sequencing')
    return '\n'.join((
        head('ChIP-exo'), '<main class="wrap"><h1>ChIP-exo</h1>',
        '<p><a href="01_chemistry.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table((read_spec('Sequencing output', None,
                                    'SOLiD tag from the λ-defined boundary in yeast DNA', 'include'),),
                        graph.sequencing[terminal].limitation),
        info('The analysis calls forward- and reverse-strand peaks separately and pairs them '
             'around the binding site. These peak pairs are derived after alignment.'),
        panel(states[terminal].state.rows(),
              caption='Regional Reb1 library. The source shows the native binding motif. '
                      'The recovered supplement identifies the P1 and P2 stocks. '
                      'Full occupied seals and loaded read sites remain open.'),
        '<h2>From ChIP-retained chromatin to the SOLiD library</h2>',
        workflow_panel(route),
        '<details><summary>Full yeast ChIP, end processing and SOLiD library preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, terminal)),
        '</details>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW, collapse_detail_views=True),
        '</main>',
    ))


def selftest():
    from checks import Check
    c=Check();a=selected_5prime_resection('ACGTGCC',3)
    c('resectionretainsremovedandremainingDNA',a.removed+a.remaining,a.original)
    c('selectednewcopyiscomplementnotnativeidentity',a.selected_complement_copy(),'GGCA')
    c('callerselectedreferenceinferred',a.inferred,True)
    try:selected_5prime_resection('ACGT',4);bad=False
    except ValueError:bad=True
    c('stopbeyondretainedDNArejected',bad,True)
    g=protocol_graph()
    c('Digested material reaches RecJf before physical elution',
      (g.steps['recjf'].inputs[0].material, g.steps['elute'].inputs[0].material),
      ('lambda_product', 'recjf_product'))
    c('The P2 extension uses the denatured stock as one template input',
      tuple(port.material for port in g.steps['p2_extend'].inputs if port.role is R.TEMPLATE),
      ('denature_p2',))
    c('Both strand populations stay in the same stock',
      tuple(port.material for port in g.steps['view_denatured_p2_stock'].inputs),
      g.steps['denature'].outputs)
    c('Co-present strands remain in the denatured stock',
      set(g.materials['denature_p2'].state.strands), {'retained', 'companion'})
    c('P1ligationfollowsP2copying',g.steps['p1_ligate'].inputs[0].material,'extended')
    p1 = g.materials['p1_product'].state.strands
    extended = g.materials['extended'].state.strands
    c('P1 ligation retains both genomic strands of the prior extension duplex',
      (p1['regional library path'].segs[1:-1], p1['retained genomic template'].segs,
       p1['retained genomic template'].partner),
      (extended['daughter'].segs[1:], extended['parent'].segs[:-2], 'regional library path'))
    c('Reb1 motif remains on the selected strand through DNA release and protein removal',
      tuple(g.materials[key].state.strands['top'].segs[1].top
            for key in ('lambda_product', 'elute_kept', 'pk_product')), ('TTACCCG',) * 3)
    c('The selected P1/P2 PCR daughter carries the complementary motif',
      g.materials['pcr_product'].state.strands['PCR daughter'].segs[3].top, 'CGGGTAA')
    c('sourceSI/geometryboundariespreventpromotion',bool(g.publication_problems()),True);c.report()
if __name__=='__main__':selftest()
