"""Protocol-owned TOP-seq graph and page for the human Ion Proton library."""
from dataclasses import dataclass, replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, feature, revcomp,
                      workflow_from_protocol_graph, workflow_panel)
from endprep import EndPreparedDuplex, dA_tailed_scene
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SourceCoverage,SourceClaim,SourceDiscrepancy,SequencingPlan,Terminal,Disposition,DetailView,AnnotationSlot
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry

def op(g,key,x,label,kind=S.MAGIC,*,reagent='source reagents; geometry unassembled',product=None,state=None,catalyst=False,extra_inputs=()):
    stock=g.input(key+'_stock',reagent,K.CATALYST if catalyst else K.CONDITION)
    out=g.product(key+'_product',product or label+'; molecular mixture/remnants unassembled',K.MOLECULAR,state=state)
    kw={'reason':'Source operation established; exact molecular ends, companion species and geometry unassembled.'} if kind in {S.MAGIC,S.GENERIC} else {}
    g.react(key,label,kind,((x,R.TEMPLATE),(stock,R.CATALYST if catalyst else R.CONDITION))+tuple(extra_inputs),(out,),**kw);return out

def cleanup(g,key,x,label,*,state=None):
    stock=g.input(key+'_condition',label,K.CONDITION)
    out=g.product(key+'_kept','Source recovered preparation; recovery and carryover unquantified',K.MOLECULAR,state=state)
    waste=g.product(key+'_waste','Actual source-separated workup fractions',K.WASTE)
    g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(stock,R.CONDITION)),(out,waste));g.discard(waste,'Source physical cleanup, no perfect partition implied.');return out


SOURCE=('Published version of record, Molecular Cell 65:554–564.e1–e6 (Cell Press mmc5 '
        'Article plus Supplemental Information), STAR Methods Key Resources and Steps 1–5, '
        'read processing, and Figures S1–S2; associated accepted manuscript PMC5291818 '
        'agrees for the chemistry used here. DOI 10.1016/j.molcel.2016.12.012.')
A1='GATTGGAAGAGTGGTTCAGCAGGAATGCTGAG'
A2='ACACTCTTTCCCTACATGACACTCTTCCAATCT'
TO_METHODS='T(alkyneU)TTATATATTTATTGGAGACTGACTACCAGATGTAACA'
TO_TABLE='(alkyneU)TTATATATTTATTGGAGACTGACTACCAGATGTAACA'
EP = 'TGTTACATCTGGTAGTCAGTCTCCAATAAATATAT'
FUSION_A1 = 'CCATCTCATCCCTGCGTGTCTCCGACTCAGCTAAGGTAACTGTTACATCTGGTAGTCAGTCTC'
FUSION_A6 = 'CCATCTCATCCCTGCGTGTCTCCGACTCAGTAAGGAGAACTGTTACATCTGGTAGTCAGTCTC'
FUSION_A2 = 'CCTCTCTATGGGCAGTCGGTGATCACTCTTTCCCTACATGACACT'
SOURCE_OLIGO_EXCEPTIONS = {
    'fusion_r': 'The Key Resources trP1–A2 order spans JATS extraction lines 357–359, with an '
                'internal extraction space on line 358. The local selftest matches the complete '
                'named order after joining its whitespace. Independently verified and approved '
                'by the coordinator on 2026-12-07 for this input only.',
}


def tether_primer_contact():
    shared_body = 'TTATATATTTATTGGAGACTGACTACCAGATGTAACA'
    target = revcomp(EP)
    prefix, contact, suffix = shared_body.partition(target)
    if not contact or suffix:
        raise ValueError('The printed EP body must pair to the shared TO 3′ interval')
    body = Segment('Shared TO pairing interval', contact)
    primer = Segment('EP pairing interval', EP)
    view = Scene()
    view.strand('TO', [Segment('Unpaired TO upstream region', '[5′ tether region]', placeholder=True),
                       Segment('Shared unpaired base', prefix), body])
    view.anneal('EP', [primer], to='TO', pair=(primer.name, body.name),
                label='EP order with LNA positions unassigned')
    return view


def regional_barcode_primer():
    varying = [i for i, (a, b) in enumerate(zip(FUSION_A1, FUSION_A6, strict=True)) if a != b]
    start, end = varying[0], varying[-1] + 1
    return Construct((
        Segment('Fixed 5′ fusion arm', FUSION_A1[:start]),
        Segment('Minimum variable barcode window', 'N' * (end - start), placeholder=True,
                feature=feature('top_barcode_interval', 'sample_index', 'unknown',
                                note='Variable interval across two printed orders. Full barcode boundaries and selected member remain open.')),
        Segment('Fixed barcode-primer and EP-side tail', FUSION_A1[end:]),
    ), name='A–EP barcode primer family')

@dataclass(frozen=True)
class SelectedTether:
    dna:str
    cytosine:int
    stage:str='native'
    def __post_init__(self):
        if not self.dna or set(self.dna)-set('ACGT') or type(self.cytosine)is not int or not 0<=self.cytosine<len(self.dna)-1 or self.dna[self.cytosine:self.cytosine+2]!='CG':raise ValueError('explicit selected unmodified CpG cytosine required')
        if self.stage not in {'native','azide','tethered'}:raise ValueError('source tag stage required')
    def tag(self):
        if self.stage!='native':raise ValueError('tag only native selected uCG class')
        return replace(self,stage='azide')
    def tether(self):
        if self.stage!='azide':raise ValueError('CuAAC tethering needs azide-tagged DNA')
        return replace(self,stage='tethered')
    def selected_copied_region(self,template_path):
        # Relation for explicitly chosen template coordinates, not full EP-derived
        # first strand or prediction of unresolved proximity-driven invasion.
        if self.stage!='tethered' or not template_path or any(type(i)is not int or not 0<=i<len(self.dna) for i in template_path) or any(a<=b for a,b in zip(template_path,template_path[1:])):raise ValueError('explicit3to5path on tethered DNA required')
        return ''.join({'A':'T','C':'G','G':'C','T':'A'}[self.dna[i]] for i in template_path)

def adapter(seq,name,phosphate=False):
    sc=Scene();sc.strand(name,[Segment(name,seq)],mod5='phosphate' if phosphate else '');return sc

def adapter_duplex():
    """Representative 13-base placement of the printed A1 and A2 strands."""
    duplex = Scene()
    duplex.strand('A1', [Segment('A1 stem', A1[:13]), Segment('A1 arm', A1[13:])],
                  mod5='phosphate')
    duplex.anneal('A2', [Segment('A2 arm', A2[:-14]), Segment('A2 stem', A2[-14:-1]),
                         Segment('A2 terminal T', A2[-1:])],
                   to='A1', pair=('A2 stem', 'A1 stem'),
                   unpaired=('A2 arm', 'A2 terminal T'))
    duplex.ligation_end('A2', 'A2 terminal T', kind='cohesive',
                        polarity='3-prime', owner='adapter')
    return duplex


PAGE_FILE = 'top-seq.html'


def render_page():
    from page import head, info
    from protocol_views import SequencingReadout, SourceRead, assemble_page

    graph = protocol_graph()
    plan = graph.sequencing['proton_library']
    title = 'TOP-seq'
    start = graph.materials['atail_clean_kept']
    route = Workflow(MolecularState('Recovered dA-tailed human genomic fragment', tuple(start.state.rows())),
                     track_graph=False)
    for key, title_text, caption in (
        ('ligated', 'Add the A1/A2 adapter stock',
         'The inferred A2 3′ dT pairs with a genomic 3′ dA during ligation. '
         'One conditional A2-bearing route is shown.'),
        ('tether_mix', 'Attach the tethered oligo at a tagged CpG',
         'A covalent side chain joins the tether to the original DNA. The two printed '
         'tether orders differ by a 5′ T and share the region recognized by EP.'),
        ('top_extension', 'Prime a copy near the tether',
         'EP starts a selected copy that reaches the A2-derived interval. The local '
         'genomic start and the native priming register remain open.'),
        ('amp', 'Amplify the selected genomic copy',
         'An inferred founding copy provides the EP-side contact for the barcoded '
         'fusion primer. Its fixed A arm and variable index interval now flank the insert.'),
        ('size_kept', 'Select library fragments for sequencing',
         'The retained pool contains copied genomic inserts of the selected size. '
         'The published design places Read 1 at the A arm.'),
    ):
        output = graph.materials[key]
        route.react(title_text, output.state.rows(), name=title_text, note=caption)
    return assemble_page(graph, [
        head(title), f'<main class="wrap" data-protocol-complete="true"><h1>{title}</h1>',
        '<p>TOP-seq reports where copies began near unmodified CpGs in human genomic DNA. '
        'An engineered methyltransferase puts an azide on unmodified CpG cytosines, a '
        'clicked oligo then primes a local copy, and PCR adds the Ion Torrent ends. '
        '<a href="#sequencing-readout">Jump to the sequencing readout</a>.</p>',
        info('<a href="https://doi.org/10.1016/j.molcel.2016.12.012">Stasevskij et al. '
             '(2017)</a>, human genomic Ion Proton library. The adapter stem register, the '
             'A2-bearing copy route and the PCR contacts are inferred from the printed '
             'oligos. LNA and phosphorothioate positions, the selected sample barcode and '
             'the native priming register are not drawn.'),
        AnnotationSlot.INTRO,
        '<h2>From the tethered human DNA to the indexed library</h2>',
        workflow_panel(route),
        '<details><summary>Full human genomic library preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'proton_library')), '</details>',
        '<details><summary>Tether and fusion-primer contacts</summary>',
        AnnotationSlot.BEFORE_WORKFLOW, AnnotationSlot.AFTER_WORKFLOW, '</details>',
        SequencingReadout(
            'proton_library',
            note='One variable-length Ion Proton read starts in the A arm of the barcode '
                 'fusion primer and runs through EP into the copied genomic DNA. The read '
                 'start is a positional signal: the human analysis keeps alignments that '
                 'begin within three bases of a reference CpG.',
            caption='INFERRED — selected indexed TOP-seq library; barcode window and junctions open',
            reads=(SourceRead('Read 1', None, plan.read_uses['Read 1'], 'include'),)),
        f'<p>{plan.limitation} Published Figure S1 shows copies from either strand in '
        'model DNA; the strand of the selected human copy remains unassigned.</p>',
        '<p><a href="01_top_seq.html">Research notes and source scope</a></p>',
        '</main>',
    ])


def protocol_graph():
    g=ProtocolGraph('TOP-seq',authority=SOURCE,representation='published_instance')
    x=g.input('genomic','Selected source human genomic DNA; methylation state and site positions unassigned',K.MOLECULAR,primary=True)
    x=op(g,'sonicate',x,'Sonicate genomic DNA',S.FRAGMENTATION,reagent='Bioruptor UCD-200 in EB buffer to a 150–200 bp peak')
    methylase=g.input('mtag_enzyme','Engineered M.SssI (Q142A/N370A in the cited mTAG original)',K.CATALYST)
    donor=g.input('mtag_donor','Actual source Ado6azide200uM contribution; cofactor chemical form from selected source, no nucleotide replacement',K.MOLECULAR)
    tnb=g.input('tnb','Actual source TNB reaction-buffer allocation, with BSA0.1mg/ml copresent',K.MOLECULAR)
    bsa=g.product('mtag_bsa','BSA0.1mg/ml component of same actual TNB buffer allocation',K.MOLECULAR)
    salts=g.product('tnb_buffer','Tris/NaCl buffer condition from same actual TNB allocation',K.CONDITION)
    g.react('tnb_components','Expose BSA and buffer components of same actual TNB stock; not physical separation or fresh doses',S.GENERIC,((tnb,R.STRUCTURAL),),(bsa,salts),changes_molecule=False)
    x=op(g,'mtag',x,'Transfer azide side chains to unmodified CpG cytosines',S.CHEMICAL_CONVERSION,reagent='eM.SssI 0.5–1 µM and Ado-6-azide 200 µM, 30 °C for 1 h; actual TNB/BSA components supplied from the one declared buffer allocation',product='Azide-derivatized selected unmodified CpG DNA plus other genomicDNA/enzyme/cofactor remnants; no C substitution',extra_inputs=((methylase,R.CATALYST),(donor,R.STRUCTURAL),(bsa,R.STRUCTURAL),(salts,R.CONDITION)))
    x=op(g,'pk',x,'Digest the methyltransferase with proteinase K',S.DEPROTEINIZATION,product='AzideDNA plus proteolytic debris and other material retained until column',reagent='Actual source ProteinaseK0.2mg/ml contribution;55C30min programme',catalyst=True)
    x=cleanup(g,'tag_clean',x,'GeneJet PCR purification column')
    insert = Construct([Segment('unknown genomic insert', 'XXX...XXX', placeholder=True)],
                       name='Azide-tagged genomic DNA')
    blunt = Scene.duplex(list(insert), label='Selected blunt end-repaired duplex')
    tailed = dA_tailed_scene(EndPreparedDuplex(insert, five_prime_phosphate=None,
                                                    five_prime_phosphates=(None, None)),
                             label='Selected genomic duplex with opposing 3′ dA overhangs')
    x=op(g,'end_repair',x,'Blunt and phosphorylate the fragment ends',S.END_REPAIR,reagent='Thermo DNA End Repair Kit enzymes, vendor conditions',catalyst=True,state=blunt)
    x=cleanup(g,'end_clean',x,'GeneJet purification column',state=blunt)
    datp=g.input('atail_datp','Actual source dATP0.5mM contribution in Klenow reaction',K.MOLECULAR)
    x=op(g,'atail',x,'Add a 3′ dA to each fragment end',S.TAILING,reagent='Klenow exo− with 0.5 mM dATP, 37 °C for 45 min; 75 °C for 15 min',catalyst=True,extra_inputs=((datp,R.STRUCTURAL),),state=tailed)
    x=cleanup(g,'atail_clean',x,'GeneJet purification column',state=tailed)
    a=g.input('a1','Source5phosphate A1',K.ADAPTER,state=adapter(A1,'a1',True));b=g.input('a2','Source A2; no invented phosphate',K.ADAPTER,state=adapter(A2,'a2'));enzyme=g.input('t4ligase','SourceT4DNAligase15U',K.CATALYST)
    paired = g.product('paired_adapters', 'Annealed A1/A2 adapter stock', K.ADAPTER,
                       state=adapter_duplex(), inferred=True)
    g.react('anneal_adapters', 'INFERRED — pair A1 and A2 in the reported adapter stock',
            S.BINDING, ((a, R.TEMPLATE), (b, R.STRUCTURAL)), (paired,),
            source='Associated manuscript PMC5291818, Methods Step 2 and Key Resources')
    regional_product = Scene()
    regional_product.strand('adapter-bearing original',
                            [Segment('Source A2 interval', A2, inferred=True), *insert],
                            label='INFERRED — one A2-bearing genomic strand')
    regional_product.note('adapter-bearing original', 'Only the strand followed in the selected '
                          'copying path is drawn. Native seals and other adapter ends remain open.')
    y = g.product('ligated', 'A1/A2-adapter-ligated DNA and retained reaction companions',
                  K.MOLECULAR, state=regional_product, inferred=True)
    g.react('ligate', 'Ligate the annealed A1/A2 stock to dA-tailed genomic fragments',
            S.LIGATION, ((x,R.TEMPLATE),(paired,R.STRUCTURAL),(enzyme,R.CATALYST)), (y,),
            geometry=AdapterLigationGeometry.known(
                'cohesive', x.state, paired.state,
                statement='The inferred 13-base paired register of the printed adapters places '
                          'the A2 terminal T opposite the recovered DNA dA. The contact is '
                          'conditional; the sealed product remains unassembled.'))
    stopped = op(g, 'inactivate_ligase', y, 'Heat-inactivate ligase before column recovery',
                 S.THERMAL_TREATMENT, reagent='Source 65 °C for 10 min', state=y.state,
                 product='Adapter-bearing DNA and inactivated ligation mixture')
    x=cleanup(g,'lig_clean',stopped,'Zymo DNA Clean & Concentrator-5 column',state=stopped.state)
    to=g.input('to','Alkyne-U tethered oligo (TO); the two printed 5′ orders differ by one T',K.OLIGO)
    tethered_view = Scene()
    tethered_view.strand('tethered original', regional_product.strands['adapter-bearing original'].segs,
                        label='INFERRED — A2-bearing strand with a covalently tethered oligo')
    tethered_view.note('tethered original', 'The selected azide site acquires a tether. '
                       'Its location within the genomic segment is unassigned.')
    catalyst=g.input('cu','Source CuBr:TBTA3.3mM/60–65%DMSO',K.CATALYST)
    y=g.product('tether_mix','Covalently tethered genomicDNA/TO classes plus freeTO/adapters/reagent remnants',
                K.MOLECULAR,state=tethered_view,inferred=True)
    click_program=g.input('tether_program','10 µM TO, 3.3 mM CuBr:TBTA in 60–65% DMSO, 45 °C for 2.5 or 6 h',K.CONDITION)
    g.react('tether','Click the alkyne tethered oligo onto azide-tagged CpG sites',S.CHEMICAL_CONVERSION,((x,R.TEMPLATE),(to,R.STRUCTURAL),(catalyst,R.CATALYST),(click_program,R.CONDITION)),(y,))
    x=cleanup(g,'tether_clean',y,'Dilute DMSO below 1% and recover on a Zymo Clean & Concentrator-25 column',state=y.state)
    g.annotate(DetailView(
        x.id, 'TO–EP contact common to both printed TO orders',
        'The shared 3′ TO interval pairs to the printed EP base order. '
        'The modified 5′ tether lies upstream of the contact. Native occupancy, '
        'LNA positions, and the extension register on genomic DNA remain open.',
        state=tether_primer_contact()))

    nt=g.input('top_nt','Actual source dNTP0.2mM contribution to50ul TOP reaction',K.MOLECULAR)
    ep=g.input('ep','Source EP body with custom LNA positions unassembled',K.OLIGO,
               state=adapter(EP,'EP'))
    pfu=g.input('pfu','SourcePfu5U',K.CATALYST)
    copied_insert = Segment('Selected copied genomic interval', 'XXXX...XXXX', placeholder=True)
    a2_arm = regional_product.strands['adapter-bearing original'].segs[0]
    top_copy = Construct((Segment('Retained EP body', EP), copied_insert,
                          Segment('Copied A2 interval', revcomp(a2_arm.top), inferred=True)),
                         name='Conditional selected EP-primed strand')
    copy_scene = Scene()
    copy_scene.strand('TOP copy', list(top_copy), label='INFERRED — selected EP copy reaching A2')
    y=g.product('top_extension','Conditional EP-primed genomic DNA copies with original covalently tagged templates and reaction companions',K.MOLECULAR,state=copy_scene,inferred=True)
    top_program=g.input('top_program','One cycle: 95 °C 1 min, 65 °C 1 min, 72 °C 1 min',K.CONDITION)
    g.react('top','Prime Pfu copying from EP bound to the tether',S.EXTENSION,((x,R.TEMPLATE),(ep,R.STRUCTURAL),(pfu,R.CATALYST),(nt,R.STRUCTURAL),(top_program,R.CONDITION)),(y,))
    aliquot=g.product('pcr_aliquot','TOP reaction aliquot taken into PCR',K.MOLECULAR,state=y.state);rest=g.product('top_remainder','Remaining TOP reaction; later fate unassigned',K.MOLECULAR);g.react('allocate','Take an aliquot of the TOP reaction into PCR',S.SPLIT,((y,R.TEMPLATE),),(aliquot,rest));g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'Unallocated source mixture retained.'))
    barcode = regional_barcode_primer()
    f = g.input('fusion_f', '63-nt EP-side barcode-primer family; exact member and PS positions unassigned',
                K.OLIGO, chemical_state=barcode, source=SOURCE)
    reverse_primer = Scene()
    reverse_primer.strand('trP1–A2', [Segment('trP1–A2 fixed base order', FUSION_A2)])
    reverse_primer.note('trP1–A2', 'The source reports phosphorothioate modification; bond positions remain open.')
    a2_primer = Construct((Segment('trP1–A2 fixed base order', FUSION_A2),), name='trP1–A2')
    r = g.input('fusion_r', '45-nt trP1–A2 primer from Key Resources',
                K.OLIGO, state=reverse_primer, chemical_state=a2_primer, source=SOURCE)
    master = g.input('maxima', 'Source 2× Maxima Hot Start PCR Master Mix', K.MOLECULAR)
    poly=g.product('maxima_polymerase','Polymerase component from actual Maxima master allocation',K.CATALYST)
    nts=g.product('maxima_nt','Nucleotide component from same actual Maxima master allocation; formulation unassigned',K.MOLECULAR)
    buffer=g.product('maxima_buffer','Buffer component from same actual Maxima master allocation; formulation unassigned',K.CONDITION)
    g.react('maxima_components','Expose same-stock master components, not a physical separation or fresh additions',S.GENERIC,((master,R.TEMPLATE),),(poly,nts,buffer),changes_molecule=False)
    a2_anneal = next(len(FUSION_A2) - i for i in range(len(FUSION_A2)) if FUSION_A2[i:] in A2)
    ep_anneal = next(len(FUSION_A1) - i for i in range(len(FUSION_A1)) if FUSION_A1[i:] in EP)
    footprint = StrandPCRGeometry(
        aliquot.state, (PCRStrandContact('TOP copy', r.id, a2_primer, a2_anneal),),
        'INFERRED — local trP1–A2 contact on the selected first TOP copy. '
        'The opposite EP primer can bind after a complementary copy has formed.')
    founding = footprint.bindings()[0].product('Inferred first PCR copy')
    finished = PrimerExtension(founding, barcode, ep_anneal,
                              'INFERRED — barcode-family primer contact on the first PCR copy')
    reverse_copy = Scene.duplex(list(finished.product()),
                                label='INFERRED — selected copied DNA and sample-barcode interval')
    reverse_copy.note('top', 'The sample-barcode window is the minimum '
                      'interval that differs between the two printed fusion oligos. '
                      'The study-selected barcode and exact native junctions remain open.')
    y = g.product('amp', 'Indexed PCR copies and accompanying original templates and primers',
                  K.MOLECULAR, state=reverse_copy, inferred=True)
    program=g.input('library_pcr_program','Published program: 94 °C for 4 min, then 15 cycles at 95/60/72 °C for 1 min each',K.CONDITION)
    g.react('pcr','Amplify the selected TOP aliquot with barcoded fusion primers',S.PCR,((aliquot,R.TEMPLATE),(f,R.STRUCTURAL),(r,R.STRUCTURAL),(poly,R.CATALYST),(nts,R.NUCLEOTIDES),(buffer,R.CONDITION),(program,R.CONDITION)),(y,),geometry=footprint)
    g.annotate(DetailView('pcr', 'INFERRED — EP-side contact after the first PCR copy',
                          'The conditional first copy supplies the terminal EP-side footprint. '
                          'Native occupancy, modifications and sample barcode remain open.',
                          state=finished.rows()))
    column_recovered = cleanup(g, 'post_pcr_column', y, 'Purify PCR products through Zymo columns', state=y.state)
    magjet = g.input('magjet', 'MagJet NGS Cleanup and Size-selection kit', K.SELECTION)
    x = g.product('size_kept', 'Library fragments selected around 250 bp', K.LIBRARY, state=column_recovered.state)
    excluded = g.product('size_waste', 'Excluded size-selection fractions', K.WASTE)
    g.react('size', 'Select library fragments around 250 bp', S.SELECTION,
            ((column_recovered, R.TEMPLATE), (magjet, R.SELECTION)), (x, excluded),
            changes_molecule=False)
    g.discard(excluded, 'Physical fractions excluded by the size-selection step.')
    run_source = ('Published PMC5291818, STAR Methods, genomic library sequencing '
                  'and read processing, and Key Resources Table.')
    chip = g.input('ion_pi_chip', 'Ion Proton with Ion PI Chip Kit v3',
                   K.CONDITION, source=run_source)
    submitted = g.product('proton_library', 'Size-selected library at Ion Proton acquisition',
                          K.LIBRARY, state=x.state, source=run_source)
    g.react('submit_proton', 'Submit the size-selected library for Ion Proton sequencing',
            S.GENERIC, ((x, R.TEMPLATE), (chip, R.CONDITION)), (submitted,),
            changes_molecule=False, source=run_source)
    g.declare_reviewed_scope((chip.id, 'submit_proton', submitted.id), run_source)
    g.declare_reviewed_scope((
        'genomic', 'sonicate', 'sonicate_stock', 'mtag', 'mtag_enzyme', 'mtag_donor',
        'mtag_stock', 'tnb', 'tnb_components', 'pk', 'pk_stock', 'tag_clean',
        'tag_clean_condition',
    ), 'Associated PMC5291818, genomic DNA input and Methods Step 1, named reagent roles.')
    g.declare_reviewed_scope((
        'end_repair', 'end_repair_stock', 'end_clean', 'end_clean_condition', 'atail',
        'atail_stock', 'atail_datp', 'atail_clean', 'atail_clean_condition', a.id,
        b.id, enzyme.id, 'anneal_adapters', 'ligate', 'inactivate_ligase',
        'inactivate_ligase_stock', 'lig_clean', 'lig_clean_condition',
    ), 'Associated PMC5291818 Methods Step 2 and Key Resources, adapter bodies and preparation.')
    g.declare_reviewed_scope((
        catalyst.id, to.id, 'tether', 'tether_program', 'top_program', 'tether_clean', 'tether_clean_condition', ep.id,
        pfu.id, nt.id, 'top', 'allocate', f.id, r.id, master.id, 'maxima_components',
        program.id, 'pcr', 'post_pcr_column', 'post_pcr_column_condition', magjet.id, 'size',
    ), 'Associated PMC5291818 Figure 1, Methods Steps 3–4 and Key Resources. '
       'The source establishes the named roles and body sequences. The TO discrepancy, '
       'full occupied geometry and study oligo modifications remain open.')
    g.sequence(submitted, SequencingPlan(
        acquired_roles=('Read 1',),
        read_uses={'Read 1': 'The A arm leads into the selective genomic copy. Align the '
                            'trimmed insert to hg19 and compare its start with the nearest CG.'},
        limitation='The matched human IMR90-4 R3 run SRR5087290 contains one variable-length '
                   'Ion Proton read (stored mean 153.46 bases, SD 58.50). '
                   'The human analysis trims retained reads to at most 165 '
                   'bases. The instrument mask, precise sequencing primer contact and '
                   'sample-barcode read assignment remain open.',
    ))
    g.annotate(SourceDiscrepancy(
        'tether', 'Published tethered-oligo order differs by one 5′ T',
        (SourceClaim('Published Molecular Cell 65:554, STAR Methods Step 3 (p. e3)',
                     "5′-T(alkyneU)TTATATATTTATTGGAGACTGACTACCAGATGTAACA"),
         SourceClaim('Published STAR Methods Key Resources Table, Sequence-Based Reagents',
                     "5′-(alkyneU)TTATATATTTATTGGAGACTGACTACCAGATGTAACA-3′")),
        'Neither 5′ order is selected. The diagrams use only the 3′ interval common to both, '
        'which carries the EP contact.',
        'The version of record and the PMC accepted manuscript print the same two values.',
        'Which order was synthesized for the libraries is unresolved. The difference lies '
        'upstream of the EP contact and does not change the drawn copy or read.'))
    g.add_source_item(SourceItem(
        'pending', 'Native TOP oligo and acquisition records',
        'Published version of record (mmc5) STAR Methods and Key Resources, published '
        'Supplemental Information (mmc1, Figures S1–S2) and Tables S2–S6 (mmc2–mmc4), '
        'associated manuscript PMC5291818 and SRA SRX2404555.'))
    g.cover_source_item(SourceCoverage('pending', 'modelled', 'proton_library'))
    return g

def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    import xml.etree.ElementTree as ET
    c=Check();native=SelectedTether('AACGTT',2);tag=native.tag().tether()
    c('covalent tethering preserves actual genomic nucleotide inventory',tag.dna,native.dna)
    c('explicit selected template path produces complementary copied region only',tag.selected_copied_region((5,4,3)), 'AAC')
    try:native.tether();bad=False
    except ValueError:bad=True
    c('tether cannot precede installed azide',bad,True)
    try:SelectedTether('AACTTT',2);bad=False
    except ValueError:bad=True
    c('target declaration rejects nonCpG site',bad,True)
    src=Source(sources_root()/'top-seq__10.1016+j.molcel.2016.12.012'/'j.molcel.2016.12.012_PMC5291818.xml.txt','Standard get_sources; actual Methods165 versus KeyResources333–336')
    if have(c,src,label='source TO alternative transcription'):
        text=src.path.read_text();table=''.join(text.split('TO (tethered oligonucleotide):',1)[1].split('A1 (adapter):',1)[0].split())
        c('actual source Methods and TO-table preserve the distinct leadingT alternatives',(TO_METHODS in text,TO_TABLE in table,TO_METHODS in table),(True,True,False))
        primer_row = text.split('Ad(trP1)-A2-primer (45 nt): 5’-', 1)[1].split('-3’', 1)[0]
        c('whole wrapped trP1–A2 order matches the Key Resources row',
          ''.join(primer_row.split()), FUSION_A2)
        primer_a1 = text.split('Ad(A1)-TO-barcode-primer (63 nt): 5’-', 1)[1].split('3’', 1)[0]
        primer_a6 = text.split('Ad(A6)-TO-barcode-primer (63 nt) 5’-', 1)[1].split('-3’', 1)[0]
        c('Both source barcode-primer variants match the complete printed oligo body',
          (''.join(primer_a1.split()).rstrip('-'), ''.join(primer_a6.split())),
          (FUSION_A1, FUSION_A6))
    vor_text=Source(src.path.parent/'1-s2.0-S1097276516308504-mmc5.pdf.txt','https://ars.els-cdn.com/content/image/1-s2.0-S1097276516308504-mmc5.pdf')
    if have(c,vor_text,label='version-of-record TO discrepancy'):
        flat=''.join(vor_text.path.read_text().split())
        c('Version of record prints both TO orders (Methods Step 3 and Key Resources)',
          ('T(alkyneU)TTATATATTTATTGGAGACTGACTACCAGATGTAACA' in flat,
           '(alkyneU)TTATATATTTATTGGAGACTGACTACCAGATGTAACA-30' in flat), (True, True))
    g=protocol_graph()
    c('BSA derives from actual TNB stock, not an invented fresh BSA dose',g.steps['tnb_components'].inputs[0].material,'tnb')
    c('PK is a source catalyst rather than only a condition',g.materials['pk_stock'].kind,K.CATALYST)
    c('PCR consumes enzyme from actual master allocation',g.steps['pcr'].inputs[3].material,'maxima_polymerase')
    c('Master components originate from one actual physical stock',g.steps['maxima_components'].inputs[0].material,'maxima')
    c('unallocated TOPreaction remains independent',g.terminals['top_remainder'].disposition,Disposition.UNRESOLVED)
    c('Founding PCR contact belongs to the actual retained TOP copy',
      (g.steps['pcr'].geometry.template is g.materials['pcr_aliquot'].state,
       g.steps['pcr'].geometry.contacts[0].anneal_nt), (True, 22))
    c('Sequenced copy retains its source-scoped variable barcode interval',
      [len(part.top) for part in g.materials['proton_library'].state.strands['top'].segs if part.feature],
      [7])
    archive = Source(src.path.parent / 'sra-SRX2404555-full.xml', 'Official SRA Archive XML for SRX2404555')
    if have(c,archive,label='Matched human Ion Proton archive'):
        record = ET.parse(archive.path)
        reads = record.findall(".//RUN[@accession='SRR5087290']/Statistics/Read")
        c('Matched archive describes one variable-length read',
          (len(reads), float(reads[0].get('stdev', '0')) > 0) if reads else (0, False),
          (1, True))
    c('Reviewed graph satisfies publication requirements',g.publication_problems(),[]);c.report()
if __name__=='__main__':selftest()
