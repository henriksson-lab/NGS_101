"""Protocol-owned source-qualified incomplete graph; no publication marker."""
from dataclasses import dataclass, replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, Scene,Segment,revcomp, workflow_from_protocol_graph, workflow_panel
from endprep import EndPreparedDuplex, dA_tailed_scene
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition,DetailView,AnnotationSlot
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry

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


SOURCE='Associated accepted manuscript NIHMS838518/PMC5291818 mainDesign64, Methods153–177, KeyResources333–361; DOI10.1016/j.molcel.2016.12.012; final VOR applicability/chemistry SI unreviewed.'
A1='GATTGGAAGAGTGGTTCAGCAGGAATGCTGAG'
A2='ACACTCTTTCCCTACATGACACTCTTCCAATCT'
TO_METHODS='T(alkyneU)TTATATATTTATTGGAGACTGACTACCAGATGTAACA'
TO_TABLE='(alkyneU)TTATATATTTATTGGAGACTGACTACCAGATGTAACA'
EP = 'TGTTACATCTGGTAGTCAGTCTCCAATAAATATAT'
FUSION_A1 = 'CCATCTCATCCCTGCGTGTCTCCGACTCAGCTAAGGTAACTGTTACATCTGGTAGTCAGTCTC'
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


def top_pcr_contacts(*, side=None):
    """Regional sequence compatibility from the key resources oligo table."""
    sc = Scene()
    for name, primer, donor in [('A2-side', FUSION_A2, A2), ('EP-side', FUSION_A1, EP)]:
        if side is not None and side != name:
            continue
        footprint = next(primer[i:] for i in range(len(primer)) if primer[i:] in donor)
        copied = Segment('local template', revcomp(footprint), inferred=True)
        sc.strand(name, [copied], label=f'INFERRED {name} copied interval')
        if side is not None:
            sc.anneal(name + ' primer', [
                Segment('upstream primer sequence', primer[:-len(footprint)]),
                Segment('3′ terminal match', footprint),
            ], to=name, pair=('3′ terminal match', 'local template'),
               unpaired=('upstream primer sequence',), label=f'{name} fusion primer')
    return sc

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
    from protocol_views import render_annotations
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    plan = graph.sequencing['proton_library']
    title = 'TOP-seq — private library schematic'
    return '\n'.join((
        head(title), f'<main class="wrap"><h1>{title}</h1>',
        '<p><a href="01_top_seq.html">Research notes</a></p>',
        info('Associated author manuscript. The A1/A2 placement is inferred from the printed '
             'sequences. The sealed junction, competing TO sequences, exact modifications '
             'and full PCR and sequencing geometry remain open.'),
        '<h2>Sequencing readout</h2>',
        read_spec_table((
            read_spec('Read 1', None, plan.read_uses['Read 1'], 'include'),
        ), plan.limitation),
        '<h2>Human genomic library preparation</h2>',
        workflow_panel(workflow_from_protocol_graph(graph, 'proton_library')),
        *(render_annotations(graph, slot, collapse_detail_views=True) for slot in AnnotationSlot),
        '</main>',
    ))


def protocol_graph():
    g=ProtocolGraph('TOP-seq',authority=SOURCE,representation='published_instance')
    x=g.input('genomic','Source human or S.aureus genomicDNA; methylation state/site positions unassigned',K.MOLECULAR,primary=True)
    x=op(g,'sonicate',x,'Source Bioruptor peak150–200bp',S.FRAGMENTATION,reagent='source sonication/EB')
    methylase=g.input('mtag_enzyme','Engineered M.SssI (Q142A/N370A in the cited mTAG original)',K.CATALYST)
    donor=g.input('mtag_donor','Actual source Ado6azide200uM contribution; cofactor chemical form from selected source, no nucleotide replacement',K.MOLECULAR)
    tnb=g.input('tnb','Actual source TNB reaction-buffer allocation, with BSA0.1mg/ml copresent',K.MOLECULAR)
    bsa=g.product('mtag_bsa','BSA0.1mg/ml component of same actual TNB buffer allocation',K.MOLECULAR)
    salts=g.product('tnb_buffer','Tris/NaCl buffer condition from same actual TNB allocation',K.CONDITION)
    g.react('tnb_components','Expose BSA and buffer components of same actual TNB stock; not physical separation or fresh doses',S.GENERIC,((tnb,R.STRUCTURAL),),(bsa,salts),changes_molecule=False)
    x=op(g,'mtag',x,'Source eM.SssI0.5–1µM/Ado6azide200µM30°C1h',S.CHEMICAL_CONVERSION,reagent='Source30C1h programme; actual TNB/BSA components supplied from the one declared buffer allocation',product='Azide-derivatized selected unmodified CpG DNA plus other genomicDNA/enzyme/cofactor remnants; no C substitution',extra_inputs=((methylase,R.CATALYST),(donor,R.STRUCTURAL),(bsa,R.STRUCTURAL),(salts,R.CONDITION)))
    x=op(g,'pk',x,'Source ProteinaseK0.2mg/ml55°C30min',S.DEPROTEINIZATION,product='AzideDNA plus proteolytic debris and other material retained until column',reagent='Actual source ProteinaseK0.2mg/ml contribution;55C30min programme',catalyst=True)
    x=cleanup(g,'tag_clean',x,'Source GeneJetPCRpurification')
    insert = Construct([Segment('unknown genomic insert', 'XXX...XXX', placeholder=True)],
                       name='Azide-tagged genomic DNA')
    blunt = Scene.duplex(list(insert), label='Selected blunt end-repaired duplex')
    tailed = dA_tailed_scene(EndPreparedDuplex(insert, five_prime_phosphate=None,
                                                    five_prime_phosphates=(None, None)),
                             label='Selected genomic duplex with opposing 3′ dA overhangs')
    x=op(g,'end_repair',x,'Source DNAEndRepairKit end filling',S.END_REPAIR,reagent='historical DNAEndRepairKit enzymes',catalyst=True,state=blunt)
    x=cleanup(g,'end_clean',x,'Source GeneJetpurification',state=blunt)
    datp=g.input('atail_datp','Actual source dATP0.5mM contribution in Klenow reaction',K.MOLECULAR)
    x=op(g,'atail',x,'Source Klenowexo-/dATP0.5mM37°C45min;75°C15min',S.TAILING,reagent='Actual source Klenowexo- contribution',catalyst=True,extra_inputs=((datp,R.STRUCTURAL),),state=tailed)
    x=cleanup(g,'atail_clean',x,'Source GeneJetpurification',state=tailed)
    a=g.input('a1','Source5phosphate A1',K.ADAPTER,state=adapter(A1,'a1',True));b=g.input('a2','Source A2; no invented phosphate',K.ADAPTER,state=adapter(A2,'a2'));enzyme=g.input('t4ligase','SourceT4DNAligase15U',K.CATALYST)
    paired = g.product('paired_adapters', 'Annealed A1/A2 adapter stock', K.ADAPTER,
                       state=adapter_duplex(), inferred=True)
    g.react('anneal_adapters', 'INFERRED — pair A1 and A2 in the reported adapter stock',
            S.BINDING, ((a, R.TEMPLATE), (b, R.STRUCTURAL)), (paired,),
            source='Associated manuscript PMC5291818, Methods Step 2 and Key Resources')
    regional_product = Scene.duplex(list(insert), label='Selected DNA interval in the adapter-bearing class')
    regional_product.note('top', 'A1/A2-associated product; occupied ends and sealed junction remain open.')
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
    x=cleanup(g,'lig_clean',stopped,'Source ZymoDNAcleanConcentrator5',state=stopped.state)
    to=g.input('to','Source alkyneU-bearingTO; Methods165 leadingT versus KeyResources333 unresolved; neither body silently selected',K.OLIGO)
    catalyst=g.input('cu','Source CuBr:TBTA3.3mM/60–65%DMSO',K.CATALYST);y=g.product('tether_mix','Covalently tethered genomicDNA/TO classes plus freeTO/adapters/reagent remnants',K.MOLECULAR)
    g.react('tether','Source CuAAC45°C2.5or6h',S.CHEMICAL_CONVERSION,((x,R.TEMPLATE),(to,R.STRUCTURAL),(catalyst,R.CATALYST)),(y,))
    x=cleanup(g,'tether_clean',y,'Source diluteDMSO<1% thenZymoDNAcleanConcentrator25')
    g.annotate(DetailView(
        x.id, 'TO–EP contact common to both printed TO orders',
        'The shared 3′ TO interval pairs to the printed EP base order. '
        'The modified 5′ tether lies upstream of the contact. Native occupancy, '
        'LNA positions, and the extension register on genomic DNA remain open.',
        state=tether_primer_contact()))

    nt=g.input('top_nt','Actual source dNTP0.2mM contribution to50ul TOP reaction',K.MOLECULAR)
    ep=g.input('ep','SourceEP bodyTGTTACATCTGGTAGTCAGTCTCCAATAAATATAT with customLNA positions unassembled',K.OLIGO);pfu=g.input('pfu','SourcePfu5U',K.CATALYST);y=g.product('top_extension','Conditional EP-primed genomic DNA copies with original covalently tagged templates and reaction companions',K.MOLECULAR,state=top_pcr_contacts())
    g.react('top','SourcePfu/nonhomologous proximitypriming95°C1min65°C1min72°C1min',S.EXTENSION,((x,R.TEMPLATE),(ep,R.STRUCTURAL),(pfu,R.CATALYST),(nt,R.STRUCTURAL)),(y,))
    aliquot=g.product('pcr_aliquot','Source5µl TOPmix allocatedtoPCR',K.MOLECULAR,state=y.state);rest=g.product('top_remainder','Remaining TOPmixture; laterfate unassigned',K.MOLECULAR);g.react('allocate','Source5µl of50µlTOPreaction',S.SPLIT,((y,R.TEMPLATE),),(aliquot,rest));g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'Unallocated source mixture retained.'))
    f = g.input('fusion_f', '63-nt EP-side barcode fusion primer; exact PS positions unassigned',
                K.OLIGO, source=SOURCE)
    reverse_primer = Scene()
    reverse_primer.strand('trP1–A2', [Segment('trP1–A2 fixed base order', FUSION_A2)])
    reverse_primer.note('trP1–A2', 'The source reports phosphorothioate modification; bond positions remain open.')
    r = g.input('fusion_r', '45-nt trP1–A2 primer from Key Resources',
                K.OLIGO, state=reverse_primer, source=SOURCE)
    master = g.input('maxima', 'Source 2× Maxima Hot Start PCR Master Mix', K.MOLECULAR)
    poly=g.product('maxima_polymerase','Polymerase component from actual Maxima master allocation',K.CATALYST)
    nts=g.product('maxima_nt','Nucleotide component from same actual Maxima master allocation; formulation unassigned',K.MOLECULAR)
    buffer=g.product('maxima_buffer','Buffer component from same actual Maxima master allocation; formulation unassigned',K.CONDITION)
    g.react('maxima_components','Expose same-stock master components, not a physical separation or fresh additions',S.GENERIC,((master,R.TEMPLATE),),(poly,nts,buffer),changes_molecule=False)
    reverse_copy = Scene.duplex(
        [Segment('trP1–A2-derived product end', FUSION_A2, inferred=True)],
        label='INFERRED — fixed primer-derived end of one copied DNA product',
    )
    reverse_copy.note('top', 'The native connected insert, phosphorothioate positions and opposite primer end remain open.')
    y = g.product('amp', 'Indexed PCR copies and accompanying original templates and primers',
                  K.MOLECULAR, state=reverse_copy, inferred=True)
    program=g.input('library_pcr_program','Published program: 94 °C for 4 min, then 15 cycles at 95/60/72 °C for 1 min each',K.CONDITION)
    g.react('pcr','Amplify the selected TOP aliquot with barcoded fusion primers',S.PCR,((aliquot,R.TEMPLATE),(f,R.STRUCTURAL),(r,R.STRUCTURAL),(poly,R.CATALYST),(nts,R.STRUCTURAL),(buffer,R.CONDITION),(program,R.CONDITION)),(y,),geometry=PCRGeometry.unavailable(
        aliquot.state, reason='The printed fusion primer ends are compatible with inferred copies of A2 and EP. '
                             'The connected template and exact modified oligo geometry remain open.'))
    for side in ('A2-side', 'EP-side'):
        g.annotate(DetailView(
            'pcr', f'INFERRED — {side} local primer contact',
            'This fragment shows one conditional contact. Both occupied sites on one connected '
            'native PCR precursor remain unresolved.',
            state=top_pcr_contacts(side=side)))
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
    g.sequence(submitted, SequencingPlan(
        acquired_roles=('Read 1',),
        read_uses={'Read 1': 'Align the trimmed human reads to hg19 and compare their '
                            'starts to the nearest CG.'},
        limitation='The human library uses single-end Ion Proton sequencing. Human '
                   'IMR90-4 R3 (GSM2419868, SRX2404555) corroborates the platform and processing. '
                   'Analysis '
                   'filters short reads and caps retained human reads at 165 nt after '
                   'trimming. The physical run mask and primer geometry remain open.',
    ))
    g.add_source_item(SourceItem(
        'pending', 'Chemical supplement and native TOP oligo and acquisition records',
        'The associated Methods and Key Resources table differ in the 5′ TO order. '
        'The publisher supplement route and the linked SRX2404555 experiment did not '
        'return an inspectable original. GSM2419868 is readable and corroborates the '
        'human processing, while exact LNA/PS positions, occupied geometry and acquired '
        'length remain open.'))
    return g

def selftest():
    from checks import Check,Source,have
    from storage import sources_root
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
    g=protocol_graph()
    c('BSA derives from actual TNB stock, not an invented fresh BSA dose',g.steps['tnb_components'].inputs[0].material,'tnb')
    c('PK is a source catalyst rather than only a condition',g.materials['pk_stock'].kind,K.CATALYST)
    c('PCR consumes enzyme from actual master allocation',g.steps['pcr'].inputs[3].material,'maxima_polymerase')
    c('Master components originate from one actual physical stock',g.steps['maxima_components'].inputs[0].material,'maxima')
    c('Original source/modification/read obligation stays uncovered','pending' in g.source_coverage,False)
    c('unallocated TOPreaction remains independent',g.terminals['top_remainder'].disposition,Disposition.UNRESOLVED)
    c('source-limited graph cannot publish',bool(g.publication_problems()),True);c.report()
if __name__=='__main__':selftest()
