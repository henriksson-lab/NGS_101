"""Protocol-owned selected chemical classes; incomplete source-qualified graph."""
from dataclasses import dataclass
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import (MolecularState, Scene, Segment, Workflow, complement_segments,
                      feature, revcomp, workflow_panel)
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition
from pcr import PCRGeometry
from adapter_ligation import AdapterLigationGeometry
from protocol_model import role

PAGE_FILE = 'term-seq.html'
TABLE_S9 = 'Associated NIHMS75525 SOM, Table S9 rows 1–5 and modification footnote'
RNA_ADAPTER_TAIL = 'AGATCGGAAGAGCGTCGTGT'
RT_PRIMER = 'TCTACACTCTTTCCCTACACGACGCTCTTC'
CDNA_ADAPTER_TAIL = 'AGATCGGAAGAGCACACGTCTGAACTCCAGTCAC'
PCR_FORWARD = 'AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCT'
PCR_REVERSE_HEAD = 'CAAGCAGAAGACGGCATACGAGAT'
PCR_REVERSE_TAIL = 'GTGACTGGAGTTCAGAC'
RT_CONTACT = 14
RNA_ADAPTER = (
    Segment('RNA adapter 5′ random bases', 'NN', placeholder=True),
    Segment('RNA adapter index', 'N' * 12, placeholder=True,
            feature=feature('term_seq.ligation_index', 'inline_barcode', 'unknown')),
    Segment('RNA adapter internal random bases', 'NNNN', placeholder=True),
    Segment('Internal DNA handle', RNA_ADAPTER_TAIL[:-RT_CONTACT]),
    Segment('RT primer contact on RNA adapter', RNA_ADAPTER_TAIL[-RT_CONTACT:]),
)
RT_PARTS = (
    Segment('RT primer 5′ extension', RT_PRIMER[:-RT_CONTACT]),
    Segment('RT primer 3′ contact', RT_PRIMER[-RT_CONTACT:]),
)
CDNA_ADAPTER = (
    Segment('cDNA adapter 5′ random bases', 'NN', placeholder=True),
    Segment('cDNA adapter handle', CDNA_ADAPTER_TAIL),
)
PCR_REVERSE = (
    Segment('PCR reverse 5′ arm', PCR_REVERSE_HEAD),
    Segment('PCR reverse index', 'N' * 8, placeholder=True),
    Segment('PCR reverse 3′ tract', PCR_REVERSE_TAIL),
)


def ordered_oligo(label, parts, *, adapter=False):
    sc = Scene()
    sc.strand(label, parts, mod5='p' if adapter else '', mod3='NH2' if adapter else '')
    if adapter:
        sc.ligation_end(label, parts[0].name, kind='single-strand', polarity='5-prime',
                        text='Ligation donor: 5′ phosphate')
    return sc

def scene(name,text):
    sc=Scene();sc.strand(name,[Segment(name,text,placeholder=True)]);return sc

def clean(g,key,x,label,*,state=None):
    condition=g.input(key+'_condition',label,K.CONDITION)
    if state is None:
        state = x.state
    kept=g.product(key+'_kept','Source recovered material; no perfect purity or quantitative partition assumed',K.MOLECULAR,state=state)
    waste=g.product(key+'_waste','Actually separated cleanup fractions with unquantified molecular carryover',K.WASTE)
    g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(condition,R.CONDITION)),(kept,waste));g.discard(waste,'Source physical separation, not perfect molecular classification.');return kept

def op(g,key,x,label,kind=S.MAGIC,*,reagent='source mixture',catalyst=False,product=None,state=None,chemical_state=None):
    stock=g.input(key+'_reagent',reagent,K.CATALYST if catalyst else K.CONDITION)
    y=g.product(key+'_product',product or label+'; all physical reaction companions retained until separation',K.MOLECULAR,state=state,chemical_state=chemical_state)
    kwargs={}
    if kind==S.MAGIC:kwargs['reason']='Source operation established; exact internal chemistry/geometry not assembled from unreviewed historical originals.'
    if kind==S.PCR:
        kwargs['geometry']=PCRGeometry.unavailable(
            x.state,
            reason='The selected native single-stranded cDNA carries the RT-primer-derived 5′ end and the '
                   'second ligated adapter at 3′. Table S9 supplies the ordered primer tracts. '
                   'These compatible local contacts leave the full first-cycle and native sequencing footprints unassigned.')
    inputs=[(x,R.TEMPLATE),(stock,R.CATALYST if catalyst else R.CONDITION)]
    if kind in {S.DIGESTION,S.END_REPAIR,S.EXTENSION,S.TAILING,S.PROXIMITY_LIGATION,S.REVERSE_TRANSCRIPTION,S.PCR} and not catalyst:
        enzyme=g.input(key+'_enzyme','Explicit catalytic component of source mixture: '+reagent,K.CATALYST);inputs.append((enzyme,R.CATALYST))
    if kind==S.REVERSE_TRANSCRIPTION:
        primer = g.input('rt_primer', 'Table S9 oligo 2, reverse-transcription primer', K.OLIGO,
                         state=ordered_oligo('RT primer', RT_PARTS), source=TABLE_S9)
        inputs.append((primer, R.STRUCTURAL))
    if kind==S.LIGATION:
        parts = RNA_ADAPTER if key == 'first_ligation' else CDNA_ADAPTER
        oligo = 'RNA-end adapter' if key == 'first_ligation' else 'cDNA-end adapter'
        adapter_state = ordered_oligo(oligo, parts, adapter=True)
        adapter = g.input(key + '_adapter', oligo + ', Table S9', K.ADAPTER,
                          state=adapter_state, source=TABLE_S9)
        inputs.append((adapter, R.STRUCTURAL))
        kwargs['geometry'] = AdapterLigationGeometry.known(
            'single-strand', x.state, adapter_state,
            statement='The selected substrate supplies a 3′ end to the source single-stranded '
                      '5′-phosphorylated DNA donor. Sample-specific recovery remains open.')
    if kind==S.PCR:
        for arm, parts in (('f', (Segment('PCR forward', PCR_FORWARD),)), ('r', PCR_REVERSE)):
            primer = g.input(key + '_primer_' + arm, 'Table S9 PCR primer ' + arm,
                             K.OLIGO, state=ordered_oligo('PCR primer ' + arm, parts),
                             source=TABLE_S9)
            inputs.append((primer, R.STRUCTURAL))
    g.react(key,label,kind,inputs,(y,),**kwargs);return y

def qc_split(g,key,x,label):
    assay=g.product(key+'_assay','Physically separate source analytical aliquot',K.QC,state=x.state)
    kept=g.product(key+'_retained','Unassayed retained preparation for downstream library work',K.MOLECULAR,state=x.state)
    g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(assay,kept));g.mark_terminal(Terminal(assay.id,Disposition.QC,'Source analytical aliquot never feeds retained library.'));return kept
SOURCE='Published Science352aad9822 first-party finalPDF, originaltitle/DOI/datechecked, Methods1531–1668; associatedAMPMC5756622 Methods124–146 selectedcomparisononly. Associated Table S9 supplies oligo orders and modifications for the published selected reactions.'
@dataclass(frozen=True)
class TaggedEnd:
    rna:str
    adapter:str
    def __post_init__(self):
        if not self.rna or set(self.rna)-set('ACGU') or not self.adapter or set(self.adapter)-set('ACGT'):raise ValueError('ExplicitRNAandDNAadapterrequired')
    def selected_first_copy(self,primer):
        # Caller supplies actual primer; only selected RNA extension upstream of adapter binding.
        if not primer or set(primer)-set('ACGT') or not primer.endswith(revcomp(self.adapter)):raise ValueError('ExplicitprimerfullycomplementarytoselectedDNAadapterregisterrequired')
        return primer+revcomp(self.rna.replace('U','T'))
    def selected_rna_fragment(self,start):
        if type(start)is not int or not 0<=start<len(self.rna):raise ValueError('Explicitretained3endfragmentrequired')
        return (self.rna[:start],TaggedEnd(self.rna[start:],self.adapter))
def allocate(g,key,x,label):
    used=g.product(key+'_used','Sourceallocatedfraction',K.MOLECULAR,state=x.state);rest=g.product(key+'_remainder','Sourceunallocatedremainder;fateunassigned',K.MOLECULAR,state=x.state);g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(used,rest));g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'No source storage/discardinstructionassumed.'));return used

def native_rna_scene(*, adapted=False, fragmented=False, copied=False):
    sc = Scene()
    rna = Segment('Selected 3′ terminal RNA fragment' if fragmented else 'RNA from B. subtilis str. 168',
                  'X' * 18, placeholder=True)
    parts = (rna, *RNA_ADAPTER) if adapted else (rna,)
    sc.strand('RNA', parts, label='Selected RNA strand', mod3='NH2' if adapted else '')
    if adapted:
        sc.junction('RNA', rna.name, RNA_ADAPTER[0].name, 'Original RNA 3′ end')
    if copied:
        product = (*RT_PARTS, *complement_segments(parts[:-1]))
        sc.anneal('cDNA', product, to='RNA',
                  pair=(RT_PARTS[-1].name, RNA_ADAPTER[-1].name),
                  label='INFERRED — extended RT primer and selected template')
    return sc


def native_cdna_scene(*, adapter_ligated=False, amplified=False) -> Scene:
    # Retain the local library interval supported by the adapter orders.
    hybrid = native_rna_scene(adapted=True, fragmented=True, copied=True)
    parts = list(hybrid.strands['cDNA'].segs)
    if adapter_ligated:
        parts.extend(CDNA_ADAPTER)
    if amplified:
        return Scene.duplex(parts, label='INFERRED — adapter-bearing interval within the PCR library')
    sc = Scene()
    sc.strand('cDNA', parts, label='Selected single-stranded cDNA',
              mod3='NH2' if adapter_ligated else '')
    if adapter_ligated:
        sc.junction('cDNA', parts[-len(CDNA_ADAPTER)-1].name, CDNA_ADAPTER[0].name,
                    'cDNA 3′ adapter ligation')
    sc.strand('other', [role('Possible co-carried unextended, unligated or fragmented material')],
              label='Separate companion material')
    return sc


def pcr_contact_views():
    contacts = Scene()
    for label, substrate, primer in (
        ('PCR reverse primer on the second adapter', CDNA_ADAPTER_TAIL, PCR_REVERSE_TAIL),
        ('PCR forward primer on a complementary RT-derived copy', revcomp(RT_PRIMER),
         RT_PRIMER[:-2]),
    ):
        register = revcomp(primer)
        before, match, after = substrate.partition(register)
        if not match:
            raise ValueError(f'The Table S9 contact is absent from {label}')
        parts = [Segment(name, bases) for name, bases in (
            ('Upstream window', before), ('Complementary contact', match),
            ('Downstream window', after)) if bases]
        contacts.strand(label, parts)
        contacts.anneal(label + ' contact', [Segment('Primer 3′ tract', primer)],
                        to=label, pair=('Primer 3′ tract', 'Complementary contact'))
    return contacts


def graph_for_kit(kit='Ribo-ZeroMRZB12424'):
    if kit not in {'Ribo-ZeroMRZB12424','MICROBExpressAM1905'}:raise ValueError('Actualsourcekitbranchrequired')
    g=ProtocolGraph('Term-seq — final2016mainMethods/'+kit,authority=SOURCE,representation='published_instance')
    x=g.input('bacterial_pellet','Selected frozen Bacillus subtilis 168 laboratory pellet',K.MOLECULAR,primary=True)
    x=op(g,'extract',x,'SourceFastprep/FastRNAPROblueRNAextraction',reagent='Source116025050kit;historicalinternalsunreviewed')
    x=qc_split(g,'rna_qc',x,'SourceQubitRNA/Tapestationanalyticalaliquots')
    x=op(g,'dnase',x,'SourceTURBODNasetreatment',S.DIGESTION,reagent='TURBODNaseAM2238',catalyst=True,product='RNAplusdigestedDNAandenzymaticremnantsuntilactualcleanup',
         state=native_rna_scene())
    x=op(g,'first_ligation',x,'SourceRNA3endDNAadapterligation23C2.5h',S.LIGATION,reagent='SourceT4RNL1/ATP/DMSO/PEG8000',product='RNA-DNAadapterclassesplusunligatedRNA/freeDNAadapter/digestedDNA/reagentsuntilSPRI',
         state=native_rna_scene(adapted=True))
    x=clean(g,'first_spri',x,'Source2.2xSPRI,70%EtOH,elute5–10ul')
    x=op(g,'fragment',x,'SourceAmbionRNAfragmentation72C1.5min',S.FRAGMENTATION,reagent='Sourcefragmentationbuffer',product='Adapter-retaining3terminalRNAfragmentsplusotherRNAfragmentsandDNAadapter/remnants;fragmentationdoesnotdiscardunadaptedfragments',
         state=native_rna_scene(adapted=True, fragmented=True))
    x=clean(g,'fragment_spri',x,'Source2.2xSPRIelute28ul')
    x=op(g,'ribodeplete',x,'Source'+kit+'rRNAdepletion',reagent='Historicalsourcekitinternals/separationfatesunassembled',product='SourceprocessedrRNA-depletedpreparationandunresolvedcompanionfractions;nomechanism/perfectdepletionorremnantdiscardinferred',
         state=x.state)
    x=op(g,'rt',x,'SourceadapterprimedAffinityScriptRT42C45min',S.REVERSE_TRANSCRIPTION,reagent='SourceAffinityScript600559',product='cDNA plus original RNA/DNA adapter templates, unextended primer and kit remnants',
         state=native_rna_scene(adapted=True, fragmented=True, copied=True))
    heat_stopped = g.product(
        'rt_heat_stopped', 'Heat-terminated RT mixture with cDNA and RNA template', K.MOLECULAR, state=x.state
    )
    g.react('rt_heat_stop', 'Terminate reverse transcription at 75 °C for 15 min',
            S.GENERIC, ((x, R.TEMPLATE),), (heat_stopped,), changes_molecule=False)
    x = heat_stopped
    x=op(g,'rnase_h',x,'SourceRNaseH37C30min',S.DIGESTION,reagent='SourceRNaseHM0297',catalyst=True,product='cDNAplusRNAhydrolysisproducts,DNAadaptertemplates/freeprimersandkitremnantsuntilSPRI')
    x=clean(g,'cdna_spri',x,'INFERRED selected strand — recover cDNA in 5.5 µL after 2.2× SPRI',
            state=native_cdna_scene(adapter_ligated=False))
    x=allocate(g,'cdna_allocate',x,'Source5ulof5.5ulcDNAintosecondligation')
    x=op(g,'second_ligation',x,'INFERRED selected strand — ligate the distinct second adapter to cDNA 3′ end',S.LIGATION,reagent='Source T4 RNL1, 23 °C for 4–8 h',product='Double-adaptercDNAclassesplusoriginalDNA/freeadapters/ligationremnants',
         state=native_cdna_scene(adapter_ligated=True))
    x=clean(g,'second_spri',x,'Source1.8xSPRIelute23ul',state=x.state)
    x=allocate(g,'pcr_allocate',x,'Source22ulof23ulligatedcDNAforPCR')
    x=op(g,'pcr',x,'SourceKAPAHiFiKK2601PCR16–18cycles',S.PCR,reagent='SourceKAPAready-mix',product='SourcePCRcopiesplusoriginalcDNA/DNAadapter/unextendedprimersandreagents',
         state=native_cdna_scene(adapter_ligated=True, amplified=True))
    x=clean(g,'final_spri',x,'Source0.9xSPRI')
    x=qc_split(g,'library_qc',x,'SourceQubitdsDNA/Tapestationanalyticalaliquots')
    lib=g.product('library','Selected Term-seq DNA library',K.LIBRARY,state=x.state);g.react('identity','Sourcefinalphysicallibraryidentity',S.GENERIC,((x,R.TEMPLATE),),(lib,),changes_molecule=False)
    g.sequence(lib, SequencingPlan(limitation=(
        'The published Methods list MiSeq, HiSeq 1500 and NextSeq 500 across library methods. '
        'Table S10 identifies Dar_lib1–3 as B. subtilis Term-seq validation libraries and '
        'leaves their ENA accession cells blank. Per-library platform, read cycles and '
        'acquired index cycles remain open.'
    )))
    g.add_source_item(SourceItem(
        'pending', 'Historical kit and native primer occupancy',
        'The associated supplement supplies Table S9 orders and the published Methods establish '
        'their reaction roles. The selected kit details and full native PCR and sequencing '
        'primer contacts remain open.'
    ))
    g.add_source_item(SourceItem(
        'run_assignment', 'Run assignments for the selected libraries',
        'The associated Table S10 rows Dar_lib1–3 do not identify their ENA runs. '
        'The published study-wide platform list does not assign individual libraries.'
    ))
    g.declare_reviewed_scope(
        ('first_ligation_adapter', 'rt_primer', 'second_ligation_adapter',
         'pcr_primer_f', 'pcr_primer_r'), TABLE_S9)
    g.declare_reviewed_scope(
        ('bacterial_pellet', 'extract', 'extract_reagent', 'rna_qc', 'ribodeplete',
         'ribodeplete_reagent', 'rt_enzyme', 'pcr_enzyme'),
        'Published Term-seq library preparation, named kit and aliquot roles.')
    g.declare_reviewed_scope(
        ('dnase', 'dnase_reagent', 'first_ligation', 'first_ligation_reagent',
         'first_spri', 'first_spri_condition', 'fragment', 'fragment_reagent',
         'fragment_spri', 'fragment_spri_condition', 'rt', 'rt_reagent', 'rt_heat_stop',
         'rnase_h', 'rnase_h_reagent', 'cdna_spri', 'cdna_spri_condition', 'cdna_allocate',
         'second_ligation', 'second_ligation_reagent', 'second_spri', 'second_spri_condition',
         'pcr_allocate', 'pcr', 'pcr_reagent', 'final_spri', 'final_spri_condition',
         'library_qc', 'identity', 'library'),
        'Published Dar et al., Term-seq library preparation and Deep-sequencing, read mapping, '
        'and counting. Operation and material roles; exact oligo orders are scoped separately.',
    )
    return g

def protocol_graph():return graph_for_kit()


def render_page():
    from chemdraw import panel, workflow_from_protocol_graph
    from page import head
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    start = graph.materials['dnase_product']
    workflow = Workflow(MolecularState('Selected laboratory B. subtilis RNA',
                                      tuple(start.state.rows())), track_graph=False)
    for key, title, caption in (
        ('first_ligation_product', 'Tag the original RNA 3′ end',
         'The first DNA adapter marks the position of the RNA end before fragmentation.'),
        ('fragment_product', 'Retain the tagged terminal fragment',
         'The fragment carrying the original 3′ junction preserves the end to be mapped.'),
        ('rt_product', 'Copy the tagged fragment into cDNA',
         'The primer contacts the first adapter through its 14-base matching suffix. The copy extends '
         'across the adapter index and the original RNA end.'),
        ('cdna_spri_kept', 'Separate the copied cDNA from the RNA template',
         'RNase H hydrolyses the RNA. The recovered single strand retains the copied adapter interval.'),
        ('second_ligation_product', 'Tag the cDNA 3′ end with a different adapter',
         'The retained cDNA now has two adapter-derived regions.'),
        ('library', 'Recover amplified library DNA',
         'The representative duplex preserves the terminal RNA-derived interval. '
         'The reported PCR primer orders support local contacts; distal library ends remain open.'),
    ):
        state = graph.materials[key]
        workflow.react(title, state.state.rows(), name=title, note=caption)

    return '\n'.join((
        head('Term-seq'), '<main class="wrap"><h1>Term-seq</h1>',
        '<p><a href="01_chem.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        '<p>The first aligned nucleotide of a trimmed Term-seq read marks the original '
        'RNA 3′ end. This schematic represents the laboratory <i>B. subtilis</i> str. 168 '
        'library. Sample-specific acquisition and index read assignments remain open.</p>',
        read_spec_table((read_spec('Sequencing output', None,
                                   'Original RNA 3′ endpoint at the first mapped nucleotide', 'include'),),
                        graph.sequencing['library'].limitation),
        '<h2>From the RNA end to the library</h2>', workflow_panel(workflow),
        '<details><summary>Conditional PCR contacts on the two library ends</summary>',
        panel(pcr_contact_views().rows(), caption='Table S9 primer 3′ tracts pair with the selected '
              'second adapter and a complementary copy of the RT-primer-derived arm. '
              'The two views show local compatibility. The full PCR and sequencing footprints remain open.'),
        '</details>',
        '<details><summary>RNA preparation, recovery and library handling</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library')),
        '</details></main>',
    ))


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();a=TaggedEnd('ACGUACGU','GACT');lost,b=a.selected_rna_fragment(3)
    c('FragmentationconservesRNAand3endDNAadapter',(lost+b.rna,b.adapter),(a.rna,a.adapter))
    c('FirstcDNAextendsprimerwithoutcopyingDNAadaptertwice',b.selected_first_copy('AGTC'),'AGTCACGTA')
    g=protocol_graph();h=graph_for_kit('MICROBExpressAM1905')
    c('RNaseHactsafterRTandbeforeactualSPRI',(g.steps['rt_heat_stop'].inputs[0].material,g.steps['rnase_h'].inputs[0].material,g.steps['cdna_spri'].inputs[0].material),('rt_product','rt_heat_stopped','rnase_h_product'))
    c('LibraryPCRusesallocatedpreparation',g.steps['pcr'].inputs[0].material,'pcr_allocate_used')
    c('Unreviewedkitdoesnotinventaffinitydiscard',h.steps['ribodeplete'].kind,S.MAGIC)
    c('UnusedcDNAfateremainsunresolved',g.terminals['cdna_allocate_remainder'].disposition,Disposition.UNRESOLVED)
    c('Selected endpoint carries the same inferred duplex recovered from PCR',
      g.materials['library'].state is g.materials['pcr_product'].state, True)
    c('Knownoperationsdonotpromoteincompletelibrary',bool(g.publication_problems()),True)
    src=Source(sources_root()/'term-seq__10.1126+science.aad9822'/'source_pdf_9a78b21ecf9cf7bedd9a.pdf.txt','get_sources --slugs term-seq__10.1126+science.aad9822')
    if have(c,src,label='publishedfinalMethods'):
        t=src.path.read_text();c('PublishedfinaldefinesdistinctRNAandcDNAadapterligations','cDNA-specific ligation adapter' in t and '3′ end–specific ligation' in t,True)
    table_source = Source(src.path.parent / 'NIHMS75525-supplement-SOM.docx.txt',
                          'https://www.ebi.ac.uk/biostudies/files/S-EPMC5756622/NIHMS75525-supplement-SOM.docx')
    if have(c, table_source):
        table = table_source.path.read_text().split('Table S9 – Oligonucleotides used in study', 1)[1]
        rows = [line.split('\t') for line in table.splitlines()]
        orders = {fields[0].strip(): fields[2].strip() for fields in rows
                  if len(fields) >= 3 and fields[0].strip() in {'1', '2', '3', '4', '5'}}
        c('All five analytical library oligo orders match the associated Table S9',
          orders, {'1': 'NN-12mer_index-NNNN-' + RNA_ADAPTER_TAIL, '2': RT_PRIMER,
                   '3': 'NN' + CDNA_ADAPTER_TAIL, '4': PCR_FORWARD,
                   '5': PCR_REVERSE_HEAD + '-8mer_index-' + PCR_REVERSE_TAIL})
        c('Both ligation adapters have source 5′ phosphate and 3′ amino block',
          'Oligos 1 and 3 were ordered as deoxy-oligonucleotides, 5\' phosphorylated, 3\' amino blocked' in table,
          True)
    hybrid = g.materials['rt_product'].state
    c('RT hybrid copies the adapter index and shows a compatible 3′ contact',
      (revcomp(RT_PARTS[-1].top), hybrid.strands['cDNA'].segs[4].feature.role),
      (RNA_ADAPTER[-1].top, 'inline_barcode'))
    c('Forward and reverse PCR reference tracts match the ordered primers',
      (PCR_FORWARD.endswith(RT_PRIMER[:-2]), pcr_contact_views().strands[
          'PCR reverse primer on the second adapter contact'].segs[0].top),
      (True, PCR_REVERSE_TAIL))
    c.report()
if __name__=='__main__':selftest()
