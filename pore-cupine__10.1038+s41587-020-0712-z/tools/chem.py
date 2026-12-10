"""Private source-qualified partial preparation; no complete molecular/absence claim."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import (MolecularState, Scene, Segment, Workflow,
                      workflow_from_protocol_graph, workflow_panel)
from adapter_ligation import AdapterLigationGeometry
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SourceCoverage,SequencingPlan,Terminal,Disposition
PAGE_FILE = 'pore-cupine.html'
OLIGO_A = 'GGCTTCTTCTTGCTCTTAGGTAGTAGGTTC'
TETRA_OLIGO_B = 'GAGGCGAGCGGTCAATTTTCCTAAGAGCAAGAAGAAGCCCGAGTACTCC'
TETRA_REFERENCE_TAIL = 'GGAGUACUCG'
PDB_ID = '1X8W'
TETRA_ARCHIVE = 'https://www.ncbi.nlm.nih.gov/sra/SRX8237439'
TETRA_RUNS = (
    ('SRR11676514', '452.16', '271.54'),
    ('SRR11676515', '443.13', '178.86'),
    ('SRR14294994', '166.47', '181.96'),
    ('SRR14294995', '248.71', '779.85'),
)
RTA_SOURCE = 'Published Supplementary Table 3, Oligo A and Oligo B Tetrahymena.'
MOTOR_SOURCE = 'Tetrahymena NAI-N3 sample GSM4490616 (SRX8237439), Treatment protocol; exposure duration unassigned.'
DOCKING_SOURCE = RTA_SOURCE + ' Cited Tetrahymena ribozyme structural reference 1X8W, RNA terminus.'


def adapter_inventory():
    scene = Scene()
    scene.strand('A', [Segment('Oligo A', OLIGO_A)], mod5='p')
    scene.strand('B', [Segment('Oligo B Tetrahymena', TETRA_OLIGO_B)])
    return scene


def adapter_contact():
    scene = Scene()
    scene.strand('A', [Segment('A bases 1–20', OLIGO_A[:20], inferred=True),
                      Segment('A 3′ flank', OLIGO_A[20:])], mod5='p')
    scene.anneal('B', [Segment('B 5′ flank', TETRA_OLIGO_B[:19]),
                       Segment('B bases 20–39', TETRA_OLIGO_B[19:39], inferred=True),
                       Segment('B 3′ flank', TETRA_OLIGO_B[39:])],
                 to='A', pair=('B bases 20–39', 'A bases 1–20'),
                 unpaired=('B 5′ flank', 'B 3′ flank'))
    scene.ligation_end('A', 'A bases 1–20', kind='splinted', polarity='5-prime', owner='adapter')
    return scene


def linked_rta(rna, adapter, *, motor=False):
    a = adapter.strands['A'].segs
    b = adapter.strands['B'].segs
    scene = Scene()
    scene.strand('RNA–A', (*rna.strands['recovered RNA'].segs, *a),
                 label='INFERRED — RNA joined at its 3′ end to the phosphorylated Oligo A')
    scene.anneal('B', b, to='RNA–A', pair=('B bases 20–39', 'A bases 1–20'),
                 unpaired=('B 5′ flank',), label='Oligo B spans the RNA and A contact')
    scene.junction('RNA–A', 'receiving 3′ terminal interval', 'A bases 1–20',
                   'Inferred RNA 3′ to A 5′ seal')
    scene.note('B', 'The ten-base RNA contact matches the terminus of the cited structural reference. '
               'The native template end and the occupied register in this preparation remain open.')
    if motor:
        scene.note('RNA–A', 'Motor-associated library. The motor contact remains unresolved.')
    return scene


def assemble_rta(graph):
    inventory = adapter_inventory()
    a = Scene()
    a.strand('A', inventory.strands['A'].segs, mod5='p')
    b = Scene()
    b.strand('B', inventory.strands['B'].segs)
    top = graph.input('oligo_a', 'Published phosphorylated Oligo A', K.OLIGO,
                      state=a, source=RTA_SOURCE)
    bottom = graph.input('oligo_b_tetra', 'Published Oligo B Tetrahymena', K.OLIGO,
                         state=b, source=RTA_SOURCE)
    duplex = graph.product('tetra_rta', 'Replacement RTA with verified local contact',
                           K.ADAPTER, state=adapter_contact(), source=RTA_SOURCE, inferred=True)
    graph.react('assemble_rta', 'INFERRED — anneal the paired interval of the two published oligos',
                S.HYBRIDIZATION, ((top,R.TEMPLATE),(bottom,R.STRUCTURAL)), (duplex,),
                changes_molecule=False, source=RTA_SOURCE)
    graph.declare_reviewed_scope(('oligo_a','oligo_b_tetra','assemble_rta'), RTA_SOURCE)
    return duplex


class B:
    def __init__(self,title,authority,label,kind=K.MOLECULAR):
        self.g=ProtocolGraph(title,authority=authority,representation='published_instance');self.x=self.g.input('source',label,kind,primary=True)
    def stock(self,key,label,kind=K.MOLECULAR,role=R.STRUCTURAL,**kw):return(self.g.input(key,label,kind,**kw),role)
    def cat(self,key,label):return self.stock(key,label,K.CATALYST,R.CATALYST)
    def cond(self,key,label):return self.stock(key,label,K.CONDITION,R.CONDITION)
    def op(self,key,label,kind=S.MAGIC,inputs=(),product='Actual source preparation; whole occupied substrates/products/side products and conversion unassembled',*,state=None,**kw):
        y=self.g.product(key+'_product',product,K.MOLECULAR,state=state)
        if kind==S.MAGIC:kw.setdefault('reason','Positive source operation; whole occupied molecules, end distributions, detailed molecular products and conversion unassembled, not a source-absence claim.')
        if kind==S.GENERIC:kw['changes_molecule']=False
        self.g.react(key,label,kind,((self.x,R.TEMPLATE),)+tuple(inputs),(y,),**kw);self.x=y;return y
    def clean(self,key,label):
        y=self.g.product(key+'_kept','Actual retained physical source fraction, carryover/recovery unassigned',K.MOLECULAR);w=self.g.product(key+'_waste','Actual excluded workup fraction',K.WASTE)
        self.g.react(key,label,S.CLEANUP,((self.x,R.TEMPLATE),self.cond(key+'_condition',label)),(y,w));self.g.discard(w,'Actual source workup fraction excluded; no quantitative purification claim.');self.x=y;return y


AUTHORITY='Published main Nature HTML abstract/ExtendedData4 caption; actual author/publisher corrections read. Full main Methods uninspected; Supplementary Table 3 establishes the standalone Tetrahymena adapter. Narrow in-vitro TetrahymenaRNA5min branch only, no full kit or successor equivalence.'
def protocol_graph():
    b=B('PORE-cupine selected chemical-probed native-RNA preparation',AUTHORITY,'Source in-vitro transcribed full-length Tetrahymena RNA; synthesis/whole sequence/ends unassembled');g=b.g
    g.add_source_item(SourceItem('author_correction','Published AuthorCorrection10.1038/s41587-020-00755-w actual body707: missing Lambert affiliation and acknowledgment.','Retain stated correction scope only; does not establish complete article/recipe equivalence.'))
    g.cover_source_item(SourceCoverage(
        'author_correction', 'not applicable',
        reason='The correction supplies a missing author affiliation and acknowledgment. '
               'Its body contains no correction to the selected library preparation.'))
    g.add_source_item(SourceItem('publisher_correction','Published PublisherCorrection10.1038/s41587-021-00889-5 actual body713: initially attached ReportingSummary belonged to another paper.','Use current main caption only for selected preparation; corrected summary not read or inherited.'))
    g.add_source_item(SourceItem('selected_scope','Published main ExtendedData4f–i caption: NAI-N3 100mM5min and25min comparison with Bioanalyzer/mapping/readlength results.','Model selects source5min condition; no inference of complete adduct occupancy, RNA ends, library recipe or modification-to-signal specificity. Unmodified and25min comparisons are not pooled into this branch.'))
    selected_rna = Scene()
    selected_rna.strand('selected RNA', [
        Segment('Tetrahymena RNA body', '[Tetrahymena RNA sequence]', placeholder=True),
        Segment('receiving 3′ terminal interval', TETRA_REFERENCE_TAIL, inferred=True),
    ], label='Selected probed Tetrahymena RNA')
    b.op(
        'probe', 'Chemically modify the selected RNA with NAI-N3',
        S.CHEMICAL_CONVERSION,
        inputs=(b.stock('nai_n3', 'NAI-N3 molecular contributor'),
                b.cond('probe_conditions', 'Source 100 mM NAI-N3 for five minutes')),
        product='Chemically probed Tetrahymena RNA with an unresolved distribution of adducts',
        state=selected_rna,
    )
    qc = g.product('bioanalyzer_aliquot', 'RNA supplied to analytical sizing', K.QC,
                   state=b.x.state)
    production = g.product('probed_rna_stock', 'Probed RNA retained for native library construction',
                           K.MOLECULAR, state=b.x.state)
    g.react('bioanalyzer', 'Allocate RNA for sizing while retaining the library preparation',
            S.SPLIT, ((b.x, R.TEMPLATE),), (qc, production), changes_molecule=False)
    analyzer = g.input('bioanalyzer_instrument', 'Bioanalyzer sizing instrument', K.CONDITION)
    profiled = g.product('bioanalyzer_profile', 'RNA size profile following the selected treatment', K.QC)
    assayed = g.product('bioanalyzer_assayed', 'Assayed Tetrahymena RNA aliquot', K.QC,
                        state=qc.state)
    g.react('bioanalyzer_measure', 'Measure RNA size on the analytical aliquot', S.GENERIC,
            ((qc, R.TEMPLATE), (analyzer, R.CONDITION)), (profiled, assayed), changes_molecule=False)
    g.mark_terminal(Terminal(profiled.id, Disposition.QC, 'Sizing output remains in the analytical branch.'))
    g.mark_terminal(Terminal(assayed.id, Disposition.QC, 'Physical analytical material.'))
    g.declare_reviewed_scope(('source', 'probe', 'nai_n3', 'probe_conditions',
                              'bioanalyzer', 'bioanalyzer_instrument', 'bioanalyzer_measure'),
                             'Published Extended Data Fig. 4f–i caption')
    b.x = production
    column = g.input('rna_column', 'RNA purification column reported for the Tetrahymena NAI-N3 deposit',
                     K.SELECTION)
    rna_region = Scene()
    rna_region.strand('recovered RNA', production.state.strands['selected RNA'].segs,
                      label='Selected column-purified RNA')
    rna_region.ligation_end('recovered RNA', 'receiving 3′ terminal interval',
                            kind='splinted', polarity='3-prime', owner='substrate',
                            text='Inferred terminal interval from the cited Tetrahymena reference')
    recovered = g.product('column_rna', 'Column-purified RNA supplied for native adapter ligation',
                          K.MOLECULAR, state=rna_region, inferred=True)
    other = g.product('column_remainder', 'Material outside the recovered RNA fraction', K.MOLECULAR)
    g.react('column_recovery', 'INFERRED — purify RNA on a column before adapter ligation', S.CLEANUP,
            ((b.x, R.TEMPLATE), (column, R.SELECTION)), (recovered, other), source=MOTOR_SOURCE)
    g.mark_terminal(Terminal(other.id, Disposition.UNRESOLVED, 'Column retention and wash fate are unassigned.'))
    g.declare_reviewed_scope((column.id, 'column_recovery'), MOTOR_SOURCE)
    b.x = recovered
    rta = assemble_rta(g)
    retained = linked_rta(recovered.state, rta.state)
    b.op('native_finish', 'INFERRED — ligate the replacement adapter to the RNA 3′ end', S.LIGATION,
         inputs=((rta,R.STRUCTURAL),), product='Native RNA preparation after adapter ligation',
         state=retained,
         geometry=AdapterLigationGeometry.known(
             'splinted', recovered.state, rta.state,
             statement='The 3′ flank of Oligo B matches the cited 1X8W RNA terminus '
                       'and places it next to the 5′ phosphorylated Oligo A in the inferred junction.'),
         source=DOCKING_SOURCE + ' ' + MOTOR_SOURCE)
    b.op('associate_motor', 'INFERRED — associate the motor with the RNA adapter', S.BINDING,
         inputs=(b.stock('motor','Source motor-protein contribution for nanopore sequencing'),),
         product='Motor-associated native RNA library preparation',
         state=linked_rta(recovered.state, rta.state, motor=True), changes_molecule=False,
         source=MOTOR_SOURCE)
    g.declare_reviewed_scope(('native_finish','motor','associate_motor'), MOTOR_SOURCE)
    lib = g.product('library', 'Motor-associated native RNA at sequencing submission',
                    K.LIBRARY, state=b.x.state, inferred=True)
    acquisition_source = 'Published Extended Data Fig. 4 caption'
    g.react('loading', 'Submit the motor-associated preparation for native RNA sequencing',
            S.GENERIC, ((b.x, R.TEMPLATE),), (lib,), changes_molecule=False,
            source=acquisition_source)
    g.declare_reviewed_scope(('loading', lib.id), acquisition_source)
    g.sequence(lib,SequencingPlan(acquired_roles=('Read 1',),
                                 read_uses={'Read 1': 'Basecall the RNA and align it to the transcript reference. Interpret dwell and current features on the aligned molecule.'},
                                 limitation='The published branch reads native RNA. The matched GSM4490616 '
                                            'archive records four MinION runs with variable-length reads. '
                                            'The archive exposure duration, physical flow cell and '
                                            'actual motor contact remain open.'))
    g.add_source_item(SourceItem(
        'tetrahymena_adapter_role', 'Published Supplementary Table 3, Oligo A and Oligo B Tetrahymena',
        'The table identifies the annealed pair as a replacement for the reverse transcription '
        'adapter (RTA). The reference-supported docking example leaves native occupied ends open.',
    ))
    g.add_source_item(SourceItem(
        'basecalling_reference', 'Published Code availability repository, README basecalling section',
        'The authors name SQK-RNA001 and FLO-MIN106 as basecaller settings. The README does not '
        'assign a physical adapter stock, flow cell or exact kit revision to the five-minute branch.',
    ))
    return g

def render_page():
    from page import head
    from seqprimers import read_spec, read_spec_table

    title = 'PORE-cupine'
    graph = protocol_graph()
    plan = graph.sequencing['library']
    start = graph.materials['probed_rna_stock']
    workflow = Workflow(MolecularState('Probed Tetrahymena RNA', tuple(start.state.rows())),
                        track_graph=False)
    for key, label, caption in (
        ('column_rna', 'Recover the RNA for library preparation',
         'The selected RNA fraction supplies the receiving 3′ end.'),
        ('native_finish_product', 'Join the replacement adapter to the RNA 3′ end',
         'In the inferred junction, Oligo B pairs to the last ten bases of the reference RNA '
         'and to the first twenty bases of phosphorylated Oligo A.'),
        ('library', 'Associate the motor with the retained native library',
         'The construction record places motor association after adapter ligation. '
         'The motor contact and instrument setup remain open.'),
    ):
        output = graph.materials[key]
        workflow.react(label, output.state.rows(), name=label, note=caption)

    return '\n'.join((
        head(title),
        '<main class="wrap"><h1>PORE-cupine</h1>',
        '<p><a href="01_pore-cupine.html">Research notes</a></p>',
        '<p>The Tetrahymena example uses nanopore current measurements to study the structure '
        'of chemically probed RNA.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table((read_spec('Read 1', 'Variable', plan.read_uses['Read 1'], 'include'),),
                        plan.limitation),
        '<h2>From the recovered RNA to the motor-associated library</h2>',
        workflow_panel(workflow),
        '<details><summary>Matched Tetrahymena sequencing archive</summary>',
        f'<p><a href="{TETRA_ARCHIVE}">SRA experiment SRX8237439</a> groups these MinION runs.</p>',
        '<ul>' + ''.join(f'<li>{run}, mean {mean} bases, standard deviation {stdev}.</li>'
                         for run, mean, stdev in TETRA_RUNS) + '</ul></details>',
        '<details><summary>Tetrahymena probing and library preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library')),
        '</details>',
        '<details><summary>Tetrahymena replacement adapter assembly</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'tetra_rta')),
        '</details></main>',
    ))


def selftest():
    import xml.etree.ElementTree as ET

    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph()
    c('Probe chemical contributes molecular inventory',g.steps['probe'].inputs[1].role,R.STRUCTURAL)
    c('QC sample is separate physical allocation',g.terminals['bioanalyzer_profile'].disposition,Disposition.QC)
    c('Source Bioanalyzer analytical fraction has QC material kind',g.materials['bioanalyzer_aliquot'].kind,K.QC)
    c('Analytical fraction does not enter native RNA finishing',g.steps['column_recovery'].inputs[0].material,'probed_rna_stock')
    c('Author metadata correction does not introduce a procedural gate',
      any("'author_correction'" in p for p in g.publication_problems()), False)
    c('Selected preparation and replacement-summary requirements remain open',
      all(any(repr(k) in p for p in g.publication_problems())
          for k in ('publisher_correction', 'selected_scope')), True)
    c('Submission uses the motor-associated preparation',
      g.steps['loading'].inputs[0].material, 'associate_motor_product')
    c('No copied cDNA transition imported',all(x.kind!=S.REVERSE_TRANSCRIPTION for x in g.steps.values()),True)
    p=sources_root()/Path(__file__).resolve().parents[1].name/'s41587-020-0712-z.html.txt'
    if have(c,Source(p,'https://www.nature.com/articles/s41587-020-0712-z')):
        t=''.join(p.read_text().split());c('Selected literal probe example in published caption','NAI-N3(100mMfor5minsor25mins)modifiedTetrahymenaRNA' in t,True);c('Filter remains computational','longerthan50%ofannotatedlengths' in t,True)
    table = sources_root() / Path(__file__).resolve().parents[1].name / (
        's41587-020-0712-z_41587_2020_712_MOESM5_ESM.xlsx.txt')
    if have(c, Source(table, 'Published Supplementary Table 3 (MOESM5)')):
        rows = [tuple(cell.strip() for cell in line.split('\t'))
                for line in table.read_text().splitlines() if '\t' in line]
        oligos = {name: seq for name, seq, *_ in rows}
        c('Table 3 Oligo A sequence and 5′ phosphorylation',
          oligos['Oligo A'], '/5PHOS/' + OLIGO_A)
        c('Table 3 Tetrahymena Oligo B sequence',
          oligos['Oligo B Tetrahymena'], TETRA_OLIGO_B)
    selected = g.materials['native_finish_product'].state
    c('Oligo B reaches the retained reference end in the submitted library',
      (selected.strands['RNA–A'].segs[1].top,
       selected.strands['B'].segs == g.materials['library'].state.strands['B'].segs),
      (TETRA_REFERENCE_TAIL, True))
    reference = Source(table.parent / f'pdb-{PDB_ID}.fasta', 'Official PDB 1X8W RNA FASTA')
    if have(c, reference, label='Cited Tetrahymena structural reference'):
        header, *sequence = reference.path.read_text().splitlines()
        c('The selected RNA terminus matches the end of the cited reference',
          (header.startswith('>1X8W_1|'), ''.join(sequence).endswith(TETRA_REFERENCE_TAIL)),
          (True, True))
    archive = Source(table.parent / 'sra-SRX8237439-full.xml', 'Official MinION SRA experiment XML')
    if have(c, archive, label='Matched Tetrahymena NAI-N3 archive'):
        record = ET.parse(archive.path)
        runs = [(run.get('accession'), read.get('average'), read.get('stdev'))
                for run in record.findall('.//RUN') for read in run.findall('./Statistics/Read')
                if read.get('index') == '0']
        c('Matched archive links the RNA sample to four variable-length MinION runs',
          (record.findtext('.//SAMPLE/TITLE'), record.findtext('.//INSTRUMENT_MODEL'), sorted(runs)),
          ('tetra_NAI_N3', 'MinION', list(TETRA_RUNS)))
    c('Private incomplete chemistry',bool(g.publication_problems()),True);c.report()
if __name__=='__main__':selftest()
