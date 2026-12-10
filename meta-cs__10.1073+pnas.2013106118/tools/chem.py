"""Published selected preparation; private partial molecular model, not a complete audit."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition
from chemdraw import MolecularState, Scene, Segment, Workflow
from pcr import PCRGeometry

TITLE='META-CS selected single-cell preparation'
AUTHORITY='Published PNAS 2021 PMC7923680 Methods 169–195 and Datasets S1–S2. Earlier SI Appendix figure review supports context.'
INITIAL='Single nucleus from the human prefrontal cortex neuron preparation'
DEFERRED='Exact deposited mate lengths and index acquisition; source-specific Tn5/genomic ends and historical NEB primer orders; linked META/Dip-C and LIANTI source scope remains open.'

from nextera import ME
from illumina import TRUSEQ_READ1,TRUSEQ_READ2
from chemdraw import complement_segments,revcomp,feature
TAG_PREFIXES=('GGCACCGAAAA', 'CTCGGCGATAAA', 'GGTGGAGCATAA', 'CGAGCGCATTAA', 'AGCCCGGTTATA', 'TCGGCACCAATA', 'GCCTGTGGATTA', 'GCGACCCTTTTA', 'GCATGCGGTAAT', 'GCGTTGCCATAT', 'GGCCGCATTTAT', 'ACCGCCTCTATT', 'CCGTGCCAAAAT', 'TCTCCGGGAATT', 'CCGCGCTTATTT', 'CTGAGCTCGTTTT')
def oligos(kind):
    tags=tuple(t+ME for t in TAG_PREFIXES)
    if kind=='tag':return tags
    arm=TRUSEQ_READ1 if kind=='adp1' else TRUSEQ_READ2[2:]
    return tuple(arm+t[:-6] for t in tags)
def inventory_state(label):
    kind='tag' if 'equal16' in label else 'adp1' if label.startswith('Adp1') else 'adp2' if label.startswith('Adp2') else None
    if kind:
        sc=Scene()
        for i,seq in enumerate(oligos(kind)):
            prefix=TAG_PREFIXES[i];start=seq.index(prefix);parts=[]
            if start:parts.append(Segment('source primer arm',seq[:start]))
            parts.extend([Segment('META finite tag',prefix,feature=feature('meta_tag_'+str(i+1),'molecular_complex_barcode','fixed')),Segment('source mosaic-end interval',seq[start+len(prefix):])]);sc.strand(kind+str(i+1),parts)
        return sc
    if label.startswith('Carrier'):
        sc=Scene();sc.strand('carrier',[Segment('carrier DNA','TCAGGTTTTCCTGAA')]);return sc
    return None

def tagged_descendant(scene, left, right, *, second_strand):
    """Regional duplex derived from one starting strand in Fig. 1C."""
    tag_inventory = inventory_state('equal16')
    left_tag = tag_inventory.strands[f'tag{left}'].segs
    right_tag = tag_inventory.strands[f'tag{right}'].segs
    insert = Segment('genomic fragment', 'X' * 40, placeholder=True)
    paired = [*left_tag, insert, *complement_segments(right_tag, suffix=' complement')]
    name = f'original-side strand {left}'
    left_arm = [Segment('Adp2 Read 2 arm', TRUSEQ_READ2[2:])] if second_strand else []
    scene.strand(name, [*left_arm, *paired],
                 label='Representative Adp2-tagged copy' if second_strand
                 else 'Representative strand before Adp2 extension')
    scene.anneal(
        f'Adp1 strand {right}', [Segment('Adp1 Read 1 arm', TRUSEQ_READ1),
                       *complement_segments(paired, suffix=' copy')],
        to=name, pair=('genomic fragment copy', 'genomic fragment'),
        label='Adp1-tagged template',
    )

def paired_tagging_products(*, second_strand=True):
    scene = Scene()
    tagged_descendant(scene, 1, 2, second_strand=second_strand)
    tagged_descendant(scene, 2, 1, second_strand=second_strand)
    return scene

def transposed_end():
    scene = Scene()
    tag_parts = inventory_state('equal16').strands['tag1'].segs
    scene.strand('tagged genomic end', [*tag_parts,
                 Segment('Genomic strand', 'XXXXXXXX', placeholder=True)],
                 label='INFERRED — one transferred META tag at a genomic end')
    return scene

def protocol_graph():
    g=ProtocolGraph(TITLE,authority=AUTHORITY,representation='published_instance')
    x=g.input('input',INITIAL,K.BIOLOGICAL,primary=True)
    def op(key,label,kind,reagent,product,oligos=(),*,state=None):
        nonlocal x
        enzyme=kind in {S.DIGESTION,S.END_REPAIR,S.EXTENSION,S.TAILING,S.PCR,S.DEPROTEINIZATION,S.TAGMENTATION,S.CHEMICAL_CONVERSION}
        c=g.input(key+'_stock',reagent,K.CATALYST if enzyme else K.CONDITION)
        inputs=[(x,R.TEMPLATE),(c,R.CATALYST if enzyme else R.CONDITION)]
        for i,a in enumerate(oligos):
            o=g.input(key+'_oligo_'+str(i),a,K.OLIGO,state=inventory_state(a));inputs.append((o,R.STRUCTURAL))
        kw={}
        if kind==S.MAGIC:kw['reason']='Actual published component; full source-specific molecular transition unassembled.'
        if kind==S.PCR:kw['geometry']=PCRGeometry.unavailable(x.state, reason='The PCR mix enters the retained ExoI-treated second-tagging preparation. Fig. 1C establishes the representative Adp1/Adp2 arm classes, while the named NEB oligo kit options leave the selected orders and founding contacts unassigned.')
        y=g.product(key+'_product',product,K.MOLECULAR,state=state);g.react(key,label,kind,inputs,(y,),**kw);x=y
    def clean(key,label):
        nonlocal x
        c=g.input(key+'_condition',label,K.CONDITION);y=g.product(key+'_kept','Physical source recovered preparation; carryover and recovery unquantified',K.MOLECULAR,state=x.state);w=g.product(key+'_waste','Actual source physically separated fractions',K.WASTE)
        g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(c,R.CONDITION)),(y,w));g.discard(w,'Physical workup, not a perfect molecular specificity assertion.');x=y
    def qc(key,label):
        nonlocal x
        y=g.product(key+'_retained','Production preparation retained after independent analytical allocation',K.MOLECULAR,state=x.state);q=g.product(key+'_assay',label,K.QC,state=x.state);g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(y,q));g.mark_terminal(Terminal(q.id,Disposition.QC,'Analytical aliquot; not returned to production.'));x=y
    genomic = Scene.duplex([Segment('Cortical nucleus genomic DNA', 'XXXXXXXX', placeholder=True)])
    op('lysis','2ul50C1h/70C15min',S.DEPROTEINIZATION,'METAlysisbuffer20mMTris/20mMNaCl/0.15percentTriton/25mMDTT/1mMEDTA/Qiagenprotease1.5mgml','Source cell lysate with genomic DNA/proteolysis products/reagents; optional-80C storage not imposed',('Carrier ssDNA500nM TCAGGTTTTCCTGAA',), state=genomic)
    op('tag','Add8ul;55C10min',S.TAGMENTATION,'META16-tagTn5transposome0.38nM/10mMTAPS/5mMMgCl2/8percentPEG8000','Tn5-tagged genomic fragments plus unprocessed DNA; randomtagpair combinations, off-products and exact junctions unassembled',('Source equal16 META tags annealed5uM each thenpooled;Tn5equimolar30minRT/125nMstock-80C',), state=transposed_end())
    op('strip','Add2ulstopbuffer50C30min/70C15min',S.DEPROTEINIZATION,'Source printed300nMNaCl/45mMEDTA/0.01percentTriton/Qiagenprotease1mgml','Proteolyzed source transposition preparation; cleavage products/remnants retained',state=x.state)
    op('adp1','Add13ulQ5mix;72C3min/98C30s/62C5min/72C1min',S.EXTENSION,'Q5polymerase0.25ul/buffer/GCenhancer/Mg/dNTP/BSA','Source first tagged-strand extension products plus templates/unused primers',('Adp1 source16primer pool0.8ul50uMtotal',), state=paired_tagging_products(second_strand=False))
    op('exo1','Add1ulExoI37C30min/80C20min',S.DIGESTION,'ExonucleaseI','Source first-extension preparation with cleaved primer fragments; no physical wash or perfect ssDNA specificity asserted',state=x.state)
    op('adp2','Add4ulQ5mix;98C30s/62C5min/72C1min',S.EXTENSION,'Q5polymerase0.05ul/buffer/GCenhancer/dNTP','Source second tagged-strand extension products plus earlier species/reagents',('Adp2 source16primer pool1ul50uMtotal',),
       state=paired_tagging_products())
    op('exo2','Add1ulExoI37C30min/80C20min',S.DIGESTION,'ExonucleaseI','Source doublytagged strand preparations plus primer fragments/reagents',state=x.state)
    amplified_state = Scene()
    for left, right in ((1, 2), (2, 1)):
        template = x.state.strands[f'original-side strand {left}']
        adp1_arm = x.state.strands[f'Adp1 strand {right}'].segs[0]
        # Figure 1C places the Adp1 and Adp2 internal read arms in the
        # amplified molecules. The complete outer indexed ends remain open.
        first = Segment('Unassigned amplified left end', 'XXX', placeholder=True)
        last = Segment('Unassigned amplified right end', 'XXX', placeholder=True)
        copied = [first, *template.segs, *complement_segments([adp1_arm]), last]
        name = f'Library class {left}'
        amplified_state.strand(name, copied,
                               label='INFERRED — representative amplified tagged genomic region')
        partner = complement_segments(copied, suffix=' PCR complement')
        amplified_state.anneal(name + ' opposite', partner, to=name,
                              pair=('genomic fragment PCR complement', 'genomic fragment'),
                              label='Copied tagged genomic interval')
    op('pcr','INFERRED — amplify tagged genomic material with the source Q5 mix',S.PCR,
       '19 µL Q5 mix with 0.2 µL polymerase, buffer, GC enhancer and dNTPs; '
       '98 °C for 20 s, 10 cycles (11 for haploid) of 98 °C for 10 s and 72 °C for 2 min, '
       'then 72 °C for 2 min',
       'Amplified regional tag classes; exact outer primers and molecular recovery remain open',
       ('NEBMultiplexUniversalPrimer5ul exacthistoricalidentityunassembled',
        'NEBIndexPrimer5ulE7335S/E7500S/E7710S/E7730S exactidentityunassembled'),
       state=amplified_state)
    clean('column','DCC5columncleanup')
    qc('bioanalyzer','SourceBioanalyzer amplificationefficiency QC')
    other=g.input('other_cells','Other independently prepared single-cell libraries; identities/masses unassigned',K.LIBRARY,primary=True);pool=g.product('cell_pool','Physicalsource single-cell library pool',K.MOLECULAR,state=x.state);g.react('pool_cells','Sourcepool BEFORE sizefractionation',S.POOL,((x,R.TEMPLATE),(other,R.TEMPLATE)),(pool,));x=pool
    def size_fraction(key, template, label, retention, bead_charge):
        beads = g.input(key + '_beads', bead_charge, K.SELECTION)
        kept = g.product(key, retention, K.LIBRARY, state=template.state)
        liquid = g.product(key + '_supernatant', 'Supernatant after ' + label.lower(), K.MOLECULAR, state=template.state)
        g.react(key + '_cut', label, S.CLEANUP,
                ((template, R.TEMPLATE), (beads, R.SELECTION)), (kept, liquid))
        return kept, liquid

    long, liquid = size_fraction('long', x, 'Recover the long-size fraction',
                                 'First bead-retained long fraction', 'AMPure XP, 0.6×')
    mid, liquid = size_fraction('middle', liquid, 'Recover the middle-size fraction',
                                'Second bead-retained middle fraction', 'Further 0.15× AMPure XP')
    short, rest = size_fraction('short', liquid, 'Recover the short-size fraction',
                                'Third bead-retained short fraction', 'Further 0.15× AMPure XP')
    g.mark_terminal(Terminal(rest.id, Disposition.UNRESOLVED, 'The last supernatant’s fate is unassigned.'))
    g.mark_terminal(Terminal(short.id, Disposition.UNRESOLVED,
                             'The study reports short-fraction sequencing only for named 340-series samples.'))
    acquisition_source = 'Published META-CS Methods, PMC7923680 JATS line 195'
    for part, instrument, cycles in ((long, 'HiSeq 2500', 250), (mid, 'HiSeq 4000', 150)):
        phix = g.input(part.id + '_phix', 'Source 20% PhiX loading addition; absolute volume unassigned',
                       K.LIBRARY, primary=True)
        sequencer = g.input(part.id + '_sequencer', instrument, K.CONDITION, source=acquisition_source)
        out = g.product(part.id + '_load', 'Library and PhiX pool; view follows the selected library',
                        K.LIBRARY, state=part.state)
        g.react(part.id + '_pool', 'Add PhiX for sequencing', S.POOL,
                ((part, R.TEMPLATE), (phix, R.TEMPLATE)), (out,), source=acquisition_source)
        acquired = g.product(part.id + '_acquisition', instrument + ' loading stock',
                             K.LIBRARY, state=out.state)
        g.react(part.id + '_submit', 'Submit the PhiX-containing library fraction', S.GENERIC,
                ((out, R.TEMPLATE), (sequencer, R.CONDITION)), (acquired,),
                changes_molecule=False, source=acquisition_source)
        g.declare_reviewed_scope((phix.id, sequencer.id, part.id + '_pool',
                                  part.id + '_submit', acquired.id), acquisition_source)
        g.sequence(acquired, SequencingPlan(acquired_roles=('Read 1', 'Read 2'),
            read_lengths={'Read 1': cycles, 'Read 2': cycles},
            limitation=instrument + ' paired-end acquisition. Exact primer and index geometry remains open.'))
    g.declare_reviewed_scope((
        'input', 'lysis', 'lysis_stock', 'lysis_oligo_0', 'tag', 'tag_stock', 'tag_oligo_0',
        'strip', 'strip_stock', 'adp1', 'adp1_stock', 'adp1_oligo_0', 'exo1', 'exo1_stock',
        'adp2', 'adp2_stock', 'adp2_oligo_0', 'exo2', 'exo2_stock', 'pcr', 'pcr_stock',
        'column', 'column_condition', 'bioanalyzer', 'other_cells', 'pool_cells',
        'long_cut', 'long_beads', 'middle_cut', 'middle_beads', 'short_cut', 'short_beads',
    ), 'Published PMC7923680 Fig. 1B–C and Methods 173–195, source operations and reagent classes.')
    g.add_source_item(SourceItem('pending',DEFERRED,'Selected original sections read; linked-source/whole molecular geometry review incomplete. No accepted absence claim.'))
    return g

PAGE_FILE = 'meta-cs.html'


def render_page():
    from chemdraw import workflow_from_protocol_graph, workflow_panel
    from page import head
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    title = 'META-CS cortical nuclei'
    start = graph.materials['lysis_product']
    workflow = Workflow(MolecularState(start.label, tuple(start.state.rows())), track_graph=False)
    for output, action, note in (
        ('tag_product', 'Fragment genomic DNA and attach META tags',
         'Each fragment receives tags drawn from sixteen source sequences. One transferred end is shown.'),
        ('adp1_product', 'Copy each original strand using Adp1',
         'Adp1 installs the Read 1-side arm in each regional descendant. The two descendants are displayed separately.'),
        ('adp2_product', 'Copy the first descendants and add the Adp2 arm',
         'Adp2 supplies the Read 2-side arm. The two original-strand descendants carry the tag pair in reciprocal order.'),
        ('pcr_product', 'Amplify the two tagged descendant classes',
         'The selected duplexes preserve both tag intervals and both read-side arms. The outer indexed ends remain open.'),
        ('long_acquisition', 'Recover a selected fraction for sequencing',
         'Both sequenced size fractions retain the shown library classes. The pathway below follows the long fraction.'),
    ):
        material = graph.materials[output]
        workflow.react(action, material.state.rows(), name=action, note=note)
    reads = read_spec_table((
        read_spec('Read 1', '250 long; 150 middle',
                  'Reads into one genomic end from the Adp1 side. Its alignment orientation helps classify the original strand.',
                  'include'),
        read_spec('Read 2', '250 long; 150 middle',
                  'Reads into the opposite genomic end from the Adp2 side.',
                  'include'),
    ), note='Methods report the long fraction on HiSeq 2500 and the middle fraction on HiSeq 4000.')
    return '\n'.join((
        head(title),
        '<main class="wrap"><h1>META-CS cortical nuclei</h1>',
        '<p>Separate copies of the two original genomic strands support strand-agreement variant calling.</p>',
        '<h2>Sequencing readout</h2>',
        reads,
        '<p>The finite META tag pair identifies a fragment class. Its order reverses in the '
        'two strand-derived products. Actual sequencing-primer placement and instrument index '
        'acquisition remain open. The short fraction is reported only for other named samples.</p>',
        '<p>For cortical neuron 362-11, archive entries '
        '<a href="https://www.ncbi.nlm.nih.gov/sra/SRR8981983">362-11-A</a> and '
        '<a href="https://www.ncbi.nlm.nih.gov/sra/SRR8981929">362-11-B</a> list the long- '
        'and middle-fraction instruments and report mean spot lengths of 500 and 302 bases. '
        'The middle archive total differs from the stated 2 × 150 acquisition. '
        'Per-mate archive lengths remain unassigned.</p>',
        '<h2>From the selected cortical genome to both strand-derived library classes</h2>',
        workflow_panel(workflow),
        '<details><summary>Full preparation and long-fragment library</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'long_acquisition')),
        '</details>',
        '<details><summary>Middle-fragment recovery from the long-cut supernatant</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'middle_acquisition', stop_steps={'long_cut'})),
        '</details>',
        '<p><a href="01_meta-cs.html">Research notes and remaining sources</a></p></main>',
    ))


def selftest():
    import csv

    from checks import Check, Source, have
    from storage import sources_root

    c=Check();g=protocol_graph()
    c('ExoI followsfirsttagging',g.steps['exo1'].inputs[0].material,'adp1_product')
    c('Secondtagging retainsexonuclease reactionmixture',g.steps['adp2'].inputs[0].material,'exo1_product')
    c('PCR followssecondExoI',g.steps['pcr'].inputs[0].material,'exo2_product')
    c('Pooling precedessizefractionation',g.steps['long_cut'].inputs[0].material,'cell_pool')
    c('Each subsequent size selection uses the preceding supernatant',
      [g.steps[key].inputs[0].material for key in ('middle_cut', 'short_cut')],
      ['long_supernatant', 'middle_supernatant'])
    c('Unassignedshortfractionretained',g.terminals['short'].disposition,Disposition.UNRESOLVED)
    c('All48sourceoligosassembled',sum(len(oligos(k)) for k in ('tag','adp1','adp2')),48)
    for size in ('long', 'middle'):
        strands = g.materials[size + '_acquisition'].state.strands
        c(f'PCR retains both internal read arms in the {size} library',
          (strands['Library class 1'].segs[1].top, strands['Library class 1'].segs[-2].top),
          (TRUSEQ_READ2[2:], revcomp(TRUSEQ_READ1)))
        c(f'The {size} library retains two reciprocal tag orders',
          [tuple(part.feature.id for part in strands[f'Library class {i}'].segs if part.feature)
           for i in (1, 2)],
          [('meta_tag_1', 'meta_tag_2'), ('meta_tag_2', 'meta_tag_1')])
    archive = Source(sources_root() / Path(__file__).resolve().parents[1].name / 'runinfo.html',
                     'Original PRJNA533595 RunInfo for human cortical neuron 362-11')
    if have(c, archive, label='Matched 362-11 archive'):
        with archive.path.open() as handle:
            matching_runs = [(row['Run'], row['LibraryName'], row['Model'], row['avgLength'])
                             for row in csv.DictReader(handle) if row['SampleName'] == '362-11']
        c('Archive distinguishes PFC 362-11 run identities and spot-length means',
          sorted(matching_runs), [
              ('SRR8981929', '362-11-B', 'Illumina HiSeq 4000', '302'),
              ('SRR8981983', '362-11-A', 'Illumina HiSeq 2500', '500'),
          ])
    c('Private partial model cannot be publicly promoted',bool(g.publication_problems()),True)
    c.report()
if __name__=='__main__':selftest()
