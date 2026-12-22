"""Published selected preparation; private partial molecular model, not a complete audit."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from protocol_graph import AnnotationSlot,SourceClaim,SourceDiscrepancy,ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SourceCoverage,SequencingPlan,Terminal,Disposition
from chemdraw import MolecularState, Scene, Segment, Workflow
from pcr import PCRGeometry, PCRPrimer
from chemdraw import Construct
import seqprimers as sp

TITLE='META-CS selected single-cell preparation'
AUTHORITY='Published PNAS 2021 PMC7923680 Methods 169–195 and Datasets S1–S2. Earlier SI Appendix figure review supports context.'
INITIAL='Single nucleus from the human prefrontal cortex neuron preparation'
DEFERRED='Exact deposited mate lengths and index acquisition; source-specific Tn5/genomic ends and historical NEB primer orders; linked META/Dip-C and LIANTI source scope remains open.'

from nextera import ME
from illumina import TRUSEQ_READ1,TRUSEQ_READ2,P5,P7,NEBNEXT_UNIVERSAL_PRIMER
from chemdraw import complement_segments,revcomp,feature
TAG_PREFIXES=('GGCACCGAAAA', 'CTCGGCGATAAA', 'GGTGGAGCATAA', 'CGAGCGCATTAA', 'AGCCCGGTTATA', 'TCGGCACCAATA', 'GCCTGTGGATTA', 'GCGACCCTTTTA', 'GCATGCGGTAAT', 'GCGTTGCCATAT', 'GGCCGCATTTAT', 'ACCGCCTCTATT', 'CCGTGCCAAAAT', 'TCTCCGGGAATT', 'CCGCGCTTATTT', 'CTGAGCTCGTTTT')
# NEBNext Multiplex Oligos (E7335S/E7500S/E7710S/E7730S): universal primer and
# six-base index primers. Standard Illumina chemistry drawn inferred (2026-12-20 rule).
UNIVERSAL_PRIMER = NEBNEXT_UNIVERSAL_PRIMER
INDEX_PRIMER = P7 + 'NNNNNN' + TRUSEQ_READ2


def index_segment():
    return Segment('NEBNext i7 index', 'NNNNNN', placeholder=True,
                   feature=feature('meta_cs.nebnext_i7', 'sample_index', 'fixed',
                                   note='Six-base NEBNext Multiplex Oligos index; member per cell unassigned.'))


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
    if label.startswith('NEBNext Multiplex Oligos universal'):
        sc=Scene();sc.strand('universal primer',[Segment('P5',P5[:-4],inferred=True),Segment('TruSeq Read 1',TRUSEQ_READ1,inferred=True)]);return sc
    if label.startswith('NEBNext six-base index'):
        sc=Scene();sc.strand('index primer',[Segment('P7',P7,inferred=True),index_segment(),Segment('TruSeq Read 2',TRUSEQ_READ2,inferred=True)]);return sc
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
        if kind==S.PCR:
            template = x.state.strands['original-side strand 1']
            adp1_arm = x.state.strands['Adp1 strand 2'].segs[0]
            kw['geometry'] = PCRGeometry.exact(
                Construct([*template.segs, *complement_segments([adp1_arm])]),
                PCRPrimer('NEBNext index primer', INDEX_PRIMER, inferred=True),
                PCRPrimer('NEBNext universal primer', UNIVERSAL_PRIMER, inferred=True),
                statement='The index primer’s 3′ TruSeq Read 2 part pairs with the Adp2 arm; the universal '
                          'primer’s 3′ Read 1 part pairs with the copied Adp1 arm (Fig. 1C; NEBNext '
                          'Multiplex Oligos, inferred).')
        y=g.product(key+'_product',product,K.MOLECULAR,state=state);g.react(key,label,kind,inputs,(y,),**kw);x=y
    def clean(key,label):
        nonlocal x
        c=g.input(key+'_condition',label,K.CONDITION);y=g.product(key+'_kept','Physical source recovered preparation; carryover and recovery unquantified',K.MOLECULAR,state=x.state);w=g.product(key+'_waste','Actual source physically separated fractions',K.WASTE)
        g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(c,R.CONDITION)),(y,w));g.discard(w,'Physical workup, not a perfect molecular specificity assertion.');x=y
    def qc(key,label):
        nonlocal x
        y=g.product(key+'_retained','Production preparation retained after independent analytical allocation',K.MOLECULAR,state=x.state);q=g.product(key+'_assay',label,K.QC,state=x.state);g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(y,q));g.mark_terminal(Terminal(q.id,Disposition.QC,'Analytical aliquot; not returned to production.'));x=y
    genomic = Scene.duplex([Segment('Cortical nucleus genomic DNA', 'XXXXXXXX', placeholder=True)])
    op('lysis','Lyse the nucleus and digest proteins',S.DEPROTEINIZATION,'2 µL META lysis buffer (20 mM Tris, 20 mM NaCl, 0.15% Triton X-100, 25 mM DTT, 1 mM EDTA, Qiagen protease 1.5 mg/mL); 50 °C 1 h, 70 °C 15 min','Source cell lysate with genomic DNA/proteolysis products/reagents; optional-80C storage not imposed',('Carrier ssDNA500nM TCAGGTTTTCCTGAA',), state=genomic)
    op('tag','Fragment genomic DNA with META-tag Tn5 transposomes',S.TAGMENTATION,'8 µL transposition mix: 0.38 nM META transposome, 10 mM TAPS, 5 mM MgCl2, 8% PEG 8000; 55 °C 10 min','Tn5-tagged genomic fragments plus unprocessed DNA; randomtagpair combinations, off-products and exact junctions unassembled',('Pool of 16 annealed META transposons (equal16 tags) loaded on Tn5',), state=transposed_end())
    op('strip','Remove Tn5 from the fragments',S.DEPROTEINIZATION,'2 µL stop buffer as printed: 300 nM NaCl, 45 mM EDTA, 0.01% Triton X-100, Qiagen protease 1 mg/mL; 50 °C 30 min, 70 °C 15 min','Proteolyzed source transposition preparation; cleavage products/remnants retained',state=x.state)
    op('adp1','Fill the gaps and copy each strand with Adp1',S.EXTENSION,'13 µL Strand Tagging Mix 1 with 0.25 µL Q5 polymerase; 72 °C 3 min, 98 °C 30 s, 62 °C 5 min, 72 °C 1 min','Source first tagged-strand extension products plus templates/unused primers',('Adp1 source16primer pool0.8ul50uMtotal',), state=paired_tagging_products(second_strand=False))
    op('exo1','Digest unused Adp1 primers',S.DIGESTION,'1 µL exonuclease I; 37 °C 30 min, 80 °C 20 min','Source first-extension preparation with cleaved primer fragments; no physical wash or perfect ssDNA specificity asserted',state=x.state)
    op('adp2','Copy the Adp1 strands with Adp2',S.EXTENSION,'4 µL Strand Tagging Mix 2 with 0.05 µL Q5 polymerase; 98 °C 30 s, 62 °C 5 min, 72 °C 1 min','Source second tagged-strand extension products plus earlier species/reagents',('Adp2 source16primer pool1ul50uMtotal',),
       state=paired_tagging_products())
    op('exo2','Digest unused Adp2 primers',S.DIGESTION,'1 µL exonuclease I; 37 °C 30 min, 80 °C 20 min','Source doublytagged strand preparations plus primer fragments/reagents',state=x.state)
    amplified_state = Scene()
    for left, right in ((1, 2), (2, 1)):
        template = x.state.strands[f'original-side strand {left}']
        adp1_arm = x.state.strands[f'Adp1 strand {right}'].segs[0]
        # Figure 1C places the Adp1 and Adp2 internal read arms in the
        # amplified molecules. The complete outer indexed ends remain open.
        first = [Segment('P7 (NEBNext index primer)', P7, inferred=True), index_segment(),
                 Segment('index-primer Read 2 extension', TRUSEQ_READ2[:2], inferred=True)]
        last = Segment('P5 (NEBNext universal primer)', revcomp(P5[:-4]), inferred=True)
        copied = [*first, *template.segs, *complement_segments([adp1_arm]), last]
        name = f'Library class {left}'
        amplified_state.strand(name, copied,
                               label='INFERRED — representative amplified tagged genomic region')
        partner = complement_segments(copied, suffix=' PCR complement')
        amplified_state.anneal(name + ' opposite', partner, to=name,
                              pair=('genomic fragment PCR complement', 'genomic fragment'),
                              label='Copied tagged genomic interval')
    op('pcr','INFERRED — add P5, P7 and the sample index by PCR',S.PCR,
       '19 µL Q5 mix with 0.2 µL polymerase, buffer, GC enhancer and dNTPs; '
       '98 °C for 20 s, 10 cycles (11 for haploid) of 98 °C for 10 s and 72 °C for 2 min, '
       'then 72 °C for 2 min',
       'Amplified regional tag classes; exact outer primers and molecular recovery remain open',
       ('NEBNext Multiplex Oligos universal primer (5 µL)',
        'NEBNext six-base index primer (5 µL; E7335S/E7500S/E7710S/E7730S, member unassigned)'),
       state=amplified_state)
    clean('column','Purify the library on a column')
    qc('bioanalyzer','Bioanalyzer aliquot')
    other=g.input('other_cells','Other independently prepared single-cell libraries; identities/masses unassigned',K.LIBRARY,primary=True);pool=g.product('cell_pool','Physicalsource single-cell library pool',K.MOLECULAR,state=x.state);g.react('pool_cells','Pool single-cell libraries before size fractionation',S.POOL,((x,R.TEMPLATE),(other,R.TEMPLATE)),(pool,));x=pool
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
        g.sequence(acquired, SequencingPlan(
            library=Construct(acquired.state.strands['Library class 1'].segs),
            primers=(sp.TRUSEQ['R1'], sp.TRUSEQ['R2']),
            acquired_roles=('Read 1', 'Read 2'),
            read_lengths={'Read 1': cycles, 'Read 2': cycles},
            read_uses={'Read 1': 'include', 'Read 2': 'include'},
            limitation=(instrument + f' paired-end 2 × {cycles} acquisition is reported. The TruSeq read '
                        'sites come from the Adp1/Adp2 arms (Dataset S1); the outer P5/P7 ends and the '
                        'six-base index are the NEBNext Multiplex Oligos design, inferred. The index '
                        'member per cell and the index-read program are not reported.')))
    g.declare_reviewed_scope((
        'input', 'lysis', 'lysis_stock', 'lysis_oligo_0', 'tag', 'tag_stock', 'tag_oligo_0',
        'strip', 'strip_stock', 'adp1', 'adp1_stock', 'adp1_oligo_0', 'exo1', 'exo1_stock',
        'adp2', 'adp2_stock', 'adp2_oligo_0', 'exo2', 'exo2_stock', 'pcr', 'pcr_stock',
        'pcr_oligo_0', 'pcr_oligo_1',
        'column', 'column_condition', 'bioanalyzer', 'other_cells', 'pool_cells',
        'long_cut', 'long_beads', 'middle_cut', 'middle_beads', 'short_cut', 'short_beads',
    ), 'Published PMC7923680 Fig. 1B–C and Methods 173–195, source operations and reagent classes.')
    g.add_source_item(SourceItem('pending',DEFERRED,'Selected original sections read; linked-source/whole molecular geometry review incomplete. No accepted absence claim.'))
    g.cover_source_item(SourceCoverage('pending', 'excluded', reason=PENDING_REVIEW))
    g.annotate(SourceDiscrepancy(
        'strip', 'Stop-buffer salt unit',
        (SourceClaim('META-CS Methods (PMC7923680), Tn5 removal',
                     'The 2 µL stop buffer contains “300 nM NaCl, 45 mM EDTA, 0.01% Triton X-100”.'),
         SourceClaim('Tan et al. 2018 Science Supplementary Materials, META transposition stop',
                     'The predecessor stop mix adds 1 µL of 0.5 M NaCl with 75 mM EDTA.')),
        'The salt concentration does not change any drawn molecule; the printed value is kept in the condition.',
        'A nanomolar salt addition would be negligible beside the reaction buffer; the predecessor uses a '
        'molar NaCl stock, so “nM” probably stands for “mM”.',
        'The authors do not state the intended unit.'))
    return g

PENDING_REVIEW = (
    'Reviewed 2026-12-21: published PNAS PMC7923680 (version of record) Methods "Whole-Genome '
    'Amplification and Library Preparation by META-CS" and "Sequencing", Fig. 1B–C, Dataset S1 '
    '(16 tags, Adp1, Adp2) and Dataset S2 (per-cell reads; no read lengths); the delegated META '
    'transposon preparation in Tan et al. 2018 Science Supplementary Materials ("Preparation of META '
    'reagents": [tag]-AGATGTGTATAAGAGACAG annealed to 5′-phosphorylated CTGTCTCTTATACACATCT); '
    'LIANTI is cited only for the carrier, whose sequence META-CS prints. Tn5 protein purification '
    '(ref. 37) and nuclei isolation (Krishnaswami 2016) precede the depicted molecular route and '
    'do not change any drawn molecule. The NEBNext Multiplex Oligos universal and six-base index '
    'primers are standard Illumina chemistry drawn inferred under the 2026-12-20 rule. Open study '
    'values shown on the page: the index member per cell, the index-read program and per-mate '
    'archive lengths (362-11-B mean spot 302 bases versus the stated 2 × 150).')

PAGE_FILE = 'meta-cs.html'


def render_page():
    from chemdraw import workflow_from_protocol_graph, workflow_panel
    from page import head, info
    from protocol_views import SequencingReadout, SourceRead, assemble_page

    graph = protocol_graph()
    return assemble_page(graph, [
        head('META-CS — single-cell strand-resolved whole-genome amplification'),
        '<main class="wrap" data-protocol-complete="true"><h1>META-CS</h1>',
        '<p>Tn5 transposomes carrying sixteen META tags fragment the genome of one cortical neuron '
        'nucleus. Two single-primer extensions copy each original strand separately, first with '
        'Adp1 and then with Adp2, so the two strands of every fragment end up in products whose '
        'tag order is reversed. PCR adds P5, P7 and a sample index. Variants seen in both '
        'strand-derived products are called. '
        '<a href="#sequencing-readout">Jump to the sequencing readout</a>.</p>',
        '<p><a href="https://doi.org/10.1073/pnas.2013106118">Xing et al., PNAS (2021)</a> · '
        '<a href="01_meta-cs.html">Research notes and source evidence</a></p>',
        info('The META tags, mosaic end and Adp1/Adp2 primers are printed in Dataset S1. The outer '
             'P5/P7 ends and the six-base index come from the named NEBNext Multiplex Oligos and are '
             'drawn as inferred; the index member for each cell is not reported.'),
        AnnotationSlot.INTRO,
        '<h2>From the transposed genome to the long-fraction library</h2>',
        workflow_panel(workflow_from_protocol_graph(graph, 'long_acquisition', stop_steps={'lysis'})),
        '<details><summary>Nucleus lysis before transposition</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'lysis_product')),
        '</details>',
        '<details><summary>Middle-size fraction recovered from the long-cut supernatant</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'middle_acquisition', stop_steps={'long_cut'})),
        '</details>',
        SequencingReadout(
            'long_acquisition',
            caption='INFERRED — strand-tagged META-CS library (long fraction, one tag order shown)',
            reads=(SourceRead('Read 1', 250, 'Reads from the Adp1 arm through the second META tag and '
                              'mosaic end into one genomic end', 'include'),
                   SourceRead('Read 2', 250, 'Reads from the Adp2 arm through the first META tag and '
                              'mosaic end into the other genomic end', 'include')),
            after_html=('<p>The middle-size fraction carries the same library and is read 2 × 150 on a '
                        'HiSeq 4000. The META tag pair identifies a fragment; its order is reversed in '
                        'the product of the other original strand. For neuron 362-11 the archive lists '
                        '<a href="https://www.ncbi.nlm.nih.gov/sra/SRR8981983">362-11-A</a> (HiSeq 2500, '
                        'mean spot 500 bases) and <a href="https://www.ncbi.nlm.nih.gov/sra/SRR8981929">'
                        '362-11-B</a> (HiSeq 4000, mean spot 302 bases).</p>')),
        '</main>',
    ])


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
          (strands['Library class 1'].segs[3].top, strands['Library class 1'].segs[-2].top),
          (TRUSEQ_READ2[2:], revcomp(TRUSEQ_READ1)))
        c(f'The {size} library retains two reciprocal tag orders',
          [tuple(part.feature.id for part in strands[f'Library class {i}'].segs if part.feature and part.feature.id.startswith('meta_tag'))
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
    c('Publication gate accounts for every source item',g.publication_problems(),[])
    c.report()
if __name__=='__main__':selftest()
