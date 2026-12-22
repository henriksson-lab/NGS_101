"""Protocol-owned source-qualified partial chemistry. No public schematic endpoint."""
from dataclasses import replace
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'lib'))
from chemdraw import (Construct, MolecularState, Scene, Segment, Workflow, complement_segments,
                      feature, revcomp, workflow_from_protocol_graph, workflow_panel)
from protocol_graph import ProtocolGraph, MaterialKind as K, InputRole as R, StepKind as S, AnnotationSlot, DepositedReadLayout, DetailView, SourceClaim, SourceCoverage, SourceDiscrepancy, SourceItem, SequencingPlan, Terminal, Disposition
from pcr import PCRGeometry, PCRStrandContact, StrandPCRGeometry
import seqprimers as sp
from adapter_ligation import AdapterLigationGeometry
from protocol_model import role
from protocol_views import deposited_read_layouts, render_annotations
import illumina as il

TABLE_S4 = 'Lalanne et al. 2018 Cell, Supplemental Table S4, Library preparation rows'
LINKER1 = 'CTGTAGGCACCATCAAT'
RT_BINDING = revcomp(LINKER1)
OCJ485_PARTS = (
    Segment('ocj485 5′ block', 'AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT'),
    Segment('Internal Spacer 18', '[iSp18]', placeholder=True),
    Segment('ocj485 second block', il.P7),
    Segment('ocj485 3′ contact', RT_BINDING),
)
O231 = il.P7[:21]
INDEX_ARM = 'CGACAGGTTCAGAGTTC'
LI_2014_EEP = ('Li et al. 2014 Cell 157:624, Extended Experimental Procedures '
               '(user_rendseq_mmc6.pdf), Ribosome Profiling, cDNA library conversion')
# Li 2014 EEP prints the predecessor RT primer o225-Link1; its 5' block carries the site of
# the Table S4 indexing-primer 3' arm (read 2026-12-20, user_rendseq_mmc6.pdf.txt line 1358).
O225_LINK1_5P_BLOCK = 'GATCGTCGGACTGTAGAACTCTGAACCTGTCGGTGGTCGCCGTATCATT'


def predecessor_arm_contact():
    """Indexing-primer arm contact on the Li 2014 o225-Link1 5′ block."""
    return revcomp(INDEX_ARM) in O225_LINK1_5P_BLOCK


def index_arm_contact():
    """Longest 3′ suffix of the printed indexing-primer arm that pairs on a known circle block."""
    circle = ''.join(part.top for part in OCJ485_PARTS if not part.placeholder) + LINKER1
    known = (circle, revcomp(circle))
    return max((k for k in range(1, len(INDEX_ARM) + 1)
                if any(revcomp(INDEX_ARM[-k:]) in block for block in known)), default=0)
P5_SIDE_BASIS = ('INFERRED from the ocj485 5′ block, which is the exact complement of the '
                 'TruSeq Read 1 sequencing-primer site, and from the P5 end that HiSeq 2000 and '
                 'NextSeq 500 clustering requires (Illumina Adapter Sequences, TruSeq P5 and Read 1).')
P5_SIDE_PRIMER = Construct([
    Segment('P5', il.P5, 'p5', inferred=True),
    Segment('Sample index window', 'N' * 6, 'cbc', placeholder=True, inferred=True,
            feature=feature('rend.sample', 'sample_index', 'fixed',
                            note='Six bases as in the printed indexing-primer family; '
                                 'sequence and exact placement unassigned.')),
    Segment('Read 1 arm', il.TRUSEQ_READ1, 'r1', inferred=True),
], name='INFERRED P5-side Read 1 primer')
P5_SIDE_CONTACT = len(il.TRUSEQ_READ1)
if revcomp(il.TRUSEQ_READ1) != OCJ485_PARTS[0].top:
    raise ValueError('the ocj485 5′ block must be the TruSeq Read 1 complement')
FINAL_LIBRARY = Construct([
    *P5_SIDE_PRIMER.segments,
    Segment('RNA fragment', 'N' * 24, placeholder=True, inferred=True,
            note='15–45 nt RNA-derived insert; width symbolic'),
    Segment('linker1', LINKER1),
    Segment('P7 from ocj485', il.P7_RC, 'p7'),
], name='INFERRED — Rend-seq library')
SEQ_PRIMERS = (sp.TRUSEQ['R1'],)
_problems = sp.verify(FINAL_LIBRARY, SEQ_PRIMERS, required_roles=('Read 1',))
if _problems:
    raise ValueError('invalid Rend-seq endpoint: ' + '; '.join(_problems))
PAGE_FILE = 'rend-seq.html'
BASELINE_ARCHIVE = tuple(
    DepositedReadLayout(accession, (('Stored read', 50),),
                        f'https://www.ncbi.nlm.nih.gov/sra/{accession}')
    for accession in ('SRR5278501', 'SRR5278502')
)
SOURCE_OLIGO_EXCEPTIONS = {
    'linker1': 'Table S4 prints the additional terminal nucleotide as /3ddc. The text '
               'guard strips this modification, while the molecule retains the physical '
               'dideoxy-C. The whole printed order and terminal base are checked locally.',
}


def scene(name, text):
    sc = Scene(); sc.strand(name, [Segment(name, text, placeholder=True)]); return sc

def op(g, key, x, label, kind=S.MAGIC, *, reagent='Source mixture; internal chemistry unassembled', product=None, structural=(), state=None, condition=None):
    catalyst = kind in {S.DIGESTION, S.END_REPAIR, S.EXTENSION, S.TAILING, S.REVERSE_TRANSCRIPTION, S.PCR, S.DEPHOSPHORYLATION, S.PHOSPHORYLATION}
    stock = g.input(key + '_reagent', reagent, K.CATALYST if catalyst else K.CONDITION)
    inputs = [(x, R.TEMPLATE), (stock, R.CATALYST if catalyst else R.CONDITION)]
    inputs.extend((a, R.STRUCTURAL) for a in structural)
    if condition:
        inputs.append((g.input(key + '_condition', condition, K.CONDITION), R.CONDITION))
    kwargs = {}
    if kind == S.MAGIC:
        kwargs['reason'] = 'Source operation established; exact molecular transition/kit internals unassembled. No accepted absence claim.'
    if kind == S.PCR:
        kwargs['geometry'] = PCRGeometry.unavailable(x.state, reason='The precipitated single-stranded cDNA circle is the precursor. Table S4 specifies o231 and the indexing primer family. The printed 3′ arms lack verified full contacts on the known blocks of the represented circle; native first-copy and subsequent primer geometry remain open.')
        if len(structural) < 2:
            for arm in ('f', 'r'):
                inputs.append((g.input(key + '_' + arm, 'Source PCR primer; exact identity/landing unassembled', K.OLIGO, state=scene(key + '_' + arm, '[source primer]')), R.STRUCTURAL))
    if kind == S.REVERSE_TRANSCRIPTION and not structural:
        inputs.append((g.input(key + '_primer', 'Source RT primer; geometry unassembled', K.OLIGO, state=scene(key + '_primer', '[source RT primer]')), R.STRUCTURAL))
    y = g.product(key + '_product', product or label + '; physical companions retained until separation', K.MOLECULAR, state=state)
    g.react(key, label, kind, inputs, (y,), **kwargs); return y

def clean(g, key, x, label, *, recovered_state=None):
    condition = g.input(key + '_condition', label, K.CONDITION)
    kept = g.product(key + '_kept', 'Source physically recovered fraction; carryover/yield unquantified',
                     K.MOLECULAR, state=x.state if recovered_state is None else recovered_state)
    waste = g.product(key + '_waste', 'Actual separated cleanup fractions; no perfect classification assumed', K.WASTE)
    g.react(key, label, S.CLEANUP, ((x, R.TEMPLATE), (condition, R.CONDITION)), (kept, waste))
    g.discard(waste, 'Actual physical separation rather than computational removal.'); return kept

def qc(g, key, x, label):
    kept = g.product(key + '_kept', 'Source retained preparation', K.MOLECULAR)
    assay = g.product(key + '_aliquot', 'Separate analytical aliquot; no return to library assumed', K.QC)
    g.react(key, label, S.SPLIT, ((x, R.TEMPLATE),), (kept, assay))
    g.mark_terminal(Terminal(assay.id, Disposition.QC, 'Source analytical aliquot.')); return kept

def aliquot(g,key,x,label):
    take=g.product(key+'_used',label,K.MOLECULAR);rest=g.product(key+'_rest','Physical unused remainder; no downstream assignment',K.MOLECULAR)
    g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(take,rest));g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'Retained outside selected path; not computationally discarded.'));return take

def finish(g, x, *, exonuclease):
    lib=g.product('library','Gel-selected Rend-seq library submitted for sequencing',K.LIBRARY, state=x.state)
    source = 'Published Rend-seq Methods, Library preparation and sequencing'
    instrument = g.input('rend_sequencer', 'Illumina HiSeq 2000 or NextSeq 500',
                         K.CONDITION, source=source)
    g.react('interface', 'Submit the gel-selected DNA for Illumina sequencing', S.GENERIC,
            ((x, R.TEMPLATE), (instrument, R.CONDITION)), (lib,),
            changes_molecule=False, source=source)
    g.declare_reviewed_scope((instrument.id, 'interface', lib.id), source)
    limitation = ('Published Rend-seq lists HiSeq 2000 or NextSeq 500. The archived baseline runs '
                  'store one 50-base read per spot; the programmed run length and any index read '
                  'are not reported.')
    g.sequence(lib, SequencingPlan(
        library=FINAL_LIBRARY, primers=SEQ_PRIMERS,
        acquired_roles=('Read 1',),
        read_uses={'Read 1': 'include'},
        deposited_reads=() if exonuclease else BASELINE_ARCHIVE,
        limitation=limitation))
    g.add_source_item(SourceItem(
        'pending', 'Native PCR, endpoint geometry and remaining procedural sources',
        'The published Table S4 supplies the oligo orders. The delegated '
        + LI_2014_EEP + ' was read on 2026-12-20: its indexing primer pairs with the '
        'predecessor o225-Link1 RT primer, not with Rend-seq ocj485. No reviewed source prints '
        'the P5-side indexing primer actually used with ocj485, so the PCR that installs the '
        'Read 1 end and sample index remains unassigned.'))
    g.cover_source_item(SourceCoverage(
        'pending', 'modelled', 'pcr',
        'Reviewed 2026-12-21. Published article, Figures S1–S6, Table S4 and the Li 2014 EEP read; '
        'the PMC author-manuscript copies are superseded. The ocj485 5′ block is the exact TruSeq '
        'Read 1 complement, so the P5-side primer is drawn as inferred standard P5 plus Read 1 '
        'with an unassigned six-base index window; the printed indexing primer conflict is a '
        'declared published discrepancy.'))
    return g

from circular import CircularizationGeometry, circularize_ssdna
SOURCE='Published final author-hosted Cell173(2018) source_pdf_cb028449b9993071a147.pdf Methods1549–1568,1966–1989; AMPMC5978003 selected sections consistent; Published Table S4 Library preparation rows verified.'
def protocol_graph_for(exonuclease=False):
    g=ProtocolGraph('Rend-seq'+(' Terminator control'if exonuclease else' baseline'),authority=SOURCE,representation='published_instance')
    x = g.input('rna', 'Extracted RNA from the documented E. coli K-12 MG1655 wild-type route',
                K.MOLECULAR, primary=True)
    if exonuclease:
        x=op(g,'terminator',x,'7.5ugtotalRNA17ulwater+2ul10xbufferA+1ulTerminator;30C60min',S.DIGESTION,reagent='Terminator5primeP-dependentexonuclease',product='Exonuclease-treated RNA plus digestedcomponents; no perfect elimination assumed')
        x=clean(g,'exo_clean',x,'Source isopropanol precipitation; no rRNAremoval for these samples')
    else:
        guide = 'MICROBExpress AM1905 Rev. C, Fig. 1 and §§II.B–D; study revision open'
        probes = g.input('rrna_probes', 'MICROBExpress rRNA capture oligonucleotide mix',
                         K.OLIGO, inferred=True, source=guide)
        hybrid = g.product('rrna_hybridized', 'RNA with probe-bound rRNA and uncaptured RNA',
                           K.MOLECULAR, inferred=True)
        g.react('rrna_anneal', 'INFERRED — anneal capture oligos to rRNA',
                S.HYBRIDIZATION, ((x, R.TEMPLATE), (probes, R.STRUCTURAL)),
                (hybrid,), source=guide)
        beads = g.input('rrna_beads', 'Prepared MICROBExpress oligo magnetic beads',
                        K.SELECTION, inferred=True, source=guide)
        depleted = g.product('rrna_kept', 'Recovered RNA in the supernatant and bead wash',
                             K.MOLECULAR, inferred=True)
        retained = g.product('rrna_beads_retained', 'Bead-bound rRNA hybrids and carryover',
                             K.MOLECULAR, inferred=True)
        g.react('rrna', 'INFERRED — capture the hybrids and recover the unbound RNA',
                S.AFFINITY_CAPTURE, ((hybrid, R.TEMPLATE), (beads, R.SELECTION)),
                (depleted, retained), source=guide)
        g.mark_terminal(Terminal(retained.id, Disposition.UNRESOLVED,
                                 'Bead-associated fraction excluded from the selected library.'))
        g.declare_reviewed_scope(('rrna_probes', 'rrna_anneal', 'rrna_beads', 'rrna'), guide)
        x = clean(g, 'rrna_clean', depleted, 'Recover the depleted RNA by isopropanol precipitation')
        g.declare_reviewed_scope(('rrna_clean', 'rrna_clean_condition'),
                                 'Published STAR Methods, Rend-seq library generation')
    x=op(g,'preheat',x,'RNA95C2min thenice>=1min',S.THERMAL_TREATMENT,reagent='Source heating/cooling',product='Preheated/cooled physical RNA mixture; no cleavage assigned beforefragmentationbuffer')
    x = op(g, 'fragment', x, 'Fragment RNA with the source zinc reagent at 95 °C for 25 s',
           S.FRAGMENTATION, reagent='Source RNA fragmentation buffer',
           product='RNA with a mixture of original and newly cleaved ends')
    stop = g.input('fragmentation_stop', 'Source stop buffer followed by transfer to ice', K.CONDITION)
    stopped = g.product('stopped_fragments', 'Quenched RNA fragmentation mixture', K.MOLECULAR,
                        state=x.state)
    g.react('stop_fragmentation', 'Quench fragmentation before isolating the RNA',
            S.GENERIC, ((x, R.TEMPLATE), (stop, R.CONDITION)), (stopped,), changes_molecule=False)
    x = clean(g, 'precip', stopped, 'Source isopropanol precipitation')
    g.declare_reviewed_scope(
        ('rna', 'preheat', 'preheat_reagent', 'fragment', 'fragment_reagent',
         'fragmentation_stop', 'stop_fragmentation', 'precip', 'precip_condition'),
        'Published STAR Methods, Growth Conditions and Rend-seq library generation')
    x=clean(g,'short',x,'15percentTBE-ureaPAGE;physicallyexcise15–45ntRNA')
    rna = Segment('size-selected RNA', '[RNA fragment]', placeholder=True)
    linker = Segment('linker1 DNA body', LINKER1)
    blocked_c = Segment('linker1 terminal ddC', 'C', note='Printed 3′ dideoxycytidine')
    repaired_rna = Scene()
    repaired_rna.strand('RNA', [rna], mod3='OH',
                        label='Representative 3′-dephosphorylated RNA fragment')
    repaired_rna.ligation_end('RNA', rna.name, kind='single-strand',
                              polarity='3-prime', owner='substrate')
    x=op(g,'pnk',x,'T4 PNK removes RNA 3′ phosphate',S.DEPHOSPHORYLATION,
         reagent='Source T4 PNK; 5′ end status unassigned',state=repaired_rna)
    ends = Scene()
    ends.strand('linker1', [linker, blocked_c], mod5='rApp', mod3='ddC')
    ends.ligation_end('linker1', linker.name, kind='single-strand', polarity='5-prime')
    linker_stock = Scene()
    linker_stock.strand('linker1', [linker, blocked_c], mod5='rApp', mod3='ddC')
    adapter = g.input('linker1', 'Table S4 linker1, 5′ adenylated and 3′ blocked',
                      K.ADAPTER, state=linker_stock, source=TABLE_S4)
    ligase = g.input('ligate_reagent','Truncated T4 RNA ligase 2 K277Q',K.CATALYST)
    joined = Scene()
    joined.strand('joined RNA–DNA', [rna, linker, blocked_c], mod3='ddC')
    joined.junction('joined RNA–DNA', rna.name, linker.name, 'RNA 3′ to linker1 5′ bond')
    joined.strand('carryover', [Segment('companions','[unligated RNA, adapter and reaction material]',
                                       placeholder=True)])
    ligated = g.product('ligate_product','3′-adapted RNA and reaction companions',
                        K.MOLECULAR,state=joined)
    ligation_condition = g.input('ligate_condition', '100 pmol linker1 to 3 pmol RNA, 37 °C for 2.5 h in 25% PEG 8000',
                                 K.CONDITION)
    g.react('ligate','Ligate linker1 to the RNA 3′ end',
            S.LIGATION, ((x,R.TEMPLATE),(adapter,R.STRUCTURAL),(ligase,R.CATALYST),
                         (ligation_condition,R.CONDITION)),(ligated,),
            geometry=AdapterLigationGeometry.known(
                'single-strand',x.state,ends,
                statement='The selected Methods specify a dephosphorylated RNA 3′ end and '
                          'a 5′-adenylated, 3′-blocked single-stranded DNA linker.'))
    selected = Scene()
    selected.strand('joined RNA–DNA', [rna, linker, blocked_c], mod3='ddC')
    selected.junction('joined RNA–DNA', rna.name, linker.name, 'RNA 3′ to linker1 5′ bond')
    x = clean(g, 'lig_clean', ligated, 'Recover the linker-bearing RNA by denaturing PAGE',
              recovered_state=selected)
    primer_stock = Scene()
    primer_stock.strand('ocj485', OCJ485_PARTS, mod5='P')
    primer = g.input('ocj485', 'Table S4 ocj485 RT primer', K.OLIGO,
                     state=primer_stock, source=TABLE_S4)
    contact = Scene()
    retained_rna = x.state.strands['joined RNA–DNA']
    contact.strand('adapted RNA', retained_rna.segs, mod3=retained_rna.mod3)
    contact.junction('adapted RNA', rna.name, linker.name, 'RNA–linker bond')
    contact.anneal('ocj485', OCJ485_PARTS, to='adapted RNA',
                   pair=(OCJ485_PARTS[-1].name, linker.name),
                   unpaired=tuple(part.name for part in OCJ485_PARTS[:-1]), mod5='P')
    g.annotate(DetailView(
        'lig_clean_kept', 'ocj485 contact on the printed linker1',
        'Table S4 supplies the two ordered oligos. The paired interval uses the linker body. '
        'The terminal ddC and the primer’s non-nucleotide spacer remain explicit.',
        state=contact))
    body = Construct([*OCJ485_PARTS, role('copied RNA insert', inferred=True)],
                     name='Representative first-strand cDNA')
    first_copy = Scene()
    first_copy.strand('cDNA', body.segments, mod5='P', mod3='OH',
                      label='INFERRED — representative first-strand cDNA')
    x=op(g,'rt',x,'Reverse-transcribe the linker-bearing RNA from ocj485',S.REVERSE_TRANSCRIPTION,
         reagent='SuperScript III reverse transcriptase',structural=(primer,),state=first_copy,
         condition='50 °C for 45 min')
    x=clean(g,'rt_clean',x,'10percentTBE-ureaPAGEcDNAsizeexcision; RNA/remnants removed onlytoextentofphysicalseparation')
    circle_geometry = CircularizationGeometry.known(
        'single-strand intramolecular ligation',
        statement='The selected single-stranded cDNA joins its own termini. '
                  'Exact junction bases and conversion extent remain open.')
    recovered_cdna = x.state.strands['cDNA']
    recovered_body = Construct(recovered_cdna.segs, name='PAGE-recovered first-strand cDNA')
    closed = circularize_ssdna(recovered_body, five_prime_phosphate=recovered_cdna.mod5 == 'P')
    interim = g.product('circle_interim', 'First-hour mixture with closed and potentially open cDNA',
                        K.MOLECULAR, state=closed)
    first_enzyme = g.input('circligase', 'First 100 U CircLigase addition', K.CATALYST)
    circle_condition = g.input('circle_condition', '60 °C; second CircLigase addition after the first hour',
                               K.CONDITION)
    g.react('circle_first_hour', 'Close the cDNA with the first CircLigase addition',
            S.CIRCULARIZATION, ((x, R.TEMPLATE), (first_enzyme, R.CATALYST), (circle_condition, R.CONDITION)),
            (interim,), geometry=circle_geometry, source=SOURCE)
    supplemental_enzyme = g.input('circligase_supplement', 'Additional 100 U CircLigase after the first hour',
                                  K.CATALYST)
    x = g.product('circle_product', 'Circularized ss-cDNA plus unclosed templates and reagents',
                  K.MOLECULAR, state=closed)
    g.react('circle', 'Add CircLigase to the same tube and continue the circularization',
            S.CIRCULARIZATION, ((interim, R.TEMPLATE), (supplemental_enzyme, R.CATALYST), (circle_condition, R.CONDITION)),
            (x,), geometry=circle_geometry, source=SOURCE)
    x=clean(g,'circle_clean',x,'Source inherited isopropanol cDNA precipitation beforePCR; postcircle rRNAcapture omitted forRend')
    g.declare_reviewed_scope(
        ('circligase', 'circle_condition', 'circle_first_hour', 'circligase_supplement', 'circle',
         'circle_clean_condition', 'circle_clean'), SOURCE)

    o231 = Construct([Segment('o231', O231)], name='Published o231')
    forward = g.input('pcr_o231', 'Published o231 PCR primer', K.OLIGO,
                      state=o231, source=TABLE_S4)
    reverse = g.input('pcr_p5', 'INFERRED — P5-side Read 1 primer that pairs with the ocj485 5′ block',
                      K.OLIGO, state=P5_SIDE_PRIMER, inferred=True, source=P5_SIDE_BASIS)
    inherited_site = recovered_body.segments[2]
    daughter_site = Segment('Complement made through the ocj485 internal cassette',
                            revcomp(inherited_site.top), inferred=True)
    copying_view = Scene()
    copying_view.strand('conditional PCR daughter', [daughter_site])
    start = daughter_site.top.index(revcomp(o231.top()))
    copying_view.anneal('o231', o231.segments, to='conditional PCR daughter',
                        pair=(o231.segments[0].name, daughter_site.name), shift=start)
    g.annotate(DetailView(
        'circle_clean_kept', 'INFERRED — o231 on a daughter that copies the ocj485 cassette',
        'o231 has a full contact on the complement of the retained ocj485 cassette. '
        'The first PCR initiation site, passage through the spacer and native occupancy remain open.',
        state=copying_view,
    ))
    duplex = Scene.duplex(list(FINAL_LIBRARY.segments),
                          label='INFERRED — amplified library between the P5-side primer and o231')
    polymerase = g.input('pcr_reagent', 'Source Phusion DNA polymerase', K.CATALYST)
    amplified = g.product('pcr_product', 'Amplified library mixture including independent reaction companions',
                          K.MOLECULAR, state=duplex, inferred=True)
    g.react('pcr', 'Amplify the circularized cDNA with o231 and a P5-side Read 1 primer', S.PCR,
            ((x, R.TEMPLATE), (forward, R.STRUCTURAL), (reverse, R.STRUCTURAL),
             (polymerase, R.CATALYST)), (amplified,),
            geometry=StrandPCRGeometry(
                x.state, (PCRStrandContact('circle', reverse.id, reverse.state, P5_SIDE_CONTACT),),
                'The inferred P5-side primer pairs its Read 1 arm with the ocj485 5′ block on the '
                'closed cDNA and copies across the closure; o231 then pairs with the P7 end of '
                'that copy.'))
    x = amplified
    x=clean(g,'pcr_clean',x,'8percentTBPAGEsizeexcision')
    g.declare_reviewed_scope(
        ('short', 'short_condition', 'pnk', 'pnk_reagent', 'ligate', 'ligate_reagent', 'ligate_condition',
         'lig_clean', 'lig_clean_condition', 'rt', 'rt_reagent', 'rt_condition', 'rt_clean',
         'rt_clean_condition', 'pcr', 'pcr_reagent', 'pcr_clean', 'pcr_clean_condition'),
        'Published Cell version-of-record Methods, Rend-seq library generation, pp. e10–e11, '
        'and inherited ribosome-profiling preparation p. e3.',
    )
    g.declare_reviewed_scope(('linker1', 'ocj485', 'pcr_o231'), TABLE_S4)
    g.declare_reviewed_scope(('pcr_p5',), P5_SIDE_BASIS)
    contact = index_arm_contact()
    g.annotate(SourceDiscrepancy(
        'pcr', 'Printed indexing primer has no contact on the ocj485-derived circle',
        (SourceClaim('Published Cell 2018 STAR Methods p. e3 (ribosome profiling) and Rend-seq library generation pp. e10–e11',
                     'circularized ocj485 cDNA is amplified with o231 and the indexing primers'),
         SourceClaim('Published Table S4, Library preparation rows (indexing primers, ocj485, linker1)',
                     f'indexing primer 3′ arm {INDEX_ARM}; ocj485 and linker1 printed orders')),
        'Use o231 with an inferred P5-side primer whose Read 1 arm pairs with the ocj485 5′ block; '
        'do not draw the printed indexing primer on the ocj485 library.',
        f'Computed from the printed orders: the longest 3′ suffix of the indexing-primer arm that pairs '
        f'on a known block of the circle or its complement is {contact} nt. o231 pairs fully on the '
        f'complement of the ocj485 P7 block.',
        'The delegated ' + LI_2014_EEP + ' prints the same indexing primer with the predecessor RT '
        'primer o225-Link1, whose 5′ block contains the full complement of the indexing-primer 3′ arm '
        f'({len(INDEX_ARM)} nt). The Table S4 indexing primer therefore belongs to the predecessor '
        'design. The ocj485 5′ block is the TruSeq Read 1 complement; the study primer that '
        'pairs there is not printed in any reviewed source. The drawn P5 end and sample-index '
        'window are inferred standard Illumina chemistry; the actual index sequence is unassigned.'))
    return finish(g, x, exonuclease=exonuclease)
def protocol_graph():return protocol_graph_for()
def render_page():
    from page import head, info
    from protocol_views import SequencingReadout, assemble_page

    graph = protocol_graph()
    workflow = workflow_from_protocol_graph(
        graph, 'library', stop_steps=frozenset(('pnk',)),
        omit_unchanged={'rt_clean', 'circle_clean', 'pcr_clean', 'interface'})
    return assemble_page(graph, [
        head('Rend-seq — end-enriched RNA sequencing'),
        '<main class="wrap" data-protocol-complete="true"><h1>Rend-seq</h1>',
        '<p>Rend-seq fragments bacterial RNA very briefly, so that only a small share of each '
        'transcript’s copies is cut. Short fragments that keep an original 5′ or 3′ end are '
        'therefore over-represented, and counting read starts and ends separately reveals '
        'transcript boundaries. The fragments are converted to a library through a 3′ DNA '
        'linker, reverse transcription, cDNA circularization and PCR.</p>',
        info('<a href="https://doi.org/10.1016/j.cell.2018.03.007">Lalanne et al., Cell (2018)</a>, '
             'STAR Methods and Table S4; baseline <i>E. coli</i> MG1655 library. INFERRED: the '
             'P5-side PCR primer is not printed for the ocj485 RT primer; it is drawn as standard '
             'P5 and TruSeq Read 1 with an unassigned sample-index window. '
             '<a href="#sequencing-readout">Jump to the readout</a>.'),
        AnnotationSlot.INTRO,
        '<h2>From the 3′-dephosphorylated RNA fragment to the library</h2>',
        workflow_panel(workflow),
        '<details><summary>Full baseline RNA preparation, rRNA depletion and gel recoveries</summary>',
        deposited_read_layouts(graph.sequencing['library']),
        workflow_panel(workflow_from_protocol_graph(graph, 'library')),
        '</details>',
        '<details><summary>RT primer and o231 contacts</summary>',
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        SequencingReadout(
            'library',
            note='INFERRED P5 end. Read 1 starts at the 5′ end of the RNA fragment and is mapped '
                 'after trimming linker1; the 5′ and 3′ ends of the mapped fragments are counted '
                 'separately. The archived baseline runs store 50 bases per read.',
            caption='INFERRED — Rend-seq library with the TruSeq Read 1 site from ocj485'),
        '<p><a href="01_rend-seq.html">Research notes</a></p>',
        '</main>',
    ])


def selftest():
    from checks import Check, Source, have
    from storage import sources_root

    c=Check();a=protocol_graph();b=protocol_graph_for(True)
    cache = sources_root() / Path(__file__).resolve().parents[1].name
    workbook_text = cache / '1-s2.0-S0092867418302873-mmc4.xlsx.txt'
    if not workbook_text.is_file():
        workbook_text = cache / 'cell_2018_302873_mmc4.xlsx.txt'
    workbook = Source(workbook_text, 'Cell Table S4, library oligos')
    if have(c, workbook):
        orders = dict(tuple(line.split('\t', 2)[:2])
                      for line in workbook.path.read_text().splitlines() if '\t' in line)
        head, _, p7, contact = OCJ485_PARTS
        c('Table S4 linker1 order', '/5rApp/'+LINKER1+'/3ddc', orders['linker1'])
        linker = a.materials['linker1'].state.strands['linker1']
        c('Table S4 linker1 retains its physical terminal dideoxy-C',
          (''.join(part.top for part in linker.segs), linker.mod3), (LINKER1 + 'C', 'ddC'))
        c('Table S4 ocj485 order', '/5Phos/'+head.top+'/iSp18/'+p7.top+contact.top,
          orders['ocj485'])
        c('Table S4 o231 order', a.materials['pcr_o231'].state.top(), orders['o231'])
        c('Table S4 indexing primer family is the one the discrepancy cites',
          il.P5[:24] + il.INDEX1_PRIMER[4:] + 'NNNNNN' + INDEX_ARM, orders['indexing primers'])
    c('Baseline rRNA processing precedes fragmentation',a.steps['preheat'].inputs[0].material,'rrna_clean_kept')
    c('Exonuclease route omits rRNAremoval','rrna'in b.steps,False)
    c('Exo route actually cleaned',b.steps['preheat'].inputs[0].material,'exo_clean_kept')
    c('Exact archived read lengths are assigned only to the baseline sample',
      (a.sequencing['library'].deposited_reads,
       b.sequencing['library'].deposited_reads,
       a.sequencing['library'].read_lengths),
      (BASELINE_ARCHIVE, (), {}))
    c('15–45ntphysical selection precedesPNK',a.steps['pnk'].inputs[0].material,'short_kept')
    c('Ligated RNA physicallypurifiedbeforeRT',a.steps['rt'].inputs[0].material,'lig_clean_kept')
    c('RT input shows the gel-selected ligation product', tuple(a.materials['lig_clean_kept'].state.strands),
      ('joined RNA–DNA',))
    c('cDNAcircle followsRT-PAGE',a.steps['circle_first_hour'].inputs[0].material,'rt_clean_kept')
    c('PCR follows inherited precipitation',a.steps['pcr'].inputs[0].material,'circle_clean_kept')
    copying_view = next(detail.state for detail in a.annotations
                        if detail.title.startswith('INFERRED — o231 on a daughter'))
    c('o231 uses the inferred daughter complement of the retained ocj485 cassette',
      (copying_view.strands['conditional PCR daughter'].segs[0].top,
       copying_view.strands['o231'].segs[0].top),
      (revcomp(OCJ485_PARTS[2].top), O231))
    c('Library ends: inferred P5 primer and the ocj485 P7 complement that o231 primes',
      (FINAL_LIBRARY.top().startswith(il.P5), FINAL_LIBRARY.top().endswith(revcomp(O231))), (True, True))
    c('Printed indexing-primer arm lacks a 3′ contact on the known circle blocks',
      index_arm_contact() < 6, True)
    c('No postcircle rRNA inheritance','post_circle_rrna'in a.steps,False)
    c('No inherited V.natriegens SMARTerfinish','smarter'in a.steps,False)
    eep = Source(cache / 'user_rendseq_mmc6.pdf.txt', 'Li 2014 Cell Extended Experimental Procedures')
    if have(c, eep, label='Li 2014 o225-Link1 transcription'):
        c('Li 2014 EEP prints the o225-Link1 5′ block', O225_LINK1_5P_BLOCK in ''.join(eep.path.read_text().split()), True)
    c('Table S4 indexing-primer arm pairs on the predecessor o225-Link1 block, not on ocj485',
      (predecessor_arm_contact(), index_arm_contact() < len(INDEX_ARM)), (True, True))
    c('Published page carries the publication marker', 'data-protocol-complete="true"' in render_page(), True)
    c('Selected source scope satisfies publication requirements', a.publication_problems(), []);c.report()
if __name__=='__main__':selftest()
