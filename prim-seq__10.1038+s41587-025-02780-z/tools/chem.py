"""PRIM-seq private Fig. S9 component and HEK-1 library-handoff views."""
from pathlib import Path
import re, sys
HERE=Path(__file__).resolve().parent
sys.path.insert(0,str(HERE.parents[1]/'lib'))
from chemdraw import (MolecularState, Scene, Segment, Workflow, complement_segments, feature, revcomp,
                      workflow_from_protocol_graph, workflow_panel)
from adapter_ligation import AdapterLigationGeometry
from illumina import P5, P7, TRUSEQ_READ1, TRUSEQ_READ2
from page import head, info
from pcr import PCRGeometry
from protocol_model import molecule
from protocol_views import deposited_read_layouts, render_annotations
from protocol_graph import SourceClaim, SourceDiscrepancy, AnnotationSlot, DetailView, ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,Terminal,Disposition,SourceItem,SequencingPlan,DepositedReadLayout
BOTTOM_AS_PRINTED_3_TO_5='GGTTACCGCGGCCCGGAAAGAAATACAAAAACCGCAGAACCAGT'
BOTTOM_5_TO_3=BOTTOM_AS_PRINTED_3_TO_5[::-1]
TOP='TGACCAATGGCGCCGGGCCTTTCTTTATGTTTTTGGCGTCTTGG'
AUTHORITY='Published 2025 PRIM-seq article Methods (Preparation of the linker; REILIS Steps 1-3) and published SI1 Fig. 9 (PDF p13). Linker component and HEK-1 handoff only; SMART-display is delegated to the article reference 48 and is not drawn.'
MAIN_PDF='s41587-025-02780-z.pdf.txt'
METHODS_BOTTOM='5′-/Phos/TGACCAAGACGCCAAAAACA/iBiodT/AAAGAAAGGCCCGGCGCCATTGG-3′'
BIOTIN_DT_POSITION=21  # Methods: iBiodT follows the 20-nt TGACCAAGACGCCAAAAACA
PAGE_FILE = 'prim-seq.html'
GEO_SOURCE = 'GSE270010 / GSM8332737 (HEK-1), author-deposited extraction protocol'
PLATFORM_NOTE = (
    'The GSM8332737 extraction protocol names NovaSeq 6000 and 150 cycles per mate. '
    'Its instrument field and the matched SRR29432925 archive report HiSeq 4000; '
    'the archive has 101 bases per mate. The reason for the discrepancy is unresolved.'
)
ARCHIVE = DepositedReadLayout('SRR29432925', (('Read 1', 101), ('Read 2', 101)),
                              'https://www.ncbi.nlm.nih.gov/sra/SRR29432925')


def bottom_scene(activated=True):
    sc=Scene();sc.strand('bottom',[Segment('published44ntDNA',BOTTOM_5_TO_3)],mod5='App'if activated else'P');sc.note('bottom','Methods: 5′ phosphate before adenylation; internal biotin-dT is nucleotide 21 (IDT /iBiodT/)');
    if activated:sc.ligation_end('bottom','published44ntDNA',kind='single-strand',polarity='5-prime',text='Knownsource5App donor in FREEactivatedlinker; afterligationactivationAMPisreleased,notbackbone')
    return sc
def top_scene():
    sc=Scene();sc.strand('top',[Segment('published44ntDNA',TOP)],mod5='P');return sc
def duplex_scene(joined=False,inferred=True):
    if TOP[3:]!=revcomp(BOTTOM_5_TO_3[3:]):raise ValueError('Source41bplinkercoredoesnotpair')
    sc=Scene();sc.strand('top',[Segment('source5overhang','TGA'),Segment('pairedtopDNA',TOP[3:])],mod5='P')
    parts=([Segment('INFERREDupstreamRNA','[sourceRNA]',placeholder=True,inferred=inferred,note='FullnativeRNA/endprocessingunassembled; intended3OHacceptorviewinferred') ]if joined else[])+[Segment('sourcebottom5overhang',BOTTOM_5_TO_3[:3]),Segment('pairedbottomDNA',BOTTOM_5_TO_3[3:])]
    sc.anneal('bottom',parts,to='top',pair=('pairedbottomDNA','pairedtopDNA'),mod5=''if joined else'App');sc.note('bottom','Sourceinternalbiotinpresent. PostligationpartialviewhasRNA-DNAjunctionandNOretained5App; fullRNA/productgeometryunassembled'if joined else'Sourcefreelinker5App/internalbiotin; RNArecipientnotincluded');return sc

def protocol_graph():
    g=ProtocolGraph('PRIM-seq private linker component and HEK-1 library handoff',
                    authority=AUTHORITY + ' ' + GEO_SOURCE,representation='published_instance')
    dna=g.input('bottom_dna','ActualsourceFig9bottomDNA/internalbiotin; preactivation5endchemistryunassigned',K.OLIGO,state=bottom_scene(False),primary=True,chemical_state={'source_3_to_5_ordering':BOTTOM_AS_PRINTED_3_TO_5,'five_to_three_transcription':'reverseprintedcharacters, notcomplement','biotin':'Sourceinternalmarkpresent; exactatompositionunassembled'})
    supplies=g.input('adenylation_supplies','Actualsource5DNAadenylationreagentinventory; identities/doses/packagingunassembled',K.MOLECULAR)
    activated=g.product('activated_donor','Source5App-activatedbottomDNA; completeadenylationmixture/byproductfatesunassembled',K.ADAPTER,state=bottom_scene(),chemical_state={'five_prime_activation':'Appactivatingadenylate, notDNAbackboneresidue','DNA_length':44,'biotin':'Internalmarkpresent'})
    activation = g.input('adenylation_conditions', 'Source activation conditions unassigned',
                         K.CONDITION)
    g.react('adenylate', 'Activate the DNA linker bottom strand by 5′ adenylation',
            S.CHEMICAL_CONVERSION, ((dna, R.TEMPLATE), (supplies, R.STRUCTURAL), (activation, R.CONDITION)),
            (activated,), source='Published Supplementary Figure 9a–b. Reagents and coproducts '
                                 'remain unassigned.')
    rna=g.input('rna','SourceRNArecipientinFig9; exactsequence/quantities/endprocessingunassembled, intended3OHclassderived',K.BIOLOGICAL,primary=True)
    lig_sup=g.input('ligation_supplies','ActualsourceRNA-linkerligationreagents; identity/dose/packagingunassembled',K.MOLECULAR)
    joined=g.product('joined_mixture','SourceRNA-linkedbottomDNA plusactivationAMP/coproducts/unreactedclassesCOPRESENT; noimaginedAMPphysicalseparation',K.MOLECULAR,chemical_state={'intended_junction':'RNA3O toDNA5P derivedfromsource5Appdonor/intendedligation; wholeoccupiedmoleculesunassembled','activation_AMP':'Releasedfromactivateddonorbyintendedligation; remainscopresentmixture, notDNABACKBONE; downstreamfateunassigned'})
    g.react('rna_ligate', 'Ligate RNA to the activated linker bottom strand', S.LIGATION,
            ((rna, R.TEMPLATE), (activated, R.STRUCTURAL), (lig_sup, R.STRUCTURAL)),
            (joined,), source='Published Supplementary Figure 9b–d.',
            geometry=AdapterLigationGeometry.known(
                'single-strand', bottom_scene(),
                statement='The figure shows a 5′ adenylated DNA donor. The RNA acceptor '
                          'and intended local junction are inferred; the occupied products remain open.'))
    top=g.input('top_dna','Actualsource5PhostopDNA',K.OLIGO,state=top_scene())
    partial=g.product('annealed_partial','SourceFig9e partialRNA-linkedDNAduplexmixture includingcopresentAMP/unreactedclasses; wholePRIMreporterunassembled',K.MOLECULAR,state=duplex_scene(True))
    g.react('anneal','SourceFig9d+e→RNA-linkedduplexannealing',S.HYBRIDIZATION,((joined,R.TEMPLATE),(top,R.STRUCTURAL)),(partial,))
    g.mark_terminal(Terminal(partial.id,Disposition.UNRESOLVED,'Component-onlypartialmixture. FullSMART-display/REILISandactualNGSlibrarypreparationnotread; no fabricatedsequencingendpoint.'))
    g.declare_reviewed_scope(('bottom_dna', 'top_dna', 'adenylate', 'rna_ligate', 'anneal'),
                             'Published Supplementary Figure 9, linked oligo orders and component sequence only.')
    g.add_source_item(SourceItem('source_orientation','PublishedSI1Fig9printedbottom3→5; AppatRIGHT5end, captionexplicit5DNAadenylation; top5Phos.', 'Scraper3Apporientationlabelisnotauthority. Reverseprintedbottombodyto5→3; activationAMPnotDNAbackbone.41bpduplexderived; wholeRNA/productinferred/unassembled.'))
    add_library_handoff(g)
    return g


def add_library_handoff(graph):
    captured_insert = Segment('HEK-1 chimeric DNA insert', 'N' * 24, placeholder=True)
    ligated = Scene.duplex([captured_insert], label='Selected portion of adapter-ligated HEK-1 DNA')
    library_prep = graph.input(
        'hek_adapter_mix', 'HEK-1 adapter-ligated DNA preparation', K.MOLECULAR,
        state=ligated,
        primary=True,
    )
    beads = graph.input('hek_capture_beads', 'Streptavidin T1 beads', K.SELECTION)
    retained = graph.product('hek_bound', 'Retained bead-bound fragment preparation', K.MOLECULAR,
                             state=library_prep.state)
    flowthrough = graph.product('hek_unbound', 'Non-retained capture fraction', K.MOLECULAR)
    graph.react('hek_capture', 'Select adapter-ligated DNA on streptavidin beads', S.AFFINITY_CAPTURE,
                ((library_prep, R.TEMPLATE), (beads, R.SELECTION)), (retained, flowthrough))
    graph.mark_terminal(Terminal(flowthrough.id, Disposition.UNRESOLVED,
                                 'Outside the retained template route; exact composition is unassigned.'))

    conditions = graph.input('hek_wash_buffers', 'Sequential bead-wash solutions', K.CONDITION)
    washed = graph.product('hek_pcr_input', 'Washed bead-bound DNA for library indexing PCR', K.MOLECULAR,
                           state=retained.state)
    separated = graph.product('hek_wash_remainder', 'Physically separated wash fractions', K.WASTE)
    graph.react('hek_wash', 'Wash the captured DNA and retain the bead preparation', S.CLEANUP,
                ((retained, R.TEMPLATE), (conditions, R.CONDITION)), (washed, separated))
    graph.discard(separated, 'Outside the retained bead preparation; recovery is unquantified.')
    premix = graph.input('hek_pcr_premix', 'HEK-1 indexing PCR premix added directly to the beads', K.MOLECULAR)
    vendor_source = 'NEB E7335 manual v8.0 (June 2024), Set 1 primer table, p. 5'
    index = Segment('Index 1 primer bases', 'CGTGAT', inferred=True,
                    feature=feature('prim_seq.hek1.sample', 'sample_index', 'fixed'))
    universal_view = molecule('INFERRED — E7335 Universal Primer reference', (
        Segment('P5 and primer arm', P5[:-4] + TRUSEQ_READ1, inferred=True),
    ))
    indexed_view = molecule('INFERRED — E7335 Index 1 Primer reference', (
        Segment('P7', P7, inferred=True),
        index,
        Segment('Index PCR primer arm', TRUSEQ_READ2, inferred=True),
    ))
    for view in (universal_view, indexed_view):
        view.note('molecule', 'Terminal C–T phosphorothioate bond in vendor reference.')
    universal = graph.product('hek_universal', 'NEBNext Universal PCR Primer contribution', K.OLIGO,
                              state=universal_view, inferred=True, source=vendor_source)
    indexed = graph.product('hek_index1', 'NEBNext E7335S Primer Mix–Index 1 contribution', K.OLIGO,
                            state=indexed_view, inferred=True, source=vendor_source)
    mastermix = graph.product('hek_mastermix', 'Polymerase in the NEBNext PCR Master Mix contribution', K.CATALYST)
    premix_other = graph.product('hek_premix_other', 'Other components of the same PCR premix',
                                 K.MOLECULAR)
    graph.react('hek_pcr_components', 'Identify the co-present premix components', S.GENERIC,
                ((premix, R.TEMPLATE),), (universal, indexed, mastermix, premix_other), changes_molecule=False)
    for primer, title in ((universal, 'Universal PCR Primer'), (indexed, 'Index 1 Primer')):
        graph.annotate(DetailView(primer.id, 'INFERRED — E7335 ' + title,
                                  vendor_source))
    selected_class = Scene.duplex([
        *universal_view.strands['molecule'].segs,
        Segment('Unknown adapter and insert junction', 'X' * 8, placeholder=True),
        captured_insert,
        Segment('Unknown insert and adapter junction', 'X' * 8, placeholder=True),
        *complement_segments(indexed_view.strands['molecule'].segs),
    ], label='INFERRED — conditional HEK-1 duplex with the vendor primer-derived arms')
    selected_class.note('top', 'The primer-derived arms apply to a product of the named primer pair '
                              'with the documented E7335 revision. The captured insert boundaries '
                              'and the primer contacts on the starting template remain open.')
    amplified = graph.product('hek_amplified', 'HEK-1 library indexing PCR product',
                              K.MOLECULAR, state=selected_class, inferred=True)
    graph.react('hek_index_pcr', 'INFERRED — amplify the washed bead preparation with index 1 (15 cycles)', S.PCR,
                ((washed, R.TEMPLATE), (universal, R.STRUCTURAL), (indexed, R.STRUCTURAL),
                 (mastermix, R.CATALYST), (premix_other, R.STRUCTURAL)), (amplified,),
                geometry=PCRGeometry.unavailable(
                    washed.state, reason='The deposited sample names the two primer contributions. '
                    'The named vendor reference specifies their sequences. Binding sites on captured DNA remain unassigned.'))
    ampure = graph.input('hek_ampure', '0.75× AMPure XP cleanup and elution', K.CONDITION)
    recovered = graph.product('hek_recovered_library', 'Purified HEK-1 sequencing library',
                              K.LIBRARY, state=amplified.state)
    remainder = graph.product('hek_cleanup_remainder', 'Separated PCR cleanup fractions', K.WASTE)
    graph.react('hek_final_clean', 'Purify and elute the indexed product', S.CLEANUP,
                ((amplified, R.TEMPLATE), (ampure, R.CONDITION)), (recovered, remainder))
    graph.discard(remainder, 'Outside the recovered sequencing library.')
    archive_source = "Original GSM8332737 sample record and SRR29432925 run metadata"
    sequencer = graph.input('hek_reported_sequencer', 'HiSeq 4000 in the HEK-1 archive metadata',
                            K.CONDITION, source=archive_source)
    library = graph.product('hek_library', 'Purified HEK-1 library presented for acquisition',
                            K.LIBRARY, state=recovered.state)
    graph.react('hek_load_library', 'Submit the recovered indexed HEK-1 library',
                S.GENERIC, ((recovered, R.TEMPLATE), (sequencer, R.CONDITION)), (library,),
                changes_molecule=False, source=archive_source)
    graph.declare_reviewed_scope((sequencer.id, 'hek_load_library', library.id), archive_source)
    graph.sequence(library, SequencingPlan(
        acquired_roles=('Read 1', 'Read 2'),
        deposited_reads=(ARCHIVE,),
        limitation='The matched SRR29432925 archive reports 101 bases in each mate. '
        'The sample narrative reports 150 cycles each. HEK-1 processing trims adapters with '
        'Cutadapt, maps against hg38, and produces chimeric read pairs for RNA–protein '
        'association analysis. Primer placement and the acquisition mask remain unresolved.',
    ))
    graph.declare_reviewed_scope(
        ('hek_adapter_mix', 'hek_capture_beads', 'hek_capture', 'hek_wash_buffers', 'hek_wash',
         'hek_pcr_premix', 'hek_pcr_components', 'hek_index_pcr', 'hek_ampure', 'hek_final_clean'),
        GEO_SOURCE,
    )
    graph.annotate(SourceDiscrepancy('hek_load_library', 'Sequencer and read length differ between the article and the deposit',
        (SourceClaim('Article Methods, PRIM-seq Step 3 (PDF text line 7559)',
                     'paired-end, 150 cycles per read, on an Illumina NovaSeq 6000'),
         SourceClaim('GSM8332737 instrument field and SRX24945765 / SRR29432925 run XML',
                     'Illumina HiSeq 4000; two stored reads of 101 bases')),
        'Draw the deposited 101-base mates for the linked HEK-1 run and report the article statement beside them.',
        'Both originals were read; the article describes the method in general, the deposit describes this sample.',
        'Whether the article statement covers a different run or the archive records trimmed or re-basecalled reads is unresolved; no reads were sampled.'))
    graph.add_source_item(SourceItem(
        'hek_upstream_downstream', 'Exact producer connecting the two previewed portions and full library geometry',
        'Published Methods (Step 3) and GSM8332737 now both read; the NEBNext adaptor ligation, streptavidin capture and index PCR are named, '
        'but the adaptor and its junction to the cDNA1-linker-cDNA2 insert are vendor-defined; the cDNA1 end (BbvCI cut TSO) is not yet drawn.',
    ))


def render_page():
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    plan = graph.sequencing['hek_library']
    start = graph.materials['hek_adapter_mix']
    retained = Workflow(MolecularState('Adapter-ligated HEK-1 DNA', tuple(start.state.rows())),
                        track_graph=False)
    for key, title, caption in (
        ('hek_bound', 'Select biotin-linked adapter-ligated DNA',
         'Streptavidin beads retain a subset of the adapter-ligated fragments. The full capture population remains open.'),
        ('hek_amplified', 'Add the sample index to the retained fragments',
         'The washed bead preparation goes directly into indexing PCR. The inferred product displays '
         'the arms of the vendor primer pair named in the deposit.'),
        ('hek_library', 'Recover the indexed HEK-1 library',
         'The selected chimeric insert and primer-derived index stay with the recovered product.'),
    ):
        output = graph.materials[key]
        retained.react(title, output.state.rows(), name=title, note=caption)
    return '\n'.join([
        head('PRIM-seq'), '<main class="wrap"><h1>PRIM-seq</h1>',
        '<p><a href="01_prim-seq.html">Research notes</a></p>',
        '<p>The HEK-1 library uses chimeric DNA read pairs to report associations between RNA and proteins.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table(tuple(read_spec(read, length, 'One chimeric reporter mate after adapter trimming', 'include')
                              for read, length in ARCHIVE.reads),
                        'Lengths are fixed in the matched HEK-1 archive. The native sequencing primer placements remain open.'),
        '<p>' + PLATFORM_NOTE + '</p>',
        '<p>The selected vendor reference places a six-base sample index in the PCR primer. '
        'Its acquisition and the exact study kit lot remain open.</p>',
        '<h2>From the selected HEK-1 fragments to the indexed library</h2>',
        workflow_panel(retained),
        '<details><summary>Full retained HEK-1 library handoff</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'hek_library')),
        '</details>',
        '<details><summary>Conditional vendor primer orders and matched archive</summary>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW), deposited_read_layouts(plan), '</details>',
        '<details><summary>Published RNA-linker component from Supplementary Figure 9</summary>',
        info('The original article Methods are needed to connect this illustrated linker to the HEK-1 handoff.'),
        workflow_panel(workflow_from_protocol_graph(graph, 'annealed_partial'), reference=True), '</details>',
        '</main>',
    ])


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();p=sources_root()/HERE.parent.name/'s41587-025-02780-z_41587_2025_2780_MOESM1_ESM.pdf.txt'
    if have(c,Source(p,'https://doi.org/10.1038/s41587-025-02780-z')):
        t=p.read_text();m=p.parent/MAIN_PDF
    if have(c,Source(m,'https://doi.org/10.1038/s41587-025-02780-z')):
        mt=' '.join(m.read_text().split());c('Methods bottom strand verbatim (5′-Phos, iBiodT at nt 21)',METHODS_BOTTOM in mt and re.sub(r'/(?!iBiodT)[A-Za-z]+/','',METHODS_BOTTOM[3:-3]).replace('/iBiodT/','T')==BOTTOM_5_TO_3 and METHODS_BOTTOM.split('/iBiodT/')[0].count('/')==2 and len(METHODS_BOTTOM.split('/iBiodT/')[0].split('/Phos/')[1])==BIOTIN_DT_POSITION-1,True)
        c('Methods top strand verbatim','/Phos/ '+TOP in mt or '/Phos/'+TOP in mt,True)
        c('Methods RNA end repair by Quick CIP before App-linker ligation','end-repaired using Quick CIP' in mt and 'T4 RNA Ligase 2, truncated KQ' in mt,True)
    c('Wholeprinted3to5bottomsource',BOTTOM_AS_PRINTED_3_TO_5 in t,True);c('Whole5Phostopsource','/Phos/'+TOP in t,True);c('Sourceexplicit5DNAadenylation','5´ DNA adenylation'in t or'5′ DNA adenylation'in t,True)
    g=protocol_graph();sc=duplex_scene(True)
    c('Reverseprintedbottomnotrevcomp',BOTTOM_5_TO_3[::-1],BOTTOM_AS_PRINTED_3_TO_5)
    c('RNAviewinferreddefault',sc.strands['bottom'].segs[0].inferred,True)
    c('PostligationviewnoactivationApp',sc.strands['bottom'].mod5,'')
    c('FreedonorhasactivationApp',bottom_scene().strands['bottom'].mod5,'App')
    c('Annealingusespostligationmixture',g.steps['anneal'].inputs[0].material,'joined_mixture')
    c('NoimaginedAMPseparation',all(m.id!='released_amp'for m in g.materials.values()),True)
    c('The linker component remains an unresolved intermediate',
      g.terminals['annealed_partial'].disposition,Disposition.UNRESOLVED)
    c('Biotin selection consumes already adapter-ligated DNA',
      g.steps['hek_capture'].inputs[0].material,'hek_adapter_mix')
    c('The washed bead precursor receives the retained capture fraction',
      g.steps['hek_wash'].inputs[0].material,'hek_bound')
    c('HEK-1 archived read lengths', g.sequencing['hek_library'].deposited_reads[0].reads,
      (('Read 1', 101), ('Read 2', 101)))
    lib = g.materials['hek_library'].state.strands['top'].segs
    c('Library carries the modeled reverse complement of the Index 1 primer end',
      tuple(part.top for part in lib[-3:]),
      tuple(part.top for part in complement_segments(g.materials['hek_index1'].state.strands['molecule'].segs)))
    archive = Source(p.parent / 'sra-SRX24945765-full.xml', 'Official SRA XML for the matched HEK-1 library')
    if have(c, archive):
        import xml.etree.ElementTree as ET
        record = ET.parse(archive.path)
        reads = record.findall(f".//RUN[@accession='{ARCHIVE.accession}']/Statistics/Read")
        c('Matched archive records the stored mate lengths',
          [(read.get('average'), read.get('stdev')) for read in reads],
          [(str(length), '0') for _, length in ARCHIVE.reads])
    c('Componentisnotcompleteprotocol',bool(g.publication_problems()),True);c.report()
if __name__=='__main__':selftest()
