"""Source-owned fragmented, random-nonamer SHAPE-MaP preparation."""
from chemdraw import Construct, Scene, Segment, feature
import illumina as il
import seqprimers as sp
from endprep import EndPreparedDuplex, dA_tailed_scene
from protocol_model import role
from protocol_graph import (ProtocolGraph, MaterialKind as M, InputRole as I,
                            StepKind as K, SequencingPlan)
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry

TITLE = 'SHAPE-MaP — RNA structure by mutational profiling'
NOTES = '01_shape-map.html'
SOURCE = '<a href="https://doi.org/10.1038/nmeth.3029">Siegfried et al. (2014)</a>, published author manuscript PMC4259394, Online Methods pp. 8–10.'
SUMMARY = 'SHAPE RNA 2′-O-adducts cause mutations during MaP reverse transcription. This graph selects the fragmented E. coli 16S rRNA branch with random nonamer DNA primers.'
CAVEAT = 'The 16S rRNA sequence window shows reference positions 20–39 from the model-RNA supplement; fragment boundaries and individual adduct sites are unassigned. Native component states show independent RNA, DNA and residual reagent populations. The dA/dT junction uses a qualified TruSeq reference; the endogenous sample’s adapter and index choices, PCR sites and acquisition cycles remain unassigned. Untreated/denatured controls and other RNA preparation routes are outside this selected preparation.'
FINAL_LIBRARY = None
SEQ_PRIMERS = ()
SHOW_READ_CONTENT = False
SEQUENCING_ENDING = ('The fragmented preparation was sequenced on MiSeq or HiSeq. '
                     'Platform assignment, run lengths and primer sites remain open '
                     'for the illustrated 16S rRNA library.')
READ_SPECS = (sp.read_spec(
    'Sequencing output', 'unassigned',
    'cDNA reads carry reverse-transcription mutations used to measure 16S rRNA reactivity.',
    'include'),)
READ_SPECS_NOTE = ('The processing method retains reads with at least 25 bases after quality '
                   'trimming at Q10. In the random-nonamer route it excludes ten bases '
                   'at the 3′ end from mutation counting. These are processing boundaries.')


# Model-RNA supplement, model_RNAs_DATA/16S.1m7.map, rows 20–39, sequence column.
RIBOSOMAL_WINDOW = 'UGGCUCAGAUUGAACGCUGG'


def truseq_reference(*, joined=False):
    """Draw a local TruSeq single-index fork from the vendor reference sequences."""
    universal = il.NEBNEXT_UNIVERSAL_PRIMER
    core_width = len(il.STEM)
    y_left = Segment("Reference universal arm", universal[:-(core_width + 1)], inferred=True)
    universal_core = Segment("Universal paired stem", il.STEM_COMPLEMENT, inferred=True)
    ligating_t = Segment("Adapter 3′ dT", universal[-1], inferred=True)
    indexed_core = Segment("Indexed paired stem", il.CANONICAL_ARM_READ2[:core_width], inferred=True)
    indexed_arm = Segment("Reference indexed arm", il.CANONICAL_ARM_READ2[core_width:], inferred=True)
    index = Segment("Vendor example index 1", "ATCACG", inferred=True,
                    feature=feature("shape_truseq_index_reference", "sample_index", "fixed"))
    p7 = Segment("Reference P7-side arm", il.P7_RC, inferred=True)
    forward = [y_left, universal_core, ligating_t]
    reverse = [indexed_core, indexed_arm, index, p7]
    scene = Scene()
    if joined:
        insert = Segment("Unknown MaP cDNA interval", "X" * 24, placeholder=True)
        other_insert = Segment("Opposite cDNA interval", "x" * 24, placeholder=True)
        added_a = Segment("cDNA-derived dA", "A", inferred=True)
        forward.append(insert)
        reverse[:0] = [other_insert, added_a]
    scene.strand("universal strand", forward,
                 label="INFERRED — selected local TruSeq attachment" if joined else
                       "INFERRED — reference TruSeq universal adapter arm")
    scene.anneal("indexed strand", reverse, to="universal strand",
                 pair=(indexed_core.name, universal_core.name),
                 unpaired=(y_left.name, indexed_arm.name, index.name, p7.name))
    if joined:
        scene.junction("universal strand", ligating_t.name, insert.name, "Adapter-to-cDNA bond")
        scene.junction("indexed strand", added_a.name, indexed_core.name, "cDNA-to-adapter bond")
    else:
        scene.ligation_end("universal strand", ligating_t.name, kind="cohesive",
                           polarity="3-prime", owner="adapter", text="Reference 3′ dT end")
    return scene


def native(stage):
    insert = Segment('MaP DNA insert', 'X' * 24, placeholder=True,
                     note='Representative duplex of unknown sequence and length')
    if stage == 'tailed':
        prepared = EndPreparedDuplex(Construct([insert]), five_prime_phosphate=False,
                                     three_prime_overhang='A')
        sc = dA_tailed_scene(prepared, label='Representative dA-tailed MaP duplex')
    elif stage == 'repaired':
        sc = Scene.duplex([insert], label='Representative end-repaired blunt MaP duplex')
    elif stage == 'adapted':
        sc = truseq_reference(joined=True)
    else:
        sc = Scene()
    if stage in ('rna', 'modified', 'fragmented'):
        sc.strand('RNA', [role('upstream 16S rRNA context'),
                          Segment('16S rRNA positions 20–39', RIBOSOMAL_WINDOW),
                          role('downstream 16S rRNA context')],
                  label={
                      'rna': 'Folded 16S rRNA; sequence window',
                      'modified': 'Modified 16S rRNA; 2′-O-adduct positions vary',
                      'fragmented': 'Representative fragment covering the sequence window; ends unassigned',
                  }[stage])
    else:
        sc.strand('original_RNA', [role('possible carried original SHAPE-modified RNA/fragments; recovery unresolved')], label='original RNA lineage; adducts not copied into DNA')
        if stage == 'rt':
            sc.strand('cDNA', [Segment('incorporated random DNA primer', 'N'*9), role('new DNA copy; mutations at some adduct sites; exact positions unassigned')], label='independent primer-extended DNA; not modified RNA')
        elif stage not in ('repaired', 'tailed', 'adapted'):
            body = [role('MaP DNA insert; sequence and termini unassigned')]
            if stage in ('adapted', 'library'):
                body = [role('forked-adapter-derived DNA left end; assembly unassigned'), *body,
                        role('forked-adapter-derived DNA right end; assembly unassigned')]
            sc.strand('DNA_one', body, label='DNA '+stage+' strand population; exact ends unassigned')
            sc.strand('DNA_two', [role('independent second DNA strand; pairing/overhangs unassigned')], label='second-strand DNA; no fabricated duplex columns')
        sc.strand('residual_oligos', [role('possible free nonamers, off-target DNA and native reagents; class recovery unresolved')])
        if stage in ('adapted', 'library'):
            sc.strand('residual_adapters', [role('possible free forked adapters, adapter dimers and unligated DNA; physical fates unresolved')])
        if stage == 'library':
            sc.strand('PCR_daughters', [role('new DNA amplification products; selected primer/end assembly unassigned')], label='PCR daughters; original RNA adducts are not copied chemical groups')
            sc.strand('residual_primers', [role('possible original PCR primers and original ligated templates; no post-PCR purification inferred')])
    return sc


def protocol_graph():
    g = ProtocolGraph(TITLE, authority=SOURCE)
    def inp(i, label, kind=M.CONDITION, state=None):
        return g.input(i, label, kind, state=state)
    def op(i, label, kind, x, extra, stage):
        y = g.product(i+'_out', label+' mixture', M.MOLECULAR, state=native(stage))
        g.react(i, label, kind, ((x,I.TEMPLATE), *extra), (y,))
        return y
    def cleanup(i, label, x):
        selection = inp(i+'_selection', label, M.SELECTION)
        y = g.product(i+'_out', label+' retained mixture', x.kind, state=x.state)
        waste = g.product(i+'_waste', label+' nonretained fraction', M.WASTE)
        g.react(i, label, K.CLEANUP, ((x,I.TEMPLATE),(selection,I.SELECTION)), (y,waste))
        g.discard(waste, 'Physical cleanup fraction; exact RNA/DNA/oligo recoveries are unresolved, not assumed class-pure.')
        return y
    raw = g.input('rna', 'folded E. coli DH5α 16S rRNA aliquot', M.MOLECULAR, state=native('rna'), primary=True)
    reagent = inp('shape', 'SHAPE reagent condition; untreated/denatured controls independently prepared')
    x = op('modify', 'Acylate flexible RNA 2′ hydroxyls', K.CHEMICAL_CONVERSION, raw, ((reagent,I.CONDITION),), 'modified')
    x = cleanup('modification_cleanup', 'RNeasy MinElute or G-50 purification named by source; selection unresolved', x)
    frag = inp('fragment_condition', 'Mg-containing fragmentation condition; source Online Methods p. 9')
    x = op('fragment', 'Fragment original modified RNA', K.FRAGMENTATION, x, ((frag,I.CONDITION),), 'fragmented')
    x = cleanup('fragment_desalt', 'G-50 spin-column desalting', x)
    primer_scene = Scene(); primer_scene.strand('primer', [Segment('random nonamer DNA','N'*9)], label='source random nonamer DNA pool')
    primer = inp('rt_primer', 'random nonamer DNA primers for fragmented 16S rRNA', M.OLIGO, primer_scene)
    rt = inp('map_rt', 'SuperScript II under source Mn-containing MaP conditions', M.CATALYST)
    x = op('reverse_transcribe', 'Copy RNA into mutationally encoded DNA', K.REVERSE_TRANSCRIPTION, x, ((primer,I.STRUCTURAL),(rt,I.CATALYST)), 'rt')
    x = cleanup('rt_desalt', 'G-50 spin-column desalting after RT', x)
    second = inp('second_mix', 'NEBNext E6111 second-strand synthesis module', M.CATALYST)
    x = op('second_strand', 'Synthesize independent second DNA strand', K.EXTENSION, x, ((second,I.CATALYST),), 'duplex')
    x = cleanup('second_cleanup', 'PureLink Micro PCR cleanup', x)
    repair = inp('repair_mix', 'NEBNext E6050 end repair', M.CATALYST)
    x = op('end_repair', 'Repair double-stranded cDNA ends', K.END_REPAIR, x, ((repair,I.CATALYST),), 'repaired')
    x = cleanup('repair_cleanup', 'AMPure XP 1.6:1 bead cleanup', x)
    tail = inp('tail_mix', 'NEBNext E6053 dA tailing', M.CATALYST)
    x = op('da_tail', 'Add 3′ dA overhangs to the repaired duplex', K.TAILING, x, ((tail,I.CATALYST),), 'tailed')
    adapter = inp("truseq_adapters", "Study's TruSeq-compatible forked adapters, shown by vendor reference",
                  M.ADAPTER, truseq_reference())
    ligase = inp('ligation_mix', 'NEB M2200 quick ligation module', M.CATALYST)
    ligated = g.product('adapted', 'Native ligated DNA mixture with a selected local junction',
                        M.MOLECULAR, state=native('adapted'))
    g.react('ligate_adapters', 'INFERRED — join forked adapter 3′ dT to a selected cDNA dA end',
            K.LIGATION, ((x,I.TEMPLATE),(adapter,I.STRUCTURAL),(ligase,I.CATALYST)), (ligated,),
            geometry=AdapterLigationGeometry.known(
                "cohesive", x.state, adapter.state,
                statement="The source names dA-tailed cDNA and forked TruSeq adapters. "
                          "Illumina's single-index reference specifies an opposing dT end. "
                          "The shown example does not identify the study's adapter or index member.",
            ))
    f = inp('pcr_forward', 'fragmented-library forward PCR primer; identity unassigned', M.OLIGO)
    r = inp('pcr_reverse', 'fragmented-library reverse PCR primer; identity unassigned', M.OLIGO)
    pol = inp('pcr_polymerase', 'Q5 Hot Start High-Fidelity DNA Polymerase (NEB M0493)', M.CATALYST)
    program = inp('pcr_program', 'Thirty cycles in emulsion; internal program unassigned', M.CONDITION)
    library = g.product('library', 'PCR DNA daughters plus possible native residuals', M.LIBRARY, state=native('library'))
    g.react('library_pcr', 'Emulsion PCR of actual ligated DNA mixture', K.PCR, ((ligated,I.TEMPLATE),(f,I.STRUCTURAL),(r,I.STRUCTURAL),(pol,I.CATALYST),(program,I.CONDITION)), (library,), geometry=PCRGeometry.unavailable(ligated.state, reason='Actual incoming ligated material is the template; selected primer identities/sites and full amplified assembly remain unassigned.'))
    g.sequence(library, SequencingPlan(limitation=SEQUENCING_ENDING+' Source reports Qubit quantification, Bioanalyzer verification and pooling before sequencing; sampling volumes, physical QC aliquots and companion libraries are not reconstructed.'))
    g.declare_reviewed_scope(REVIEWED, SOURCE)
    return g.require_publishable()

REVIEWED = ('rna','shape','modify','modification_cleanup_selection','modification_cleanup','fragment_condition','fragment','fragment_desalt_selection','fragment_desalt','rt_primer','map_rt','reverse_transcribe','rt_desalt_selection','rt_desalt','second_mix','second_strand','second_cleanup_selection','second_cleanup','repair_mix','end_repair','repair_cleanup_selection','repair_cleanup','tail_mix','da_tail','truseq_adapters','ligation_mix','ligate_adapters','pcr_forward','pcr_reverse','pcr_polymerase','pcr_program','library_pcr','library')
