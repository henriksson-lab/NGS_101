"""Private workflow-only m6A-label-seq model, published SI FigS4 scope."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import (MolecularState, Scene, Segment, Workflow, revcomp,
                      workflow_from_protocol_graph, workflow_panel)
from protocol_model import role
from protocol_graph import DepositedReadLayout,ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition
from seqprimers import read_spec, read_spec_table
TITLE='m⁶A-label-seq'
AUTHORITY='Published SI31 Figure S4 and Table 4, main Figure 5g and RefSeq NM_017730.4. Core Methods not available in selected final main. No analytical probe/validation primer is assigned to production library.'
PAGE_FILE = 'm6a-label-seq.html'

# Figure 5g identifies the QRICH1 site at chr3:49057338 with the motif TGACA.
# SI Table 4 locates the same site on NM_017730. RefSeq NM_017730.4 positions
# 1094–1112 supply the depicted RNA context, with the site at position 1103.
UPSTREAM = 'GACUUACUG'
DOWNSTREAM = 'CAGUAGACA'
ARCHIVE = ('Matched treated HEK293T runs SRR11592064 and SRR11592065 each store two '
           'fixed 150-base reads per spot on HiSeq X Ten.')
DEPOSITS = tuple(DepositedReadLayout(accession, (('Read 1', 150), ('Read 2', 150)),
                                   'https://www.ncbi.nlm.nih.gov/sra/' + accession)
                 for accession in ('SRR11592064', 'SRR11592065'))


def selected_rna_window(modification):
    scene = Scene()
    scene.strand('rna', (
        role('upstream RNA context'),
        Segment('upstream reference interval', UPSTREAM),
        Segment('selected QRICH1 site', 'X', placeholder=True),
        Segment('downstream reference interval', DOWNSTREAM),
        role('downstream RNA context'),
    ), label='Human QRICH1 RNA')
    scene.mark('rna', 'selected QRICH1 site', modification)
    return scene


def selected_first_copy(modification, copied_site):
    scene = selected_rna_window(modification)
    dna = (
        Segment('DNA opposite the downstream interval', revcomp(DOWNSTREAM.replace('U', 'T')), inferred=True),
        Segment('candidate first-strand base', copied_site, placeholder=copied_site == 'V', inferred=True),
        Segment('DNA opposite the upstream interval', revcomp(UPSTREAM.replace('U', 'T')), inferred=True),
    )
    scene.anneal('cDNA', dna, to='rna', pair=(dna[0].name, 'downstream reference interval'),
                 unpaired=(dna[1].name,), label='INFERRED — conditional first-strand window')
    if copied_site == 'V':
        scene.mark('cDNA', dna[1].name, 'A/C/G candidates')
    return scene


def render_page():
    from page import head

    graph = protocol_graph()
    plan = graph.sequencing['treated_submission']
    start = graph.materials['treated']
    route = Workflow(MolecularState('Enriched human RNA carrying the a⁶A label',
                                    tuple(start.state.rows())), track_graph=False)
    for key, title, caption in (
        ('cyc_rna', 'Convert a⁶A to cyc-A in the enriched RNA',
         'Cyclization changes the labelled RNA base at the selected site and keeps the flanking sequence.'),
        ('treated_first_copy', 'Copy across the cyclized site',
         'The paired flanks use the QRICH1 reference. The candidate DNA bases at the '
         'centre are A, G or C for a T, C or G call in the RNA reference orientation.'),
        ('treated_submission', 'Carry the copied interval into the treated sequencing library',
         'The study-specific library ends, primer occupancy and index acquisition remain open.'),
    ):
        output = graph.materials[key]
        route.react(title, output.state.rows(), name=title, note=caption)
    return '\n'.join((
        head(TITLE), '<main class="wrap"><h1>' + TITLE + '</h1>',
        '<p><a href="01_chem.html">Research notes</a></p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        read_spec_table(tuple(
            read_spec(role, None, plan.read_uses[role], 'include') for role in plan.acquired_roles
        ), 'Supplementary Figure 4 reports A in the untreated comparison and T, C or G '
           'at the cyclized site in the RNA reference orientation. The variant calls arise during '
           'copying and are used to locate the label. Read-primer, index and cycle settings remain open.'),
        '<p>' + ARCHIVE + ' <a href="https://www.ncbi.nlm.nih.gov/sra/SRX8158973">Matched archive</a></p>',
        '<h2>From the recovered labelled RNA to the treated library</h2>',
        workflow_panel(route),
        '<details><summary>Full treated HEK293T preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'treated_submission')), '</details>',
        '<details><summary>Untreated enriched RNA comparison</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'ip_submission',
                                                    stop_steps={'comparison_split'})), '</details>',
        '</main>',
    ))


def protocol_graph():
    g=ProtocolGraph(TITLE,authority=AUTHORITY,representation='published_instance');x=g.input('labelled_mrna','Source a6A-labelled cellular mRNA after native metabolic allyl transfer; upstream cellular extraction/formulation unassembled',K.MOLECULAR,primary=True)
    condition = g.input('fragment_condition', 'RNA fragmentation conditions unassigned',
                        K.CONDITION)
    frag = g.product('fragments', 'Fragmented a6A-labelled mRNA', K.MOLECULAR)
    g.react('fragment', 'Fragment the labelled mRNA', S.FRAGMENTATION,
            ((x, R.TEMPLATE), (condition, R.CONDITION)), (frag,),
            source='Published Supplementary Figure S4.')
    saved=g.product('saved_input','Source saved input portion before IP; amount and subsequent full path unassembled',K.MOLECULAR);ip=g.product('ip_input','Source remaining fragments for IP; allocation unknown',K.MOLECULAR);g.react('save_input','SourceFigS4 Save some as Input',S.SPLIT,((frag,R.TEMPLATE),),(saved,ip));g.mark_terminal(Terminal(saved.id,Disposition.UNRESOLVED,'Source input exists; no guessed allocation or library recipe.'))
    ab=g.input('a6a_antibody','Source anti-a6A antibody',K.SELECTION);bound=g.product('bound','Sourcea6A-RIP preparation; full binding/wash geometry unassembled',K.MOLECULAR);g.react('ip','Source a6A immunoprecipitation',S.BINDING,((ip,R.TEMPLATE),(ab,R.SELECTION)),(bound,))
    eluent = g.input('a6atp', 'Source a6ATP (compound 4) eluent; concentration unassigned',
                     K.MOLECULAR)
    elu = g.product('eluate', 'Recovered IP RNA; a6ATP carryover and recovery unassigned',
                    K.MOLECULAR)
    residual = g.product('ip_residual', 'Material outside the recovered eluate', K.MOLECULAR)
    g.react('elute', 'Recover immunoprecipitated RNA by competitive a6ATP elution',
            S.CLEANUP, ((bound, R.TEMPLATE), (eluent, R.STRUCTURAL)), (elu, residual),
            source='Published Supplementary Figure S4.')
    g.mark_terminal(Terminal(residual.id, Disposition.UNRESOLVED, 'Residual fraction fate unassigned'))
    untreated=g.product('untreated','Sourcea6A-RIP comparator preparation; actual parallel-stock/split allocation unassembled',K.MOLECULAR,state=selected_rna_window('a6A'));treated=g.product('treated','Source preparation for iodination/cyclization; actual parallel-stock/split allocation unassembled',K.MOLECULAR,state=selected_rna_window('a6A'));g.react('comparison_split','SourceFigS4 untreatedIP versus treatedIP comparisons; actual parallel-stock/split allocation unassembled',S.MAGIC,((elu,R.TEMPLATE),),(untreated,treated),reason='Figure establishes comparison preparations, not a documented physical split recipe; common preparation provenance retained without assigned allocation.')
    iodine=g.input('iodine','Source iodination reagent molecular contribution; exact formulation unassembled',K.MOLECULAR);cond=g.input('iodination_conditions','Source iodination-induced cyclization; complete recipe unassembled',K.CONDITION);cyc=g.product('cyc_rna','Sourcecyc-A treatedRNA and residual a6A/unlabelled classes; conversion yield unassigned',K.MOLECULAR,state=selected_rna_window('cyc-A'));g.react('cyclize','Source iodination-induced cyclization',S.CHEMICAL_CONVERSION,((treated,R.TEMPLATE),(iodine,R.STRUCTURAL),(cond,R.CONDITION)),(cyc,))
    treated_source = 'Matched HEK293T GEO GSM4491380 and BioSample SAMN14674440'
    isopropanol = g.input('treated_isopropanol', 'Isopropanol for cyclized RNA precipitation',
                           K.CONDITION, source=treated_source)
    recovered = g.product('recovered_cyclized_rna', 'Recovered HEK293T cyclized IP RNA',
                          K.MOLECULAR, state=cyc.state)
    separated = g.product('cyclized_precipitation_remainder', 'Separated precipitation material',
                           K.WASTE)
    g.react('precipitate_cyclized_rna', 'Precipitate cyclized RNA before reverse transcription',
            S.CLEANUP, ((cyc,R.TEMPLATE),(isopropanol,R.CONDITION)), (recovered,separated),
            source=treated_source)
    g.discard(separated, 'Outside the recovered cyclized RNA.')
    g.declare_reviewed_scope((isopropanol.id,'precipitate_cyclized_rna'),treated_source)
    for arm,start in [('ip',untreated),('treated',recovered)]:
        primer=g.input(arm+'_rt_primer','Production RT primer; ordered sequence unassigned',K.OLIGO)
        rt_label = 'HIV reverse transcriptase' if arm == 'treated' else 'Production RT enzyme; stock unassigned'
        rt_source = treated_source if arm == 'treated' else None
        rt=g.input(arm+'_rt_enzyme',rt_label,K.CATALYST,source=rt_source)
        if rt_source:
            g.declare_reviewed_scope((rt.id,),rt_source)
        rt_supply=g.input(arm+'_rt_substrates','RT nucleotide supply; original formulation unassigned',K.MOLECULAR)
        # Figure S4 reports the displayed calls in the RNA reference orientation.
        first_view = selected_first_copy('cyc-A', 'V') if arm == 'treated' else selected_first_copy('a⁶A', 'T')
        first=g.product(arm+'_first_copy','Selected first-strand cDNA with RT reaction companions',
                        K.MOLECULAR,state=first_view)
        g.react(arm+'_rt','Reverse-transcribe the '+arm+' RNA preparation',S.REVERSE_TRANSCRIPTION,
                ((start,R.TEMPLATE),(primer,R.STRUCTURAL),(rt,R.CATALYST),(rt_supply,R.STRUCTURAL)),(first,))
        prep=g.input(arm+'_prep','Original downstream library preparation reagents; stock assignments open',K.MOLECULAR)
        copied_window = Scene()
        copied_window.strand('copied interval', first_view.strands['cDNA'].segs,
                             label='INFERRED — read-bearing interval; library ends unresolved')
        if arm == 'treated':
            copied_window.mark('copied interval', 'candidate first-strand base', 'A/C/G candidates')
        lib=g.product(arm+'_library','Source '+arm+' cDNA library; full molecules unassigned',
                      K.LIBRARY, state=copied_window)
        g.react(arm+'_library_prep','Prepare a library from the first-strand product',S.MAGIC,
                ((first,R.TEMPLATE),(prep,R.STRUCTURAL)),(lib,),
                reason='Figure S4 establishes RT before library construction. Study-specific '
                       'reagents and the final library pathway remain open.')
        platform = (ARCHIVE + ' ' if arm == 'treated' else '')
        submitted = g.product(arm + '_submission', 'Independent ' + arm + ' sequencing submission',
                              K.LIBRARY, state=lib.state)
        acquisition_source = ('Author-deposited SRA SRX8158973, matched GSM4491380'
                              if arm == 'treated' else 'Published Supplementary Figure S4 workflow')
        g.react(arm + '_load', 'Submit this arm’s library for sequencing',
                S.GENERIC, ((lib,R.TEMPLATE),), (submitted,), changes_molecule=False,
                source=acquisition_source)
        if arm == 'treated':
            g.declare_reviewed_scope((arm + '_load', submitted.id), acquisition_source)
        g.sequence(submitted, SequencingPlan(
            acquired_roles=('Read 1', 'Read 2') if arm == 'treated' else (),
            read_uses={
                'Read 1': 'Sequence one end of the RNA-derived library for alignment and variant detection.',
                'Read 2': 'Sequence the opposite end for the same RNA-derived fragment.',
            } if arm == 'treated' else {},
            deposited_reads=DEPOSITS if arm == 'treated' else (),
            limitation=platform + 'Library primer, index and complete read layout remain open.',
        ))

    g.declare_reviewed_scope(
        ('labelled_mrna', 'fragment', 'save_input', 'a6a_antibody', 'ip', 'a6atp', 'elute',
         'comparison_split', 'cyclize', 'ip_rt', 'treated_rt',
         'ip_library_prep', 'treated_library_prep', 'ip_load', 'ip_submission'),
        'Published abstract and Supplementary Figure 4, including the labelled and cyclized RNA '
        'comparison and reported base calls. This scope covers the named workflow; exact '
        'reagent formulations, copy initiation, complete library products and run settings remain open.',
    )
    g.add_source_item(SourceItem('pending','Actual final main Methods needed; SI31 validation oligos and analytical RT screens are not assigned to core library. Workflow-only source scope.','No confirmed absence or complete source review.'));return g

def selftest():
    from checks import Check
    c=Check();g=protocol_graph();c('Savedinputnotinventedlibrary',g.terminals['saved_input'].disposition,Disposition.UNRESOLVED)
    c('Cyclizationhasmolecularcontribution',any(p.material=='iodine'and p.role==R.STRUCTURAL for p in g.steps['cyclize'].inputs),True)
    c('UntreatedIPnotcyclized',g.steps['ip_rt'].inputs[0].material,'untreated')
    c('TreatedIPaftercyclization',g.steps['treated_rt'].inputs[0].material,'recovered_cyclized_rna')
    c('Production RT primer sites remain unassigned',
      [m.state for m in g.materials.values() if m.kind is K.OLIGO], [None, None])
    c('Each submitted interval reuses its own cDNA copy and keeps the selected base class',
      tuple(g.materials[arm+'_submission'].state.strands['copied interval'].segs[1].top
            for arm in ('ip', 'treated')),
      ('T', 'V'))
    c('Archive lengths do not populate instrument cycles',
      (g.sequencing['treated_submission'].deposited_reads,
       g.sequencing['ip_submission'].deposited_reads,
       g.sequencing['treated_submission'].read_lengths),
      (DEPOSITS, (), {}))
    c('Privatepartialworkflow',bool(g.publication_problems()),True);c.report()
if __name__=='__main__':selftest()
