"""Private workflow-only m6A-label-seq model, published SI FigS4 scope."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Scene, Segment, workflow_from_protocol_graph, workflow_panel
from protocol_model import role
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition
TITLE='m6A-label-seq: published FigS4 workflow boundary'
AUTHORITY='Published SI31 Figure S4 and Table 4, main Figure 5g and RefSeq NM_017730.4. Core Methods not available in selected final main. No analytical probe/validation primer is assigned to production library.'
PAGE_FILE = 'm6a-label-seq.html'

# Figure 5g identifies the QRICH1 site at chr3:49057338 with the motif TGACA.
# SI Table 4 locates the same site on NM_017730. RefSeq NM_017730.4 positions
# 1094–1112 supply the depicted RNA context, with the site at position 1103.
UPSTREAM = 'GACUUACUG'
DOWNSTREAM = 'CAGUAGACA'


def selected_rna_window(modification):
    scene = Scene()
    scene.strand('rna', (
        role('upstream RNA context'),
        Segment('upstream reference interval', UPSTREAM),
        role(modification + ' at the selected QRICH1 site'),
        Segment('downstream reference interval', DOWNSTREAM),
        role('downstream RNA context'),
    ), label='Human QRICH1 RNA')
    return scene


def render_page():
    from page import head, info

    graph = protocol_graph()
    return '\n'.join((
        head(TITLE), '<main class="wrap"><h1>' + TITLE + '</h1>',
        info('Private partial preview of the human mRNA workflow. The RNA diagrams '
             'follow a successfully labelled and cyclized QRICH1 site. Figure 5g '
             'identifies the site and RefSeq supplies the reference flanks. '
             'The matched cyclized HEK293T record identifies HIV reverse transcriptase and HiSeq X Ten. Fragment ends, library oligos and exact read layout remain unresolved.'),
        '<h2>Untreated enriched RNA</h2>',
        workflow_panel(workflow_from_protocol_graph(graph, 'ip_submission')),
        '<h2>Cyclization and library construction</h2>',
        workflow_panel(workflow_from_protocol_graph(graph, 'treated_submission',
                                                   stop_steps={'comparison_split'})),
        '<p><a href="01_chem.html">Research notes and remaining source review</a></p></main>',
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
        first_view=Scene()
        first_view.strand('cDNA',[role('copied RNA-derived tract; junction and sequence unassigned')],
                          label='Representative first-strand cDNA')
        first_view.strand('parental RNA', [role('RNA supplied to this arm')],
                          label='Original RNA in the first-strand reaction')
        first=g.product(arm+'_first_copy','Selected first-strand cDNA with RT reaction companions',
                        K.MOLECULAR,state=first_view)
        g.react(arm+'_rt','Reverse-transcribe the '+arm+' RNA preparation',S.REVERSE_TRANSCRIPTION,
                ((start,R.TEMPLATE),(primer,R.STRUCTURAL),(rt,R.CATALYST),(rt_supply,R.STRUCTURAL)),(first,))
        prep=g.input(arm+'_prep','Original downstream library preparation reagents; stock assignments open',K.MOLECULAR)
        lib=g.product(arm+'_library','Source '+arm+' cDNA library; full molecules unassigned',K.LIBRARY)
        g.react(arm+'_library_prep','Prepare a library from the first-strand product',S.MAGIC,
                ((first,R.TEMPLATE),(prep,R.STRUCTURAL)),(lib,),
                reason='Figure S4 establishes RT before library construction. Study-specific '
                       'reagents and the final library pathway remain open.')
        platform = ('Matched GEO GSM4491380 records HiSeq X Ten. ' if arm == 'treated' else '')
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
            limitation=platform + 'Library primer, index and complete read layout remain open.',
        ))

    g.add_source_item(SourceItem('pending','Actual final main Methods needed; SI31 validation oligos and analytical RT screens are not assigned to core library. Workflow-only source scope.','No confirmed absence or complete source review.'));return g

def selftest():
    from checks import Check
    c=Check();g=protocol_graph();c('Savedinputnotinventedlibrary',g.terminals['saved_input'].disposition,Disposition.UNRESOLVED)
    c('Cyclizationhasmolecularcontribution',any(p.material=='iodine'and p.role==R.STRUCTURAL for p in g.steps['cyclize'].inputs),True)
    c('UntreatedIPnotcyclized',g.steps['ip_rt'].inputs[0].material,'untreated')
    c('TreatedIPaftercyclization',g.steps['treated_rt'].inputs[0].material,'recovered_cyclized_rna')
    c('Production RT primer sites remain unassigned',
      [m.state for m in g.materials.values() if m.kind is K.OLIGO], [None, None])
    c('Privatepartialworkflow',bool(g.publication_problems()),True);c.report()
if __name__=='__main__':selftest()
