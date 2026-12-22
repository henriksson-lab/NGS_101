"""Published selected preparation; private partial molecular model, not a complete audit."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition
import nanopore_library as ont
from chemdraw import Construct, MolecularState, Scene, Segment, Workflow, workflow_from_protocol_graph, workflow_panel
from page import head, info
from endprep import EndPreparedDuplex, blunt_duplex_scene, dA_tailed_scene
from adapter_ligation import AdapterLigationGeometry
from protocol_model import molecule, role

TITLE='Replicon-seq selected Mcm4-MNase/BrdU route'
AUTHORITY='Published Method S1 steps 57–84 for the selected library route; associated PMC8995386 Methods and Figure 1 for interpretation.'
INITIAL='SourceW303-derivedyeastwithMcm4-MNasefusion; selectedreplicationDNAroute, not4thiouracilnascentRNAcontrol'
READOUT='Method S1 names SQK-LSK109 or LSK110 and MinION FLO-MIN106 R9. The individual run-to-kit assignment and physical AMX contact remain open. DNAscent BrdU-score filtering is computational.'
DEFERRED='Final article, per-run kit and revision assignment, exact AMX strand junction and named flow-cell preparation and wash guides. Saleh 2021 ChEC dependency remains open.'
METHOD_S1 = 'Claussin et al., published Method S1, Cell S1097276522001150, steps 57–84'
STRAND_USE = ('Map a single long DNA strand. For an intact nascent replicon, the authors assign '
              'the 5′ end to lagging-strand synthesis and the 3′ end to leading-strand synthesis '
              'at the sister fork.')

WT_RUN = 'SRR17666139'
WT_RUN_XML = ('https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi'
              '?db=sra&id=SRX13834079&rettype=full&retmode=xml')


def protocol_graph():
    g=ProtocolGraph(TITLE,authority=AUTHORITY,representation='published_instance')
    x=g.input('input',INITIAL,K.BIOLOGICAL,primary=True)
    def op(key,label,kind,reagent,product,*,state=None,reason=None):
        nonlocal x
        enzyme=kind in {S.DIGESTION,S.END_REPAIR,S.EXTENSION,S.TAILING,S.DEPROTEINIZATION,S.TAGMENTATION,S.CHEMICAL_CONVERSION} or key=='wall'
        c=g.input(key+'_stock',reagent,K.CATALYST if enzyme else K.CONDITION)
        inputs=[(x,R.TEMPLATE),(c,R.CATALYST if enzyme else R.CONDITION)]
        if key=='wall':
            buf=g.input('wall_buffer','Source250ulZymolyasebuffer:1Msorbitol/1mMEGTA/10mMbetaME/50mMTrispH7.5',K.CONDITION);inputs.append((buf,R.CONDITION))
        if kind == S.MAGIC and reason is None:
            reason = 'The source establishes the operation; its detailed molecular transition remains unassigned.'
        y = g.product(key+'_product', product, K.MOLECULAR, state=state)
        g.react(key, label, kind, inputs, (y,), reason=reason)
        x = y
    def clean(key,label):
        nonlocal x
        c=g.input(key+'_condition',label,K.CONDITION);y=g.product(key+'_kept','Physical source recovered preparation; carryover and recovery unquantified',K.MOLECULAR,state=x.state);w=g.product(key+'_waste','Actual source physically separated fractions',K.WASTE)
        g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(c,R.CONDITION)),(y,w));g.discard(w,'Physical workup, not a perfect molecular specificity assertion.');x=y
    def qc(key,label):
        nonlocal x
        y=g.product(key+'_retained','Production preparation retained after independent analytical allocation',K.MOLECULAR);q=g.product(key+'_assay',label,K.QC);g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(y,q));g.mark_terminal(Terminal(q.id,Disposition.QC,'Analytical aliquot; not returned to production.'));x=y
    op('label','SourceYPD25C/OD6000.35;alpha-factor2h45min;BrdU400ugml30minbeforereleaseand30minrelease',S.MAGIC,'Alpha-factorhourly5/5/1ugml;BrdUinYPD','SourceS-phasecellswithnascentBrdU-DNAandunlabelledparentalDNA; no perfectlabelspecificity')
    clean('harvest','100mlculture4000rpm1min/iceEDTA20mM-EGTA1mMwash/re-pellet/liquidnitrogenfreeze;thawice10minEDTA-EGTA/10000g30sec')
    clean('wash','Three1mlSolutionAwashes;15mMTrispH7.5/80mMKCl/0.1mMEGTA/PIC/spermidine/spermine')
    op('permeabilize','570ulA30C1min+30ul2percentdigitonin30C5min/ice2min',S.PERMEABILIZATION,'Source digitonin','Permeabilizedsourcecellpreparation; notpurifiednascentDNA')
    op('cut','AddCaCl2to2mM;ice10seconds',S.DIGESTION,'Source alreadycell-associatedMcm4MNase (notanaddedfreeMNasestock);addedCaCl2','Sourcefork-proximalcutDNAincludingdaughterandparentalendsplusuncutDNA; exactstrandendsnotpredicted')
    op('quench','Add610ul2xstopbuffer',S.QUENCHING,'400mMNaCl/20mMEDTA/8mMEGTA','Quenchedsourcecell/DNApreparation')
    clean('pellet','10000g20secsourcecellpellet')
    op('wall','250ul30C3min',S.PERMEABILIZATION,'Zymolyase100T5mg','Sourcespheroplastmixturepluswallfragments; no implicitDNAextraction')
    clean('spheroplast_wash','TwoZymolyasebufferwashes/oneRNasebufferwash')
    op('rna','500ulbuffer+10ulRNasecocktail37C2h',S.DIGESTION,'RNAsecocktail','SourceDNA/RNAcleavageproductsandmatrix')
    op('protein','SDS2percent/50mgChelex/10ul20mgmlPK55C1h',S.DEPROTEINIZATION,'ProteinaseK/SDS/Chelex','SourceDNA/proteinfragments/RNAremnants/resin/reagents')
    for round_number, key in enumerate(('extract', 'extract_again'), 1):
        solvent = g.input(key+'_condition', 'Phenol–chloroform in a phase-lock tube',
                          K.CONDITION)
        aqueous = g.product(key+'_kept', f'Recovered aqueous DNA phase after extraction {round_number}',
                            K.MOLECULAR)
        excluded = g.product(key+'_waste', 'Excluded organic and interphase material', K.WASTE)
        g.react(key, f'Extract and transfer the aqueous phase, round {round_number}', S.EXTRACTION,
                ((x,R.TEMPLATE),(solvent,R.CONDITION)), (aqueous,excluded))
        g.discard(excluded, 'Excluded at aqueous phase transfer; exact carryover open.')
        x = aqueous
    clean('precipitate_dna', 'Recover DNA by ethanol precipitation and resuspend overnight in 40 µL water')
    insert = Construct([Segment('representative yeast DNA duplex', 'XXXX', placeholder=True,
                                note='Local unknown sequence and length; fork-relative ends unassigned')])
    extracted = Scene.duplex(insert.segments, label='Representative recovered yeast DNA interior')
    extracted.note('top', 'Physical termini are omitted. The preparation includes nascent BrdU-bearing '
                   'and unlabelled DNA. BrdU positions are unresolved.')
    kit_input = g.product('kit_input','Source 1.2–1.8 µg recovered genomic DNA',K.MOLECULAR,state=extracted)
    input_remainder = g.product('kit_input_remainder','Any remaining extracted DNA',K.MOLECULAR)
    g.react('allocate_kit_dna','Allocate extracted DNA to library preparation',S.SPLIT,
            ((x,R.TEMPLATE),),(kit_input,input_remainder))
    g.mark_terminal(Terminal(input_remainder.id,Disposition.UNRESOLVED,'Untransferred extracted DNA remains outside this route.'))
    x=kit_input
    repaired = blunt_duplex_scene(insert, label='Representative repaired DNA duplex with unassigned 5′ groups')
    op('repair', 'INFERRED — blunt duplex ends during the shared repair and end-prep reaction',
       S.END_REPAIR, 'Source NEBNext FFPE DNA repair and Ultra II end-prep supplies',
       'Representative repaired duplex during combined end preparation', state=repaired)
    repaired_insert = Construct(x.state.strands['top'].segs)
    tailed = dA_tailed_scene(EndPreparedDuplex(repaired_insert, five_prime_phosphate=None,
                                                  five_prime_phosphates=(None, None)),
                             label='Representative dA-tailed duplex; 5′ chemistry unassigned')
    tailed_product = g.product('tail_product', 'Representative A-tailed DNA after combined end preparation',
                               K.MOLECULAR, state=tailed, inferred=True)
    end_prep_supplies = g.materials['repair_stock']
    g.react('tail', 'INFERRED — add 3′ dA during the same combined end-prep reaction', S.TAILING,
            ((x, R.TEMPLATE), (end_prep_supplies, R.CATALYST)), (tailed_product,), source=METHOD_S1)
    x = tailed_product
    clean('endprep_cleanup', 'Recover the A-tailed DNA from beads into water for ligation')
    g.declare_reviewed_scope(
        ('allocate_kit_dna', 'repair', 'repair_stock', 'tail',
         'endprep_cleanup', 'endprep_cleanup_condition'),
        METHOD_S1,
    )
    g.declare_reviewed_scope(
        ('extract_condition', 'extract', 'extract_again_condition', 'extract_again',
         'precipitate_dna_condition', 'precipitate_dna'),
        'Associated PMC8995386, MNase cleavage and library preparation Methods; selected '
        'DNA recovery through aqueous extraction and ethanol precipitation.',
    )
    # INFERRED SQK-LSK109 AMX DNA strands from ONT's Dorado templates (class b,
    # ref/concepts/ont_adapter_disclosure.md); motor and leader not published.
    donor_view = ont.ligation_adapter_scene(ont.ligation_adapter('SQK-LSK109'), name='AMX', declare_end=False)
    adapter = g.input('adapter','Nanopore Adapter Mix (AMX); DNA strands inferred',K.ADAPTER,state=donor_view,
                      inferred=True,source=METHOD_S1)
    ligase = g.input('ligase', 'NEBNext Quick T4 DNA Ligase', K.CATALYST, source=METHOD_S1)
    ligation_buffer = g.input('ligation_buffer', 'Ligation Buffer (LNB)',
                              K.CONDITION, source=METHOD_S1)
    regional_product = Scene.duplex(repaired_insert.segments, label='Selected adapter-associated genomic DNA interval')
    regional_product.note('top','AMX is associated after ligation; the occupied end and junction remain unassigned.')
    ligated = g.product('ligated','Selected native ligation product region',K.MOLECULAR,
                        state=regional_product,inferred=True,source=METHOD_S1)
    g.react('kit','Ligate AMX to DNA from the first bead eluate',S.LIGATION,
            ((x,R.TEMPLATE),(adapter,R.STRUCTURAL),(ligase,R.CATALYST),
             (ligation_buffer,R.CONDITION)),(ligated,),
            geometry=AdapterLigationGeometry.unavailable(
                'Method S1 assigns the water eluate from the first bead cleanup as the input. '
                'AMX strands and ligating ends and the sealed junction remain open.', x.state, donor_view),
            source=METHOD_S1)
    wash_buffer = g.input('post_ligation_wash_stock', 'Long Fragment Buffer (LFB)',
                          K.MOLECULAR, source=METHOD_S1)
    beads = g.input('post_ligation_beads', 'AMPure XP beads', K.SELECTION,
                    source=METHOD_S1)
    bound = g.product('post_ligation_washed', 'Washed bead-retained ligated DNA',
                      K.MOLECULAR, state=ligated.state)
    wash = g.product('post_ligation_waste', 'Separated supernatant and washes',
                     K.WASTE)
    g.react('post_ligation_wash', 'Retain the ligated DNA on beads through the LFB wash',
            S.CLEANUP, ((ligated, R.TEMPLATE), (beads, R.SELECTION), (wash_buffer, R.STRUCTURAL)),
            (bound, wash), source=METHOD_S1)
    g.discard(wash, 'Separated before recovering the final eluate.')
    elution_buffer = g.input('post_ligation_elution_buffer', 'Kit Elution Buffer',
                             K.MOLECULAR, source=METHOD_S1)
    x = g.product('post_ligation_cleanup_kept', 'Recovered ligated DNA eluate',
                  K.MOLECULAR, state=bound.state)
    pellet = g.product('post_ligation_cleanup_waste', 'Excluded bead pellet',
                       K.WASTE)
    g.react('post_ligation_cleanup', 'Recover ligated DNA from the second bead cleanup',
            S.CLEANUP, ((bound, R.TEMPLATE), (elution_buffer, R.STRUCTURAL)),
            (x, pellet), source=METHOD_S1)
    g.discard(pellet, 'Separated at final eluate transfer.')
    g.declare_reviewed_scope(
        ('adapter', 'ligase', 'ligation_buffer', 'kit', 'post_ligation_wash_stock',
         'post_ligation_beads', 'post_ligation_wash', 'post_ligation_elution_buffer',
         'post_ligation_cleanup'), METHOD_S1,
    )
    qc_aliquot = g.product('library_qc', 'Independent Qubit concentration aliquot', K.QC)
    library_stock = g.product('library_stock', 'Recovered ligated DNA available for sequencing',
                              K.MOLECULAR, state=x.state)
    g.react('qubit_split', 'Separate the Qubit measurement from the retained ligated DNA',
            S.SPLIT, ((x, R.TEMPLATE),), (qc_aliquot, library_stock), source=METHOD_S1)
    g.mark_terminal(Terminal(qc_aliquot.id, Disposition.QC, 'Separate analytical aliquot.'))
    g.declare_reviewed_scope(('qubit_split',), METHOD_S1)
    aliquot = g.product('loading_aliquot', 'Selected ligated DNA for MinION acquisition',
                              K.MOLECULAR, state=library_stock.state)
    remainder = g.product('untransferred_library', 'Any library material outside the loading allocation',
                          K.MOLECULAR, state=library_stock.state)
    g.react('loading', 'Allocate the reported 750 ng–1 µg for MinION loading', S.SPLIT,
            ((library_stock, R.TEMPLATE),), (aliquot, remainder), source=METHOD_S1)
    g.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                             'Untransferred mass and fate are unassigned.'))
    loading_source = METHOD_S1
    sqb = g.input('sequencing_buffer', 'Sequencing Buffer (SQB)', K.CONDITION, source=loading_source)
    lb = g.input('loading_beads', 'Loading Beads (LB), separate from cleanup beads',
                 K.CONDITION, source=loading_source)
    loading_mix = g.product('prepared_loading_mix', 'Retained library in the MinION loading mix',
                            K.MOLECULAR, state=aliquot.state)
    g.react('prepare_loading_mix', 'Combine the selected ligated DNA with loading stocks',
            S.GENERIC, ((aliquot, R.TEMPLATE), (sqb, R.CONDITION), (lb, R.CONDITION)),
            (loading_mix,), changes_molecule=False, source=loading_source)
    flowcell = g.input('minion_flowcell', 'MinION FLO-MIN106 R9 flow cell', K.CONDITION)
    library = g.product('library', 'Native DNA library loaded on the reported MinION flow cell',
                        K.LIBRARY, state=loading_mix.state)
    g.react('load_minion', 'Load the selected native DNA library',
            S.GENERIC, ((loading_mix, R.TEMPLATE), (flowcell, R.CONDITION)),
            (library,), changes_molecule=False)
    g.declare_reviewed_scope((sqb.id, lb.id, 'prepare_loading_mix'), loading_source)
    g.declare_reviewed_scope(('loading', flowcell.id, 'load_minion', library.id),
                             'Associated manuscript PMC8995386, Replicon-seq library preparation, line 144')
    g.sequence(library, SequencingPlan(
        acquired_roles=('Nanopore strand',),
        read_uses={'Nanopore strand': STRAND_USE},
        limitation=READOUT))
    g.add_source_item(SourceItem('pending',DEFERRED,'Selected original sections read; linked-source/whole molecular geometry review incomplete. No accepted absence claim.'))
    return g

def selftest():
    from checks import Check
    c=Check();g=protocol_graph()
    c('MNaseonlyafterpermeabilization',g.steps['cut'].inputs[0].material,'permeabilize_product')
    c('Stopbeforecellpelleting',g.steps['pellet'].inputs[0].material,'quench_product')
    c('RNAcleavagebeforeproteinworkup',g.steps['protein'].inputs[0].material,'rna_product')
    c('Physicalextractionafterproteolysis',g.steps['extract'].inputs[0].material,'protein_product')
    c('End repair uses the allocated recovered DNA',g.steps['repair'].inputs[0].material,'kit_input')
    c('Selected ligation receives recovered A-tailed DNA',g.steps['kit'].inputs[0].material,'endprep_cleanup_kept')
    c('Combined end preparation uses the same repair stock',
      g.steps['tail'].inputs[1].material, g.steps['repair'].inputs[1].material)
    c('Method S1 names Long Fragment Buffer for the post-ligation wash',
      g.materials['post_ligation_wash_stock'].label, 'Long Fragment Buffer (LFB)')
    c('The loading allocation uses the stock retained after Qubit sampling',
      g.steps['loading'].inputs[0].material, 'library_stock')
    c('Selected Nanopore production route is PCR-free',any(step.kind is S.PCR for step in g.steps.values()),False)
    c('Wallhydrolysis is not DNA/RNA nuclease digestion',g.steps['wall'].kind,S.PERMEABILIZATION)
    c('Zymolyase catalyst role explicit',g.steps['wall'].inputs[1].role,R.CATALYST)
    c('Private partial model cannot be publicly promoted',bool(g.publication_problems()),True)
    c.report()
if __name__=='__main__':selftest()


PAGE_FILE = 'replicon-seq.html'


def render_page():
    from seqprimers import read_spec, read_spec_table

    graph = protocol_graph()
    materials = graph.materials
    plan = graph.sequencing['library']
    route = Workflow(MolecularState('Recovered yeast genomic DNA',
                                   tuple(materials['kit_input'].state.rows())), track_graph=False)
    for key, title, caption in (
        ('repair_product', 'INFERRED — make blunt DNA ends', 'The original DNA enters library preparation.'),
        ('tail_product', 'INFERRED — add dA to both 3′ ends', 'End repair and tailing occur in the same source reaction.'),
        ('post_ligation_cleanup_kept', 'Attach AMX and recover the ligated DNA',
         'Method S1 identifies the recovered pre-ligation DNA and the post-ligation cleanup. The native seal remains unresolved.'),
    ):
        route.react(title, materials[key].state.rows(), note=caption)
    return '\n'.join((
        head('Replicon-seq'), '<main class="wrap"><h1>Replicon-seq</h1>',
        '<p><a href="01_replicon-seq.html">Research notes</a></p>',
        '<h2>Sequencing readout</h2>',
        read_spec_table((read_spec('Sequencing output', 'variable', plan.read_uses['Nanopore strand'], 'include'),),
                        'One native DNA strand is read through the pore.'),
        f'<p>The WT-rep1 deposit GSM5825646 / {WT_RUN} records a single variable-length read '
        'per spot on MinION. Both unlabelled and BrdU-bearing molecules enter the library. DNAscent selection '
        'of nascent molecules uses the signal after sequencing. The study names LSK109 and LSK110 '
        'without assigning the selected run to a kit.</p>',
        '<h2>From recovered genomic DNA to the native sequencing library</h2>',
        workflow_panel(route),
        info('Published Method S1 describes combined repair and end preparation. The associated manuscript '
             'describes a separate tailing incubation. The route follows Method S1.'),
        '<details><summary>Published Method S1 workup and loading</summary>',
        workflow_panel(workflow_from_protocol_graph(
            graph, 'library', stop_steps=frozenset({'allocate_kit_dna'}))),
        info(plan.limitation), '</details>',
        f'<details><summary>WT-rep1 archive statistics</summary><p>The '
        f'<a href="{WT_RUN_XML}">archived run</a> stores one variable application read per '
        'spot, with a mean length of 7,910.28 bases.</p></details>',
        '</main>',
    ))
