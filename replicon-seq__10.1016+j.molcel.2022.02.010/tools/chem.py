"""Published selected preparation; private partial molecular model, not a complete audit."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SourceItem,SequencingPlan,Terminal,Disposition
from chemdraw import Construct, Scene, Segment, workflow_from_protocol_graph, workflow_panel
from page import head, info
from endprep import EndPreparedDuplex, blunt_duplex_scene, dA_tailed_scene
from adapter_ligation import AdapterLigationGeometry
from protocol_model import molecule, role

TITLE='Replicon-seq selected Mcm4-MNase/BrdU route'
AUTHORITY='Associated author manuscript PMC8995386 Methods 128–144 and limitations; historical LSK109 Rev AJ pp. 6–10 as a kit reference. Published final version and SI remain open.'
INITIAL='SourceW303-derivedyeastwithMcm4-MNasefusion; selectedreplicationDNAroute, not4thiouracilnascentRNAcontrol'
READOUT='Source SQK-LSK109 or LSK110; 750 ng–1 µg loaded on MinION FLO-MIN106 R9 for more than 48 h. The selected LSK109 reference leaves run-to-kit and junction assignments open. DNAscent BrdU-score filtering is computational, and unlabelled parental DNA co-sequences.'
DEFERRED='Published final version and SI1 document, exact applied LSK109/110 revisions, LSK110 branch and native ligation geometry. Saleh 2021 ChEC cleavage scope remains open.'
LSK109 = 'Oxford Nanopore SQK-LSK109 guide, GDE_9063_v109_revAJ_14Aug2019, pp. 6–10'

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
    kit_input = g.product('kit_input','Source 1.2–1.8 µg recovered genomic DNA',K.MOLECULAR)
    input_remainder = g.product('kit_input_remainder','Any remaining extracted DNA',K.MOLECULAR)
    g.react('allocate_kit_dna','Allocate extracted DNA to library preparation',S.SPLIT,
            ((x,R.TEMPLATE),),(kit_input,input_remainder))
    g.mark_terminal(Terminal(input_remainder.id,Disposition.UNRESOLVED,'Untransferred extracted DNA remains outside this route.'))
    x=kit_input
    insert = Construct([Segment('representative yeast DNA duplex', 'XXXX', placeholder=True,
                                note='Local unknown sequence and length; fork-relative ends unassigned')])
    repaired = blunt_duplex_scene(insert, label='Representative repaired DNA duplex with unassigned 5′ groups')
    op('repair', 'Repair and end-prepare extracted DNA at 20 °C for 10 minutes', S.END_REPAIR,
       'Historical LSK109/110 repair and end-prep supplies; exact stock unassigned',
       'End-prepared DNA preparation', state=repaired)
    repaired_insert = Construct(x.state.strands['top'].segs)
    tailed = dA_tailed_scene(EndPreparedDuplex(repaired_insert, five_prime_phosphate=None,
                                                  five_prime_phosphates=(None, None)),
                             label='Representative dA-tailed duplex; 5′ chemistry unassigned')
    op('tail', 'Add dA to the repaired DNA at room temperature for 30 minutes', S.TAILING,
       'Historical LSK109/110 A-tailing supplies; exact stock unassigned',
       'A-tailed DNA preparation', state=tailed)
    clean('endprep_cleanup', 'Recover the bead-bound A-tailed DNA by elution at 37 °C for 30 minutes')
    g.declare_reviewed_scope(
        ('repair', 'tail', 'endprep_cleanup'),
        'PMC8995386, Replicon-seq library preparation, line 144; the LSK109 reference '
        'locates bead cleanup between A-tailing and AMX ligation.',
    )
    donor_view = molecule('AMX stock', [role('Adapter Mix strands and ends unassigned')])
    adapter = g.input('adapter','LSK109 Adapter Mix (AMX)',K.ADAPTER,state=donor_view,source=LSK109)
    ligase = g.input('ligase', 'LSK109 reference NEBNext Quick T4 DNA Ligase', K.CATALYST, source=LSK109)
    ligation_buffer = g.input('ligation_buffer', 'LSK109 reference Ligation Buffer (LNB)',
                              K.CONDITION, source=LSK109)
    regional_product = Scene.duplex(repaired_insert.segments, label='Selected adapter-associated genomic DNA interval')
    regional_product.note('top','AMX is associated after ligation; the occupied end and junction remain unassigned.')
    ligated = g.product('ligated','Selected LSK109 ligation product region',K.MOLECULAR,
                        state=regional_product,inferred=True,source=LSK109)
    g.react('kit','Ligate AMX in the selected LSK109 reference path',S.LIGATION,
            ((x,R.TEMPLATE),(adapter,R.STRUCTURAL),(ligase,R.CATALYST),
             (ligation_buffer,R.CONDITION)),(ligated,),
            geometry=AdapterLigationGeometry.unavailable(
                'The selected guide reference receives the bead-recovered DNA after the study’s A-tailing step. '
                'AMX strands and ligating ends and the sealed junction remain open.', x.state, donor_view),
            source=LSK109)
    wash_buffer = g.input('post_ligation_wash_stock', 'Kit LFB or SFB; study choice unassigned',
                          K.MOLECULAR, source=LSK109, inferred=True)
    beads = g.input('post_ligation_beads', 'AMPure XP beads', K.SELECTION,
                    source=LSK109, inferred=True)
    bound = g.product('post_ligation_washed', 'Washed bead-retained ligated DNA',
                      K.MOLECULAR, state=ligated.state, inferred=True)
    wash = g.product('post_ligation_waste', 'Separated supernatant and washes',
                     K.WASTE, inferred=True)
    g.react('post_ligation_wash', 'INFERRED LSK109 reference — retain and wash bead-bound DNA',
            S.CLEANUP, ((ligated, R.TEMPLATE), (beads, R.SELECTION), (wash_buffer, R.STRUCTURAL)),
            (bound, wash), source=LSK109)
    g.discard(wash, 'The guide excludes these fractions from the final eluate.')
    elution_buffer = g.input('post_ligation_elution_buffer', 'Kit Elution Buffer',
                             K.MOLECULAR, source=LSK109, inferred=True)
    x = g.product('post_ligation_cleanup_kept', 'Recovered ligated DNA eluate',
                  K.MOLECULAR, state=bound.state, inferred=True)
    pellet = g.product('post_ligation_cleanup_waste', 'Excluded bead pellet',
                       K.WASTE, inferred=True)
    g.react('post_ligation_cleanup', 'INFERRED LSK109 reference — recover ligated DNA from beads',
            S.CLEANUP, ((bound, R.TEMPLATE), (elution_buffer, R.STRUCTURAL)),
            (x, pellet), source=LSK109)
    g.discard(pellet, 'The guide excludes the pellet after final eluate transfer.')
    aliquot = g.product('loading_aliquot', 'Selected ligated DNA for MinION acquisition',
                        K.MOLECULAR, state=x.state)
    remainder = g.product('untransferred_library', 'Any library material outside the loading allocation',
                          K.MOLECULAR, state=x.state)
    g.react('loading', 'Allocate the reported 750 ng–1 µg for MinION loading', S.SPLIT,
            ((x, R.TEMPLATE),), (aliquot, remainder))
    g.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                             'Untransferred mass and fate are unassigned.'))
    loading_source = 'Oxford Nanopore SQK-LSK109 GDE_9063_v109_revAJ_14Aug2019, pp. 12–14'
    sqb = g.input('sequencing_buffer', 'LSK109 reference Sequencing Buffer (SQB)',
                  K.CONDITION, source=loading_source, inferred=True)
    lb = g.input('loading_beads', 'LSK109 reference Loading Beads (LB), separate from cleanup beads',
                 K.CONDITION, source=loading_source, inferred=True)
    loading_mix = g.product('prepared_loading_mix', 'Retained library in the LSK109 reference loading mix',
                            K.MOLECULAR, state=aliquot.state, inferred=True)
    g.react('prepare_loading_mix', 'INFERRED — combine the selected library with reference loading stocks',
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
        read_uses={'Nanopore strand': 'Basecall current traces with Guppy, map reads to the custom '
                                      'yeast reference with Minimap2 and call BrdU using DNAscent v2.'},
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
    c('Selected Nanopore production route is PCR-free',any(step.kind is S.PCR for step in g.steps.values()),False)
    c('Wallhydrolysis is not DNA/RNA nuclease digestion',g.steps['wall'].kind,S.PERMEABILIZATION)
    c('Zymolyase catalyst role explicit',g.steps['wall'].inputs[1].role,R.CATALYST)
    c('Private partial model cannot be publicly promoted',bool(g.publication_problems()),True)
    c.report()
if __name__=='__main__':selftest()


PAGE_FILE = 'replicon-seq.html'


def render_page():
    return '\n'.join((
        head('Replicon-seq'), '<main class="wrap"><h1>Replicon-seq</h1>',
        '<p><a href="01_replicon-seq.html">Research notes</a></p>',
        info('Private library preparation schematic. INFERRED — the shown wash and elution follow the '
             'historical LSK109 guide. The study also reports LSK110 and does not assign individual runs to kits.'),
        workflow_panel(workflow_from_protocol_graph(
            protocol_graph(), 'library', stop_steps=frozenset({'allocate_kit_dna'}))),
        '</main>',
    ))
