"""Circle-damage-seq, published genomic CPD branch and regional library model."""
from copy import deepcopy
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,SequencingPlan,Terminal,Disposition,SourceClaim,SourceDiscrepancy
from chemdraw import (Construct, Scene, Segment, feature, panel, protocol_graph_panels,
                      workflow_from_protocol_graph, workflow_panel)
from endprep import EndPreparedDuplex, dA_tailed_scene
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRGeometry
from circular import CircularizationGeometry
from page import head, info
from protocol_model import Drawing, closed_circle, molecule, role

PAGE_FILE = 'circle-damage-seq.html'
NOTES = '01_circle-damage-seq.html'

TITLE='Circle-damage-seq — selected genomic CPD route'
AUTHORITY='Published Science Advances2021 PMC8324051 main Methods139–185; original PDF p11 adapters inspected. Deaminated branch documented in note, not silently merged.'
INITIAL='Selected 1ug genomic DNA from UVB1000J/m2 fibroblasts, isolated immediately; genomic CPD route'
READOUT=('HiSeq 2500 paired-end 150 bp. Computational 2 × 80 bp clipping and divergent alignment analysis follow acquisition. Exact sequencing primer positions and acquired index-cycle lengths remain open.')

from illumina import NEBNEXT_ARM_READ2,TRUSEQ_READ1

def adapter_sequences():
    # Published right arm deletes one C in the canonical C run; do not silently canonicalize.
    right=TRUSEQ_READ1[:11]+TRUSEQ_READ1[12:]
    t=NEBNEXT_ARM_READ2+'U'+right
    return (t,t[:-1]+'C')

def adapter_orderings():
    return tuple({'sequence':seq,'five_prime':'P','deoxy_u_positions':(seq.index('U'),),'phosphorothioate_after':(len(seq)-2,)} for seq in adapter_sequences())

def adapter_inventory():
    sc=Scene()
    for name,seq in zip(('printed T variant','printed C variant'),adapter_sequences()):
        sc.strand(name,[Segment(name,seq,note='Published internal deoxyU; phosphorothioate bond before final nucleotide; full folding unassembled')],mod5='P')
    return sc

def adapter_end_geometry(substrate):
    left, right = adapter_sequences()[0].split("U")
    ready = deepcopy(substrate)
    substrate_end = next(end for end in ready.overhangs if end.strand == 'top')
    ready.anneal('printed T-ended adapter',
                 [Segment('printed 5′ adapter flank', left),
                  Segment('source inner deoxyuridine', 'U'),
                  Segment('printed 3′ adapter flank before terminal dT', right[:-1]),
                  Segment('adapter dT', right[-1], note='Source phosphorothioate bond before dT')],
                 to=substrate_end.strand, pair=('adapter dT', substrate_end.first), mod5='P')
    donor_end = ready.ligation_end('printed T-ended adapter', 'adapter dT',
                                   kind='cohesive', polarity='3-prime')
    return AdapterLigationGeometry.known(
        'cohesive', ready, adapter_inventory(),
        contact_pairs=((donor_end, substrate_end),),
        statement='The Methods print both terminal variants. The local view pairs '
                  'one dA overhang of the retained duplex with the printed T variant. The C variant '
                  'remains in the input inventory with pairing and fate open.',
    )


def duplex_region(label, *regions):
    """Show one selected molecule while leaving the native insert symbolic."""
    return Scene.duplex([role(region) for region in regions], label=label,
                        unpaired=tuple(region + "'" for region in regions))


def circular_region():
    first = closed_circle("Lesion-bearing strand", (role("genomic interval"), role("CPD")))
    second = closed_circle("Complementary strand", (role("complementary genomic interval"),))
    return Drawing((*first.rows(), *second.rows()))


def conditional_adapter_product(geometry):
    """Show one possible seal to the 5′-phosphorylated T-variant adapter."""
    ready = geometry.scenes[0]
    donor, recipient = geometry.contact_pairs[0]
    insert_end = ready.strands[recipient.strand].segs
    adapter_parts = ready.strands[donor.strand].segs
    sealed = Scene()
    sealed.strand("selected strand", [*insert_end, *adapter_parts],
                  label="INFERRED — one conditional 3′ dA-to-adapter 5′ seal")
    sealed.junction("selected strand", recipient.first, adapter_parts[0].name,
                    text="Conditional dA–adapter 5′ seal")
    return sealed


def opened_adapter_region(ligated):
    """Carry the selected junction through removal of the adapter deoxyuridine."""
    *retained, dU, right_arm, terminal = ligated.strands["selected strand"].segs
    if dU.top != "U":
        raise ValueError("the USER reference requires the printed internal deoxyuridine")
    scene = Scene()
    scene.strand("retained region", retained,
                 label="INFERRED — conditional insert seal with printed left flank")
    scene.junction("retained region", retained[-2].name, retained[-1].name,
                   text="Conditional retained dA–adapter seal")
    scene.strand("right flank", [right_arm, terminal],
                 label="Printed right flank of the excised dU, T variant")
    scene.note("right flank", "Occupied arm pairing and C-ended product remain open.")
    return scene


def indexed_region():
    scene = Scene()
    scene.strand("indexed product", [
        role("i5-side flow-cell arm"),
        Segment("i5 sample index", "[i5]", placeholder=True,
                feature=feature("circle_damage_i5", "sample_index", "unknown")),
        role("adaptor-derived end"),
        role("lesion-opened genomic DNA"),
        role("opposite adaptor-derived end"),
        Segment("i7 sample index", "[i7]", placeholder=True,
                feature=feature("circle_damage_i7", "sample_index", "unknown")),
        role("i7-side flow-cell arm"),
    ], label="Regional indexed sequencing strand")
    return scene


def protocol_graph():
    g=ProtocolGraph(TITLE,authority=AUTHORITY,representation='published_instance')
    x=g.input('input',INITIAL,K.MOLECULAR,primary=True,
              state=duplex_region("Genomic DNA", "genomic DNA including CPD sites"))
    def op(key,label,kind,reagent,product,oligos=(),*,state=None,geometry=None):
        nonlocal x
        enzyme=kind in {S.DIGESTION,S.END_REPAIR,S.EXTENSION,S.TAILING,S.CIRCULARIZATION,S.LIGATION,S.PCR,S.DEPROTEINIZATION,S.CHEMICAL_CONVERSION}
        c=g.input(key+'_stock',reagent,K.CATALYST if enzyme else K.CONDITION)
        inputs=[(x,R.TEMPLATE),(c,R.CATALYST if enzyme else R.CONDITION)]
        for i,a in enumerate(oligos):
            o=g.input(key+'_oligo_'+str(i),a,K.OLIGO,state=adapter_inventory() if key=='adapter' else None,chemical_state=adapter_orderings() if key=='adapter' else None);inputs.append((o,R.STRUCTURAL))
        kw={}
        if kind==S.CIRCULARIZATION:
            kw['geometry'] = CircularizationGeometry.known(
                'double-strand intramolecular ligation',
                statement='The CPD workflow closes blunt, end-repaired double-stranded '
                          'fragments with T4 DNA ligase before linear-DNA digestion. '
                          'Genomic endpoints and molecule-specific closure remain open.',
            )
        if geometry is not None:kw['geometry']=geometry
        y=g.product(key+'_product',product,K.MOLECULAR,state=state);g.react(key,label,kind,inputs,(y,),**kw);x=y
    def clean(key,label):
        nonlocal x
        c=g.input(key+'_condition',label,K.CONDITION);y=g.product(key+'_kept','Physical source recovered preparation; carryover and recovery unquantified',K.MOLECULAR,state=x.state);w=g.product(key+'_waste','Actual source physically separated fractions',K.WASTE)
        g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(c,R.CONDITION)),(y,w));g.discard(w,'Physical workup, not a perfect molecular specificity assertion.');x=y
    def qc(key,label):
        nonlocal x
        y=g.product(key+'_retained','Production preparation retained after independent analytical allocation',K.MOLECULAR,state=x.state);q=g.product(key+'_assay',label,K.QC);g.react(key,label,S.SPLIT,((x,R.TEMPLATE),),(y,q));g.mark_terminal(Terminal(q.id,Disposition.QC,'Analytical aliquot; not returned to production.'));x=y
    op('shear','CovarisE220 4C to300–400bp',S.FRAGMENTATION,'Source sonication','Genomic fragments, lesions and unfragmented DNA',
       state=duplex_region('Selected sheared fragment', 'symbolic genomic DNA'))
    clean('shear_clean','DCC5 cleanup/elute42ul')
    op('repair','End repair produces blunt DNA ends',S.END_REPAIR,'RNaseH2U/T4DNApolymerase3U/T4PNK10U/dNTPs/T4ligasebuffer','End-repair mixture including repaired/unprocessed DNA and RNA fragments',
       state=duplex_region('Blunt end-repaired fragment', 'symbolic genomic DNA'))
    clean('repair_clean','DCC5 elute100ul')
    qc('dna_quant','Source NanoDrop concentration assay; allocation unspecified')
    op('circle','Joining the blunt ends closes the DNA circle',S.CIRCULARIZATION,'T4ligase1600U','Circularized dsDNA and residual linear/unclosed DNA; exact distribution unassigned',
       state=circular_region())
    clean('circle_clean','DCC5 elute42ul')
    op('linear_digest','DNase reduces the residual linear DNA',S.DIGESTION,'PlasmidSafeATPDependentDNase20U','Source circle-enriched mixture plus linear cleavage products; no perfect digestion asserted',
       state=circular_region())
    clean('linear_clean','1.8xAMPure90ul/elute35ul')
    pdg = g.input('lesion_open_stock', 'T4-PDG, 10 U', K.CATALYST)
    ape1 = g.input('lesion_ape1', 'APE1, 10 U, in the same incision reaction', K.CATALYST)
    incision_buffer = g.input('lesion_open_conditions', 'Source NEBuffer 4 and BSA, 37 °C for 20 minutes',
                              K.CONDITION)
    opposite = closed_circle('Complementary strand before S1 cleavage',
                             (role('complementary genomic interval'),))
    pdg_stage = molecule('Selected lesion strand after T4-PDG incision',
                         (role('genomic DNA'), role('incised site with remaining dimerized bases')))
    nicked = g.product('pdg_incised', 'Selected T4-PDG-incised class in the shared reaction',
                       K.MOLECULAR, state=Drawing(tuple(pdg_stage.rows() + opposite.rows())))
    g.react('pdg_incision', 'Incise at the CPD with T4-PDG', S.DIGESTION,
            ((x, R.TEMPLATE), (pdg, R.CATALYST), (incision_buffer, R.CONDITION)), (nicked,))
    ape_stage = molecule('Selected lesion strand after APE1 incision',
                         (role('genomic DNA'), role('processed incision boundary')))
    opened = g.product('lesion_open_product', 'Locally incised circles and companion DNA',
                       K.MOLECULAR, state=Drawing(tuple(ape_stage.rows() + opposite.rows())))
    g.react('lesion_open', 'Incise the 5′ side of the lesion site with APE1 in the same reaction',
            S.DIGESTION, ((nicked, R.TEMPLATE), (ape1, R.CATALYST),
                          (incision_buffer, R.CONDITION)), (opened,))
    x = opened
    clean('open_clean','1.8xAMPure72ul/elute25ul')
    photorepaired = molecule('Photorepaired incised strand',
                             (role('photorepaired DNA'), role('incision retained')))
    op('photorepair', 'Photorepair the lesion while the incision remains',
       S.CHEMICAL_CONVERSION,
       'E. coli phrB photolyase 0.75 µg; 50 µL, UVA 365 nm at 15 cm for 90 min at room temperature',
       'Source photolyase repair mixture; no quantitative lesion-removal guarantee',
       state=Drawing(tuple(photorepaired.rows() + opposite.rows())))
    clean('photo_clean','1.8xAMPure90ul/elute32ul')
    linearized = duplex_region('Selected duplex opened by opposite-strand cleavage',
                                'lesion-opened genomic DNA')
    residual = molecule('Other DNA carried into the quench',
                        (role('possible uncut circles, nicked molecules and fragments'),))
    op('s1','S1 converts the gap into a double-strand break',S.DIGESTION,'S1nuclease5U','Source gap-cleaved DNA plus fragments and remaining substrates',
       state=Drawing(tuple(linearized.rows() + residual.rows())))
    op('quench','EDTA/Tris then70C10min',S.QUENCHING,'2ul0.5MEDTA/1ul1MTrispH8','Quenched cleavage mixture',state=x.state)
    clean('s1_clean','Source1.8xAMPure72ul/elute48ul; stated volume retained without reinterpretation')
    insert = Construct(linearized.strands['top'].segs)
    tailed = dA_tailed_scene(EndPreparedDuplex(insert, five_prime_phosphate=False),
                             label='Selected dA-tailed lesion-opened duplex')
    op('atail', 'Add dA to the double-strand cleaved DNA', S.TAILING,
       'Klenow exo-minus, dATP and NEBNext buffer; 37 °C for 30 min then 70 °C for 30 min',
       'Source dA-tailed DNA mixture', state=tailed)
    geometry = adapter_end_geometry(x.state)
    op('adapter','INFERRED local product — 20C15min; source states93ul although listed55+30+1+3=89ul',S.LIGATION,'UltraIILigationMasterMix30ul/Enhancer1ul', 'Adapter-ligated and unligated DNA mixture; source T/C adapter alternatives not resolved into one perfect junction',('Source1.5uM adapter3ul: both printed5P/deoxyU/terminalPS T-or-C inventories in note',),
       state=conditional_adapter_product(geometry), geometry=geometry)
    op('user','INFERRED regional product — USER opens the adapter at dU',S.DIGESTION,'USERenzyme','Source deoxyU-cleaved adapter mixture including cleavage fragments and unprocessed substrates',
       state=opened_adapter_region(x.state))
    clean('adapter_clean', 'Clean up the USER-treated library with 96 µl (1×) AMPure XP')
    size_beads = g.input('size_condition', '0.5× AMPure XP size selection for the 300–1000 bp class',
                         K.SELECTION)
    selected = g.product('size_kept', 'Selected 300–1000 bp library fraction, eluted in 25 µl Tris-HCl',
                         K.MOLECULAR, state=x.state)
    excluded = g.product('size_excluded', 'Other fractions from the bead size selection', K.WASTE)
    g.react('size', 'Select the 300–1000 bp library class and elute', S.SELECTION,
            ((x, R.TEMPLATE), (size_beads, R.SELECTION)), (selected, excluded),
            changes_molecule=False)
    g.discard(excluded, 'Outside the selected fraction. Bead/supernatant transfer details and selection efficiency remain open.')
    pcr_source = 'Published PMC8324051, Library amplification and sequencing, line 169'
    mix = g.input('pcr_stock', '25 µl of NEBNext Ultra II Q5 Master Mix (2×)',
                  K.MOLECULAR, source=pcr_source)
    polymerase = g.product('pcr_enzyme', 'Polymerase from the supplied Q5 mix', K.CATALYST)
    components = g.product('pcr_components', 'Other components of the same Q5 mix', K.MOLECULAR)
    g.react('pcr_mix_inventory', 'Identify co-present Q5 master mix contributions',
            S.GENERIC, ((mix, R.TEMPLATE),), (polymerase, components),
            changes_molecule=False, source=pcr_source)
    forward = g.input('pcr_oligo_0', '2.5 µl NEBNext i5 primer; native order unresolved',
                      K.OLIGO, source=pcr_source)
    reverse = g.input('pcr_oligo_1', '2.5 µl NEBNext i7 primer; native order unresolved',
                      K.OLIGO, source=pcr_source)
    program = g.input('pcr_program', 'Source 12-cycle PCR program and final extension',
                      K.CONDITION, source=pcr_source)
    x = g.product('pcr_product', 'Source amplified library mixture',
                  K.MOLECULAR, state=indexed_region())
    g.react('pcr', 'Amplify the selected USER-treated library with i5 and i7 primers',
            S.PCR, ((selected, R.TEMPLATE), (forward, R.STRUCTURAL), (reverse, R.STRUCTURAL),
                    (polymerase, R.CATALYST), (components, R.STRUCTURAL), (program, R.CONDITION)),
            (x,), geometry=PCRGeometry.unavailable(
                selected.state, reason='The i5/i7 primer classes are reported. The exact oligo set '
                                       'and occupied sites on the selected eluate remain open.'),
            source=pcr_source)
    clean('pcr_clean','1xAMPure50ul/elute20ul')
    qc('qubit','SourceQubit3QC')
    qc('bioanalyzer','SourceBioanalyzerQC')
    qc('kapa','SourceKAPAlibraryquantificationQC')
    library=g.product('library','Source sequencing preparation; exact full-library geometry remains unassembled',K.LIBRARY,state=x.state)
    g.react('loading','Physical source loading preparation',S.GENERIC,((x,R.TEMPLATE),),(library,),changes_molecule=False)
    mate_use = 'Clip to 80 bases before divergent-pair alignment.'
    g.sequence(library, SequencingPlan(
        acquired_roles=('Read 1', 'Read 2'),
        read_lengths={'Read 1': 150, 'Read 2': 150},
        read_uses={'Read 1': mate_use, 'Read 2': mate_use},
        limitation=READOUT,
    ))
    g.declare_reviewed_scope((
        'input', 'shear_stock', 'shear', 'shear_clean_condition', 'shear_clean',
        'repair_stock', 'repair', 'repair_clean_condition', 'repair_clean', 'dna_quant',
        'circle_stock', 'circle', 'circle_clean_condition', 'circle_clean',
        'linear_digest_stock', 'linear_digest', 'linear_clean_condition', 'linear_clean',
        'lesion_open_stock', 'lesion_ape1', 'lesion_open_conditions', 'pdg_incision', 'lesion_open', 'open_clean_condition', 'open_clean',
        'photorepair_stock', 'photorepair', 'photo_clean_condition', 'photo_clean',
        's1_stock', 's1', 'quench_stock', 'quench', 's1_clean_condition', 's1_clean',
        'atail_stock', 'atail', 'adapter_stock', 'adapter_oligo_0', 'adapter',
        'user_stock', 'user', 'adapter_clean_condition', 'adapter_clean', 'size_condition', 'size',
        'pcr_stock', 'pcr_mix_inventory', 'pcr_oligo_0', 'pcr_oligo_1', 'pcr_program', 'pcr',
        'pcr_clean_condition', 'pcr_clean', 'qubit', 'bioanalyzer', 'kapa', 'loading', 'library',
    ), AUTHORITY)
    g.annotate(SourceDiscrepancy(
        'adapter', 'Published ligation total differs from its listed additions',
        (SourceClaim('Published Methods, Adapter ligation', '93 µL total'),
         SourceClaim('Same paragraph, listed components', '55 + 30 + 1 + 3 = 89 µL')),
        'Show the listed inputs and retain the stated total separately.',
        'Both values occur in the same published paragraph.',
        'The remaining 4 µL is unassigned.',
    ))
    g.annotate(SourceDiscrepancy(
        'pcr', 'Published PCR total differs from its listed additions',
        (SourceClaim('Published Methods, Library amplification and sequencing', '50 µL total'),
         SourceClaim('Same paragraph, listed components', '25 + 25 + 2.5 + 2.5 = 55 µL')),
        'Show the listed inputs and retain the stated total separately.',
        'Both values occur in the same published paragraph.',
        'The intended input or total volume remains open.',
    ))
    return g.require_publishable()


def render_page():
    import seqprimers as sp
    from protocol_graph import AnnotationSlot
    from protocol_views import render_annotations

    graph = protocol_graph().require_publishable()
    plan = graph.sequencing["library"]
    return "\n".join((
        head(TITLE), '<main class="wrap" data-protocol-complete="true">', f'<h1>{TITLE}</h1>',
        f'<p class="research-notes"><a href="{NOTES}">Research notes</a></p>',
        info('<a href="https://doi.org/10.1126/sciadv.abi6508">Jin et al., Science Advances (2021)</a>. '
             'Selected human genomic CPD route.'),
        '<h2 id="sequencing-readout">Read layout</h2>',
        '<p><strong>Read 1 and Read 2</strong> map outward from the lesion-derived break. '
        'The one-base gap between aligned mates places the candidate 5′ pyrimidine of the dimer '
        'on the reference. The library carries i5 and i7 sample indexes. Exact primer '
        'geometry and index acquisition remain open.</p>',
        panel(graph.materials["library"].state.rows(),
              caption="INFERRED — regional indexed library; exact adapter, index and primer geometry remains open"),
        '<h2>From circularized human DNA to a library of lesion-derived ends</h2>',
        info("The workflow closes end-repaired DNA and removes linear material. "
             "After CPD-directed incision and photorepair, S1 creates a ligatable double-strand "
             "break at the opened site. The selected DNA acquires sequencing adapters and "
             "sample indexes. The dA:dT contact uses the T-ended adapter; the C-ended "
             "variant remains documented in the input."),
        workflow_panel(workflow_from_protocol_graph(
            graph, "pcr_product", stop_steps=frozenset({"shear_clean"}),
            omit_unchanged=frozenset({"repair_clean", "dna_quant", "circle_clean", "linear_clean",
                                      "open_clean", "photo_clean", "quench", "s1_clean", "adapter_clean"})),
            caption="From sheared DNA through lesion-derived break formation to indexed PCR"),
        info("The paper gives totals for adapter ligation and PCR that differ from "
             "the sums of their stated additions."),
        '<details><summary>Published ligation and PCR volume discrepancies</summary>',
        render_annotations(graph, AnnotationSlot.INTRO),
        '</details>',
        '<details><summary>Read settings and lesion-calling limits</summary>',
        sp.read_spec_table(
            [sp.read_spec(role, plan.read_lengths[role],
                          "Genomic mate. " + plan.read_uses[role], "include")
             for role in plan.acquired_roles],
            plan.limitation), '</details>',
        '<details><summary>Full lesion preparation, library recovery and material outcomes</summary>',
        protocol_graph_panels(graph, collapse_precursors=True), '</details>',
        '</main>',
    ))


def selftest():
    from checks import Check
    c=Check();g=protocol_graph()
    c('CPD opening before photolyase',g.steps['photorepair'].inputs[0].material,'open_clean_kept')
    c('S1 follows photorepair cleanup',g.steps['s1'].inputs[0].material,'photo_clean_kept')
    c('Chemical USER follows adapter ligation',g.steps['user'].inputs[0].material,'adapter_product')
    c('PCR follows size selection',g.steps['pcr'].inputs[0].material,'size_kept')
    c('Diagnostic QC remains separate',g.terminals['kapa_assay'].disposition,Disposition.QC)
    c('Printed T adapter transcription',adapter_sequences()[0],'GATCGGAAGAGCACACGTCTGAACTCCAGTCUACACTCTTTCCTACACGACGCTCTTCCGATCT')
    c('Printed C adapter alternative retained',adapter_sequences()[1][-1],'C')
    c('Internal DNA uracil retained',adapter_sequences()[0].count('U'),1)
    c('Public page has a source-covered sequencing endpoint',g.publishable,True)
    c.report()
if __name__=='__main__':selftest()
