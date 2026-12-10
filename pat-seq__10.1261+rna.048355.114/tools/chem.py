"""Protocol-owned source-qualified partial chemistry. No public schematic endpoint."""
from copy import deepcopy
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'lib'))
from protocol_model import role
from chemdraw import Construct, MolecularState, Scene, Segment, Workflow, feature, revcomp
import seqprimers as sp
from illumina import P7, TRUSEQ_READ2
from protocol_graph import (AnnotationSlot, DepositedReadLayout, DetailView, Disposition,
                            InputRole as R, MaterialKind as K, ProtocolGraph, SequencingPlan,
                            SourceItem, StepKind as S, Terminal)
from protocol_views import render_annotations
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from adapter_ligation import AdapterLigationGeometry

def scene(name, text):
    sc = Scene(); sc.strand(name, [Segment(name, text, placeholder=True)]); return sc

def oligo(g, key, name, bases, **mods):
    sc = Scene()
    sc.strand(key, [Segment(key, bases, placeholder=bool(set(bases)-set('ACGTU')))], **mods)
    return g.input(key, name, K.OLIGO, state=sc)

def op(g, key, x, label, kind=S.MAGIC, *, reagent='Source mixture; internal chemistry unassembled', product=None, structural=(), state=None):
    catalyst = kind in {S.DIGESTION, S.END_REPAIR, S.EXTENSION, S.TAILING, S.REVERSE_TRANSCRIPTION, S.DEPHOSPHORYLATION, S.PHOSPHORYLATION}
    stock = g.input(key + '_reagent', reagent, K.CATALYST if catalyst else K.CONDITION)
    inputs = [(x, R.TEMPLATE), (stock, R.CATALYST if catalyst else R.CONDITION)]
    inputs.extend((a, R.STRUCTURAL) for a in structural)
    kwargs = {}
    if kind == S.MAGIC:
        kwargs['reason'] = 'Source operation established; exact molecular transition/kit internals unassembled. No accepted absence claim.'
    if kind == S.REVERSE_TRANSCRIPTION and not structural:
        inputs.append((g.input(key + '_primer', 'Source RT primer; geometry unassembled', K.OLIGO, state=scene(key + '_primer', '[source RT primer]')), R.STRUCTURAL))
    y = g.product(key + '_product', product or label + '; physical companions retained until separation', K.MOLECULAR, state=state)
    g.react(key, label, kind, inputs, (y,), **kwargs); return y

def clean(g, key, x, label, *, recovered_state=None):
    condition = g.input(key + '_condition', label, K.CONDITION)
    kept = g.product(key + '_kept', 'Source physically recovered fraction; carryover/yield unquantified', K.MOLECULAR, state=recovered_state)
    waste = g.product(key + '_waste', 'Actual separated cleanup fractions; no perfect classification assumed', K.WASTE)
    g.react(key, label, S.CLEANUP, ((x, R.TEMPLATE), (condition, R.CONDITION)), (kept, waste))
    g.discard(waste, 'Actual physical separation rather than computational removal.'); return kept


SOURCE = 'Published PMC4509939 Results70/Methods130–134; published SuppMethods steps1–7/reagent list. Selected detailed SI route; main differences explicit in note.'
END_EXTEND = 'CAGACGTGTGCTCTTCCGATCTTTTTTTTTTTTTTTTTT'
SPLINT_A_DNA = 'CCCTACACGACGCTCTTCCG'
SPLINT_A_RNA_AS_WRITTEN = 'ATCT'
SPLINT_B = 'NNNNAGATCGGAAGAGCGTCGTGTAGGG'
UNIVERSAL = 'AATGATACGGCGACCACCGAGATCTACACTCTTTCCCTACACGACGCTCTTCCG'
ARCHIVE = DepositedReadLayout('SRR1054315', (('Read 1', 101),),
                              'https://www.ncbi.nlm.nih.gov/sra/SRR1054315')

def scriptseq_index_primer():
    """Common order from Epicentre Lit. 312 (8/2012), §3.B."""
    sc = Scene()
    sc.strand('index primer', [
        Segment('P7 arm', P7),
        Segment('unassigned six-base index', 'N' * 6, placeholder=True,
                feature=feature('pat.sample', 'sample_index', 'unknown'),
                note='The manufacturer defines this tract as the reverse complement of the acquired index.'),
        Segment('common ScriptSeq PCR arm', TRUSEQ_READ2),
    ])
    return sc


def conditional_index_extension(founder):
    """Check the index-primer extension on a conditional first copy."""
    first, = founder.bindings()
    index = Construct(scriptseq_index_primer().strands['index primer'].segs)
    width = max(n for n in range(1, len(TRUSEQ_READ2) + 1)
                if END_EXTEND.startswith(TRUSEQ_READ2[-n:]))
    second = PrimerExtension(first.product(), index, width,
                             'Conditional copying through the Bio-EE interval.')
    return second

def splint_a():
    sc=Scene();sc.strand('splint_a',[Segment('DNA arm',SPLINT_A_DNA),Segment('Source ribonucleotide block',SPLINT_A_RNA_AS_WRITTEN,note='Source (rA)(rT)(rC)(rT) retained literally; rT not silently changed to rU')]);return sc

def splint_scene():
    # This establishes only complementary base letters, not the uncertain rT identity.
    if SPLINT_B != 'NNNN'+revcomp(SPLINT_A_DNA+SPLINT_A_RNA_AS_WRITTEN):
        raise ValueError('Published full splint B must complement the full declared A arm')
    sc=splint_a()
    sc.anneal('splint_b',[Segment('Source degenerate overhang','NNNN',placeholder=True),Segment('Pairs to source RNA block',revcomp(SPLINT_A_RNA_AS_WRITTEN)),Segment('Pairs to DNA arm',revcomp(SPLINT_A_DNA))],to='splint_a',pair=('Pairs to DNA arm','DNA arm'),unpaired=('Source degenerate overhang',))
    sc.ligation_end('splint_a', 'Source ribonucleotide block', kind='splinted',
                    polarity='3-prime', text='Splint A 3′ hydroxyl supplies the join')
    return sc


def rna_terminus():
    return [
        Segment("variable first four RNA bases", "NNNN", placeholder=True),
        Segment("remaining fragment toward poly(A)", "X" * 24, placeholder=True),
    ]


def phosphorylated_fragment():
    sc = Scene()
    sc.strand("fragment", rna_terminus(), mod5="p",
              label="5′ end of a fragment retained on the Bio-EE matrix")
    sc.ligation_end("fragment", "variable first four RNA bases", kind="splinted",
                    polarity="5-prime", owner="substrate",
                    text="RNA 5′ phosphate supplies the join")
    return sc


def ligated_fragment(*, splint_retained):
    sc = Scene()
    sc.strand("linked RNA", [*splint_a().strands["splint_a"].segs, *rna_terminus()],
              label="representative Splint A–RNA fragment")
    if splint_retained:
        sc.anneal("splint B", [
            Segment("degenerate access window", "NNNN", placeholder=True, inferred=True),
            Segment("Splint A complement", SPLINT_B[4:]),
        ], to="linked RNA", pair=("degenerate access window", "variable first four RNA bases"),
            label="noncovalent splint B; matched member and RNA bases unassigned")
    sc.junction("linked RNA", "Source ribonucleotide block", "variable first four RNA bases",
                "Splint A 3′ to RNA 5′ seal")
    sc.note("linked RNA", "The RNA 3′ end remains on the separate Bio-EE matrix beyond this view.")
    return sc


def bio_ee_scene(*, extended=False, paired=True):
    """Selected poly(A) register and local RNA-to-DNA extension."""
    handle = END_EXTEND.rstrip('T')
    dts = END_EXTEND[len(handle):]
    rna = [
        Segment('RNA body and any earlier tail bases', '[variable RNA]', placeholder=True),
        Segment('selected terminal RNA poly(A) window', 'A' * len(dts), inferred=True),
    ]
    if extended:
        rna.append(Segment('new DNA tag copied from the Bio-EE handle', revcomp(handle), inferred=True))
    template = [Segment('Bio-EE 5′ DNA handle', handle), Segment('Bio-EE dT tract', dts)]
    sc = Scene()
    sc.strand('RNA', rna, label='INFERRED — representative tail register')
    if paired:
        sc.anneal('Bio-EE', template, to='RNA',
                  pair=(template[-1].name, rna[1].name), mod5='biotin',
                  label='Separate 5′-biotinylated DNA template')
    else:
        sc.strand('Bio-EE', template, mod5='biotin', label='Independent DNA template after heating')
    if extended:
        sc.junction('RNA', rna[1].name, rna[2].name, 'RNA 3′ end extended with DNA')
    return sc


def protocol_graph():
    g=ProtocolGraph('PAT-seq — selected published supplementary workflow',authority=SOURCE,representation='published_instance')
    x=g.input('total_rna','Source1ug total yeastRNA; target and other RNAs retained',K.MOLECULAR,primary=True)
    ee=g.input('end_extend','Published5primeBio end-extend DNA; template then bead-bound RT primer, not a covalent RNA-biotin tag',K.OLIGO,state=(lambda sc:(sc.strand('ee',[Segment('Published Bio-EE DNA',END_EXTEND)],mod5="biotin"),sc)[1])(Scene()))
    annealed = g.product('bio_ee_annealed', 'Representative Bio-EE contact at a free RNA 3′ end',
                         K.MOLECULAR, state=bio_ee_scene(), inferred=True)
    g.react('anneal_bio_ee', 'INFERRED — align the RNA 3′ poly(A) terminus with Bio-EE',
            S.HYBRIDIZATION, ((x,R.TEMPLATE),(ee,R.STRUCTURAL)), (annealed,))
    end_extension_source = 'Published Supplemental Methods Step 1, Poly(A)-tail extension'
    klenow = g.input('extend_reagent', 'Source Klenow exo− enzyme added at 37 °C',
                     K.CATALYST, source=end_extension_source)
    dntps = g.input('extend_dntps', 'Source dNTPs for copying the Bio-EE DNA handle',
                    K.MOLECULAR, source=end_extension_source)
    buffer = g.input('extend_buffer', 'SSIII buffer, DTT and RNaseOUT in the prepared mixture',
                     K.CONDITION, source=end_extension_source)
    x = g.product('extend_product', 'RNA–DNA chimeras, separate Bio-EE templates and possible unextended material',
                  K.MOLECULAR, state=bio_ee_scene(extended=True))
    g.react('extend', 'INFERRED — Klenow extends the RNA 3′ end with DNA',
            S.EXTENSION, ((annealed, R.TEMPLATE), (klenow, R.CATALYST),
                          (dntps, R.STRUCTURAL), (buffer, R.CONDITION)),
            (x,), source=end_extension_source)
    x=op(g,'inactivate_klenow',x,'Heat at 80°C before limited RNA digestion',
         S.THERMAL_TREATMENT,reagent='Source 80°C hold and digest-buffer addition',
         state=bio_ee_scene(extended=True,paired=False),
         product='Tagged RNA and separate Bio-EE after denaturation; carryover unassigned')
    x=op(g,'digest',x,'SI RNaseT1 dilution1:1000 digestion on ice2min; main says1min',S.DIGESTION,reagent='Source RNaseT1/digestbuffer',product='PhysicalRNAfragments plus retainedDNA/polyAtails; no guaranteed perfectpolyAselection')
    digestion_workup = 'Published Supplemental Methods Step 2, RNase T1 workup before bead capture'
    solvent = g.input('digest_stop_phenol', 'Acid phenol/chloroform added immediately',
                      K.CONDITION, source=digestion_workup)
    quenched = g.product('digest_stopped', 'Quenched digest before phase separation', K.MOLECULAR)
    g.react('stop_digest', 'Stop RNase T1 digestion with acid phenol/chloroform', S.QUENCHING,
            ((x,R.TEMPLATE),(solvent,R.CONDITION)),(quenched,),changes_molecule=False,
            source=digestion_workup)
    aqueous = clean(g,'phenol',quenched,'Retain the aqueous RNA fraction after the acid extraction')
    x = clean(g,'extract_chloroform',aqueous,
              'Extract again with chloroform and recover the upper phase for capture')
    g.declare_reviewed_scope((solvent.id,'stop_digest','phenol_condition','phenol',
                              'extract_chloroform_condition','extract_chloroform'),digestion_workup)
    beads=g.input('beads','Streptavidinmagneticbeads',K.SELECTION)
    bound=g.product('bound','Biotin-DNA associatedRNA/otherboundmaterial',K.MOLECULAR,
                    state=bio_ee_scene(extended=True));w=g.product('capture_unbound','Actualunboundphysicalfraction',K.WASTE)
    g.react('capture','DNA:RNAduplexcapture15min37C then magneticseparation',S.AFFINITY_CAPTURE,((x,R.TEMPLATE),(beads,R.SELECTION)),(bound,w));g.discard(w,'Physicalunboundfraction;not computationalfilter')
    x=clean(g,'capture_wash',bound,'Source55C dilutedSSIIIbuffer wash and37C ligasebufferwash')
    pnk_source = 'Published Supplemental Methods Step 3, 5′ phosphorylation'
    pnk_stock = g.input('pnk_stock', 'Source PNK master mix in ATP-containing ligase buffer',
                        K.MOLECULAR, source=pnk_source)
    pnk = g.product('pnk_reagent', 'T4 PNK contribution in the master mix', K.CATALYST)
    atp = g.product('pnk_atp', 'ATP contribution in the same ligase buffer', K.MOLECULAR)
    conditions = g.product('pnk_buffer', 'Other conditions from the same buffer stock', K.CONDITION)
    g.react('pnk_inventory', 'Identify the contributors in the single PNK master mix',
            S.GENERIC, ((pnk_stock, R.TEMPLATE),), (pnk, atp, conditions),
            changes_molecule=False, source=pnk_source)
    phosphorylated = g.product("pnk_product", "Bead-associated RNA fragments with ligatable 5′ phosphate",
                               K.MOLECULAR, state=phosphorylated_fragment())
    g.react("pnk", "Phosphorylate the RNA 5′ ends at 37 °C",
            S.PHOSPHORYLATION, ((x, R.TEMPLATE), (pnk, R.CATALYST),
                                (atp, R.STRUCTURAL), (conditions, R.CONDITION)),
            (phosphorylated,), source=pnk_source)
    stopped = op(g, 'pnk_stop', phosphorylated, 'Heat-inactivate PNK before washing the beads',
                 S.THERMAL_TREATMENT, reagent='Source 70 °C hold followed by slow cooling',
                 state=phosphorylated.state)
    x = clean(g, "pnk_wash", stopped, "Wash beads after PNK",
              recovered_state=phosphorylated.state)
    a = g.input("splint_a", "Published mixed DNA/RNA Splint A; source rT retained",
                K.ADAPTER, state=splint_a())
    b = oligo(g, "splint_b", "Published Splint B with a degenerate 5′ window", SPLINT_B)
    duplex = g.product("pat_splint", "Preannealed Splint A/B duplex", K.ADAPTER,
                       state=splint_scene())
    g.react("anneal_splint", "Anneal the equimolar oligos (65 °C 10 min, then 16 °C 5 min)",
            S.HYBRIDIZATION, ((a, R.TEMPLATE), (b, R.STRUCTURAL)), (duplex,))
    ligase = g.input("ligase", "T4 RNA ligase 2 and the source PEG buffer", K.CATALYST)
    linked = g.product("ligate_product", "Splint A-adapted bead-associated RNA plus reaction companions",
                       K.MOLECULAR, state=ligated_fragment(splint_retained=True),
                       inferred=True)
    geometry = AdapterLigationGeometry.known(
        "splinted", duplex.state, x.state,
        statement=("Main Methods and SuppMethods Steps 3–4 assign a 5′ phosphate on "
                   "the RNA fragment and Splint A ligation at that end. Splint B "
                   "pairs with Splint A and has a four-base degenerate window "
                   "that can align the RNA acceptor. The representative alignment "
                   "does not resolve the source rT chemistry or member identity."))
    g.react("ligate", "INFERRED splint register — ligate Splint A to the RNA 5′ end (16 °C 16 h)",
            S.LIGATION, ((x, R.TEMPLATE), (duplex, R.STRUCTURAL), (ligase, R.CATALYST)),
            (linked,), geometry=geometry)
    washed_view = ligated_fragment(splint_retained=False)
    washed_view.strand("possible retained splint", [
        role("Residual noncovalent Splint B; occupancy and wash recovery unassigned"),
    ], label="Separate possible oligo population")
    x = clean(g, "ligation_wash", linked, "Remove the magnetic wash supernatant before RT",
              recovered_state=washed_view)
    rt_source = 'Published Supplemental Methods Step 5, Reverse Transcribe'
    preincubation = g.input('rt_preincubation_mix',
                             'One premix of water, SSIII buffer, DTT, dNTPs and RNaseOUT',
                             K.MOLECULAR, source=rt_source)
    conditions = g.product('rt_preincubation_conditions', 'Other components of that same premix',
                           K.CONDITION)
    dntps = g.product('rt_dntps', 'dNTPs carried in the same preincubation mixture', K.MOLECULAR)
    g.react('rt_mix_inventory', 'Identify the nucleotide contribution in the preincubation mixture',
            S.GENERIC, ((preincubation, R.TEMPLATE),), (conditions, dntps), changes_molecule=False,
            source=rt_source)
    g.declare_reviewed_scope(('rt_mix_inventory',), rt_source)
    warmed = g.product('rt_warmed', 'Preincubated bead-associated templates and Bio-EE primer',
                        K.MOLECULAR, state=bio_ee_scene(extended=True), inferred=True,
                        source=rt_source)
    g.react('rt_preincubation', 'Heat at 70 °C, then equilibrate the bead-associated mixture at 55 °C',
            S.THERMAL_TREATMENT, ((x, R.TEMPLATE), (conditions, R.CONDITION)),
            (warmed,), source=rt_source)
    rt_enzyme = g.input('rt_enzyme', 'SuperScript III added on the block', K.CATALYST,
                        source=rt_source)
    cdna = Scene()
    cdna.strand("selected cDNA", [Segment("Bio-EE RT primer", END_EXTEND),
                                Segment("variable copied region", "[cDNA]", placeholder=True)],
                label="representative first-strand cDNA", mod5="biotin")
    transcribed = g.product('rt_product', 'New cDNA extends the existing bead-associated Bio-EE',
                             K.MOLECULAR, state=cdna, source=rt_source)
    g.react('rt', 'Extend the bead-bound Bio-EE primer with SuperScript III',
            S.REVERSE_TRANSCRIPTION, ((warmed, R.TEMPLATE), (warmed, R.SELF_PRIMER),
                                     (rt_enzyme, R.CATALYST), (dntps, R.STRUCTURAL)),
            (transcribed,), source=rt_source)
    x = op(g, 'rt_inactivate', transcribed, 'Heat-inactivate reverse transcriptase',
           S.THERMAL_TREATMENT, reagent='70 °C hold and cooling', state=cdna)
    x = clean(g, 'rt_wash', x, 'Wash the beads after reverse transcription',
              recovered_state=cdna)
    released = g.product('released', 'Formamide-released DNA-containing liquid',
                         K.MOLECULAR, state=cdna)
    matrix = g.product('matrix', 'Sedimented magnetic matrix and associated material', K.WASTE)
    c = g.input('formamide', '2× formamide loading buffer, heating and rapid cooling', K.CONDITION)
    release_mix = g.product('formamide_release_mix', 'Released cDNA and magnetic matrix in the same tube',
                            K.MOLECULAR, state=cdna)
    g.react('release', 'Release the cDNA into formamide loading buffer', S.THERMAL_TREATMENT,
            ((x, R.TEMPLATE), (c, R.CONDITION)), (release_mix,))
    spin = g.input('matrix_pulse_spin', 'Pulse centrifugation just before loading PAGE', K.CONDITION)
    g.react('sediment_matrix', 'Sediment the magnetic beads and take the cDNA-containing liquid',
            S.CLEANUP, ((release_mix, R.TEMPLATE), (spin, R.CONDITION)), (released, matrix))
    g.discard(matrix, 'Sedimented matrix; no stoichiometric prediction of DNA release')
    page = g.input("page_gel", "6% denaturing urea PAGE", K.SELECTION)
    ladder = g.input("page_ladder", "Source 25-bp DNA ladder in a separate reference lane",
                     K.CONDITION, source=SOURCE)
    trimmed_gel = g.product("page_trimmed", "Gel retained above the bromophenol-blue band",
                            K.MOLECULAR, state=released.state)
    lower_gel = g.product("page_lower", "Lower gel portion with most free oligos", K.WASTE)
    g.react("page_trim_lower", "Run PAGE and remove the lower gel portion before staining",
            S.SELECTION, ((released, R.TEMPLATE), (page, R.SELECTION), (ladder, R.CONDITION)),
            (trimmed_gel, lower_gel), changes_molecule=False, source=SOURCE)
    g.discard(lower_gel, "The lower gel portion is removed before staining the retained gel.")
    stain_source = "Published PAT-seq Supplemental Methods Step 6, post-run staining and excision"
    stain = g.input("page_stain", "GelStar nucleic acid stain in 1× TBE",
                    K.CONDITION, source=stain_source)
    stained = g.product("page_stained", "Stained retained portion of the yeast cDNA gel",
                        K.MOLECULAR, state=trimmed_gel.state, source=stain_source)
    g.react("page_stain_retained", "Stain the retained gel portion before imaging",
            S.GENERIC, ((trimmed_gel, R.TEMPLATE), (stain, R.CONDITION)),
            (stained,), changes_molecule=False, source=stain_source)
    g.declare_reviewed_scope((stain.id, "page_stain_retained"), stain_source)
    image = g.input("page_image", "Stained gel image printed at 1:1 scale for excision",
                    K.CONDITION, source=SOURCE)
    gel_slice = g.product("page_slice", "Excised 120–300-base yeast cDNA band",
                          K.MOLECULAR, state=cdna)
    excluded = g.product("page_excluded", "Remaining gel outside the excised band", K.WASTE)
    blade = g.input("page_excision_blade", "Scalpel for excising the stained interval", K.SELECTION,
                    source=SOURCE)
    g.react("page", "Excise the 120–300-base yeast cDNA band", S.SELECTION,
            ((stained, R.TEMPLATE), (blade, R.SELECTION), (image, R.CONDITION)),
            (gel_slice, excluded),
            changes_molecule=False, source=SOURCE)
    g.discard(excluded, "Excluded during excision of the selected gel band")
    page_recovery_source = 'Published Supplemental Methods Step 6, after gel-band excision'
    water = g.input('page_soak_water', 'Water for soaking the shredded PAGE slice',
                    K.CONDITION, source=page_recovery_source)
    slurry = g.product('page_slurry', 'Eluted cDNA in the shredded gel slurry',
                       K.MOLECULAR, state=gel_slice.state)
    g.react('page_water_elution', 'Shred the excised slice and elute its cDNA into water',
            S.EXTRACTION, ((gel_slice, R.TEMPLATE), (water, R.CONDITION)), (slurry,),
            source=page_recovery_source)
    eluate = clean(g, "page_elution", slurry,
                   "Separate the cDNA-containing liquid from the slurry in the X-spin column",
                   recovered_state=slurry.state)
    g.declare_reviewed_scope((water.id, 'page_water_elution'), page_recovery_source)
    x = clean(g, "page_precipitation", eluate,
              "Precipitate cDNA with ammonium acetate, GlycoBlue and isopropanol, wash with ethanol and resuspend",
              recovered_state=cdna)
    selected = deepcopy(x.state)
    rt_primer, copied = selected.strands['selected cDNA'].segs
    selected.strand(
        'Splint A-complete cDNA',
        (rt_primer, Segment(copied.name, 'N' * 24, placeholder=True,
                            note='Schematic span; copied insert length unassigned.'),
         Segment('Copied mixed-sugar tract', revcomp(SPLINT_A_RNA_AS_WRITTEN), inferred=True),
         Segment('Copied Splint A DNA arm', revcomp(SPLINT_A_DNA), inferred=True)),
        label='INFERRED — first-strand class if RT copies through the Splint A arm',
    )
    production = g.product("pcr_input", "10 µL of 30 µL selected cDNA", K.MOLECULAR, state=selected)
    remaining = g.product("remaining_cdna", "Remaining 20 µL cDNA, fate unassigned",
                          K.MOLECULAR, state=x.state)
    pcr_source = 'Published Supplemental Methods, Step 7, together with the preceding 30 µL resuspension'
    g.react('aliquot', 'Transfer 10 µL of the resuspended first-strand cDNA into PCR',
            S.SPLIT, ((x, R.TEMPLATE),), (production, remaining),
            changes_molecule=False, source=pcr_source)
    g.mark_terminal(Terminal(remaining.id, Disposition.UNRESOLVED,
                             'Source assigns no fate to the remaining 20 µL cDNA.'))
    universal = Construct((Segment('Published universal primer', UNIVERSAL),))
    f = g.input("universal", "Published universal primer", K.OLIGO, state=universal)
    index = g.input("index_primer", "ScriptSeq Index PCR reverse primer, member unresolved",
                    K.OLIGO, state=scriptseq_index_primer())
    mix = g.input("pcr_reagent", "AmpliTaq Gold 360 master mix", K.MOLECULAR)
    polymerase = g.product("pcr_polymerase", "Polymerase in the AmpliTaq Gold 360 master mix",
                           K.CATALYST)
    components = g.product("pcr_mix_components", "Other components of the same master mix",
                           K.MOLECULAR)
    g.react("pcr_mix_inventory", "Identify co-present master mix contributions",
            S.GENERIC, ((mix, R.TEMPLATE),), (polymerase, components),
            changes_molecule=False, source=pcr_source)
    dilution = g.input("pcr_dilution", "37 µL water added to the published 100 µL PCR mix", K.CONDITION)
    pcr_program = g.input("pcr_program", "Supplemental Methods Step 7 thermal programme",
                          K.CONDITION)
    founding = StrandPCRGeometry(
        production.state,
        (PCRStrandContact('Splint A-complete cDNA', f.id, universal, len(SPLINT_A_DNA)),),
        'The published universal primer contacts the selected strand that copied the '
        'Splint A DNA arm. Incomplete first strands may lack the contact.',
    )
    second = conditional_index_extension(founding)
    amplicon = Scene.duplex(list(second.product()),
                           label='INFERRED — conditional amplicon with unassigned ScriptSeq index')

    amplicon.strand("co-carried originals", [
        Segment("Possible original cDNA and unused reaction material",
                "[molecular fractions unresolved]", placeholder=True),
    ], label="Independent possible residual material before sampling and cleanup")
    x = g.product("pcr_product", "Indexed PCR products with reaction companions",
                  K.MOLECULAR, state=amplicon, inferred=True)
    g.react("pcr", "Amplify and index the size-selected cDNA (16 cycles)", S.PCR,
            ((production, R.TEMPLATE), (polymerase, R.CATALYST),
             (components, R.STRUCTURAL), (dilution, R.CONDITION),
             (f, R.STRUCTURAL), (index, R.STRUCTURAL), (pcr_program, R.CONDITION)), (x,),
            geometry=founding, source=pcr_source)
    g.annotate(DetailView(
        'pcr', 'INFERRED — ScriptSeq contact on the universal-primer daughter',
        'The ScriptSeq primer can bind if the universal-primer daughter reaches the '
        'Bio-EE interval. The study-selected index remains unassigned.', state=second.rows()))
    aliquot = g.product('agarose_aliquot', '10% of amplified product for the agarose assay',
                        K.QC, state=amplicon, inferred=True)
    retained = g.product('agarose_kept', 'Production stock after removing the agarose aliquot', K.MOLECULAR, state=amplicon, inferred=True)
    g.react('agarose', 'Withdraw the analytical agarose aliquot',
            S.SPLIT, ((x, R.TEMPLATE),), (retained, aliquot), changes_molecule=False)
    gel = g.input('agarose_assay_gel', 'High-resolution 2% agarose gel', K.CONDITION)
    measured = g.product('agarose_spent', 'Analyzed agarose aliquot', K.QC,
                         state=aliquot.state, inferred=True)
    intensity = g.product('agarose_intensity', 'Relative band intensity for pooling', K.CONDITION)
    g.react('measure_agarose', 'Use the analytical band intensity to guide pooling',
            S.GENERIC, ((aliquot, R.TEMPLATE), (gel, R.CONDITION)), (measured, intensity),
            changes_molecule=False)
    g.mark_terminal(Terminal(measured.id, Disposition.QC, 'Analyzed material outside the library pool.'))
    contribution = g.product('selected_pool_aliquot', 'Library contribution selected by band intensity',
                             K.MOLECULAR, state=retained.state, inferred=True)
    remainder = g.product('untransferred_pool_stock', 'Untransferred PAT library stock',
                          K.MOLECULAR, state=retained.state, inferred=True)
    g.react('allocate_pool_contribution', 'Select a pooling contribution using the gel intensity',
            S.SPLIT, ((retained, R.TEMPLATE), (intensity, R.CONDITION)),
            (contribution, remainder), changes_molecule=False)
    g.mark_terminal(Terminal(remainder.id, Disposition.UNRESOLVED,
                             'Untransferred amount and fate remain open.'))
    other = g.input('other_libraries', 'Other separately prepared PAT libraries for the same pool',
                    K.LIBRARY, primary=True)
    pool = g.product('pooled', 'Pooled PAT libraries', K.MOLECULAR, state=amplicon, inferred=True)
    g.react('pool', 'Pool indexed libraries using the separate gel measurements',
            S.POOL, ((contribution, R.TEMPLATE), (other, R.TEMPLATE)),
            (pool,), changes_molecule=False)
    facility = 'Published Supplemental Methods Step 7, final paragraph'
    cleanup_beads = g.input('facility_cleanup_condition',
                            'Sequencing facility bead reagent for primer removal',
                            K.SELECTION, source=facility)
    cleaned_pool = g.product('facility_cleanup_kept', 'Cleaned PAT-seq DNA pool', K.MOLECULAR, state=amplicon, inferred=True)
    cleanup_waste = g.product('facility_cleanup_waste', 'Excluded bead cleanup fraction', K.WASTE)
    g.react('facility_cleanup', 'Remove leftover primers from the pooled PAT-seq libraries',
            S.CLEANUP, ((pool, R.TEMPLATE), (cleanup_beads, R.SELECTION)),
            (cleaned_pool, cleanup_waste), changes_molecule=False, source=facility)
    g.discard(cleanup_waste, 'The bead cleanup removes free primers from the retained DNA pool.')
    lib = g.product('library', 'Quantified PAT-seq DNA pool retained for sequencing', K.LIBRARY,
                    state=amplicon, inferred=True)
    assay = g.product('quantify_aliquot', 'Analytical material for facility quantification', K.QC)
    g.react('quantify', 'Allocate cleaned pool material for facility quantification',
            S.SPLIT, ((cleaned_pool, R.TEMPLATE),), (lib, assay),
            changes_molecule=False, source=facility)
    facility_assay = g.input('facility_quantification_method',
                             'Sequencing facility quantification method, identity unresolved',
                             K.CONDITION, source=facility)
    measured_pool_aliquot = g.product('facility_quantification_sample',
                                      'Assayed material from the cleaned pool', K.QC)
    concentration = g.product('facility_pool_concentration', 'Facility pool quantification result',
                              K.CONDITION)
    g.react('measure_cleaned_pool', 'Quantify the cleaned pooled library at the facility',
            S.GENERIC, ((assay, R.TEMPLATE), (facility_assay, R.CONDITION)),
            (measured_pool_aliquot, concentration), changes_molecule=False, source=facility)
    g.mark_terminal(Terminal(measured_pool_aliquot.id, Disposition.QC,
                             'Analytical material outside the sequenced pool.'))
    sequencing_source = 'Published PAT-seq Methods, PMC4509939, p. 1507'
    instrument = g.input('hiseq1500', 'Illumina HiSeq 1500, rapid chemistry',
                         K.CONDITION, source=sequencing_source)
    loaded = g.product('sequencing_input', 'Quantified PAT-seq DNA pool submitted to a single lane',
                       K.LIBRARY, state=lib.state, inferred=True)
    g.react('submit_pool', 'Submit the quantified facility pool to the HiSeq 1500',
            S.GENERIC, ((lib, R.TEMPLATE), (concentration, R.CONDITION),
                        (instrument, R.CONDITION)), (loaded,),
            changes_molecule=False, source=sequencing_source)
    g.declare_reviewed_scope((instrument.id, 'submit_pool', loaded.id), sequencing_source)
    g.sequence(loaded, SequencingPlan(
        acquired_roles=('Read 1',), read_lengths={'Read 1': 100},
        deposited_reads=(ARCHIVE,),
        read_uses={'Read 1': 'Read in RNA-sense orientation from the fragment 5′ end toward the native poly(A) tail. '
                             'Align the clipped insert and extend the alignment through reference-matching A bases. '
                             'Count the remaining observed A bases toward the tail.'},
        limitation='The main Methods report HiSeq 1500 single-end 100-base acquisition. '
                   'The matched wild-type yeast SRR1054315 archive stores a fixed 101-base read. The supplemental '
                   'workflow also describes a 150-base example. Exact primer and '
                   'index geometry remain open.'))
    g.declare_reviewed_scope((
        'total_rna', 'end_extend', 'anneal_bio_ee', 'extend_reagent', 'extend_buffer', 'extend_dntps', 'extend',
        'inactivate_klenow_reagent', 'inactivate_klenow', 'digest_reagent', 'digest',
        'beads', 'capture', 'capture_wash_condition', 'capture_wash',
        'pnk_reagent', 'pnk_stock', 'pnk_inventory', 'pnk', 'pnk_stop_reagent', 'pnk_stop', 'pnk_wash_condition', 'pnk_wash', 'splint_a', 'splint_b',
        'anneal_splint', 'ligase', 'ligate', 'ligation_wash_condition', 'ligation_wash',
        'rt_preincubation_mix', 'rt_preincubation', 'rt_enzyme', 'rt', 'rt_inactivate_reagent',
        'rt_inactivate', 'rt_wash_condition', 'rt_wash', 'formamide', 'release', 'matrix_pulse_spin', 'sediment_matrix', 'page_gel', 'page_ladder', 'page_trim_lower', 'page_image', 'page_excision_blade', 'page',
        'page_elution_condition', 'page_elution', 'page_precipitation_condition', 'page_precipitation',
    ), 'Published Supplemental Methods Steps 1–6, Reagent list, and main Methods p. 1507')
    g.declare_reviewed_scope((
        'aliquot', 'universal', 'pcr_reagent', 'pcr_mix_inventory', 'pcr_dilution', 'pcr_program', 'pcr', 'agarose', 'agarose_assay_gel',
        'measure_agarose', 'allocate_pool_contribution', 'other_libraries', 'pool', 'facility_cleanup_condition',
        'facility_cleanup', 'quantify', 'facility_quantification_method', 'measure_cleaned_pool', 'library',
    ), 'Published Supplemental Methods Step 7 and main Methods p. 1507')
    g.declare_reviewed_scope(('index_primer',), 'Published Supplemental Methods Step 7; '
                             'Epicentre ScriptSeq Index PCR Primers Lit. 312, August 2012, §3.B')
    g.add_source_item(SourceItem(
        'page_reagent_delegate', 'Protocol Exchange 1889 gel reagent reference',
        'Supplementary Methods Step 6 links the exact legacy reagent page. Its contents '
        'remain inaccessible. The PAT-seq supplement prints the gel formulation, '
        'staining, yeast band excision and recovery used in this graph. The linked '
        'page is introduced as additional reagent information.'))
    g.add_source_item(SourceItem(
        'splint_rt_identity', 'Chemical identity of the source rT residues',
        'The Supplementary Methods oligo list prints (rA)(rT)(rC)(rT). The local geometry '
        'retains the printed base letters. The inferred copied cDNA register is compatible '
        'with pairing to either uracil or ribothymidine at the printed rT positions. '
        'Standard library basecalls cannot identify that methyl group. An oligo order '
        'or a source clarification is needed to settle the residue chemistry.'))
    g.add_source_item(SourceItem(
        'indexed_pcr_occupancy', 'Selected ScriptSeq index and the occupied cDNA endpoint',
        'Supplementary Methods Step 7 identifies ScriptSeq. Epicentre Lit. 312 §3.B '
        'establishes the family and distinguishes it from TruSeq, while the study-specific '
        'member and its occupied native cDNA endpoint remain open. The submitted single-end '
        'read layout does not establish a separately acquired index read. The legacy '
        'gel reagent original remains unreviewed before any raw-read analysis.'))
    return g

PAGE_FILE = 'pat-seq.html'


def render_page():
    from chemdraw import panel, workflow_from_protocol_graph, workflow_panel
    from page import head
    from protocol_views import deposited_read_layouts

    graph = protocol_graph()
    endpoint = 'sequencing_input'
    plan = graph.sequencing[endpoint]
    actual = Construct(graph.materials[endpoint].state.strands['top'].segs,
                       name='Conditional retained PAT-seq amplicon')
    start = graph.materials['bio_ee_annealed']
    retained = Workflow(MolecularState('Eligible native RNA tail with the Bio-EE template',
                                       tuple(start.state.rows())), track_graph=False)
    for key, title, caption in (
        ('extend_product', 'Extend the native poly(A) RNA end',
         'Klenow copies the handle from the separate Bio-EE template. The selected RNA gains '
         'a DNA tag, while biotin stays on the separate oligo.'),
        ('ligate_product', 'Tag the 5′ end of the recovered RNA fragment',
         'After limited digestion and bead capture, phosphorylation and splint ligation '
         'add the Splint A region at the retained fragment’s 5′ end.'),
        ('rt_product', 'Copy the RNA from the retained Bio-EE primer',
         'The bead-associated oligo now serves as the DNA primer. The copy extent at the opposite end remains open.'),
        ('pcr_product', 'Amplify the selected cDNA and add a sample index',
         'The conditional full-length copy supports the universal and ScriptSeq primer contacts. '
         'The indexed duplex preserves the opposite transcript and tail-side regions.'),
        ('sequencing_input', 'Recover and pool the PAT-seq libraries',
         'The selected library interval survives cleanup and pooling. The same duplex supplies the reference Read 1 contact below.'),
    ):
        output = graph.materials[key]
        retained.react(title, output.state.rows(), name=title, note=caption)
    return ''.join((
        head('PAT-seq'), '<main class="wrap"><h1>PAT-seq</h1>',
        '<p><a href="01_chem.html">Research notes</a></p>',
        '<p>PAT-seq uses the RNA-sense insert and its adjacent poly(A) tract to locate '
        'adenylation sites. Reads that reach the in-phase 3′ adapter anchor can '
        'support a complete-tail estimate. Other reads report the observed part of the tail.</p>',
        '<h2 id="sequencing-readout">Sequencing readout</h2>',
        sp.read_spec_table((sp.read_spec('Read 1', plan.read_lengths['Read 1'],
                                       plan.read_uses['Read 1'], 'include'),),
                           'The published Methods specify a 100-base single-end HiSeq 1500 run.'),
        '<p>The matched wild-type yeast archive stores a fixed 101-base read. The source '
        'workflow also describes a 150-base example. Exact primer and index acquisition remain open.</p>',
        '<p>The main Methods give one minute of RNase T1 digestion, while the detailed '
        'preparation uses two minutes as shown here.</p>',
        '<h2>From the native RNA tail to the sequencing library</h2>',
        workflow_panel(retained),
        '<details><summary>Full yeast library preparation and pooling</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, endpoint)), '</details>',
        '<details><summary>Independent agarose and facility quantification</summary>',
        workflow_panel(workflow_from_protocol_graph(
            graph, 'agarose_spent', stop_steps={'agarose'}), reference=True),
        workflow_panel(workflow_from_protocol_graph(
            graph, 'facility_quantification_sample', stop_steps={'quantify'}), reference=True),
        '</details>',
        '<details><summary>Conditional endpoint and sequencing-primer references</summary>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        panel(graph.materials[endpoint].state.rows(), caption=(
            'INFERRED — a representative fully copied amplicon with both primer-derived ends. '
            'The product is conditional on the two contacts shown above. The selected index '
            'and native product population remain unresolved.')),
        sp.section(
            actual, (sp.TRUSEQ['R1'],),
            heading='INFERRED — standard TruSeq Read 1 footprint',
            intro='The standard footprint ends four bases beyond the printed universal PCR oligo. '
                  'A product that copies the mixed-sugar splint tract with the printed base letters '
                  'supplies those four bases. In that selected product, Read 1 starts in the '
                  'RNA-sense insert, consistent with the direction in the Supplemental Methods. '
                  'The actual loaded sequencing primer remains unverified.',
            required_roles=('Read 1',), show_read_content=False,
        ),
        sp.section(
            actual, (sp.TRUSEQ['I1'],),
            heading='INFERRED — ScriptSeq index-primer footprint',
            intro='Epicentre Lit. 312 §3.C identifies the Illumina Multiplexing Index Sequencing '
                  'Primer as compatible with ScriptSeq indexed libraries. On the conditional PAT-seq '
                  'amplicon the full primer lands next to the six-base index. The actual index '
                  'member, primer loaded for this study, and acquired index cycles remain open.',
            required_roles=('Index 1 (i7)',), show_read_content=False,
        ),
        '</details><details><summary>Matched wild-type yeast archive</summary>',
        deposited_read_layouts(plan), '</details></main>',
    ))


def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph()
    c('RT uses the primer already on the preincubated bead-associated template',
      [(port.material, port.role) for port in g.steps['rt'].inputs if port.role == R.SELF_PRIMER],
      [('rt_warmed', R.SELF_PRIMER)])
    c('Capture separates actual unbound fraction',g.terminals['capture_unbound'].disposition,Disposition.DISCARD)
    c('Unusedtwo-thirds retained explicitly',g.terminals['remaining_cdna'].disposition,Disposition.UNRESOLVED)
    c('PCR receives selected physicalaliquot',g.steps['pcr'].inputs[0].material,'pcr_input')
    c('Library pool receives the gel-guided contribution', g.steps['pool'].inputs[0].material,
      'selected_pool_aliquot')
    c('Gel intensity guides allocation from production DNA',
      tuple(item.material for item in g.steps['allocate_pool_contribution'].inputs),
      ('agarose_kept', 'agarose_intensity'))
    c('Facilitycleanup followsphysicalpool',g.steps['facility_cleanup'].inputs[0].material,'pooled')
    terminal = Construct(g.materials['sequencing_input'].state.strands['top'].segs)
    contact = sp.locate(terminal, sp.TRUSEQ['R1'])
    c('Conditional Read 1 starts within the same recovered insert',
      'variable copied region' in contact.reads_from and contact.free5 == 0, True)
    c('Partialmodelcannotpublish',bool(g.publication_problems()),True)
    src=Source(sources_root()/'pat-seq__10.1261+rna.048355.114'/'rna.048355.114_supp_supp_048355.114_SuppMethods.docx.txt','get_sources --slugs pat-seq__10.1261+rna.048355.114')
    if have(c,src,label='publishedworkflow'):
        t=src.path.read_text();c('WholeBioEEtranscription',END_EXTEND in t,True);c('Whole5primeBtranscription',SPLINT_B in t,True);c('Wholeuniversaltranscription',UNIVERSAL in t,True);c('SourceexplicitRNAthymidine', '(rA)(rT)(rC)(rT)' in t,True)
    c.report()
if __name__=='__main__':selftest()
