"""Published POINT nascent-RNA isolation and source-specific library branch prefixes."""
from copy import deepcopy
from dataclasses import dataclass, replace
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from protocol_graph import AnnotationSlot, DetailView, ProtocolGraph, MaterialKind, InputRole, StepKind, Terminal, Disposition
from chemdraw import Construct, Scene, Segment, complement_segments, feature
from dumbbell import Dumbbell, OpenedDumbbell
import illumina as il
import seqprimers as sp
from adapter_ligation import reported_adapter_end
from endprep import EndPreparedDuplex, dA_tailed_scene
from pcr import PCRStrandContact, PrimerExtension, StrandPCRGeometry
from protocol_model import molecule, role
from protocol_handoff import declare_input_origin
SOURCE='Sousa-Luís et al.2021 doi:10.1016/j.molcel.2021.02.034, VOR STAR Methods JATS487–503'
VENDOR = 'NEB E7760S Instruction Manual v1.0, April 2017, §§ 4.3–4.9 and FAQ'
OLIGO_GUIDE = 'https://www.neb.com/-/media/nebus/files/manuals/manuale7335.pdf?rev=4bf1622b342b4d73a2b01443068ed2c5'
OLIGO_SOURCE = 'NEB E7335 Set 1 manual v8.0_6/24, pp. 3–6'
HAIRPIN = il.NEBNEXT_HAIRPIN_MODEL
OPENING = HAIRPIN.user_open_at(il.NEBNEXT_HAIRPIN_DU_POS)
HAIRPIN_ORDER = Construct((
    Segment('Hairpin 5′ arm', OPENING.left_arm, 'r2'),
    Segment('USER cleavage site', 'U'),
    Segment('Hairpin 3′ arm and terminal dT', OPENING.right_arm, 'r1'),
), name='E7335 hairpin adapter')
INDEXED = Construct((
    Segment('P7', il.P7, 'p7'),
    Segment('Index 1 in the oligo', 'CGTGAT', 'cbc',
            feature=feature('point.vendor_reference_i7', 'sample_index', 'fixed')),
    Segment('Read 2 arm', il.TRUSEQ_READ2, 'r2'),
), name='E7335 Index 1 PCR primer')
UNIVERSAL = Construct((
    Segment('P5 outside the Read 1 footprint', il.NEBNEXT_UNIVERSAL_PRIMER[:-len(il.TRUSEQ_READ1)], 'p5'),
    Segment('Read 1 arm', il.TRUSEQ_READ1, 'r1'),
), name='E7335 universal PCR primer')
BRANCHES={'seq':('POINT-seq','NEBNext Ultra II Directional RNA E7760S'),
          '5':('POINT-5','SMARTer Stranded RNA-seq634836'),
          'nano':('POINT-nano','ONT direct cDNA SQK-DCS109')}

@dataclass(frozen=True)
class NascentRNA:
    carrier: str='RNA'
    artificial_poly_a: bool=False
    native_end_population: str='unassigned native RNA ends'
    def tail(self):
        if self.artificial_poly_a: raise ValueError('do not silently add the same artificial tail twice')
        return replace(self,artificial_poly_a=True)


def prefix_graph_for_branch(branch):
    if branch not in BRANCHES: raise ValueError('POINT branches are seq,5,nano')
    name,kit=BRANCHES[branch]
    g=ProtocolGraph(name+' — Pol-II-associated intact RNA',authority=SOURCE,representation='published_instance')
    sample=g.input('chromatin','nuclear/chromatin fraction from source cells;'+('4×10^7' if branch=='nano' else '10^7')+' cells',MaterialKind.BIOLOGICAL,primary=True)
    dnase=g.input('dnase','Turbo DNase in modified NUN/Empigen preparation',MaterialKind.CATALYST)
    digest=g.product('digested_chromatin','solubilized chromatin including RNA–PolII complexes and DNA digestion products',MaterialKind.MOLECULAR)
    g.react('digest_dna','Source modified NUN/Empigen chromatin preparation and DNase digestion',StepKind.DIGESTION,
            ((sample,InputRole.TEMPLATE),(dnase,InputRole.CATALYST)),(digest,))
    soluble=g.product('soluble_fraction','soluble digested chromatin supernatant',MaterialKind.MOLECULAR)
    pellet=g.product('centrifuge_pellet','material rejected by source13,000rpm clarification',MaterialKind.WASTE)
    g.react('clarify','Centrifuge digested chromatin and retain supernatant',StepKind.CLEANUP,
            ((digest,InputRole.TEMPLATE),),(soluble,pellet));g.discard(pellet,'Actual clarification pellet')
    antibody=g.input('polii_beads','anti-PolII antibody-conjugated beads',MaterialKind.SELECTION)
    captured=g.product('captured_complex','PolII-associated intact RNA complexes',MaterialKind.MOLECULAR)
    flow = g.product('ip_waste', 'Immunoprecipitation flow-through', MaterialKind.WASTE)
    g.react('capture', 'Capture Pol II complexes for 1 h at 4 °C', StepKind.AFFINITY_CAPTURE,
            ((soluble, InputRole.TEMPLATE), (antibody, InputRole.SELECTION)), (captured, flow))
    g.discard(flow, 'Separated IP flow-through.')
    buffer = g.input('net_washes', 'Ice-cold NET-2E buffer', MaterialKind.CONDITION)
    washed = g.product('washed_complex', 'Washed bead-associated Pol II complexes', MaterialKind.MOLECULAR)
    waste = g.product('ip_wash_waste', 'Separated wash solutions', MaterialKind.WASTE)
    g.react('wash_capture', 'Wash the captured complexes six times with NET-2E',
            StepKind.CLEANUP, ((captured, InputRole.TEMPLATE), (buffer, InputRole.CONDITION)),
            (washed, waste))
    g.discard(waste, 'Separated IP wash fractions.')
    state=NascentRNA()
    rna=g.product('purified_rna','Direct-zol-purified nascent RNA after further DNase treatment',MaterialKind.MOLECULAR,chemical_state=state)
    extract_waste=g.product('extraction_waste','extraction/column cleanup reject',MaterialKind.WASTE)
    g.react('extract','Source two Direct-zol purifications with intervening DNase treatment',StepKind.CLEANUP,
            ((washed,InputRole.TEMPLATE),),(rna,extract_waste));g.discard(extract_waste,'Physical extraction/column reject')
    endpoint=rna
    if branch=='seq':
        condition=g.input('fragmentation','historical E7760S fragmentation mixture;90°C10min',MaterialKind.CONDITION)
        endpoint=g.product('fragmented_rna','RNA-fragment mixture targeting150–200nt; all molecular fragments retained here',MaterialKind.MOLECULAR,
                           chemical_state=replace(state,native_end_population='mixture includes newly created fragment ends'))
        g.react('fragment','Fragment RNA before directional RNA library preparation',StepKind.FRAGMENTATION,
                ((rna,InputRole.TEMPLATE),(condition,InputRole.CONDITION)),(endpoint,))
    elif branch=='nano':
        pap=g.input('pap','E.coli poly(A) polymerase',MaterialKind.CATALYST)
        atp=g.input('atp','ATP required for poly(A) synthesis; source buffer recipe unreviewed',MaterialKind.MOLECULAR,inferred=True)
        tailed=g.product('poly_a_rna','RNA bearing in-vitro-added poly(A); tail length unassigned',MaterialKind.MOLECULAR,chemical_state=state.tail())
        g.react('tail','In-vitro polyadenylation before ONT direct-cDNA library prep',StepKind.TAILING,
                ((rna,InputRole.TEMPLATE),(pap,InputRole.CATALYST),(atp,InputRole.STRUCTURAL)),(tailed,))
        beads=g.input('size_beads','SPRISelect0.6×',MaterialKind.SELECTION)
        endpoint=g.product('selected_rna','source-selected polyadenylated RNA; removes RNA below500nt',MaterialKind.MOLECULAR,chemical_state=state.tail())
        small=g.product('small_rna_reject','RNA rejected by physical size selection',MaterialKind.WASTE)
        g.react('size_select','Source SPRISelect selection before SQK-DCS109',StepKind.SELECTION,
                ((tailed,InputRole.TEMPLATE),(beads,InputRole.SELECTION)),(endpoint,small));g.discard(small,'Physical size-selection reject')
    g.mark_terminal(Terminal(endpoint.id,Disposition.UNRESOLVED,
        kit+' downstream molecular inputs/oligos/revision and exact read geometry remain unreviewed. '
        +('POINT-5 uses random-N6/template switching without RNA fragmentation.' if branch=='5' else '')
        +' No other branch recipe is substituted.'))
    g.declare_reviewed_scope(('chromatin','dnase','digest_dna','clarify','polii_beads','capture','extract'),SOURCE)
    return g

# Only the defining POINT-seq branch is completed here; other branches retain
# their independently source-qualified RNA prefixes and unreviewed kit boundaries.
PAGE_FILE='point.html'

def graph_for_branch(branch):
    return seq_graph() if branch=='seq' else prefix_graph_for_branch(branch)

READOUT_DESCRIPTION = ('The article reports paired-end NovaSeq 6000 sequencing. The illustrated '
                       'E7335 Index 1 example provides compatible primer footprints. The article '
                       'does not name its NEBNext index-primer set, sample indexes or run cycles; '
                       'all NEBNext Multiplex Oligos sets share the drawn hairpin adapter. '
                       'Trim Galore removed adapters and Phred <20 ends and discarded processed '
                       'reads shorter than 10 nt.')


def protocol_graph():return seq_graph()

def opened_first_strand(opened):
    scene = Scene()
    scene.strand('First cDNA strand', (
        Segment('USER-opened 5′ arm', opened.left.right_arm, 'r1', inferred=True),
        *opened.closed.insert.segments,
        Segment('Ligation-derived dA', opened.closed.insert_overhang, inferred=True),
        Segment('USER-opened 3′ arm', opened.right.left_arm, 'r2', inferred=True),
    ), label='Inferred retained first-strand cDNA', mod5='P', mod3='P')
    return scene


def e7335_reference_library(precursor, insert):
    """Derive both finished boundaries from the same recovered first-strand cDNA."""
    template = Construct(precursor.strands['First cDNA strand'].segs)
    first = PrimerExtension(
        template, INDEXED, len(OPENING.left_arm) + 1,
        'The indexed primer binds the opened 3′ arm and dA and supplies P7 and i7.')
    second = PrimerExtension(
        first.product('Index-primer daughter'), UNIVERSAL, len(OPENING.right_arm),
        'The universal primer binds the copied 5′ arm and supplies P5.')
    library = Construct((
        *UNIVERSAL.segments, *insert,
        Segment('Ligation-derived dA', 'A', inferred=True),
        Segment('Completed Read 2 and index priming arm', il.INDEX1_PRIMER, 'r2', inferred=True),
        *complement_segments(INDEXED.segments[:2], suffix=' copy'),
    ), name='Conditional POINT-seq E7335 library')
    if not PrimerExtension.matches_reference(second.product(), library):
        raise ValueError('The reciprocal E7335 PCR copies must supply both POINT-seq library ends')
    return library, first, second



def seq_graph():
    from protocol_graph import (MaterialKind as K,InputRole as R,StepKind as S,
                                SequencingPlan)
    g=ProtocolGraph('POINT-seq — source Pol-II nascent-RNA library',authority=SOURCE,
                    representation='published_instance')
    nuclear_material = molecule('Crude nuclear pellet', (
        role('nuclear chromatin and associated nascent-RNA complexes; occupancy unassigned'),
    ))
    pellet = g.input(
        'chromatin', 'Crude nuclear pellet from 10⁷ HeLa or HCT116 cells', K.MOLECULAR,
        primary=True, state=nuclear_material,
        source='POINT STAR Methods, POINT methodology and library prep; '
               'Nojima et al. (2016), DOI 10.1038/nprot.2016.012, cell fractionation steps 8–12',
    )
    declare_input_origin(
        g, pellet, stage='Crude nuclear pellet collected before NUN1 resuspension',
        source='POINT published STAR Methods (JATS line 489); Nojima et al. 2016, '
               'Cell fractionation steps 8–13, with pellet recovered at step 12.',
        limitation='POINT uses the cited crude nuclear preparation and supplies its '
                   'own downstream detergent treatment. The crude fraction is '
                   'represented as a molecular class with unassigned occupancy.',
        version='Nature Protocols 11:413–429 (2016)',
        title='Nojima et al. mammalian NET-seq protocol',
        url='https://doi.org/10.1038/nprot.2016.012',
    )
    def material(k,label,kind=K.MOLECULAR):return g.input(k,label,kind)
    def op(k,label,x,extra,kind):
        out=g.product(k+'_product',label+' material; exact occupied molecules and recovery unassembled',
                      K.MOLECULAR, state=x.state if kind is S.GENERIC else None)
        g.react(k,label,kind,((x,R.TEMPLATE),)+tuple(extra),(out,),changes_molecule=kind is not S.GENERIC)
        return out
    def clean(k,label,x,supply):
        kept=g.product(k+'_kept','Actual retained '+label+' fraction; purity/recovery unassigned',K.MOLECULAR)
        waste=g.product(k+'_waste','Physical '+label+' rejects',K.WASTE)
        g.react(k,label,S.CLEANUP,((x,R.TEMPLATE),(supply,R.CONDITION if supply.kind is K.CONDITION else R.STRUCTURAL)),(kept,waste));g.discard(waste,'Source physical workup rejects; not a species-specific complete removal claim')
        return kept
    nun1 = material('nun1', 'NUN1 resuspension buffer (Tris, NaCl, EDTA and glycerol)',
                    K.CONDITION)
    suspended = op('nun_resuspend', 'Resuspend crude nuclear pellet in NUN1',
                   pellet, ((nun1, R.CONDITION),), S.GENERIC)
    nun2 = material('nun2', 'Modified NUN2 with 3% Empigen, urea and NP-40; source '
                    'HEPES, NaCl, EDTA, MgCl₂ and inhibitors', K.CONDITION)
    treated = op('nun_treat', 'Treat the suspension with modified NUN2 by gentle '
                 'inversion and incubate on ice for 10 min', suspended,
                 ((nun2, R.CONDITION),), S.GENERIC)
    chromatin = g.product('collected_chromatin', 'Chromatin pellet collected after detergent treatment',
                          K.MOLECULAR)
    supernatant = g.product('chromatin_supernatant', 'Supernatant from the 400 × g spin', K.WASTE)
    g.react('chromatin_recover', 'Collect chromatin at 400 × g for 30 s', S.CLEANUP,
            ((treated, R.TEMPLATE),), (chromatin, supernatant))
    g.discard(supernatant, 'Separated supernatant before the pellet wash; composition unassigned.')
    pbs = material('pbs', 'PBS for the single chromatin pellet wash', K.CONDITION)
    pellet = clean('chromatin_wash', 'Wash the collected chromatin pellet once in PBS',
                   chromatin, pbs)
    chromatin_source = 'Published POINT STAR Methods, POINT methodology and library prep; Supplementary Figure S1B–D'
    dnase = material('dnase', 'Turbo DNase (0.2 U/µL)', K.CATALYST)
    dnase_buffer = material('dnase_supplies', 'Tris-HCl, NaCl and MnCl₂ digestion buffer',
                            K.CONDITION)
    inhibitor = material('dnase_ribolock', 'RiboLock RNase inhibitor (2 U/µL)')
    digested = g.product('digest_dna_product', 'Chromatin after DNA digestion in the presence of RNase inhibitor',
                         K.MOLECULAR)
    g.react('digest_dna', 'Digest chromatin DNA at 37 °C for 15 minutes',
            S.DIGESTION, ((pellet, R.TEMPLATE), (dnase, R.CATALYST),
                          (inhibitor, R.STRUCTURAL), (dnase_buffer, R.CONDITION)),
            (digested,), source=chromatin_source)
    soluble = g.product('clarify_kept', 'Soluble chromatin recovered from the digest',
                        K.MOLECULAR)
    residual = g.product('clarify_waste', 'Separated insoluble chromatin residue',
                         K.WASTE)
    spin = material('clarification_supply', 'Centrifuge at 13,000 rpm for 10 minutes', K.CONDITION)
    g.react('clarify', 'Collect the soluble digested-chromatin supernatant',
            S.CLEANUP, ((digested, R.TEMPLATE), (spin, R.CONDITION)), (soluble, residual),
            source=chromatin_source)
    g.discard(residual, 'Excluded insoluble material. The soluble fraction enters immunocapture preparation.')
    net = material('net_dilution', 'Ice-cold NET-2E buffer containing 3% Empigen BB',
                   K.CONDITION)
    x = op('dilute', 'Dilute the soluble fraction tenfold in NET-2E',
           soluble, ((net, R.CONDITION),), S.GENERIC)
    g.declare_reviewed_scope(('dnase_ribolock',), chromatin_source)
    antibody=material('polii_beads','Actual10ug antiPolII antibody on200ul Dynabeads anti-mouseIgG for POINT-seq; ready-conjugated source reagent class',K.SELECTION)
    kept = g.product('captured', 'Bead-associated Pol II and nascent RNA complexes', K.MOLECULAR,
                     state=molecule('Pol II-bound RNA', (role('Captured nascent RNA'),)))
    waste = g.product('ip_reject', 'IP flow-through', K.WASTE)
    g.react('capture', 'Capture Pol II complexes for 1 h at 4 °C', S.AFFINITY_CAPTURE,
            ((x, R.TEMPLATE), (antibody, R.SELECTION)), (kept, waste))
    g.discard(waste, 'Separated IP flow-through.')
    washed = clean('wash_capture', 'Wash the captured complexes six times with 1 mL ice-cold NET-2E',
                   kept, material('net_washes', 'Ice-cold NET-2E wash buffer'))
    x = clean('extract_first', 'First source Direct-zol/Trizol RNA purification', washed,
              material('directzol_first', 'Actual first Direct-zol/Trizol workup contributions; internal formulation unassembled'))
    fresh=material('fresh_dnase','Actual fresh intervening Turbo DNase treatment37C10min; amount unassigned',K.CATALYST)
    x=op('rna_dnase','Fresh source DNase treatment37C10min; products retained until workup',x,((fresh,R.CATALYST),),S.DIGESTION)
    x=clean('extract_second','Second source Direct-zol RNA purification',x,material('directzol_second','Actual second Direct-zol workup contributions'))
    qa=g.product('rna_qa','Actual source RNA size-analysis aliquot; amount unassigned',K.QC);stock=g.product('rna_stock','Isolated nascent-RNA stock after analytical allocation; amount unassigned',K.MOLECULAR)
    g.react('rna_qa_allocate','Separate actual TapeStation RNA analytical contribution',S.SPLIT,((x,R.TEMPLATE),),(qa,stock))
    qa_conditions = material('tapestation', 'Agilent 4150 TapeStation with High Sensitivity '
                             'RNA ScreenTape', K.CONDITION)
    qa_result = g.product('rna_qa_result', 'Analytical RNA size profile', K.QC)
    g.react('rna_qa_assay', 'Measure RNA size on the TapeStation', S.GENERIC,
            ((qa, R.TEMPLATE), (qa_conditions, R.CONDITION)), (qa_result,),
            changes_molecule=False, source='Published STAR Methods, POINT RNA purification.')
    g.mark_terminal(Terminal(qa_result.id, Disposition.QC, 'RNA size analysis'))
    kit_input = g.product('kit_input', 'Selected 50 ng POINT-seq RNA input', K.MOLECULAR,
                          state=molecule('Isolated nascent RNA', (role('Purified nascent RNA'),)))
    rest=g.product('rna_remainder','Unallocated isolated-RNA stock class; amount/presence/fate unassigned',K.MOLECULAR)
    g.react('kit_allocate','Allocate the reported 50 ng input for POINT-seq library preparation',S.SPLIT,((stock,R.TEMPLATE),),(kit_input,rest));g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'Unallocated RNA stock; no nonzero remainder or disposal assumed'))
    kit = g.input('kit_reagents', 'Historical NEBNext E7760S reagent collection',
                  K.MOLECULAR, source='Published POINT STAR Methods Key resources table '
                  '(PMC8122139, JATS line 405); exact supplied kit edition unassigned.')
    cdna_source = 'NEB E7760S Instruction Manual v1.0, April 2017, §§ 4.1–4.4 and FAQ.'
    random_primer = g.product('kit_random_primers', 'Kit-reference random primers', K.OLIGO,
                              inferred=True)
    fragment_buffer = g.product('fragmentation', 'First Strand Synthesis Reaction Buffer',
                                K.CONDITION, inferred=True)
    specificity = g.product('kit_strand_specificity', 'NEBNext Strand Specificity Reagent',
                            K.CONDITION, inferred=True)
    rt_mix = g.product('kit_rt_mix', 'Kit-reference first-strand synthesis enzyme mix',
                       K.CATALYST, inferred=True)
    second_mix = g.product('kit_second_mix', 'Kit-reference second-strand synthesis enzyme mix',
                           K.CATALYST, inferred=True)
    dutp_buffer = g.product('kit_dutp', 'Kit-reference second-strand buffer with dUTP',
                            K.MOLECULAR, inferred=True)
    end_mix = g.product('kit_end_mix', 'Kit-reference end-preparation enzyme mix', K.CATALYST)
    end_buffer = g.product('kit_end_buffer', 'Kit-reference Ultra II End Prep Reaction Buffer',
                           K.CONDITION, inferred=True, source=VENDOR)
    ligation_mix = g.product('kit_ligation_mix', 'Kit-reference ligation master mix', K.CATALYST)
    enhancer = g.product('kit_ligation_enhancer', 'Kit-reference ligation enhancer', K.CONDITION)
    user = g.product('kit_user', 'Kit-reference USER enzyme', K.CATALYST)
    g.react('kit_cdna_components', 'Identify synthesis, end-preparation and ligation contributions in the kit',
            S.GENERIC, ((kit, R.TEMPLATE),),
            (random_primer, fragment_buffer, specificity, rt_mix, second_mix, dutp_buffer,
             end_mix, end_buffer, ligation_mix, enhancer, user),
            changes_molecule=False, source=cdna_source)
    fc = material('fragment_condition', 'POINT-seq fragmentation at 90 °C for 10 min', K.CONDITION)
    primed = g.product('fragment_product', 'Fragmented nascent RNA with random primers',
                       K.MOLECULAR, state=molecule('Fragmented and primed RNA',
                                                  (role('RNA fragments targeting 150–200 nt'),)))
    g.react('fragment', 'Fragment the RNA in the random-priming mixture', S.FRAGMENTATION,
            ((kit_input, R.TEMPLATE), (fragment_buffer, R.CONDITION), (random_primer, R.STRUCTURAL),
             (fc, R.CONDITION)), (primed,), source=SOURCE + '; ' + cdna_source)
    rna_window = Segment('Unassigned RNA fragment window', 'N' * 12, placeholder=True)
    first_window = Segment('First cDNA strand interval', 'N' * 12, placeholder=True)
    first_view = Scene()
    first_view.strand('RNA template', [rna_window])
    first_view.anneal('first cDNA strand', [first_window], to='RNA template',
                      pair=(first_window.name, rna_window.name))
    first_view.note('first cDNA strand', 'Random primer sequence and individual landing sites are unassigned.')
    first = g.product('kit_first_cdna', 'RNA-derived first-strand cDNA preparation',
                      K.MOLECULAR, state=first_view, inferred=True)
    g.react('kit_first_synthesis', 'INFERRED — make random-primed first-strand cDNA',
            S.REVERSE_TRANSCRIPTION, ((primed, R.TEMPLATE), (primed, R.SELF_PRIMER),
                                      (rt_mix, R.CATALYST), (specificity, R.CONDITION)),
            (first,), source=cdna_source)
    duplex = Scene()
    kept_first = first.state.strands['first cDNA strand']
    duplex.strand('first cDNA strand', kept_first.segs,
                  label='First cDNA strand retained into second-strand synthesis')
    second_window = Segment('Complementary second cDNA strand interval', 'N' * 12, placeholder=True)
    duplex.anneal('marked second strand', [second_window], to='first cDNA strand',
                  pair=(second_window.name, first_window.name))
    duplex.note('marked second strand', 'dUTP is supplied for second-strand marking. '
                'Individual positions and occupancy remain unassigned.')
    duplex.strand('RNA processing remnants', [
        role('Possible RNA fragments or residual RNA after second-strand synthesis'),
    ], label='Separate population; exact carryover unassigned')
    second = g.product('kit_second_cdna', 'Directional cDNA duplex preparation', K.MOLECULAR,
                       state=duplex, inferred=True)
    g.react('kit_second_synthesis', 'INFERRED — synthesize the dUTP-marked second strand',
            S.EXTENSION, ((first, R.TEMPLATE), (second_mix, R.CATALYST),
                          (dutp_buffer, R.STRUCTURAL)), (second,), source=cdna_source)
    beads = g.input('cdna_cleanup_beads', 'Kit-reference cDNA cleanup beads',
                    K.SELECTION, inferred=True)
    recovered = g.product('kit_recovered_cdna', 'Recovered directional cDNA duplex',
                          K.MOLECULAR, state=second.state, inferred=True)
    cdna_rejects = g.product('cdna_cleanup_rejects', 'Separated pre-end-preparation cleanup fractions',
                             K.WASTE)
    g.react('kit_cdna_cleanup', 'INFERRED — recover the second-strand cDNA eluate',
            S.CLEANUP, ((second, R.TEMPLATE), (beads, R.SELECTION)), (recovered, cdna_rejects),
            source=cdna_source)
    g.discard(cdna_rejects, 'Outside the retained directional cDNA preparation.')
    g.declare_reviewed_scope((
        'kit_random_primers', 'kit_rt_mix', 'kit_second_mix', 'kit_dutp', 'kit_cdna_components',
        'kit_first_synthesis', 'kit_second_synthesis', 'cdna_cleanup_beads', 'kit_cdna_cleanup',
    ), cdna_source)
    end_insert = Construct(recovered.state.strands['first cDNA strand'].segs,
                           name="Representative first cDNA interval retained through cleanup")
    tailed = dA_tailed_scene(EndPreparedDuplex(end_insert, overhang_inferred=True),
                             label="INFERRED end-prepared directional cDNA")
    for name in ("top", "bottom"):
        tailed.strands[name].mod3 = "OH"
    tailed.note("bottom", "The dUTP-marked second strand is retained. Individual dU positions are unresolved.")
    ready = g.product("kit_end_prepared", "Conditional dA-tailed cDNA duplex",
                      K.MOLECULAR, state=tailed, inferred=True, source=VENDOR)
    g.react("kit_end_prepare", "INFERRED — end-prepare the recovered directional cDNA",
            S.END_REPAIR, ((recovered, R.TEMPLATE), (end_mix, R.CATALYST), (end_buffer, R.CONDITION)),
            (ready,), source=VENDOR)
    contact = deepcopy(ready.state)
    cdna_tip = ready.state.strands["top"].segs[-1].name
    contact.anneal("reference adapter end", [
        Segment("E7337A stem interval", HAIRPIN.right_stem, inferred=True),
        Segment("adapter dT", HAIRPIN.overhang_3, inferred=True),
    ], to="top", pair=("adapter dT", cdna_tip), unpaired=("E7337A stem interval",))
    contact.ligation_end("reference adapter end", "adapter dT", kind="cohesive", polarity="3-prime")
    g.annotate(DetailView(ready.id, "INFERRED — E7337A hairpin contact before ligation",
                          "The E7335 oligo manual and workflow support this local dA/dT contact. "
                          "The view shows the adapter's 3′ stem and dT at the contact; the full hairpin, "
                          "loop and dU are drawn with the adapter input. Every NEBNext Multiplex Oligos "
                          "for Illumina set supplies this same NEBNext Adaptor.",
                          state=contact))
    adapter = g.input("kit_adapter", "E7335 reference USER-dependent hairpin adapter",
                      K.ADAPTER, state=HAIRPIN_ORDER, inferred=True, source=OLIGO_SOURCE)
    diluent = g.input("kit_adapter_diluent", "Reference adapter dilution buffer",
                      K.CONDITION, inferred=True, source=VENDOR)
    diluted = g.product("kit_diluted_adapter", "Prepared diluted NEBNext adapter contribution",
                        K.ADAPTER, state=adapter.state, inferred=True, source=VENDOR)
    g.react("kit_adapter_dilution", "INFERRED — dilute the separately supplied adapter before ligation",
            S.GENERIC, ((adapter, R.TEMPLATE), (diluent, R.CONDITION)), (diluted,),
            changes_molecule=False, source=VENDOR)
    *retained_insert, retained_a = ready.state.strands['top'].segs
    ligated_view = Dumbbell(
        Construct(retained_insert, name=end_insert.name), diluted.state.top(), diluted.state.top(),
        name='Directional cDNA with an E7335 hairpin at each end',
        insert_overhang=retained_a.top, adapter_overhang=HAIRPIN.overhang_3,
        left_stem_length=HAIRPIN.stem_len, right_stem_length=HAIRPIN.stem_len,
    )
    ligated = g.product("kit_ligated", "Conditional adapter-ligated directional cDNA",
                        K.MOLECULAR, state=ligated_view, inferred=True, source=VENDOR)
    g.react("kit_ligate", "INFERRED — ligate NEBNext adapters to end-prepared cDNA",
            S.LIGATION, ((ready, R.TEMPLATE), (diluted, R.STRUCTURAL),
                         (ligation_mix, R.CATALYST), (enhancer, R.CONDITION)), (ligated,),
            source=VENDOR, geometry=reported_adapter_end(
                'E7335 5′-phosphorylated USER-sensitive hairpin', kind='cohesive',
                polarity='3-prime', terminal_sequence=HAIRPIN.overhang_3,
                body_sequence=adapter.state.top()[:-1], substrate_scenes=(ready.state,),
                statement='The oligo guide identifies the compatible dT overhang. '
                          'The modeled hairpin seals to the opposing ligation-ready dA end.'))
    opened_topology = OpenedDumbbell(ligated.state, OPENING, OPENING)
    initiating_strand = opened_first_strand(opened_topology)
    opening_mixture = deepcopy(initiating_strand)
    opening_mixture.strand('Possible second-strand species and fragments', [
        role('dU-bearing second-strand products and other reaction companions'),
    ], label='Second-strand extent and survival unassigned')
    opened = g.product("kit_opened", "USER-treated directional cDNA and reaction products",
                       K.MOLECULAR, state=opening_mixture, chemical_state=opened_topology,
                       inferred=True, source=VENDOR)
    g.react("kit_user_open", "Open the adapter loops and excise dU from the marked second strand",
            S.DIGESTION, ((ligated, R.TEMPLATE), (user, R.CATALYST)), (opened,), source=VENDOR)
    purification = g.input("kit_prepare_beads", "Kit-reference post-ligation SPRI cleanup",
                            K.SELECTION, source=VENDOR)
    precursor = g.product("kit_precursor", "Recovered adapter-bearing directional cDNA for PCR",
                          K.MOLECULAR, state=initiating_strand, chemical_state=opened.chemical_state,
                          inferred=True)
    kit_reject = g.product("kit_reject", "Excluded pre-PCR cleanup fractions", K.WASTE)
    g.react("kit_prepare", "INFERRED — recover the USER-treated library precursor", S.CLEANUP,
            ((opened, R.TEMPLATE), (purification, R.SELECTION)), (precursor, kit_reject),
            source=VENDOR)
    g.discard(kit_reject, "Physical kit workup reject. The source does not assign which workup removes short RNA.")
    polymerase = g.input("pcr_polymerase", "NEBNext Ultra II Q5 Master Mix", K.CATALYST, source=VENDOR)
    reference, first_contact, second_contact = e7335_reference_library(
        precursor.state, precursor.chemical_state.closed.insert)
    primer_views = Scene()
    for name, primer in (("Universal PCR primer", second_contact.primer),
                         ("Index 1 PCR primer", first_contact.primer)):
        parts = list(primer)
        last = parts.pop()
        terminal = Segment("Terminal primer nucleotide", last.top[-1], inferred=True)
        primer_views.strand(name, [
            *parts, Segment(last.name, last.top[:-1], inferred=True), terminal,
        ], label="INFERRED — reference " + name)
        primer_views.mark(name, terminal.name, "Phosphorothioate linkage immediately 5′ of terminal T")
    forward = g.input('pcr_forward', 'E7335 universal primer reference', K.OLIGO,
                      state=UNIVERSAL, inferred=True, source=OLIGO_SOURCE)
    reverse = g.input('pcr_reverse', 'E7335 Index 1 primer reference', K.OLIGO,
                      state=INDEXED, inferred=True, source=OLIGO_SOURCE)
    library_state = Scene.duplex(reference.segments, label=reference.name)
    library = g.product("dna_library", "POINT-seq PCR-produced DNA library", K.LIBRARY,
                        state=library_state, inferred=True,
                        chemical_state={"polymer": "DNA class of source-reported RNA-seq PCR library"})
    g.react("kit_pcr", "Amplify the directional cDNA with the example E7335 primer pair", S.PCR,
            ((precursor, R.TEMPLATE), (forward, R.STRUCTURAL), (reverse, R.STRUCTURAL),
             (polymerase, R.CATALYST)), (library,), source=VENDOR,
            geometry=StrandPCRGeometry(
                precursor.state, (PCRStrandContact('First cDNA strand', reverse.id, INDEXED,
                                                   first_contact.anneal_nt),),
                'The compatible index primer contacts the retained strand. Its daughter provides '
                'the universal PCR primer site. The article does not name its index-primer set.'))
    g.annotate(DetailView(precursor.id, "INFERRED — E7335 physical primer orders",
                          OLIGO_SOURCE + ". Guide references; the article does not name its index-primer set or member.",
                          state=primer_views))
    g.annotate(DetailView("kit_pcr", "INFERRED — E7335 index-primer contact after USER",
                          first_contact.statement, state=first_contact.rows()))
    g.annotate(DetailView("kit_pcr", "INFERRED — E7335 universal-primer contact on a copy",
                          second_contact.statement, state=second_contact.rows()))
    cleanup_source = ("NEB E7760S Instruction Manual v1.0, April 2017, "
                      "§§ 1.10, 2.13, 3.13, 4.9 and 5.9; study cleanup amounts unassigned.")
    recovery_beads = g.input(
        "pcr_cleanup_beads", "SPRIselect or NEBNext sample purification beads",
        K.SELECTION, source=cleanup_source, inferred=True)
    purified = g.product(
        "purified_dna_library", "PCR library recovered by vendor-reference bead purification",
        K.LIBRARY, state=library_state, inferred=True)
    rejects = g.product(
        "pcr_cleanup_rejects", "Separate unretained supernatant, washes and residual beads",
        K.WASTE)
    g.react("pcr_cleanup", "INFERRED vendor workflow — purify the amplified library",
            S.CLEANUP, ((library,R.TEMPLATE),(recovery_beads,R.SELECTION)),
            (purified,rejects), source=cleanup_source)
    g.discard(rejects, "Physical cleanup fractions in the dated vendor reference.")
    aliquot = g.product("loading_aliquot", "Selected POINT-seq DNA-library contribution",
                        K.LIBRARY, state=purified.state)
    remainder = g.product("library_stock", "Untransferred prepared-library stock", K.LIBRARY,
                          state=purified.state)
    g.react('load_allocate','Select source NovaSeq 6000 sequencing contribution',S.SPLIT,
            ((purified,R.TEMPLATE),),(aliquot,remainder),changes_molecule=False)
    g.mark_terminal(Terminal(remainder.id,Disposition.UNRESOLVED,'Library stock outside selected loading contribution.'))
    acquisition_source = "Sousa-Luís et al. 2021, published POINT-seq STAR Methods, mmc2 text line 1662"
    platform = g.input("novaseq_6000","Illumina NovaSeq 6000",K.CONDITION,source=acquisition_source)
    load = g.product("loaded_library","Selected POINT-seq library presented for acquisition",
                     K.LIBRARY,state=aliquot.state)
    g.react("load_library","Present the selected POINT-seq library for paired-end acquisition",
            S.GENERIC,((aliquot,R.TEMPLATE),(platform,R.CONDITION)),(load,),
            changes_molecule=False,source=acquisition_source)
    g.declare_reviewed_scope((platform.id,"load_library"),acquisition_source)
    g.sequence(load,SequencingPlan(library=reference,
        primers=(sp.TRUSEQ['R1'], sp.TRUSEQ['I1'], sp.TRUSEQ['R2']),
        acquired_roles=('Read 1', 'Read 2'), unassigned_roles=('Index 1 (i7)',),
        read_uses={'Read 1': 'include', 'Read 2': 'include'}, limitation=READOUT_DESCRIPTION))
    g.declare_reviewed_scope(("kit_end_buffer", "kit_adapter_diluent", "kit_adapter_dilution"), VENDOR)
    g.declare_reviewed_scope((user.id, specificity.id), VENDOR)
    g.declare_reviewed_scope(SEQ_SCOPE,SOURCE)
    g.declare_reviewed_scope(("pcr_cleanup_beads", "pcr_cleanup"), cleanup_source)
    return g.require_publishable()

SEQ_SCOPE=tuple("""chromatin nun1 nun_resuspend nun2 nun_treat chromatin_recover collected_chromatin chromatin_supernatant pbs chromatin_wash dnase dnase_supplies digest_dna clarification_supply clarify net_dilution dilute polii_beads capture net_washes wash_capture directzol_first extract_first fresh_dnase rna_dnase directzol_second extract_second rna_qa_allocate tapestation rna_qa_assay kit_allocate fragmentation fragment_condition fragment kit_reagents kit_end_prepare kit_adapter kit_ligate kit_user_open kit_prepare_beads kit_prepare kit_precursor pcr_polymerase pcr_forward pcr_reverse kit_pcr dna_library load_allocate loaded_library""".split())

def render_page():
    from chemdraw import MolecularState, Workflow, protocol_graph_panels, workflow_panel
    from page import head,info
    from protocol_views import SequencingReadout, SourceRead, assemble_page

    g = protocol_graph().require_publishable()
    initial = g.materials['chromatin']
    workflow = Workflow(MolecularState(initial.label, tuple(initial.state.rows())), track_graph=False)
    for endpoint, label, note in (
        ('captured', 'Capture Pol II-associated nascent RNA',
         'Detergent treatment and DNase release soluble chromatin material. Anti-Pol II beads retain the associated RNA.'),
        ('kit_input', 'Purify nascent RNA',
         'Two Direct-zol recoveries with intervening DNase yield RNA for library preparation. '
         'A separate sample supplies the TapeStation measurement.'),
        ('fragment_product', 'Fragment and prime the isolated RNA',
         'The POINT-seq method targets 150–200 nt before directional cDNA synthesis.'),
        ('kit_first_cdna', 'Copy the fragmented RNA',
         'The random primer starts the first cDNA strand, which is antisense to the RNA.'),
        ('kit_recovered_cdna', 'Synthesize and recover the directional duplex',
         'The second-strand reaction uses dUTP to mark the original complement.'),
        ('kit_end_prepared', 'Repair the ends and add 3′ dA',
         'End preparation supplies the two ligation-ready termini.'),
        ('kit_ligated', 'Seal a hairpin adapter at each end',
         'The compatible E7335 terminal dT pairs with each fragment dA.'),
        ('kit_precursor', 'Open the hairpins and recover the first cDNA strand',
         'USER opens the dU-containing loops and excises dU from the marked second strand. '
         'Second-strand recovery remains unassigned.'),
        ('dna_library', 'Amplify and index the directional library',
         'The indexed primer adds P7 and i7. The universal primer binds its daughter and supplies P5.'),
        ('loaded_library', 'Recover and submit the duplex',
         'Bead purification retains the prepared library for the paired-end NovaSeq 6000 run.'),
    ):
        output = g.materials[endpoint]
        workflow.react(label, output.state.rows(), name=output.label, note=note)
    return assemble_page(g, (
        head('POINT-seq'),
        '<main class="wrap" data-protocol-complete="true"><h1>POINT-seq</h1>',
        info('<a href="https://doi.org/10.1016/j.molcel.2021.02.034">Sousa-Luís et al. (2021)</a>'),
        '<h2>From Pol-II-associated RNA to directional cDNA</h2>',
        info(f'The publication names E7760S for the directional preparation. Its historical manual '
             f'lists the <a href="{OLIGO_GUIDE}#page=3">compatible E7335 oligos</a> shown here. '
             'The study oligo set and sample index remain open.'),
        workflow_panel(workflow, cls='long'),
        '<details><summary>Full POINT-seq preparation and material outcomes</summary>',
        protocol_graph_panels(g, collapse_precursors=True),
        '</details>',
        '<details><summary>NEBNext adapter, USER and primer-contact references</summary>',
        AnnotationSlot.AFTER_WORKFLOW,
        '</details>',
        SequencingReadout(
            'loaded_library', caption='Inferred directional duplex with the E7335 Index 1 example',
            note='The E7335 contacts place the paired reads at opposite ends of the retained first-strand cDNA.',
            reads=(
                SourceRead('Read 1', None, 'Antisense to the RNA in the first-strand cDNA model.', 'include'),
                SourceRead('Read 2', None, 'RNA-sense sequence from the opposite end of the fragment.', 'include'),
            ),
        ),
        '<details><summary>Method boundary and other POINT branches</summary>',
        '<p>Initial crude-nuclear isolation follows the cited mNET-seq protocol. The April 2017 '
        'E7760S manual supports library preparation and PCR. The vendor-reference PCR cleanup '
        'is a separate handoff before loading. The guide adds USER directly to the ligation. '
        'Study bead choice and exact adapter dilution remain open.</p>',
        '<p>The first chromatin pellet is collected after modified NUN2 treatment and washed '
        'in PBS before digestion. RNA cleanup uses a fresh DNase treatment. Small-RNA loss '
        'is reported during library preparation.</p>',
        '<p>The defining article also reports template-switch POINT-5 and direct-cDNA '
        'POINT-nano. The POINT-5 read analysis calls the initiation-side RNA 5′ end.</p>',
        '</details>', '<p class="research-notes"><a href="01_point.html">Research notes</a></p>', '</main>'))

def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph()
    c('POINT-nano remains RNA before direct-cDNA kit',graph_for_branch('nano').materials['selected_rna'].chemical_state.carrier,'RNA')
    c('POINT-5 does not inherit fragmentation','fragment' in graph_for_branch('5').steps,False)
    c('Fresh second DNase is a distinct supply',g.steps['rna_dnase'].inputs[1].material,'fresh_dnase')
    c('RNA QA is not a production library',g.terminals['rna_qa_result'].disposition,Disposition.QC)
    c('Kit produces DNA library before sequencing',g.materials['dna_library'].chemical_state['polymer'],'DNA class of source-reported RNA-seq PCR library')
    c('Actual source gate',g.publication_problems(),[])
    plan = g.sequencing['loaded_library']
    c('Index PCR supplies both retained sequencing boundaries',
      (plan.library.top().startswith(il.P5), plan.library.top().endswith(il.P7_RC)), (True, True))
    c('Compatible Index 1 primer enters the example i7 segment',
      sp.locate(plan.library, sp.TRUSEQ['I1']).reads_from, 'Index 1 in the oligo copy')
    c('First-strand synthesis uses the retained random-primed RNA', g.steps['kit_first_synthesis'].inputs[1].material,
      'fragment_product')
    c('PCR duplex remains the retained loading structure',
      g.materials['loaded_library'].state, g.materials['dna_library'].state)
    original=Source(sources_root()/'point__10.1016+j.molcel.2021.02.034'/'j.molcel.2021.02.034_PMC8122139.xml.txt','Published defining Methods489–493')
    if have(c,original,label='POINT source branch and analytical scope'):
        text=' '.join(original.path.read_text().split())
        for label,needle in [('POINT-seq kit DNA production','NEBNext Ultra II Directional RNA library prep kit to prepare PCR library'),('Source RNA QA','4150 TapeStation'),('Source second DNase','one Turbo DNase treatment at 37°C for 10 min'),('Source fragmentation','90°C for 10 min')]:c(label,needle in text,True)
    historical = Source(
        original.path.parent / 'manualE7760_Directional_RNA_library_kit_October30_2018.pdf.txt',
        'NEB E7760S v1.0, April 2017, exact vendor archive',
    )
    if have(c, historical):
        manual = ' '.join(historical.path.read_text().split())
        c('Printed historical E7760 revision', 'Version 1.0 4/17' in manual, True)
        c('Printed E7335 compatibility in E7760 §4.8.1A',
          'NEBNext Multiplex Oligos for Illumina (Set 1, NEB #E7335)' in manual, True)
    oligos = Source(original.path.parent / 'manuale7335_v8_0_6_24.pdf.txt', OLIGO_GUIDE)
    if have(c, oligos):
        manual = ''.join(oligos.path.read_text().split())
        hairpin = HAIRPIN_ORDER.top().replace('U', 'dU')
        c('Whole printed E7335 hairpin with chemical modifications',
          '/5Phos/' + hairpin[:-1] + '-s-' + hairpin[-1] in manual, True)
        for primer in (UNIVERSAL, INDEXED):
            order = primer.top()
            c('Whole printed ' + primer.name, order[:-1] + '-s-' + order[-1] in manual, True)
    c.report()

if __name__=='__main__': selftest()
