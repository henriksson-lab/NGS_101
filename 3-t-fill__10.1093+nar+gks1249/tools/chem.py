"""Protocol-owned source-qualified partial chemistry. No public schematic endpoint."""
from copy import deepcopy
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'lib'))
import illumina as il
from chemdraw import Construct, Scene, Segment, complement_segments, feature, iupac_complement, revcomp, workflow_from_protocol_graph, workflow_panel
from protocol_graph import (AnnotationSlot, DepositedReadLayout, DetailView, ProtocolGraph, MaterialKind as K, InputRole as R,
                            StepKind as S, SourceCoverage, SourceItem, SequencingPlan, Terminal, Disposition)
from pcr import PCRStrandContact, StrandPCRGeometry
from adapter_ligation import AdapterLigationGeometry
from protocol_views import deposited_read_layouts, render_annotations
from seqprimers import read_spec, read_spec_table

PAGE_FILE = "3-t-fill.html"

def scene(name, text):
    sc = Scene(); sc.strand(name, [Segment(name, text, placeholder=True)]); return sc

# Supplementary Table 3, 3′T-fill Mpx 06 rows. The terminal 3′ dT has a preceding
# phosphorothioate bond, and the reverse strand carries a 5′ phosphate.
MPX_06 = "GCCTAA"
RUN = 'SRR539265'
RUN_SOURCE = (
    'https://eutils.ncbi.nlm.nih.gov/entrez/eutils/efetch.fcgi?db=sra'
    '&id=SRR539265&rettype=full&retmode=xml'
)
# The literal Table 3 sequence has 15 added Ts after the 58-base P5 arm.
RT_TAIL = "T" * 15 + "VN"
MPX_FEATURE = feature("three_t_fill_mpx", "sample_index", "fixed")


def p7_adapter(index, member):
    backbone = Segment("P7 PE arm", il.PE_PCR_PRIMER_2)
    barcode = Segment(f"Mpx {member}", index, feature=MPX_FEATURE)
    tip = Segment("adapter dT", "T", note="Preceding phosphorothioate bond")
    barcode_rc = Segment(f"opposite Mpx {member}", revcomp(barcode.top), feature=MPX_FEATURE)
    backbone_rc = Segment("opposite P7 PE arm", revcomp(backbone.top))
    scene = Scene()
    scene.strand("P7 top", [backbone, barcode, tip], label=f"P7_T1_for_Mpx_{member}")
    scene.anneal("P7 bottom", [barcode_rc, backbone_rc], to="P7 top",
                  pair=(backbone_rc.name, backbone.name),
                  label=f"P7_T1_rev_Mpx_{member}", mod5="5′ phosphate")
    scene.ligation_end("P7 top", tip.name, kind="cohesive", polarity="3-prime", owner="adapter")
    return scene


def p7_ligation(substrate, adapter):
    # The retained upper 3′ dA pairs with the adapter's dT. The printed
    # phosphate supplies the adapter-side 5′ end for this tracked strand.
    *insert, tail = substrate.strands["cDNA"].segs
    adapter_top = adapter.strands["P7 top"].segs
    adapter_bottom = adapter.strands["P7 bottom"].segs
    sealed = Scene()
    sealed.strand("joined", [*insert, tail, *adapter_bottom], mod5=substrate.strands["cDNA"].mod5,
                  label="INFERRED dA to adapter 5′-phosphate junction")
    sealed.anneal("P7 top", adapter_top, to="joined",
                  pair=(adapter_top[-1].name, tail.name), label="P7 adapter top strand")
    sealed.junction("joined", tail.name, adapter_bottom[0].name)
    opposite = substrate.strands["opposite cDNA"].segs
    sealed.anneal("opposite cDNA", opposite, to="joined",
                  pair=(opposite[-2].name, insert[0].name),
                  label="Retained complementary cDNA")
    sealed.mark("P7 top", adapter_top[-1].name, "Opposite seal remains open")
    adapter_end, = adapter.overhangs
    cDNA_end = next(end for end in substrate.overhangs if end.strand == "cDNA")
    geometry = AdapterLigationGeometry.known(
        "cohesive", substrate, adapter,
        statement="Published Main Methods and Supplementary Table 3 establish "
                  "the dA preparation and P7_T1_Mpx 3′ dT adapter end. "
                  "The tracked sealed strand uses the adapter 5′ phosphate; "
                  "the opposite native seal remains unresolved.",
        contact_pairs=((adapter_end, cDNA_end),),
    )
    return geometry, sealed


def pe1_contact(rt_primer):
    """Selected PE1 contact conditional on second-strand copying through P5."""
    arm, poly_t, _ = rt_primer.strands['BioP5_dT16VN'].segs
    copied_arm = Segment('Complementary copy of the RT-primer P5 arm', revcomp(arm.top),
                         inferred=True)
    copied_tail = Segment('Complementary copy of added dT tract', revcomp(poly_t.top),
                          inferred=True)
    scene = Scene()
    scene.strand('second strand', (copied_tail, copied_arm),
                 label='Conditional second-strand P5-side interval')
    pe1 = Segment('PE PCR Primer 1.0', il.TRUSEQ_P5_FULL)
    scene.anneal('pe1', (pe1,), to='second strand', pair=(pe1.name, copied_arm.name),
                 label='PE1 on the complementary copy')
    return scene

def conditional_fill_template(amplified):
    """Represent the full copied cluster strand before the compatible primer is added.

    The strand is the complement of the amplified library's RT-primer strand: it
    begins at the P7 adapter arm and ends at the copied P5 arm, where the Read 1
    (Genomic DNA) primer site lies upstream of the poly(A) copy.
    """
    arm, poly_t, anchor, transcript, tail, barcode_rc, p7_rc = amplified.strands["top"].segs
    p7_end = Segment('P7 adapter arm', revcomp(p7_rc.top), inferred=True)
    barcode = Segment('Mpx 06 barcode', revcomp(barcode_rc.top), feature=MPX_FEATURE,
                      inferred=True)
    adapter_t = Segment('Adapter-derived T', revcomp(tail.top), inferred=True)
    read1 = len(il.TRUSEQ_READ1)
    target = Segment('Copied P5-side primer site', revcomp(arm.top[-read1:]),
                     inferred=True)
    flow_cell_end = Segment('Copied P5 flow-cell arm', revcomp(arm.top[:-read1]),
                            inferred=True)
    added_tail = Segment('Representative copied poly(A) tract', revcomp(poly_t.top), inferred=True)
    downstream = Segment('Poly(A)-proximal cDNA', transcript.bottom_text()[::-1],
                         placeholder=True, inferred=True)
    n_anchor = Segment('Complement of the N anchor', iupac_complement(anchor.top[1]),
                       placeholder=True, inferred=True)
    v_anchor = anchor.top[0]
    stop = Segment('Complement of the V anchor', iupac_complement(v_anchor), bottom=v_anchor,
                   placeholder=True, inferred=True,
                   note='This complement excludes A, so the dT-only extension has no next complementary substrate.')
    view = Scene()
    view.strand('cluster template', [p7_end, barcode, adapter_t, downstream, n_anchor, stop,
                                     added_tail, target, flow_cell_end],
                label='INFERRED — representative strand on the flow cell')
    return view


def anneal_fill_reference(template):
    view = deepcopy(template)
    site = view.strands['cluster template'].segs[-2]
    primer = Segment('Legacy Genomic DNA sequencing primer reference', il.TRUSEQ_READ1,
                     inferred=True)
    view.anneal('priming strand', [primer], to='cluster template',
                pair=(primer.name, site.name),
                label='INFERRED — compatible legacy primer before fill')
    return view


def extend_fill_contact(primed):
    template = primed.strands['cluster template']
    tail, target = template.segs[-3:-1]
    primer, = primed.strands['priming strand'].segs
    extension = Segment('Unlabeled dT fill', revcomp(tail.top), inferred=True)
    result = Scene()
    result.strand('cluster template', template.segs, label=template.label)
    result.anneal('priming strand', [primer, extension], to='cluster template',
                  pair=(primer.name, target.name),
                  label='INFERRED — compatible legacy primer after fill')
    result.mark('cluster template', 'Complement of the V anchor',
                'First non-A base in this conditional template')
    result.arrow('priming strand', 'Read 1 synthesis starts at the fill boundary')
    result.note('priming strand', 'The same strand carries the original primer and the new '
                'unlabelled dT. Figure 1B starts sequencing after this fill. Native V2 order, '
                'precise register and any residual fill products remain open.')
    return result


def polyadenylated_rna(*, fragment=True):
    """Representative polyadenylated RNA; the selected fragment keeps its 3′ tail."""
    segs = [Segment("RNA insert", "XXXXXX", placeholder=True),
            Segment("RNA bases before poly(A)", iupac_complement(RT_TAIL[-2:])[::-1],
                    placeholder=True),
            Segment("RNA poly(A) binding window", "A" * len(RT_TAIL[:-2]), inferred=True)]
    if not fragment:
        segs.insert(0, Segment("Upstream mRNA", "XXXXXXXX", placeholder=True))
    sc = Scene()
    sc.strand("RNA", segs, label=("INFERRED — selected polyadenylated RNA fragment" if fragment
                                 else "INFERRED — representative polyadenylated mRNA"))
    return sc


def anchored_rt_contact(rt_primer, *, copied=False):
    """Selected 3′-fragment contact with the printed biotinylated RT primer."""
    primer = list(rt_primer.strands["BioP5_dT16VN"].segs)
    arm, poly_t, _ = primer
    transcript = Segment("RNA insert", "XXXXXX", placeholder=True)
    boundary = Segment("RNA bases before poly(A)", primer[-1].bottom_text()[::-1],
                       placeholder=True)
    poly_a = Segment("RNA poly(A) binding window", "A" * len(poly_t.top), inferred=True)
    if copied:
        primer.append(Segment("Copied transcript", "xxxxxx", placeholder=True))
    sc = Scene()
    sc.strand("RNA", (transcript, boundary, poly_a),
              label="INFERRED — selected polyadenylated RNA fragment")
    sc.anneal("primer", primer, to="RNA", pair=(poly_t.name, poly_a.name),
              unpaired=(arm.name,), mod5="biotin",
              label="Primer-initiated first cDNA strand" if copied else "Anchored BioP5 primer")
    return sc


def retained_second_strand(first_strand):
    """An illustrative duplex that copied through the P5 arm."""
    top = first_strand.strands["primer"].segs
    opposite = complement_segments(top)
    sc = Scene()
    sc.strand("first cDNA", top, mod5="biotin",
              label="INFERRED — selected first cDNA retained after second-strand synthesis")
    sc.anneal("second cDNA", opposite, to="first cDNA",
              pair=(opposite[-1].name, top[0].name))
    return sc


def prepared_cdna(substrate, *, tailed=False):
    first_name, second_name = ("cDNA", "opposite cDNA") if tailed else ("first cDNA", "second cDNA")
    first = substrate.strands[first_name]
    second = substrate.strands[second_name]
    top, bottom = list(first.segs), list(second.segs)
    if tailed:
        top.append(Segment("upper 3′ dA", "A", inferred=True))
        bottom.append(Segment("lower 3′ dA", "A", inferred=True))
    state = Scene()
    state.strand("cDNA", top, label="Selected cDNA duplex", mod5=first.mod5)
    state.anneal("opposite cDNA", bottom, to="cDNA",
                 pair=(second.segs[-1].name, first.segs[0].name))
    if tailed:
        state.overhang("cDNA", top[-1].name, polarity="3-prime", owner="substrate")
        state.overhang("opposite cDNA", bottom[-1].name, polarity="3-prime", owner="substrate")
    return state


def op(g, key, x, label, kind=S.MAGIC, *, reagent='Source mixture; internal chemistry unassembled',
       product=None, structural=(), state=None):
    catalyst = kind in {S.DIGESTION, S.END_REPAIR, S.EXTENSION, S.TAILING, S.REVERSE_TRANSCRIPTION, S.LIGATION, S.DEPHOSPHORYLATION, S.PHOSPHORYLATION}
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

CLEAN_STEPS = {
    'rna_clean': 'Purify the fragmented RNA on beads',
    'rt_clean': 'Purify the first-strand product on beads',
    'second_clean': 'Purify the double-stranded cDNA on beads',
    'capture_wash': 'Wash the captured cDNA on the streptavidin beads',
    'end_wash': 'Wash the end-repaired cDNA on beads',
    'tail_wash': 'Wash the dA-tailed cDNA on beads',
    'ligation_wash': 'Wash away unligated adapter',
    'pcr_clean': 'Purify the amplified library on beads',
    'library_recovery': 'Recover the selected library',
}


def clean(g, key, x, label, *, retain_state=False):
    # The bench detail is a condition input; the visible step names the change.
    condition = g.input(key + '_condition', label, K.CONDITION)
    step_label = CLEAN_STEPS.get(key, label)
    kept = g.product(key + '_kept', 'Source physically recovered fraction; carryover/yield unquantified',
                     K.MOLECULAR, state=x.state if retain_state else None)
    waste = g.product(key + '_waste', 'Actual separated cleanup fractions; no perfect classification assumed', K.WASTE)
    g.react(key, step_label, S.CLEANUP, ((x, R.TEMPLATE), (condition, R.CONDITION)), (kept, waste))
    g.discard(waste, 'Actual physical separation rather than computational removal.'); return kept

def qc(g, key, x, label):
    kept = g.product(key + '_kept', 'Source retained preparation', K.MOLECULAR)
    assay = g.product(key + '_aliquot', 'Separate analytical aliquot; no return to library assumed', K.QC)
    g.react(key, label, S.SPLIT, ((x, R.TEMPLATE),), (kept, assay))
    g.mark_terminal(Terminal(assay.id, Disposition.QC, 'Source analytical aliquot.')); return kept

READS = (
    read_spec("Read 1", "unassigned", "Poly(A)-proximal cDNA sequence after unlabeled T-fill", "include"),
    read_spec("Read 2", "unassigned", "Inline sample barcode from the opposite direction", "demultiplex"),
)

SOURCE='PublishedPMC3597643 Methods46–59/Fig1; correctionPMC3695521 changesculture sugar1to2percent. Supplementary Table 3 first page reviewed for this ligation pass.'
def protocol_graph():
    g=ProtocolGraph('3primeT-fill — selected published main path',authority=SOURCE,representation='published_instance')
    x=g.input('rna','Prepared RNA for the YPGal yeast replicate GSM985061, with reported spike controls',
              K.MOLECULAR,primary=True,state=polyadenylated_rna(fragment=False),inferred=True)
    x=op(g,'fragment',x,'Fragment the RNA; the 3′ fragment keeps the poly(A) tail',S.FRAGMENTATION,
         reagent='80 °C for 5 min in Tris-acetate, KOAc and MgOAc fragmentation buffer',
         product='Fragmented RNA; the selected 3′ fragment carries the poly(A) tail',
         state=polyadenylated_rna())
    x=clean(g,'rna_clean',x,'1.5× AMPure XP; elute in 12.8 µL EB',retain_state=True)
    rtin=g.product('rt_input','11.2 µL of the 12.8 µL eluate',K.MOLECULAR,state=x.state)
    rem=g.product('rna_remainder','Remaining 1.6 µL eluate; fate unassigned',K.MOLECULAR,state=x.state)
    g.react('rna_aliquot','Take the RT input from the purified RNA',S.SPLIT,((x,R.TEMPLATE),),(rtin,rem),
            changes_molecule=False)
    g.mark_terminal(Terminal(rem.id,Disposition.UNRESOLVED,'Unassigned remainder'))
    rt_state = Scene()
    rt_state.strand("BioP5_dT16VN", [Segment("P5 PE arm", il.TRUSEQ_P5_FULL),
                                    Segment("literal Table 3 poly(dT)", RT_TAIL[:-2]),
                                    Segment("VN anchor", RT_TAIL[-2:], placeholder=True,
                                            bottom=iupac_complement(RT_TAIL[-2:]))],
                    label="BioP5_dT16VN", mod5="5′ biotin")
    primer = g.input("rt_primer", "5′-biotinylated BioP5_dT16VN",
                     K.OLIGO, state=rt_state)
    rt_source = "Published Methods, Library preparation and Supplementary Table 3"
    rt_nt = g.input("rt_dntps", "1 µL of 10 mM dNTP stock added before RT", K.MOLECULAR)
    rt_condition = g.input("rt_preanneal_conditions", "65 °C for 5 min, then transfer to ice", K.CONDITION)
    primed = g.product("rt_primed", "Prepared RNA and anchored BioP5 primer mixture",
                      K.MOLECULAR, state=anchored_rt_contact(rt_state), inferred=True)
    g.react("rt_preanneal", "INFERRED — anneal the anchored BioP5 primer at the RNA poly(A) boundary",
            S.HYBRIDIZATION, ((rtin, R.TEMPLATE), (primer, R.STRUCTURAL),
                              (rt_nt, R.NUCLEOTIDES), (rt_condition, R.CONDITION)),
            (primed,), source=rt_source)
    enzyme = g.input("rt_reagent", "SuperScript II reverse transcriptase", K.CATALYST)
    rt_buffer = g.input("rt_conditions", "First-strand buffer, DTT, actinomycin D and RNasin",
                        K.CONDITION, source=rt_source)
    prehold = g.input("rt_buffer_prehold", "Two-minute hold at 42 °C before enzyme addition",
                      K.CONDITION, source=rt_source)
    prepared = g.product("rt_ready", "Primed RNA prepared for reverse transcriptase addition",
                         K.MOLECULAR, state=primed.state, inferred=True)
    g.react("equilibrate_rt", "Equilibrate the primed RNA with the remaining RT reagents",
            S.THERMAL_TREATMENT, ((primed, R.TEMPLATE), (rt_buffer, R.CONDITION),
                                  (prehold, R.CONDITION)), (prepared,), changes_molecule=False,
            source=rt_source)
    copying_hold = g.input("rt_copying_hold", "Source 42 °C, 50-minute copying incubation",
                           K.CONDITION, source=rt_source)
    first = g.product("rt_product", "Selected biotinylated RNA/cDNA hybrid and reaction companions",
                     K.MOLECULAR, state=anchored_rt_contact(rt_state, copied=True), inferred=True)
    g.react("rt", "INFERRED — extend the anchored first-strand primer",
            S.REVERSE_TRANSCRIPTION, ((prepared, R.TEMPLATE), (primer, R.STRUCTURAL),
                                       (enzyme, R.CATALYST), (copying_hold, R.CONDITION)),
            (first,), source=rt_source)
    stop_heat = g.input('rt_stop_heat', '70 °C for 15 min', K.CONDITION)
    stopped_rt = g.product('stopped_rt', 'Heat-inactivated first-strand preparation',
                           K.MOLECULAR, state=first.state, inferred=True)
    g.react('stop_rt', 'Heat-inactivate SuperScript II before first-strand purification',
            S.THERMAL_TREATMENT, ((first, R.TEMPLATE), (stop_heat, R.CONDITION)),
            (stopped_rt,), changes_molecule=False, source=rt_source)
    x = clean(g, 'rt_clean', stopped_rt, '1.5× AMPure, elute in 40 µL', retain_state=True)
    x=op(g,'second_strand',x,'INFERRED — synthesize the complementary cDNA strand with RNase H and DNA polymerase I',
         S.EXTENSION,reagent='RNase H, DNA polymerase I and dNTP buffer, 16 °C for 2.5 h',
         product='Biotinylated cDNA duplex plus other reaction material',
         state=retained_second_strand(x.state))
    x=clean(g,'second_clean',x,'0.8× AMPure, elute in 20 µL',retain_state=True)
    beads=g.input('beads','20 µL Dynabeads M-280 streptavidin',K.SELECTION)
    b=g.product('bound','Biotin-associated cDNA on beads with possible carryover',K.MOLECULAR,state=x.state)
    w=g.product('unbound','Unbound fraction',K.WASTE)
    g.react('capture','Capture biotinylated cDNA on M-280 beads',S.AFFINITY_CAPTURE,
            ((x,R.TEMPLATE),(beads,R.SELECTION)),(b,w));g.discard(w,'Unbound material removed from the beads')
    x=clean(g,'capture_wash',b,'Two B&W washes and an EB wash',retain_state=True)
    x = op(g, 'end_repair', x, 'INFERRED — End repair yields a selected blunt cDNA duplex',
           S.END_REPAIR, reagent='Historical NEBNext DNA Sample Prep Master Mix Set 1',
           product='End-repaired bead-associated cDNA', state=prepared_cdna(x.state))
    x = clean(g, 'end_wash', x, 'Wash beads twice with B&W and once with EB', retain_state=True)
    x = op(g, 'a_tail', x, 'INFERRED — Add opposing 3′ dA overhangs to the selected duplex',
           S.TAILING, reagent='Klenow exo-minus, NEBuffer 2 and dATP',
           product='dA-tailed bead-associated cDNA', state=prepared_cdna(x.state, tailed=True))
    x = clean(g, 'tail_wash', x, 'Wash the dA-tailed cDNA and resuspend beads in EB',
              retain_state=True)
    adapter_state = p7_adapter(MPX_06, '06')
    ligation_geometry, sealed_end = p7_ligation(x.state, adapter_state)
    adapter = g.input("p7_adapter", "Mpx 06 P7 adapter for the GCCTAA(T) sample",
                      K.ADAPTER, state=adapter_state,
                      source='GEO GSM985061 reverse-side barcode and 3′T-fill Supplementary Table 3')
    ligase = g.input("ligase", "T4 DNA ligase", K.CATALYST)
    ligation_buffer = g.input("ligation_buffer", "Quick Ligation buffer", K.CONDITION)
    ligated = g.product("ligate_product", "Adapter-ligated preparation with physical "
                        "companions, local junction shown", K.MOLECULAR, state=sealed_end)
    g.react("ligate", "P7_T1_Mpx adapter ligation", S.LIGATION,
            ((x, R.TEMPLATE), (adapter, R.STRUCTURAL), (ligase, R.CATALYST),
             (ligation_buffer, R.CONDITION)), (ligated,), geometry=ligation_geometry)
    x = ligated
    x = clean(g, 'ligation_wash', x, 'Four B&W washes and an EB wash; resuspend in 50 µL',
              retain_state=True)
    prod = g.product('pcr_beads', '24 µL of 50 µL bead resuspension; '
                     'representative retained P7 junction shown', K.MOLECULAR, state=x.state)
    left = g.product('bead_remainder', '26 µL beads; fate unassigned',
                     K.MOLECULAR, state=x.state)
    pcr_source = 'Wilkening et al. published Library preparation, PMC3597643 line 52'
    g.react('pcr_aliquot', 'Take part of the bead-bound library into PCR',
            S.SPLIT, ((x, R.TEMPLATE),), (prod, left), changes_molecule=False, source=pcr_source)
    g.mark_terminal(Terminal(left.id, Disposition.UNRESOLVED,
                             'Bead resuspension outside the source PCR aliquot.'))
    g.annotate(DetailView(
        prod.id, 'INFERRED — PE Primer 1.0 on a copied P5 arm',
        'The full primer pairs with the complement of the printed RT-primer arm '
        'if second-strand copying reached that arm. Native occupancy remains open.',
        state=pe1_contact(rt_state)))
    # Illumina PE DNA (Obsolete), document 1000000002694 v22.
    primers = []
    for key, name, sequence in (
        ('pe1', 'PE PCR Primer 1.0', il.TRUSEQ_P5_FULL),
        ('pe2', 'PE PCR Primer 2.0', il.PE_PCR_PRIMER_2),
    ):
        order = Construct([Segment(name, sequence)], name=name)
        primers.append(g.input(key, name, K.OLIGO, state=order))
    phusion = g.input('pcr_reagent', 'Phusion Master Mix', K.CATALYST)
    amplified = Scene.duplex(list(prod.state.strands['joined'].segs),
                            label='INFERRED — selected PCR duplex with the Mpx 06 barcode')
    amplified.mark('top', 'opposite Mpx 06', 'Complement of the sample barcode on the copied strand')
    x = g.product('pcr_product', 'Physical PCR mixture before recovery',
                  K.MOLECULAR, state=amplified)
    pcr_program = g.input('pcr_program', '30 s at 96 °C; 18 cycles of 10 s at 96 °C, 10 s at 65 °C '
                          'and 10 s at 72 °C; 5 min at 72 °C', K.CONDITION, source=pcr_source)
    g.react('pcr', 'Amplify the library with PE PCR Primers 1.0 and 2.0', S.PCR,
            ((prod, R.TEMPLATE), (phusion, R.CATALYST), (pcr_program, R.CONDITION),
             (primers[0], R.STRUCTURAL), (primers[1], R.STRUCTURAL)), (x,),
            geometry=StrandPCRGeometry(
                prod.state,
                (PCRStrandContact('joined', primers[1].id,
                                  primers[1].state,
                                  len(il.PE_PCR_PRIMER_2)),),
                'PE2 can bind the retained P7-derived region after denaturation. '
                'The PE1 contact remains conditional on second-strand copying. '
                'The complete native bead-bound duplex and PCR product remain unresolved.'),
            source=pcr_source)
    x = clean(g, 'pcr_clean', x, 'Recover the amplified library with 1.8× AMPure',
              retain_state=True)
    cassette = g.input('library_size_selection_condition', '2% e-Gel SizeSelect cassette', K.SELECTION)
    selected = g.product('selected_library', 'Selected approximately 300 bp library fraction',
                         K.MOLECULAR, state=x.state)
    excluded = g.product('outside_library_window', 'Material outside the collected size class', K.WASTE)
    g.react('library_size_selection', 'Select the 300 bp fraction on the 2% e-Gel',
            S.SELECTION, ((x, R.TEMPLATE), (cassette, R.SELECTION)), (selected, excluded))
    g.discard(excluded, 'Gel fractions outside the collected size class.')
    x = clean(g, 'library_recovery', selected, 'Recover the selected 300 bp library for cBot loading',
              retain_state=True)
    loading = g.input('cluster_loading', 'Library loading on the source cBot', K.CONDITION)
    loaded = g.product('cluster_loaded', 'Recovered library in the cBot template supply',
                       K.MOLECULAR, state=x.state)
    g.react('load_cbot', 'Load the recovered library onto the cBot', S.GENERIC,
            ((x, R.TEMPLATE), (loading, R.CONDITION)), (loaded,), changes_molecule=False)
    x = op(g, 'cluster', loaded, 'INFERRED — representative cluster strand before cBot priming',
           reagent='Source cBot flow cell and cluster reagents; exact recipe unresolved',
           product='Surface-bound templates before priming; exact preparation remains open',
           state=conditional_fill_template(loaded.state))
    fill_source = 'Main Methods, The 3′T-fill reaction, and Figure 1b'
    fill_stock = g.input('fill_solution', 'Published cBot T-fill solution', K.MOLECULAR)
    sequencing_primer = g.product('seq_primer', '0.8 µL of 100 µM Illumina Genomic DNA Sequencing primer V2',
                                  K.OLIGO)
    dttp = g.product('fill_dttp', '3 µL of 10 mM unlabelled dTTP', K.MOLECULAR)
    phusion_fill = g.product('fill_phusion', '3 µL non-hot-start Phusion polymerase at 2 U/µL', K.CATALYST)
    taq_fill = g.product('fill_taq', '2 µL Taq polymerase E at 5 U/µL', K.CATALYST)
    fill_buffer = g.product('fill_buffer', '20 µL of 5× Phusion HF buffer', K.CONDITION)
    fill_water = g.product('fill_water', '101 µL water in the same T-fill solution', K.CONDITION)
    primer_environment = g.product(
        'fill_template', 'Surface-bound template in the replacement T-fill solution',
        K.MOLECULAR, state=x.state, inferred=True)
    replaced_buffer = g.product('replaced_priming_buffer', 'Displaced original cBot priming buffer',
                                K.WASTE)
    carried_fill = g.product('loaded_fill_solution','The replacement T-fill solution in the cBot',
                              K.MOLECULAR)
    g.react('exchange_fill_buffer', 'Replace the cBot priming buffer with the T-fill solution',
            S.CLEANUP, ((x,R.TEMPLATE),(fill_stock,R.STRUCTURAL)),
            (primer_environment,replaced_buffer,carried_fill), source=fill_source, changes_molecule=False)
    g.discard(replaced_buffer, 'The study replaces this buffer before primer alignment.')
    g.react('fill_components', 'Identify the contributors in the same T-fill solution',
            S.GENERIC, ((carried_fill, R.TEMPLATE),),
            (sequencing_primer, dttp, phusion_fill, taq_fill, fill_buffer, fill_water),
            changes_molecule=False, source=fill_source)
    primed = g.product('fill_primed', 'Cluster preparation with sequencing primer aligned '
                       'upstream of the poly(A) tract', K.MOLECULAR,
                       state=anneal_fill_reference(primer_environment.state), inferred=True)
    priming_conditions = g.input('fill_priming_incubation',
                                 'Single cBot priming and dT-fill incubation at 60 °C for 5 min',
                                 K.CONDITION, source=fill_source)
    fill_reagents = (
        (dttp, R.NUCLEOTIDES), (phusion_fill, R.CATALYST), (taq_fill, R.CATALYST),
        (fill_buffer, R.CONDITION), (fill_water, R.CONDITION), (priming_conditions, R.CONDITION),
    )
    retained_fill = tuple(
        (g.product('retained_' + reagent.id, reagent.label, reagent.kind,
                   state=reagent.state, source=fill_source), role)
        for reagent, role in fill_reagents
    )
    g.react('fill_anneal', 'INFERRED — align the compatible primer during the cBot incubation',
            S.HYBRIDIZATION, ((primer_environment, R.TEMPLATE), (sequencing_primer, R.STRUCTURAL),
                              *fill_reagents),
            (primed, *(reagent for reagent, _ in retained_fill)), source=fill_source)
    filled = g.product('filled_clusters', 'Surface-bound clusters after local poly(A)-directed dT fill-in',
                    K.MOLECULAR, state=extend_fill_contact(primed.state), inferred=True)
    g.react('t_fill', 'INFERRED — extend the primer in the same cBot incubation',
            S.EXTENSION, ((primed, R.TEMPLATE), (primed, R.SELF_PRIMER), *retained_fill),
            (filled,), source=fill_source)
    hiseq = g.input('hiseq_context', 'Source HiSeq 2000 acquisition', K.CONDITION,
                    source=fill_source)
    lib = g.product('library', 'Filled clusters entering paired-end acquisition',
                    K.LIBRARY, state=filled.state, inferred=True, source=fill_source)
    g.react('transfer_hiseq', 'Start HiSeq acquisition from the T-filled clusters',
            S.GENERIC, ((filled,R.TEMPLATE),(hiseq,R.CONDITION)), (lib,),
            changes_molecule=False, source=fill_source)
    g.declare_reviewed_scope((hiseq.id, 'transfer_hiseq', lib.id), fill_source)
    g.declare_reviewed_scope(("rt_dntps", "rt_preanneal_conditions", "rt_preanneal", "rt_conditions",
                              prehold.id, "equilibrate_rt", copying_hold.id), rt_source)
    g.declare_reviewed_scope(
        ('fill_solution', 'fill_components', 'exchange_fill_buffer', 'fill_priming_incubation', 'fill_anneal', 't_fill'),
        fill_source + '; compatible legacy primer reference from Illumina document 1000000002694 v01 p. 33')
    g.sequence(lib, SequencingPlan(acquired_roles=tuple(read.read for read in READS),
                                  read_uses={'Read 1': 'include', 'Read 2': 'demultiplex'},
                                  deposited_reads=(DepositedReadLayout(
                                      RUN, (('Read 1', 101), ('Read 2', 101)), RUN_SOURCE,
                                  ),),
                                  limitation='The cBot-prepared, T-filled clusters proceed to HiSeq 2000. '
                                             'The matched deposit stores 101 bases for each mate. '
                                             'Native primer landing and the programmed cycle mask remain open. '
                                             'The methods trim poly(A) and adapter sequence from '
                                             'demultiplexed reads before alignment.'))
    g.declare_reviewed_scope((
        'rna', 'fragment', 'fragment_reagent', 'rna_clean', 'rna_clean_condition', 'rna_aliquot',
        'rt', 'rt_reagent', 'rt_stop_heat', 'stop_rt', 'rt_clean', 'rt_clean_condition', 'second_strand', 'second_strand_reagent',
        'second_clean', 'second_clean_condition', 'beads', 'capture', 'capture_wash',
        'capture_wash_condition', 'end_repair', 'end_repair_reagent', 'end_wash',
        'end_wash_condition', 'a_tail', 'a_tail_reagent', 'tail_wash', 'tail_wash_condition',
        'ligase', 'ligate', 'ligation_buffer', 'ligation_wash', 'ligation_wash_condition',
        'pcr_aliquot', 'pcr', 'pcr_reagent', 'pcr_program', 'pcr_clean', 'pcr_clean_condition',
        'library_size_selection', 'library_size_selection_condition', 'library_recovery', 'library_recovery_condition',
        'cluster_loading', 'load_cbot', 'cluster', 'cluster_reagent',
    ), 'Published Main Methods, 3′T-fill library construction and The 3′T-fill reaction')
    g.declare_reviewed_scope(('rt_primer', 'p7_adapter'), 'Published Supplementary Table 3, 3′T-fill rows')
    g.declare_reviewed_scope(
        ('pe1', 'pe2'), 'Published Main Methods and Illumina document 1000000002694 v01 p. 34, PE DNA')
    g.add_source_item(SourceItem(
        'cbot_v2_stock', 'Historical genomic DNA sequencing primer V2 for cBot fill',
        'The yeast original names this exact V2 stock. The legacy Illumina Genomic DNA '
        'primer supports the conditional local contact, but does not establish historical '
        'V2 order, register or occupied geometry.'))
    g.add_source_item(SourceItem(
        'selected_hiseq_acquisition', 'Paired HiSeq 2000 readout for the GCCTAA(T) sample',
        'Figure 1 identifies the mate roles. GEO GSM985061 specifies the reverse-side '
        'GCCTAA(T) barcode and SRR539265 run statistics give two fixed 101-base stored '
        'mates. The programmed cycle mask and exact native primer landings remain open.'))
    g.cover_source_item(SourceCoverage('selected_hiseq_acquisition', 'modelled', 'transfer_hiseq'))
    # 2026-12-21 wave-4 review: Genomic DNA Sequencing Primer V2 is a standard
    # Illumina sequencing primer. Under the 2026-12-20 standard-chemistry rule it is
    # drawn, marked inferred, from Illumina document 1000000002694 (Read 1 /
    # Genomic DNA primer sequence) without an exact historical kit revision.
    g.cover_source_item(SourceCoverage('cbot_v2_stock', 'modelled', 'fill_anneal'))
    return g


OPEN_ROUTE_OMITS = frozenset({
    'rna_clean', 'rna_aliquot', 'rt_clean', 'second_clean',
    'capture_wash', 'end_wash', 'tail_wash', 'ligation_wash', 'pcr_aliquot', 'pcr_clean',
    'library_recovery', 'load_cbot', 'exchange_fill_buffer', 'transfer_hiseq',
})


def render_page():
    from chemdraw import panel
    from model_completeness import markup
    from page import head, info

    graph = protocol_graph()
    plan = graph.sequencing['library']
    title = '3′T-fill'
    publishable = graph.publishable
    completion = ' data-protocol-complete="true"' if publishable else ''
    return '\n'.join((
        head(title), f'<main class="wrap"{completion}><h1>{title}</h1>',
        markup(graph) if publishable else '',
        '<p><a href="01_chem.html">Research notes</a></p>',
        info('Yeast poly(A) RNA fragments, YPGal replicate 2 with the Mpx 06 barcode '
             '(GEO GSM985061). A biotinylated anchored oligo(dT) primer carrying the P5 arm '
             'copies the 3′ end; a barcoded P7 adapter is ligated to the other end. On the '
             'cBot, unlabelled dTTP fills the poly(A) stretch before sequencing starts. '
             'The P7 junction, PCR contacts and the fill primer contact are inferred; the '
             'study names Illumina Genomic DNA Sequencing Primer V2, drawn here from '
             'Illumina’s published Read 1 sequence. '
             '<a href="#sequencing-readout">Sequencing readout</a>'),
        '<h2>From polyadenylated RNA to T-filled clusters</h2>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library', omit_unchanged=OPEN_ROUTE_OMITS)),
        '<section id="sequencing-readout" class="sequencing-run">',
        '<h2>Sequencing readout</h2>',
        info('Unlabeled dT fill carries the primer through the poly(A) tract. Read 1 starts '
             'at the transcript’s 3′ boundary after that fill. Read 2 identifies the inline '
             'Mpx 06 sample barcode from the opposite end. The matched HiSeq 2000 deposit '
             'stores 101 bases for each mate.'),
        panel(graph.materials['library'].state.rows(),
              caption='INFERRED — T-filled cluster strand entering Read 1. The GEO sample '
                      'reports the GCCTAA(T) barcode, read from the P7 end by Read 2.'),
        read_spec_table(READS, plan.limitation),
        '</section>',
        '<details><summary>Deposited read lengths and sample record</summary>',
        deposited_read_layouts(plan),
        '</details>',
        '<details><summary>Every cleanup and transfer in the library preparation</summary>',
        workflow_panel(workflow_from_protocol_graph(graph, 'library')),
        '</details>',
        '<details><summary>Conditional adapter and primer references</summary>',
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        '</details>',
        '</main>',
    ))

def selftest():
    import xml.etree.ElementTree as ET
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph()
    c('RT uses the primed aliquot after equilibration',
      tuple(g.steps[key].inputs[0].material for key in ('rt_preanneal', 'equilibrate_rt', 'rt')),
      ('rt_input', 'rt_primed', 'rt_ready'))
    c('PCRusesactual24ulaliquot',g.steps['pcr'].inputs[0].material,'pcr_beads')
    end_repaired = g.materials[g.steps['end_repair'].outputs[0]].state.strands['cDNA']
    tailed = g.materials[g.steps['a_tail'].outputs[0]].state.strands['cDNA']
    c('A-tailing retains the same biotinylated cDNA',
      (tailed.mod5, tailed.segs[:-1]), ('biotin', end_repaired.segs))
    c('Unusedbeadsremainunresolved',g.terminals['bead_remainder'].disposition,Disposition.UNRESOLVED)
    c('T-fill annealing follows buffer exchange on the clustered substrate',
      (g.steps['exchange_fill_buffer'].inputs[0].material,
       g.steps['fill_anneal'].inputs[0].material), ('cluster_product', 'fill_template'))
    c('T-fill extends the primed cluster preparation',
      g.steps['t_fill'].inputs[0].material, 'fill_primed')
    fill = g.materials['filled_clusters'].state
    c('The copied anchor excludes A immediately beyond the unlabeled dT fill',
      (fill.strands['cluster template'].segs[5].top,
       fill.strands['priming strand'].segs[-1].top),
      ('B', RT_TAIL[:-2]))
    ligated = g.materials['ligate_product'].state
    c('The ligated parent retains separate complementary cDNA and P7 strands',
      (ligated.strands['opposite cDNA'].partner, ligated.strands['P7 top'].partner),
      ('joined', 'joined'))
    c('Actualcaptureunboundseparated',g.terminals['unbound'].disposition,Disposition.DISCARD)
    c('Reviewed endpoint is publishable',g.publication_problems(),[])
    src=Source(sources_root()/'3-t-fill__10.1093+nar+gks1249'/'PMC3695521_PMC3695521.xml.txt','get_sources --slugs 3-t-fill__10.1093+nar+gks1249')
    if have(c,src,label='formalcorrection'):c('Correctionaffectsculturesugar','2% glucose and galactose' in src.path.read_text(),True)
    table = Source(src.path.parent /
                   "nar_gks1249_supp_supp_gks1249_nar-02564-met-k-2012-File009.pdf.txt",
                   "Published Supplementary Table 3, 3′T-fill rows")
    if have(c, table, label="Supplementary Table 3"):
        rows = set(table.path.read_text().splitlines())
        c("Mpx 06 top arm and phosphorothioate match Table 3",
          il.PE_PCR_PRIMER_2 + MPX_06 + "*T" in rows, True)
        c("Mpx 06 opposite arm and 5′ phosphate match Table 3",
          "[Phos]" + revcomp(il.PE_PCR_PRIMER_2 + MPX_06) in rows, True)
        c("Full RT oligo and 5′ biotin match Table 3",
          "[Btn]" + il.TRUSEQ_P5_FULL + RT_TAIL in rows, True)
    archive = Source(src.path.parent / f"sra-{RUN}-full.xml", RUN_SOURCE)
    if have(c, archive, label="Matched YPGal replicate archive"):
        root = ET.parse(archive.path)
        run = root.find(f".//RUN[@accession='{RUN}']")
        stats = run.find("Statistics")
        observed = tuple((int(read.get("average")), read.get("stdev"),
                          read.get("count") == stats.get("nspots"))
                         for read in stats.findall("Read"))
        declared, = g.sequencing['library'].deposited_reads
        c("Both declared stored mate lengths match the fixed per-spot archive statistics",
          observed, tuple((bases, "0", True) for _, bases in declared.reads))
    c.report()
if __name__=='__main__':selftest()
