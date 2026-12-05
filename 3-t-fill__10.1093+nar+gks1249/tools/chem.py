"""Protocol-owned source-qualified partial chemistry. No public schematic endpoint."""
from pathlib import Path
import sys
sys.path.insert(0, str(Path(__file__).resolve().parents[2] / 'lib'))
import illumina as il
from chemdraw import Scene, Segment, complement_segments, feature, revcomp, workflow_from_protocol_graph, workflow_panel
from protocol_graph import (AnnotationSlot, DetailView, ProtocolGraph, MaterialKind as K, InputRole as R,
                            StepKind as S, SourceItem, SequencingPlan, Terminal, Disposition)
from pcr import PCRGeometry
from adapter_ligation import AdapterLigationGeometry
from protocol_views import render_annotations
from seqprimers import read_spec, read_spec_table

PAGE_FILE = "3-t-fill.html"

def scene(name, text):
    sc = Scene(); sc.strand(name, [Segment(name, text, placeholder=True)]); return sc

# Supplementary Table 3, 3′T-fill rows. The Mpx_01 3′ dT has a preceding
# phosphorothioate bond, and the reverse strand carries a 5′ phosphate.
MPX_01 = "CGTGAT"
# The literal Table 3 sequence has 15 added Ts after the 58-base P5 arm.
RT_TAIL = "T" * 15 + "VN"
MPX_FEATURE = feature("three_t_fill_mpx", "sample_index", "fixed")


def p7_ligation():
    backbone = Segment("P7 PE arm", il.PE_PCR_PRIMER_2)
    barcode = Segment("Mpx 01", MPX_01, feature=MPX_FEATURE)
    tip = Segment("adapter dT", "T", note="Preceding phosphorothioate bond")
    barcode_rc = Segment("opposite Mpx 01", revcomp(barcode.top), feature=MPX_FEATURE)
    backbone_rc = Segment("opposite P7 PE arm", revcomp(backbone.top))
    adapter_bottom = [barcode_rc, backbone_rc]
    insert = Segment("cDNA insert flank", "[cDNA]", placeholder=True)
    tail = Segment("cDNA dA", "A", inferred=True)

    def paired_adapter():
        sc = Scene()
        sc.strand("P7 top", [backbone, barcode, tip], label="P7_T1_for_Mpx_01")
        sc.anneal("P7 bottom", adapter_bottom, to="P7 top",
                  pair=(backbone_rc.name, backbone.name),
                  label="P7_T1_rev_Mpx_01", mod5="5′ phosphate")
        return sc

    stock = paired_adapter()
    ready = paired_adapter()
    ready.anneal("cDNA", [insert, tail], to="P7 top", pair=(tail.name, tip.name),
                 label="INFERRED representative dA-tailed cDNA end")
    ready.ligation_end("P7 top", tip.name, kind="cohesive", polarity="3-prime")
    ready.ligation_end("cDNA", tail.name, kind="cohesive", polarity="3-prime",
                       owner="substrate")

    sealed = Scene()
    sealed.strand("joined", [insert, tail, *adapter_bottom],
                  label="INFERRED dA to adapter 5′-phosphate junction")
    sealed.anneal("P7 top", [backbone, barcode, tip], to="joined",
                  pair=(tip.name, tail.name), label="P7 adapter top strand")
    sealed.junction("joined", tail.name, barcode_rc.name)
    geometry = AdapterLigationGeometry.known(
        "cohesive", ready,
        statement="Published Main Methods and Supplementary Table 3 establish "
                  "the dA preparation and P7_T1_Mpx_01 3′ dT adapter end."
    )
    return stock, geometry, sealed


def pe2_contact(sealed_end):
    """Local annealing register on one denatured, covalently joined strand."""
    scene = Scene()
    scene.strand('joined', list(sealed_end.strands['joined'].segs),
                 label='Selected cDNA–P7 joined strand after denaturation')
    primer = Segment('PE PCR Primer 2.0', il.PE_PCR_PRIMER_2)
    scene.anneal('pe2', [primer], to='joined', pair=(primer.name, 'opposite P7 PE arm'))
    return scene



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

def conditional_fill_contact(*, filled=False):
    """Show the compatible historical oligo on a representative copied P5 end."""
    primer = Segment('Legacy Genomic DNA sequencing primer reference', il.TRUSEQ_READ1,
                     inferred=True)
    target = Segment('Copied P5-side primer site', revcomp(primer.top), inferred=True)
    added_tail = Segment('Representative copied poly(A) tract', 'A' * len(RT_TAIL[:-2]),
                         inferred=True)
    downstream = Segment('Anchor and poly(A)-proximal cDNA', 'X' * 16, placeholder=True)
    view = Scene()
    view.strand('cluster template', [downstream, added_tail, target],
                label='INFERRED — representative strand on the flow cell')
    extension = [Segment('Unlabeled dT fill', revcomp(added_tail.top), inferred=True)] if filled else []
    view.anneal('priming strand', [primer, *extension], to='cluster template',
                pair=(primer.name, target.name),
                label='INFERRED — compatible legacy primer after fill' if filled
                else 'INFERRED — compatible legacy primer before fill')
    return view


def prepared_cdna(tailed=False):
    insert = Segment("cDNA insert", "X" * 16, placeholder=True, note="Sequence and length vary")
    top = [insert]
    bottom = complement_segments(top)
    if tailed:
        top.append(Segment("upper 3′ dA", "A", inferred=True))
        bottom.append(Segment("lower 3′ dA", "A", inferred=True))
    state = Scene()
    state.strand("cDNA", top, label="Selected cDNA duplex")
    state.anneal("opposite cDNA", bottom, to="cDNA",
                 pair=(bottom[0].name, insert.name))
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

def clean(g, key, x, label, *, retain_state=False):
    condition = g.input(key + '_condition', label, K.CONDITION)
    kept = g.product(key + '_kept', 'Source physically recovered fraction; carryover/yield unquantified',
                     K.MOLECULAR, state=x.state if retain_state else None)
    waste = g.product(key + '_waste', 'Actual separated cleanup fractions; no perfect classification assumed', K.WASTE)
    g.react(key, label, S.CLEANUP, ((x, R.TEMPLATE), (condition, R.CONDITION)), (kept, waste))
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
    x=g.input('rna','10ugDNaseI-treatedtotalyeastRNAwithsourceIVTspikecontrols',K.MOLECULAR,primary=True)
    x=op(g,'fragment',x,'RNA80C5minMg-acetatefragmentation',S.FRAGMENTATION,reagent='Tris-acetate/KOAc/MgOAcsourcebuffer')
    x=clean(g,'rna_clean',x,'1.5xAMPure;12.8ulelution')
    rtin=g.product('rt_input','11.2ulof12.8uleluate',K.MOLECULAR);rem=g.product('rna_remainder','Remaining1.6uleluate;fateunassigned',K.MOLECULAR)
    g.react('rna_aliquot','ActualRTinputfraction',S.SPLIT,((x,R.TEMPLATE),),(rtin,rem));g.mark_terminal(Terminal(rem.id,Disposition.UNRESOLVED,'Unassignedremainder'))
    rt_state = Scene()
    rt_state.strand("BioP5_dT16VN", [Segment("P5 PE arm", il.TRUSEQ_P5_FULL),
                                    Segment("literal Table 3 poly(dT)", RT_TAIL[:-2]),
                                    Segment("VN anchor", RT_TAIL[-2:], placeholder=True)],
                    label="BioP5_dT16VN", mod5="5′ biotin")
    primer = g.input("rt_primer", "5′-biotinylated BioP5_dT16VN",
                     K.OLIGO, state=rt_state)
    x=op(g,'rt',rtin,'SSII42C50min/70C15min;actinomycinD/RNasin',S.REVERSE_TRANSCRIPTION,reagent='SSII/dNTP/DTT/actinomycinD/RNasin',structural=(primer,))
    x=clean(g,'rt_clean',x,'1.5xAMPure;40ulelution')
    x=op(g,'second_strand',x,'RNaseH/DNApolymeraseI16C2.5h',S.EXTENSION,reagent='RNaseH/DNApolymeraseI/dNTPbuffer',product='BiotinylatedduplexDNAclasses plusRNAfragments/unextendedsubstrates/reagents')
    x=clean(g,'second_clean',x,'0.8xAMPure;20ulelution')
    beads=g.input('beads','SourceM280streptavidin20ul',K.SELECTION);b=g.product('bound','Biotin-associatedDNA/beadfractionwithcarryover',K.MOLECULAR);w=g.product('unbound','Actualphysicalunboundfraction',K.WASTE)
    g.react('capture','M280capture15min25C',S.AFFINITY_CAPTURE,((x,R.TEMPLATE),(beads,R.SELECTION)),(b,w));g.discard(w,'Actualunboundseparation')
    x=clean(g,'capture_wash',b,'TwoB&Wwashes/EBwash')
    x = op(g, 'end_repair', x, 'INFERRED — End repair yields a selected blunt cDNA duplex',
           S.END_REPAIR, reagent='Historical NEBNext DNA Sample Prep Master Mix Set 1',
           product='End-repaired bead-associated cDNA', state=prepared_cdna())
    x = clean(g, 'end_wash', x, 'Wash beads twice with B&W and once with EB', retain_state=True)
    x = op(g, 'a_tail', x, 'INFERRED — Add opposing 3′ dA overhangs to the selected duplex',
           S.TAILING, reagent='Klenow exo-minus, NEBuffer 2 and dATP',
           product='dA-tailed bead-associated cDNA', state=prepared_cdna(tailed=True))
    x = clean(g, 'tail_wash', x, 'Wash the dA-tailed cDNA and resuspend beads in EB',
              retain_state=True)
    adapter_state, ligation_geometry, sealed_end = p7_ligation()
    adapter = g.input("p7_adapter", "P7_T1_Mpx stock, displayed Mpx_01",
                      K.ADAPTER, state=adapter_state)
    ligase = g.input("ligase", "T4 DNA ligase", K.CATALYST)
    ligation_buffer = g.input("ligation_buffer", "Quick Ligation buffer", K.CONDITION)
    ligated = g.product("ligate_product", "Adapter-ligated preparation with physical "
                        "companions, local junction shown", K.MOLECULAR, state=sealed_end)
    g.react("ligate", "P7_T1_Mpx adapter ligation", S.LIGATION,
            ((x, R.TEMPLATE), (adapter, R.STRUCTURAL), (ligase, R.CATALYST),
             (ligation_buffer, R.CONDITION)), (ligated,), geometry=ligation_geometry)
    x = ligated
    x=clean(g,'ligation_wash',x,'FourB&Wwashes/EBwash;50ulresuspension')
    prod = g.product('pcr_beads', '24 µL of 50 µL bead resuspension; '
                     'representative retained P7 junction shown', K.MOLECULAR, state=sealed_end)
    left = g.product('bead_remainder', '26 µL beads; fate unassigned', K.MOLECULAR)
    g.react('pcr_aliquot','Actual24of50ulPCRinput',S.SPLIT,((x,R.TEMPLATE),),(prod,left));g.mark_terminal(Terminal(left.id,Disposition.UNRESOLVED,'Unassignedremainder'))
    g.annotate(DetailView(
        prod.id, 'PE Primer 2.0 contact on the selected P7-ligated strand',
        'The full primer pairs to the P7-derived region on the selected strand after denaturation. '
        'This local view does not assign both occupied contacts or the complete PCR product.',
        state=pe2_contact(sealed_end)))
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
        state = Scene()
        state.strand(name, [Segment(name, sequence)])
        primers.append(g.input(key, name, K.OLIGO, state=state))
    phusion = g.input('pcr_reagent', 'Phusion Master Mix', K.CATALYST)
    x = g.product('pcr_product', 'Physical PCR mixture before recovery', K.MOLECULAR)
    g.react('pcr', '18 cycles with Phusion and PE PCR Primers 1.0 and 2.0', S.PCR,
            ((prod, R.TEMPLATE), (phusion, R.CATALYST),
             (primers[0], R.STRUCTURAL), (primers[1], R.STRUCTURAL)), (x,),
            geometry=PCRGeometry.unavailable(
                prod.state, reason='The PE2 contact and conditional PE1 contact are checked separately. '
                'The complete native bead-bound duplex and PCR product remain unresolved.'))
    x=clean(g,'pcr_clean',x,'Recover the amplified library with 1.8× AMPure')
    x=clean(g,'library_size_selection',x,'Recover the 300 bp fraction from the 2% eGel')
    x=op(g,'cluster',x,'LoadfinallibrariesontocBot;clusterpreparationinternalsunassembled',reagent='SourcecBotflowcell/clusterreagents',product='Surface-boundclustertemplatesplusphysicalcompanions;no liquidlibraryidentitysubstitution')
    fill_source = 'Main Methods, The 3′T-fill reaction, and Figure 1b'
    fill_stock = g.input('fill_solution', 'Published cBot T-fill solution', K.MOLECULAR)
    sequencing_primer = g.product('seq_primer', 'Illumina Genomic DNA Sequencing primer V2',
                                  K.OLIGO)
    dttp = g.product('fill_dttp', 'Unlabelled dTTP', K.MOLECULAR)
    phusion_fill = g.product('fill_phusion', 'Non-hot-start Phusion polymerase', K.CATALYST)
    taq_fill = g.product('fill_taq', 'Taq polymerase E', K.CATALYST)
    fill_buffer = g.product('fill_buffer', 'Aqueous Phusion HF buffer', K.CONDITION)
    g.react('fill_components', 'Identify the contributors in the same T-fill solution',
            S.GENERIC, ((fill_stock, R.TEMPLATE),),
            (sequencing_primer, dttp, phusion_fill, taq_fill, fill_buffer),
            changes_molecule=False, source=fill_source)
    primed = g.product('fill_primed', 'Cluster preparation with sequencing primer aligned '
                       'upstream of the poly(A) tract', K.MOLECULAR,
                       state=conditional_fill_contact(), inferred=True)
    g.react('fill_anneal', 'INFERRED — show the compatible primer register during cBot priming',
            S.HYBRIDIZATION, ((x, R.TEMPLATE), (sequencing_primer, R.STRUCTURAL),
                              (fill_buffer, R.CONDITION)), (primed,), source=fill_source)
    x = g.product('t_fill_product', 'Cluster preparation with local poly(A)-directed dT fill-in',
                  K.MOLECULAR, state=conditional_fill_contact(filled=True), inferred=True)
    g.react('t_fill', 'INFERRED — show unlabeled extension through the poly(A) tract',
            S.EXTENSION, ((primed, R.TEMPLATE), (dttp, R.STRUCTURAL),
                          (phusion_fill, R.CATALYST), (taq_fill, R.CATALYST),
                          (fill_buffer, R.CONDITION)), (x,), source=fill_source)
    g.declare_reviewed_scope(
        ('fill_solution', 'fill_components', 'fill_anneal', 't_fill'),
        fill_source + '; compatible legacy primer reference from Illumina document 1000000002694 v01 p. 33')
    lib=g.product('library','PhysicalT-filledsurface-boundclustermaterial',K.LIBRARY,state=x.state);g.react('library_identity','Physicalacquisitioninterface',S.GENERIC,((x,R.TEMPLATE),),(lib,),changes_molecule=False)
    g.sequence(lib, SequencingPlan(acquired_roles=tuple(read.read for read in READS),
                                  limitation='Published HiSeq 2000. Exact primer landing, cycle counts '
                                             'and barcode cycle coordinates remain open.'))
    g.declare_reviewed_scope((
        'rna', 'fragment', 'fragment_reagent', 'rna_clean', 'rna_clean_condition', 'rna_aliquot',
        'rt', 'rt_reagent', 'rt_clean', 'rt_clean_condition', 'second_strand', 'second_strand_reagent',
        'second_clean', 'second_clean_condition', 'beads', 'capture', 'capture_wash',
        'capture_wash_condition', 'end_repair', 'end_repair_reagent', 'end_wash',
        'end_wash_condition', 'a_tail', 'a_tail_reagent', 'tail_wash', 'tail_wash_condition',
        'ligase', 'ligate', 'ligation_buffer', 'ligation_wash', 'ligation_wash_condition',
        'pcr_aliquot', 'pcr', 'pcr_reagent', 'pcr_clean', 'pcr_clean_condition',
        'library_size_selection', 'library_size_selection_condition', 'cluster', 'cluster_reagent',
        'library', 'library_identity',
    ), 'Published Main Methods, 3′T-fill library construction and The 3′T-fill reaction')
    g.declare_reviewed_scope(('rt_primer', 'p7_adapter'), 'Published Supplementary Table 3, 3′T-fill rows')
    g.declare_reviewed_scope(
        ('pe1', 'pe2'), 'Published Main Methods and Illumina document 1000000002694 v01 p. 34, PE DNA')
    g.add_source_item(SourceItem('pending', 'Historical genomic sequencing primer V2 and remaining read geometry',
                               'Exact sequencing primer and acquisition geometry remain open.'));return g


def render_page():
    from page import head, info

    graph = protocol_graph()
    title = '3′T-fill'
    return '\n'.join((
        head(title), '<main class="wrap"><h1>' + title + '</h1>',
        '<p><a href="01_chem.html">Research notes</a></p>',
        info('Private preview. The selected P7 junction and primer contacts are inferred. '
             'The fill drawing uses the compatible legacy Genomic DNA primer from Illumina’s '
             'sequence guide. The study names V2, and its exact reagent identity, native '
             'template occupancy and cycle coordinates remain open.'),
        workflow_panel(workflow_from_protocol_graph(graph, 'library')),
        render_annotations(graph, AnnotationSlot.AFTER_WORKFLOW),
        read_spec_table(READS),
        '</main>',
    ))

def selftest():
    from checks import Check,Source,have
    from storage import sources_root
    c=Check();g=protocol_graph()
    c('RTusesactual11.2ulaliquot',g.steps['rt'].inputs[0].material,'rt_input')
    c('PCRusesactual24ulaliquot',g.steps['pcr'].inputs[0].material,'pcr_beads')
    c('Unusedbeadsremainunresolved',g.terminals['bead_remainder'].disposition,Disposition.UNRESOLVED)
    c('T-fill primer anneals on clustered substrate',
      g.steps['fill_anneal'].inputs[0].material, 'cluster_product')
    c('T-fill extends the primed cluster preparation',
      g.steps['t_fill'].inputs[0].material, 'fill_primed')
    c('Actualcaptureunboundseparated',g.terminals['unbound'].disposition,Disposition.DISCARD)
    c('Incompleteendpointnotpublishable',bool(g.publication_problems()),True)
    src=Source(sources_root()/'3-t-fill__10.1093+nar+gks1249'/'PMC3695521_PMC3695521.xml.txt','get_sources --slugs 3-t-fill__10.1093+nar+gks1249')
    if have(c,src,label='formalcorrection'):c('Correctionaffectsculturesugar','2% glucose and galactose' in src.path.read_text(),True)
    table = Source(src.path.parent /
                   "nar_gks1249_supp_supp_gks1249_nar-02564-met-k-2012-File009.pdf.txt",
                   "Published Supplementary Table 3, 3′T-fill rows")
    if have(c, table, label="Supplementary Table 3"):
        rows = set(table.path.read_text().splitlines())
        c("Mpx 01 top arm and phosphorothioate match Table 3",
          il.PE_PCR_PRIMER_2 + MPX_01 + "*T" in rows, True)
        c("Mpx 01 opposite arm and 5′ phosphate match Table 3",
          "[Phos]" + revcomp(il.PE_PCR_PRIMER_2 + MPX_01) in rows, True)
        c("Full RT oligo and 5′ biotin match Table 3",
          "[Btn]" + il.TRUSEQ_P5_FULL + RT_TAIL in rows, True)
    c.report()
if __name__=='__main__':selftest()
