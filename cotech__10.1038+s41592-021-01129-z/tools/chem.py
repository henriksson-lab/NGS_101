"""Published CoTECH source components and ordered first-well labelling."""
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from protocol_model import role
from protocol_graph import DetailView, ProtocolGraph, InputRole as I, MaterialKind as M, StepKind as K, Terminal, Disposition, SequencingPlan
from pcr import PCRGeometry, PCRPrimer, PCRStrandContact, PrimerExtension, StrandPCRGeometry
import illumina as il
import nextera as nx
import seqprimers as sp
TITLE='CoTECH — source component-qualified joint chromatin/RNA libraries'
NOTES='01_cotech.html'
SOURCE='<a href="https://doi.org/10.1038/s41592-021-01129-z">Xiong et al., Nature Methods2021</a>; published Supplementary Table 1 and Extended Data Fig. 1; <a href="https://doi.org/10.21203/rs.3.pex-1300/v1">Luo et al. CoTECH protocol v1</a>.'
FIGURE_SOURCE = "Xiong et al. (2021), Extended Data Fig. 1a–b, published figure artwork"
TABLE_SOURCE = "Xiong et al. (2021), Supplementary Table 1, workbook MOESM3"
CAVEAT = (
    "Extended Data Fig. 1a draws a three-base longer 3′ contact on the first-round "
    "DNA reverse primer than Supplementary Table 1 prints. The model uses the ordered "
    "workbook primer. Both contacts give the same represented T7-side product. The example "
    "selects compatible printed first- and second-well oligos; the executed combination remains open."
)
RTBC = feature("cotech_round1_rt", "cell_barcode", "whitelist", whitelist="published 96 RT barcodes")
T5BC = feature("cotech_round1_t5", "cell_barcode", "whitelist", whitelist="published PA-T5 family")
T7BC = feature("cotech_round1_t7", "cell_barcode", "whitelist", whitelist="published PA-T7 family")
I5BC = feature("cotech_round2_i5", "cell_barcode", "whitelist", whitelist="published i5 primer set")
I7BC = feature("cotech_round2_i7", "cell_barcode", "whitelist", whitelist="published TruSeq i7 primers")
UMI = feature("umi", "umi", "degenerate", note="printed D8 IUPAC window")

OLIGOS=(('Mosaic-A_primer (MEA)', 'TCGTCGGCAGCGTCAGATGTGTATAAGAGACAG'), ('common annealing primer', '5Phos/CTGTCTCTTATACACATCT'), ('TSO', 'AAGCAGTGGTATCAACGCAGAGTACATrGrG+G'), ('IS primer', 'AAGCAGTGGTATCAACGCAGAGT'), ('P2 primer', 'GTGACTGGAGTTCAGACGTGTGCTCTTCCGATC'), ('connector A', 'TCGTCGGCAGCGTCTCCACGC'), ('connector B', 'GTCTCGTGGGCTCGGCTGTCC'), ('Truseq 1st round forward primer', 'ACACTCTTTCCCTACACGACGCTCTTCCGATCTTCGTCGGCAGCGTCTCCACGC'), ('Truseq 1st round reverse primer', 'GACTGGAGTTCAGACGTGTGCTCTTCCGATCTGTCTCGTGGGCTCGGCTGTCCC'), ('T5-1 (one of 24 PA-T5 barcode primers)', 'TCGTCGGCAGCGTCTCCACGCTATAGCCTGCGATCGAGGACGGCAGATGTGTATAAGAGACAG'), ('T7-1 (one of 25 PA-T7 barcode primers)', 'GTCTCGTGGGCTCGGCTGTCCCTGTCCCGAGTAATCACCGTCTCCGCCTCAGATGTGTATAAGAGACAG'), ('RT-barcode_01 (one of 96 barcoded oligo dT)', 'TCAGACGTGTGCTCTTCCGATCTAACGTGATDDDDDDDDttttttttttttttttttttttttt'))
T5=OLIGOS[9][1]
T7=OLIGOS[10][1]
RT_ORDERED=OLIGOS[11][1]
MEA = OLIGOS[0][1]
FIRST_FORWARD = OLIGOS[7][1]
FIRST_REVERSE = OLIGOS[8][1]
FIGURE_FIRST_REVERSE = FIRST_REVERSE + "TGT"
DNA_I5 = "AATGATACGGCGACCACCGAGATCTACACATAGAGGCACACTCTTTCCCTACACGACGCTCTTCCGATCT"
RNA_I5 = "AATGATACGGCGACCACCGAGATCTACACCTCTCTATTCGTCGGCAGCGTC"
TRUSEQ_I7 = "CAAGCAGAAGACGGCATACGAGATTCTCCGGAGTGACTGGAGTTCAGACGTGTGCTCTTCCGATCT"
INDEX_OLIGOS = (
    ("Truseq-502", DNA_I5),
    ("i5-N502", RNA_I5),
    ("Truseq-702", TRUSEQ_I7),
)
RT_HANDLE = RT_ORDERED[:RT_ORDERED.index("AACGTGAT")]
FINAL_METHODS = "Published CoTECH Methods, Pooling and re-distribution through RNA-partition library preparation"
P2_CONTACT = len(RT_HANDLE) - 1
DNA_INSERT = Segment("endogenous chromatin insert", "N" * 36, placeholder=True,
                     note="Schematic width; fragment sequence and length vary.")
RNA_INSERT = Segment("transcript-derived insert", "N" * 36, placeholder=True,
                     note="Schematic width; fragment sequence and length vary.")
TSO='AAGCAGTGGTATCAACGCAGAGTACATGGG'
ME_REV='CTGTCTCTTATACACATCT'
def rt_parts():
    boundary = len(RT_HANDLE)
    return [
        Segment("printed RT 5′ handle", RT_HANDLE),
        Segment("RT first-well barcode", RT_ORDERED[boundary:boundary + 8], feature=RTBC),
        Segment("D8 UMI", "D" * 8, placeholder=True, bottom="H" * 8, feature=UMI),
        Segment("source poly(dT)", RT_ORDERED[boundary + 16:].upper()),
    ]


def transfer_parts(seq, t5=True):
    side = "T5" if t5 else "T7"
    barcode = "TATAGCCT" if t5 else "CGAGTAAT"
    start = seq.index(barcode)
    return [
        Segment(f"{side} connector", seq[:start]),
        Segment(f"{side} first-well barcode", barcode, feature=T5BC if t5 else T7BC),
        Segment(f"{side} fixed adapter region", seq[start + 8:-19]),
        Segment("mosaic end", seq[-19:]),
    ]


def adapter_scene(seq,t5=True):
 sc=Scene()
 parts = ([Segment("MEA handle", nx.S5), Segment("mosaic end", nx.ME)]
          if seq == MEA else transfer_parts(seq,t5))
 sc.strand('transfer',parts,label='published transfer strand')
 sc.anneal('nontransfer',[Segment('MErev',ME_REV)],to='transfer',pair=('MErev','mosaic end'),mod5='p',label='source5′phosphorylated common annealing primer');return sc

def mixed_state(stage='initial'):
 sc=Scene()
 if stage=='initial':
  sc.strand('DNA',[role('chromatin DNA population')],label='DNA within cell container');sc.strand('RNA',[role('independent poly(A) RNA population; physicalU')],label='RNA within same cell container');return sc
 for key,seq,t5 in (('T5native',T5,True),('T7native',T7,False)):
  sc.strand(key,[*transfer_parts(seq,t5),role('native tagged chromatin strand; gap/other end not reconstructed')],label='INFERRED source-component chromatin reference; '+stage)
 if stage == 'after targeted tagmentation':
  sc.strand('RNA',[role('native poly(A) RNA still available for copying')],
            label='RNA template in the first-well mixture')
  return sc
 sc.strand('cDNA',[*rt_parts(),role('RNA-complement cDNA; native extent unassigned'),Segment('TSO-complement reference',revcomp(TSO))],label='INFERRED actual ss-cDNA component relationship; complete template-switch and first-cycle geometry unresolved')
 sc.strand('residual originals',[role('possible original RNA/DNA/nonproductive/background molecules; component recovery unassigned')],label='independent possible original population')
 return sc

def _source_duplex(left, insert, right, name):
    return Construct([*left, insert, *complement_segments(right)], name=name)


def _index_parts(order, *, i5):
    fixed = il.P5 if i5 else il.P7
    index_at = len(fixed)
    side = "i5" if i5 else "i7"
    barcode = I5BC if i5 else I7BC
    return [
        Segment("P5" if i5 else "P7", fixed),
        Segment(f"second-well {side}", order[index_at:index_at + 8], feature=barcode),
        Segment(f"{side} primer recognition arm", order[index_at + 8:]),
    ]


def _dna_library_states():
    left, right = transfer_parts(T5), transfer_parts(T7, False)
    template = _source_duplex(left, DNA_INSERT, right, "Gap-completed chromatin reference")
    # Appending only the two first-round primer tails preserves the transferred adapters.
    forward_tail = FIRST_FORWARD[:-len(left[0].top)]
    reverse_footprint = len(OLIGOS[6][1]) + 1
    reverse_tail = FIRST_REVERSE[:-reverse_footprint]
    first_left = [Segment("first-round TruSeq Read 1 arm", forward_tail), *left]
    first_right = [Segment("first-round TruSeq Read 2 arm", reverse_tail), *right]
    first = _source_duplex(first_left, DNA_INSERT, first_right, "First-round DNA enrichment product")
    final_left = [*_index_parts(DNA_I5, i5=True), *left]
    final_right = [*_index_parts(TRUSEQ_I7, i5=False), *right]
    final = _source_duplex(final_left, DNA_INSERT, final_right, "CoTECH chromatin library")
    return template, first, final


def _rna_library_states():
    # The first cDNA-copy primer ends one base before the end of the printed RT handle.
    p2_and_rt_end = OLIGOS[4][1] + RT_HANDLE[P2_CONTACT:]
    rt_end = rt_parts()[1:]
    left = [Segment("Nextera MEA handle", nx.S5), Segment("transferred mosaic end", nx.ME)]
    right = [Segment("P2 and copied RT handle", p2_and_rt_end), *rt_end]
    template = _source_duplex(left, RNA_INSERT, right, "MEA/RT-ended cDNA reference")
    final_left = [*_index_parts(RNA_I5, i5=True), left[1]]
    final_right = [*_index_parts(TRUSEQ_I7, i5=False), *rt_end]
    final = _source_duplex(final_left, RNA_INSERT, final_right, "CoTECH transcript library")
    return template, final


def oligos():
    return tuple(name + " — 5′-" + seq + "-3′" for name, seq in (*OLIGOS, *INDEX_OLIGOS))


def protocol_graph():
 g=ProtocolGraph(TITLE,authority=SOURCE)
 cells=g.input('cells','mixed cell/nucleus DNA and poly(A)RNA; published cell handling unverified',M.BIOLOGICAL,state=mixed_state(),primary=True)
 t5=g.input('t5','published T5-1 transfer/common pair',M.ADAPTER,state=adapter_scene(T5));t7=g.input('t7','published T7-1 transfer/common pair',M.ADAPTER,state=adapter_scene(T7,False))
 rt=g.input('rt_primer','published RTbarcode01, D8 UMI and printed T tract',M.OLIGO,state=Scene());rt.state.strand('RTprimer',rt_parts())
 tso=g.input('tso','published TSO withrGrG+G physical tail',M.OLIGO,state=Scene());tso.state.strand('TSO',[Segment('TSO DNA prefix',TSO[:-3]),Segment('physical TSO terminal GGG',TSO[-3:],note='source rGrG+G; two RNA G and terminal modified +G')])
 tagging = g.input("firstwell_pa_tn5", "Barcoded pA–Tn5 for targeted chromatin labelling",
                   M.CATALYST)
 tagged = g.product("firstwell_tagged", "Targeted Tn5-labelled chromatin and native RNA",
                    M.MOLECULAR, state=mixed_state("after targeted tagmentation"), inferred=True)
 g.react("firstwell_tag", "Targeted chromatin tagmentation in the first well",
         K.TAGMENTATION,
         ((cells,I.TEMPLATE),(t5,I.STRUCTURAL),(t7,I.STRUCTURAL),(tagging,I.CATALYST)),
         (tagged,), source=SOURCE)
 rt_enzyme = g.input("firstwell_rt_enzyme", "Reverse transcriptase for modified Smart-seq2",
                     M.CATALYST)
 first = g.product("firstwell", "Chromatin and first-strand cDNA in the same well",
                   M.MOLECULAR, state=mixed_state("after reverse transcription"), inferred=True)
 g.react("firstwell_rt", "INFERRED cDNA ends — reverse-transcribe the first-well RNA",
         K.REVERSE_TRANSCRIPTION,
         ((tagged,I.TEMPLATE),(rt,I.STRUCTURAL),(tso,I.STRUCTURAL),(rt_enzyme,I.CATALYST)),
         (first,), source=SOURCE)
 redistribution_source = (
     'Luo et al., CoTECH author protocol v1, DOI 10.21203/rs.3.pex-1300/v1, '
     'Redistributing cells and Releasing DNA'
 )
 redistributed = g.product('secondary_well_cells', 'Indexed cells transferred to the next well',
                           M.MOLECULAR, state=first.state)
 other_wells = g.product('other_secondary_wells', 'Indexed cells in the other redistributed wells',
                        M.MOLECULAR, state=first.state)
 g.react('redistribute_cells', 'Redistribute the indexed cells before DNA release', K.SPLIT,
         ((first, I.TEMPLATE),), (redistributed, other_wells), changes_molecule=False,
         source=redistribution_source)
 g.mark_terminal(Terminal(other_wells.id, Disposition.UNRESOLVED,
                          'Parallel wells stay outside this representative preamplification.'))
 shared = g.input('native_shared_processing', 'Proteinase K with SDS in the second-well elution buffer',
                  M.CATALYST, source=FINAL_METHODS)
 released = g.product('released_common_material', 'Mixed source material before preamplification',
                      M.MOLECULAR,state=mixed_state('pre-amplification input'),inferred=True)
 g.react('native_common_boundary','Release the retained molecules by protein digestion',K.DEPROTEINIZATION,
         ((redistributed,I.TEMPLATE),(shared,I.CATALYST)),(released,), source=FINAL_METHODS)
 neutralizer = g.input('secondary_well_sds_quench', 'Triton X-100 after the release digest',
                       M.CONDITION, source=FINAL_METHODS)
 quenched = g.product('secondary_well_quenched', 'Released material after SDS quenching',
                      M.MOLECULAR, state=released.state)
 g.react('quench_release_sds', 'Quench SDS before preamplification', K.GENERIC,
         ((released,I.TEMPLATE),(neutralizer,I.CONDITION)),(quenched,), changes_molecule=False,
         source=FINAL_METHODS)
 g.declare_reviewed_scope(('redistribute_cells', shared.id, 'native_common_boundary'),
                          redistribution_source)
 g.declare_reviewed_scope((neutralizer.id, 'quench_release_sds'), FINAL_METHODS)
 preamp_source = FIGURE_SOURCE + '; cDNA preamplification also appears in Extended Data Fig. 3a'
 is_primer = g.input('preamp_is', 'IS cDNA preamplification primer', M.OLIGO,
                     state=Construct([Segment('IS', OLIGOS[3][1])]), source=preamp_source)
 p2_primer = g.input('preamp_p2', 'P2 cDNA preamplification primer', M.OLIGO,
                     state=Construct([Segment('P2', OLIGOS[4][1])]), source=preamp_source)
 preamp_mix = g.input('preamp_mix', 'Preamplification polymerase contribution; formulation open',
                      M.CATALYST)
 is_contact = StrandPCRGeometry(
     released.state, (PCRStrandContact('cDNA', is_primer.id, is_primer.state, len(OLIGOS[3][1])),),
     "INFERRED — the printed IS primer pairs to the copied TSO on the selected released cDNA strand. "
     "The resulting complementary strand supplies the demonstrated P2 contact.",
 )
 first_copy, = is_contact.bindings()
 copy = first_copy.product("Representative first IS copy")
 p2_contact = PrimerExtension(copy, p2_primer.state, P2_CONTACT,
     "Published Fig. 1b and Table S1 support the 3′ P2 contact on the first IS copy. "
     "The terminal base of the RT handle remains in the extension.")
 prepared_state = mixed_state('possible carried precursor classes')
 prepared_state.strand('cDNA products', list(copy),
                       label='INFERRED — first IS-primed copy within the cDNA preamplification')
 prepared_state.strand("P2 copy", list(p2_contact.product("P2 extension product")),
                       label="Representative P2 copy carrying the RNA barcode and UMI")
 prepared = g.product('native_prepared', 'Mixture after the reported cDNA preamplification',
                      M.MOLECULAR,state=prepared_state,inferred=True)
 g.react('cdna_preamp','Preamplify cDNA with IS and P2',K.PCR,
         ((quenched,I.TEMPLATE),(is_primer,I.STRUCTURAL),(p2_primer,I.STRUCTURAL),
          (preamp_mix,I.CATALYST)),(prepared,),source=preamp_source,
         geometry=is_contact)
 g.declare_reviewed_scope((is_primer.id,p2_primer.id,preamp_mix.id,'cdna_preamp'),preamp_source)
 g.annotate(DetailView("cdna_preamp", "P2 contact on the first IS copy", p2_contact.statement, state=p2_contact))
 connectors = tuple(g.input(f'preamp_connector_{label.lower()}', f'Connector {label}', M.OLIGO,
                            state=Construct([Segment(f'Connector {label}', order)]),
                            source=FINAL_METHODS)
                    for label, order in (('A', OLIGOS[5][1]), ('B', OLIGOS[6][1])))
 connector_copies = g.product('post_connector_preamp', 'Mixed cDNA and chromatin after connector PCR',
                              M.MOLECULAR, state=prepared.state, inferred=True)
 g.react('connector_preamp', 'Continue preamplification after adding connector A and B', K.PCR,
         ((prepared,I.TEMPLATE), *((primer,I.STRUCTURAL) for primer in connectors),
          (preamp_mix,I.CATALYST)), (connector_copies,), source=FINAL_METHODS,
         geometry=PCRGeometry.unavailable(prepared.state, reason='The printed connectors match the T5 '
             'and T7 intervals. Occupied contacts in the mixed preparation remain open.'))
 preamp_beads = g.input('preamp_beads', 'Custom AMPure XP beads at 1.8×', M.SELECTION, source=FINAL_METHODS)
 common_eluate = g.product('common_eluate', '10.5 µl recovered preamplified mixture', M.MOLECULAR,
                           state=connector_copies.state)
 preamp_waste = g.product('preamp_waste', 'Excluded bead cleanup fractions', M.WASTE)
 g.react('recover_preamp', 'Purify and recover the preamplified mixture', K.CLEANUP,
         ((connector_copies,I.TEMPLATE),(preamp_beads,I.SELECTION)), (common_eluate,preamp_waste),
         source=FINAL_METHODS)
 g.discard(preamp_waste, 'Excluded by the published preamplification cleanup.')
 g.declare_reviewed_scope((*[primer.id for primer in connectors], 'connector_preamp',
                           preamp_beads.id, 'recover_preamp'), FINAL_METHODS)
 dna_template, dna_first, dna_library = _dna_library_states()
 rna_template, rna_library = _rna_library_states()
 aliquot = g.input("aliquot_condition", "Two 5 µl allocations from the 10.5 µl eluate",
                   M.CONDITION, source=FINAL_METHODS)
 dna = g.product("dna_aliquot", "Compatible chromatin template for enrichment", M.MOLECULAR,
                 state=dna_template, inferred=True)
 rna = g.product("rna_aliquot", "Shared preparation considered for transcript-library recovery",
                 M.MOLECULAR, state=prepared.state, inferred=True)
 residual = g.product('residual_preamp', 'Eluate outside the two reported transfers', M.MOLECULAR,
                      state=common_eluate.state)
 g.react("branch_inputs", "Transfer separate aliquots for chromatin and transcript libraries", K.SPLIT,
         ((common_eluate, I.TEMPLATE), (aliquot, I.CONDITION)), (dna, rna, residual),
         changes_molecule=False, source=FINAL_METHODS,
         reason="Each aliquot originates from the same mixture. Each branch depicts its selected component.")
 g.mark_terminal(Terminal(residual.id, Disposition.UNRESOLVED,
                          'The two 5 µl transfers account for 10 µl of the 10.5 µl eluate.'))
 dna_forward = g.input("dna_first_forward", "TruSeq first-round forward primer", M.OLIGO,
                       state=Construct([Segment("printed forward primer", FIRST_FORWARD)]),
                       source=TABLE_SOURCE)
 dna_reverse = g.input("dna_first_reverse", "TruSeq first-round reverse primer", M.OLIGO,
                       state=Construct([Segment("printed reverse primer", FIRST_REVERSE)]),
                       source=TABLE_SOURCE)
 enzyme = g.input("dna_first_polymerase", "First-round enrichment polymerase", M.CATALYST)
 first = g.product("dna_precursor", "TruSeq recognition arms on the chromatin library",
                   M.MOLECULAR, state=dna_first, inferred=True)
 geometry = PCRGeometry.exact(
     dna.state, PCRPrimer(dna_forward.label, FIRST_FORWARD, len(OLIGOS[5][1])),
     PCRPrimer(dna_reverse.label, FIRST_REVERSE, len(OLIGOS[6][1]) + 1),
     statement=CAVEAT,
 )
 g.react("dna_native_finish", "Add TruSeq recognition sites to the chromatin insert", K.PCR,
         ((dna, I.TEMPLATE), (dna_forward, I.STRUCTURAL), (dna_reverse, I.STRUCTURAL),
          (enzyme, I.CATALYST)), (first,), geometry=geometry, source=FIGURE_SOURCE)
 exoi = g.input('first_round_exoi', 'Exonuclease I for excess first-round primers', M.CATALYST,
                source=FINAL_METHODS)
 primer_cleared = g.product('dna_primer_cleared', 'Chromatin amplicon after removing excess primers',
                            M.MOLECULAR, state=first.state)
 digested_primers = g.product('digested_first_round_primers', 'Digested excess primers', M.WASTE)
 g.react('remove_dna_primers', 'Digest excess first-round primers before sample indexing', K.DIGESTION,
         ((first,I.TEMPLATE),(exoi,I.CATALYST)), (primer_cleared,digested_primers), source=FINAL_METHODS)
 g.discard(digested_primers, 'Excess primers are digested before second-round PCR.')
 g.declare_reviewed_scope((exoi.id, 'remove_dna_primers'), FINAL_METHODS)
 transposome = g.input("rna_mea_adapter", "MEA transfer strand and phosphorylated annealer",
                       M.ADAPTER, state=adapter_scene(MEA), source=TABLE_SOURCE)
 tn5 = g.input("rna_library_tn5", "Tn5 for the preamplified cDNA", M.CATALYST, source=FIGURE_SOURCE)
 tagged = g.product("rna_precursor", "cDNA with a retained RT end and an added MEA end",
                    M.MOLECULAR, state=rna_template, inferred=True)
 g.react("rna_native_finish", "Tagment cDNA and retain an MEA/RT-ended product", K.TAGMENTATION,
         ((rna, I.TEMPLATE), (transposome, I.STRUCTURAL), (tn5, I.CATALYST)), (tagged,),
         source=FIGURE_SOURCE)
 g.annotate(DetailView("rna_native_finish", "MEA transfer and retained first-well RT end",
                       "The figure shows the selected PCR-compatible topology. Native gap-fill "
                       "conditions and the yields of other tagmentation products remain open.",
                       state=rna_template))
 stop_mix = g.input('rna_tagmentation_stop', 'SDS and BSA after MEA tagmentation',
                     M.CONDITION, source=FINAL_METHODS)
 stopped = g.product('rna_tagmentation_stopped', 'Tagmented cDNA in the SDS/BSA-treated mixture',
                      M.MOLECULAR, state=tagged.state)
 g.react('stop_rna_tagmentation', 'Treat the tagged cDNA mixture with SDS and BSA', K.GENERIC,
         ((tagged,I.TEMPLATE),(stop_mix,I.CONDITION)), (stopped,), changes_molecule=False,
         source=FINAL_METHODS)
 rna_neutralizer = g.input('rna_sds_neutralizer', 'Triton X-100 before RNA library indexing',
                            M.CONDITION, source=FINAL_METHODS)
 rna_quenched = g.product('rna_sds_quenched', 'Tagged cDNA after quenching SDS',
                           M.MOLECULAR, state=stopped.state)
 g.react('quench_rna_sds', 'Quench SDS before RNA library indexing', K.GENERIC,
         ((stopped,I.TEMPLATE),(rna_neutralizer,I.CONDITION)), (rna_quenched,), changes_molecule=False,
         source=FINAL_METHODS)
 g.declare_reviewed_scope((stop_mix.id, 'stop_rna_tagmentation', rna_neutralizer.id, 'quench_rna_sds'),
                          FINAL_METHODS)
 _finish_library(g, "dna", primer_cleared, dna_library, DNA_I5,
                 (sp.TRUSEQ["R1"], sp.TRUSEQ["R2"]), len(il.TRUSEQ_READ1), len(il.TRUSEQ_READ2) - 2)
 _finish_library(g, "rna", rna_quenched, rna_library, RNA_I5,
                 (sp.NEXTERA["R1"], sp.TRUSEQ["R2"]), len(nx.S5), len(il.TRUSEQ_READ2))
 g.declare_reviewed_scope((
     "cells", "t5", "t7", "rt_primer", "tso", "firstwell_pa_tn5", "firstwell_tag",
     "firstwell_rt_enzyme", "firstwell_rt", aliquot.id, "branch_inputs", dna_forward.id,
     dna_reverse.id, enzyme.id, "dna_native_finish", transposome.id, tn5.id, "rna_native_finish",
 ), SOURCE)
 return g.require_publishable()


def _finish_library(graph, key, precursor, duplex, i5_order, sequencers, plus_contact, minus_contact):
    index5 = graph.input(key + "_forward", "Printed " + ("TruSeq-502 i5" if key == "dna" else "N502 i5"),
                        M.OLIGO, state=Construct(_index_parts(i5_order, i5=True)), source=TABLE_SOURCE)
    index7 = graph.input(key + "_reverse", "Printed TruSeq-702 i7", M.OLIGO,
                        state=Construct(_index_parts(TRUSEQ_I7, i5=False)), source=TABLE_SOURCE)
    enzyme = graph.input(key + "_polymerase", "Library PCR polymerase; exact lot unresolved",
                         M.CATALYST, source=FIGURE_SOURCE)
    geometry = PCRGeometry.exact(
        precursor.state, PCRPrimer(index5.label, i5_order, plus_contact),
        PCRPrimer(index7.label, TRUSEQ_I7, minus_contact),
        statement="Published Fig. 1 shows the two primer families. The representative orders are "
                  "from Table S1 and exemplify their shared contacts and outer arms.",
    )
    indexed = graph.product(key + "_indexed", duplex.name + " before purification",
                            M.MOLECULAR, state=duplex, inferred=True)
    graph.react(key + "_pcr", "Add indexed P5 and P7 ends in the library PCR", K.PCR,
                ((precursor, I.TEMPLATE), (index5, I.STRUCTURAL), (index7, I.STRUCTURAL),
                 (enzyme, I.CATALYST)), (indexed,), geometry=geometry, source=FIGURE_SOURCE)
    selection = graph.input(key + "_selection", "Kit and bead cleanup, 400–1000 bp gel selection and post-gel beads",
                            M.SELECTION, source=FINAL_METHODS)
    library = graph.product(key + "_library", duplex.name, M.LIBRARY, state=indexed.state, inferred=True)
    excluded = graph.product(key + "_excluded", "Excluded library fractions", M.WASTE)
    graph.react(key + "_library_recovery", "Recover the 400–1000 bp indexed library",
                K.SELECTION, ((indexed,I.TEMPLATE),(selection,I.SELECTION)), (library,excluded),
                source=FINAL_METHODS)
    graph.discard(excluded, "Outside the retained library after the reported workup.")
    graph.declare_reviewed_scope((selection.id, key + "_library_recovery"), FINAL_METHODS)
    graph.sequence(library, SequencingPlan(
        library=duplex, primers=sequencers, acquired_roles=("Read 1", "Read 2"),
        read_lengths={"Read 1": 150, "Read 2": 150},
        limitation=("Both 8-base index windows are shown in the Fig. 1 construction. "
                    "The final PCR primer families and mate entry sites are supported. "
                    "The original run’s index cycle settings and selected index members remain open."),
    ))
    graph.declare_reviewed_scope((index5.id, index7.id, enzyme.id, key + "_pcr", library.id),
                                 FIGURE_SOURCE)
