"""Di et al. 2020; selected 200-ng purified-RNA SHERRY branch."""
from pathlib import Path
import sys
ROOT=Path(__file__).resolve().parents[2]; sys.path[:0]=[str(ROOT/'lib')]
from chemdraw import Construct, Scene, Segment, oligo, feature, revcomp
from protocol_model import role
from pcr import PCRGeometry, PCRStrandContact, StrandPCRGeometry
from protocol_graph import Disposition, Terminal, InputRole, MaterialKind, ProtocolGraph, SequencingPlan, StepKind
import seqprimers as sp
import nextera as nx
import illumina as il
TITLE='SHERRY — direct tagmentation of RNA/DNA hybrids'
NOTES='01_sherry.html'
SOURCE='Defining source: <a href="https://doi.org/10.1073/pnas.1919800117">Di et al., PNAS (2020)</a>; published SI pp.2–4.'
SOURCE_OLIGO_EXCEPTIONS={'oligo_dt':'Published SI p.3 prints poly(T)30VN shorthand, verified directly; guard expands placeholder VN to NN and does not match this source shorthand. The published variable VN class is retained in the displayed ordering oligo.'}
INDEX1 = feature("sherry_i7", "sample_index", "unknown", note="Figure S2 Index 1 at P7")
INDEX2 = feature("sherry_i5", "sample_index", "unknown", note="Figure S2 Index 2 at P5")
FINAL_LIBRARY = Construct((
    Segment("P5 reference arm", il.P5, "p5", inferred=True),
    Segment("Index 2 (i5)", "N" * 8, "cbc", placeholder=True, feature=INDEX2),
    Segment("Adaptor A, Read 1 and ME", nx.ADAPTOR_S5, "r1"),
    role("transcript-derived insert"),
    Segment("Copied adaptor B, ME and Read 2", revcomp(nx.ADAPTOR_S7), "r2"),
    Segment("Index 1 (i7), opposite strand", "N" * 8, "cbc", placeholder=True, feature=INDEX1),
    Segment("P7 reference arm reverse complement", il.P7_RC, "p7", inferred=True),
), name="Representative SHERRY sequencing duplex from Figure S2")
SEQ_PRIMERS = tuple(sp.NEXTERA[key] for key in ("R1", "R2", "I1", "I2"))
INDEX_KIT = ("Vazyme TruePrep Index Kit V2 for Illumina (TD202), named in the published SI p.3 for "
             "the scSHERRY index PCR; the bulk route uses the same ‘indexed common primers’")
# INFERRED standard Nextera-type index primers (P5–i5–S5 and P7–i7–S7) of the named kit;
# the 8-base index windows follow Figure S2, the members are not printed.
N5_PRIMER = Construct((
    Segment("P5 arm", il.P5, "p5", inferred=True),
    Segment("i5 window", "N" * 8, "cbc", placeholder=True, feature=INDEX2),
    Segment("Adaptor A prefix (S5)", nx.S5, "r1", inferred=True),
), name="INFERRED Nextera-type N5xx indexed common primer")
N7_PRIMER = Construct((
    Segment("P7 arm", il.P7, "p7", inferred=True),
    Segment("i7 window", "N" * 8, "cbc", placeholder=True, feature=INDEX1),
    Segment("Adaptor B prefix (S7)", nx.S7, "r2", inferred=True),
), name="INFERRED Nextera-type N7xx indexed common primer")
RUN = "https://ngdc.cncb.ac.cn/gsa/browse/CRA002081/CRX071830"


def rna_scene():
 sc=Scene(); sc.strand('RNA',[role('poly(A) RNA')],label='independent RNA molecules'); return sc
def hybrid_scene():
    scene = Scene()
    scene.strand("cDNA", [
        Segment("Primer poly(T)30", "T" * 30),
        Segment("VN anchor", "VN", placeholder=True),
        role("first-strand cDNA"),
    ], label="Representative first-strand DNA")
    scene.anneal("RNA", [
        role("RNA transcript"),
        role("bases opposite VN"),
        Segment("Paired portion of poly(A)", "A" * 30),
    ], to="cDNA", pair=("Paired portion of poly(A)", "Primer poly(T)30"),
        unpaired=("RNA transcript", "bases opposite VN"),
        label="RNA template")
    return scene
def oligos():
    yield oligo("poly(T)30VN RT primer", [Segment("poly-T", "T" * 30),
                                        Segment("anchored VN", "VN", placeholder=True)])
    yield oligo("ME loading oligo", [Segment("mosaic-end complement", nx.ME_RC)])
    yield oligo("Adaptor A", [Segment("S5–ME", nx.ADAPTOR_S5)])
    yield oligo("Adaptor B", [Segment("S7–ME", nx.ADAPTOR_S7)])


def tagged_scene():
    scene = Scene()
    scene.strand("cDNA", (
        Segment("Transferred adaptor A", nx.ADAPTOR_S5, inferred=True),
        role("tagmented insert"),
    ), label="INFERRED — cDNA from the Figure S2 hybrid")
    scene.anneal("RNA", (
        Segment("Transferred adaptor B", nx.ADAPTOR_S7, inferred=True),
        role("tagmented insert"),
    ), to="cDNA", pair=("tagmented insert", "tagmented insert"),
        unpaired=("tagmented insert", "Transferred adaptor B"),
        label="Paired RNA with a DNA adaptor")
    return scene

def extended_scene():
    sc = Scene()
    sc.strand('DNA', [
        Segment('transferred A adaptor', nx.ADAPTOR_S5, inferred=True),
        role('transcript-derived cDNA'),
        Segment('copied B adaptor', revcomp(nx.ADAPTOR_S7), inferred=True),
    ], label='INFERRED — Fig. S2 selected cDNA route')
    sc.mark('DNA', 'copied B adaptor', 'Copied Read 2–ME region exposes a P7-side template')
    sc.mark('DNA', 'transferred A adaptor', 'Read 1–ME region carried from cDNA tagmentation')
    sc.strand('RNA', [role('residual RNA and RNA-transfer products')],
              label='RNA retained in reaction; fate unassigned')
    return sc

def loaded_scene():
 sc=Scene()
 for name,prefix in (('A',nx.S5),('B',nx.S7)):
  sc.strand(name,[Segment('prefix '+name,prefix),Segment('ME '+name,nx.ME)],label='published adaptor '+name)
  sc.anneal('loading '+name,[Segment('ME complement '+name,nx.ME_RC)],to=name,pair=('ME complement '+name,'ME '+name),label='published loading oligo')
 return sc

def protocol_graph():
 g=ProtocolGraph(TITLE,authority=SOURCE)
 rna=g.input('rna','Purified total RNA',MaterialKind.MOLECULAR,state=rna_scene(),primary=True)
 primer=g.input('oligo_dt','poly(T)30VN; no ISPCR or TSO',MaterialKind.OLIGO,state=Construct([Segment('T30','T'*30),Segment('VN','VN',placeholder=True)]))
 rt=g.input('reverse_transcriptase','SuperScript II',MaterialKind.CATALYST)
 amount=g.input('rna_amount','200 ng total RNA input (selected bulk branch)',MaterialKind.CONDITION)
 hybrid=g.product('hybrid','RNA/cDNA reaction mixture',MaterialKind.MOLECULAR,state=hybrid_scene())
 g.react('reverse_transcribe','Oligo(dT)-primed copying forms an RNA/DNA hybrid',StepKind.REVERSE_TRANSCRIPTION,((rna,InputRole.TEMPLATE),(primer,InputRole.STRUCTURAL),(rt,InputRole.CATALYST),(amount,InputRole.CONDITION)),(hybrid,))
 loaded=g.input('loaded_transposome','0.05 µl mixed Tn5 loaded separately with ME+A or ME+B',MaterialKind.ADAPTER,state=loaded_scene())
 tagged=g.product('tagged','tagmented RNA/cDNA mixture',MaterialKind.MOLECULAR,state=tagged_scene())
 tn5=g.input('tn5','loaded Tn5 catalytic protein',MaterialKind.CATALYST)
 g.react('tagment','INFERRED — tagmentation adds an adaptor to each strand of a representative hybrid',StepKind.TAGMENTATION,((hybrid,InputRole.TEMPLATE),(loaded,InputRole.STRUCTURAL),(tn5,InputRole.CATALYST)),(tagged,))
 q5=g.input('q5','Q5 High-Fidelity Master Mix',MaterialKind.CATALYST)
 extended=g.product('extended','Gap-extension mixture with both enzymes still present',MaterialKind.MOLECULAR,state=extended_scene())
 carried_q5=g.product('q5_carried','Q5 master mix already in the gap-extension preparation',MaterialKind.CATALYST)
 g.react('gap_extend','INFERRED — gap extension copies the opposite adaptor onto the cDNA',StepKind.EXTENSION,((tagged,InputRole.TEMPLATE),(rt,InputRole.CATALYST),(q5,InputRole.CATALYST)),(extended,carried_q5),source=SOURCE)
 heat = g.input('inactivation_program', '70 °C for 15 min', MaterialKind.CONDITION)
 stopped = g.product('stopped_extension', 'Gap-extended preparation after SuperScript II inactivation',
                     MaterialKind.MOLECULAR, state=extended.state)
 g.react('stop_extension', 'Inactivate SuperScript II before adding index primers', StepKind.THERMAL_TREATMENT,
         ((extended, InputRole.TEMPLATE), (heat, InputRole.CONDITION)), (stopped,),
         changes_molecule=False, source=SOURCE)
 g.declare_reviewed_scope((heat.id, 'stop_extension'), 'Published SHERRY SI, pp. 3–4, purified total RNA branch')
 primers=g.input('indexed_primers','P5-side indexed common primer (inferred N5xx type)',MaterialKind.OLIGO,state=N5_PRIMER,inferred=True,source=INDEX_KIT)
 opposite=g.input('opposite_primer','P7-side indexed common primer (inferred N7xx type)',MaterialKind.OLIGO,state=N7_PRIMER,inferred=True,source=INDEX_KIT)
 amp=g.product('amplified','PCR library before purification',MaterialKind.LIBRARY,state=FINAL_LIBRARY)
 residual=g.product('residual','RNA and non-amplified molecular products; physical partition unassigned',MaterialKind.MOLECULAR)
 g.react('index_pcr','INFERRED — PCR adds the sample indexes and flow-cell arms',StepKind.PCR,((stopped,InputRole.TEMPLATE),(primers,InputRole.STRUCTURAL),(opposite,InputRole.STRUCTURAL),(carried_q5,InputRole.CATALYST)),(amp,residual),geometry=StrandPCRGeometry(stopped.state,(PCRStrandContact('DNA',opposite.id,N7_PRIMER,len(nx.S7)),),'INFERRED — the N7xx-type primer S7 3′ end pairs with the Read 2–ME region copied onto the selected cDNA (Fig. S2). The N5xx-type primer S5 end is identical to the transferred adaptor A prefix and primes the first copied strand. The published SI names the kit (TD202) for scSHERRY and ‘indexed common primers’ for this bulk route but prints neither the primer sequences nor the sample index members.'),source=SOURCE)
 g.mark_terminal(Terminal(residual.id,Disposition.UNRESOLVED,reason='Non-amplification does not demonstrate physical removal.'))
 beads=g.input('clean_beads','VAHTS DNA Clean Beads',MaterialKind.CONDITION)
 library=g.product('library',FINAL_LIBRARY.name,MaterialKind.LIBRARY,state=FINAL_LIBRARY)
 waste=g.product('purify_waste','bead-purification non-retained fraction; composition unassigned',MaterialKind.WASTE)
 g.react('purify','Bead cleanup retains the indexed DNA library',StepKind.CLEANUP,((amp,InputRole.TEMPLATE),(beads,InputRole.CONDITION)),(library,waste))
 g.mark_terminal(Terminal(waste.id,Disposition.DISCARD,reason='Non-retained physical fraction at this source-described purification; no species-specific depletion asserted.'))
 qubit=g.product('qubit_sample','Library concentration sample for Qubit 2.0',MaterialKind.QC)
 sizing=g.product('fragment_analyzer_sample','Library sizing sample',MaterialKind.QC)
 retained=g.product('sequencing_stock','Purified SHERRY library retained after QC',
                    MaterialKind.LIBRARY,state=FINAL_LIBRARY)
 g.react('allocate_final_qc','Reserve purified library for quantification and sizing',StepKind.SPLIT,
         ((library,InputRole.TEMPLATE),),(qubit,sizing,retained),changes_molecule=False)
 g.mark_terminal(Terminal(qubit.id,Disposition.QC,'Used for Qubit 2.0 quantification.'))
 g.mark_terminal(Terminal(sizing.id,Disposition.QC,'Used for Fragment Analyzer quality control.'))
 g.sequence(retained, SequencingPlan(
     library=retained.state, primers=SEQ_PRIMERS, acquired_roles=("Read 1", "Read 2"),
     unassigned_roles=("Index 1 (i7)", "Index 2 (i5)"),
     limitation="CRX071830 records paired NextSeq 500 acquisition. Figure S2 establishes "
                "the physical index widths. The source prints neither the index members used "
                "per sample nor the index read cycles; the GSA metadata list only the two mates.",
 ))
 g.declare_reviewed_scope(('rna_amount','tn5','opposite_primer','rna','oligo_dt','reverse_transcriptase','reverse_transcribe','hybrid','loaded_transposome','tagged','tagment','q5','extended','gap_extend','indexed_primers','amplified','index_pcr','clean_beads','purify','library','allocate_final_qc',retained.id),SOURCE)
 return g.require_publishable()
