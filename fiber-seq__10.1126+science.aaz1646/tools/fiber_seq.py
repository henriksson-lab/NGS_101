"""Protocol-owned native molecules and source-bounded graph."""
from chemdraw import Construct, Scene, Segment, complement_segments, revcomp
from dumbbell import Dumbbell, smrtbell_circuit, smrtbell_sequencing_plan
import pacbio
from protocol_model import role
from protocol_graph import ProtocolGraph,MaterialKind as M,InputRole as I,StepKind as K,Terminal,Disposition,SourceClaim,SourceDiscrepancy
FINAL_LIBRARY=None
SEQ_PRIMERS=()
SEQUENCING_UNAVAILABLE=''
SHOW_READ_CONTENT=False
import seqprimers as sp
def recover(g,key,x,label):
 reagent=g.input(key+'_selection',label,M.SELECTION)
 kept=g.product(key+'_retained','recovered '+x.label,M.MOLECULAR,state=x.state)
 waste=g.product(key+'_waste','physical non-retained supernatant/washes',M.WASTE)
 g.react(key,label,K.CLEANUP,((x,I.TEMPLATE),(reagent,I.SELECTION)),(kept,waste),changes_molecule=False)
 g.discard(waste,'Actual non-retained fraction; complete species-specific depletion is not asserted.')
 return kept
def unresolved(g,x,reason):g.mark_terminal(Terminal(x.id,Disposition.UNRESOLVED,reason))
def op(g,key,x,label,kind,state,reagent,port=I.CATALYST):
 out=g.product(key+'_out',label,M.MOLECULAR,state=state)
 g.react(key,label,kind,((x,I.TEMPLATE),(reagent,port)),(out,),**({'changes_molecule':False} if kind in (K.GENERIC,K.QUENCHING) else {}))
 return out
TITLE='Fiber-seq — original 2020 native chromatin marking'
NOTES='01_fiber-seq.html'
SOURCE='Stergachis et al., Science (2020), doi:10.1126/science.aaz1646. Published article and Supplementary Materials, Fiber-seq methods.'
SUMMARY='Original Hia5 modifies accessible adenines in native chromatin. Two source extraction/precipitation rounds and AMPure cleanup precede mechanical shearing; marked original genomic strands remain distinct from any sequencing daughter.'
PLATFORM_SOURCE = (
    'PacBio April 2020 checklist 101-791-800 v02, p. 13, and Sequel II Binding Kit 2.0 '
    'insert 101-811-600 rev. 03. These establish the platform setup roles; the study does '
    'not name its binding-kit or primer stocks.'
)
PRIMER_SOURCE = (
    'INFERRED standard SMRTbell sequencing-primer contact (2026-12-20 standard-chemistry rule): '
    'the 15-base 3′ contact of PacBio Sequencing Primer v4 (lib/pacbio.py), which pairs once '
    'within the loop of the standard hairpin. Sequel II System 2.0 named by the study.'
)
CAVEAT = (
    'April 2020 PacBio examples for Sequel II 2.0 specify primer v2 for a multiplexed '
    'genomic DNA library and primer v4 for long amplicons. The study names neither; the '
    'diagram draws the standard primer v4 contact on the standard hairpin as an inference.'
)
LIMIT = ('The selected K562 experiment used Sequel II System 2.0 and circular-consensus sequencing. '
         'The sequenced template is closed. Both caps are drawn as the standard SMRTbell hairpin (inferred; the study does not print its cap); '
         'the sequencing-primer contact is the standard primer v4 footprint in the hairpin loop (inferred; the study names no primer).')
SEQUENCING_ENDING=LIMIT
READ_SPECS = (sp.read_spec(
    'Sequencing output', None,
    'Bases and polymerase timing from repeated passes over the native DNA insert',
    'include',
),)
# Short internal example from the printed CTCF inset in the published K562 Fig. 5A.
K562_CTCF_WINDOW = Segment("K562 CTCF locus", "TCGTCACGGAAGCCCCGCCAGGTG")


def fiber(marked=False, *, previous=None):
    if previous is None:
        native = [
            Segment("Unknown upstream genomic flank", "X" * 6, placeholder=True),
            K562_CTCF_WINDOW,
            Segment("Unknown downstream genomic flank", "X" * 6, placeholder=True),
        ]
        opposite = complement_segments(native)
    else:
        native = previous.strands["strandA"].segs
        opposite = previous.strands["strandB"].segs
    label = ("Original native DNA duplex; individual adenine states unassigned" if marked
             else "Original native DNA duplex")
    view = Scene()
    view.strand("strandA", native, label=label)
    view.anneal("strandB", opposite, to="strandA", pair=(opposite[1].name, native[1].name),
                label="Opposite genomic strand; independent modification pattern")
    view.strand("other", [role("Possible chromatin proteins, RNA or processing products")],
                label="Separate possible co-carried constituents")
    return view


# Shared portion of PacBio's documented hairpin primer target, in template orientation.
SMRTBELL_LOOP_WINDOW = Segment(
    "SMRTbell primer-binding interval", revcomp("AACGGAGGAGGAGGA"), inferred=True,
)


def smrtbell_from_native(sheared):
    original = sheared.strands["strandA"].segs
    opposite = sheared.strands["strandB"].segs
    if Construct(original).bottom()[::-1] != Construct(opposite).top():
        raise ValueError("The historical SMRTbell insert must retain both genomic strands")
    # Standard SMRTbell hairpin, inferred (2026-12-20 standard-chemistry rule); the study
    # does not print its cap. Blunt and A/T caps give the same closed sequence (lib/pacbio.py).
    return Dumbbell(
        Construct(original, name="Retained K562 genomic DNA"),
        pacbio.SMRTBELL_HAIRPIN, pacbio.SMRTBELL_HAIRPIN,
        name="INFERRED — closed K562 SMRTbell with standard hairpins", insert_overhang="",
        adapter_overhang="", left_stem_length=pacbio.SMRTBELL_STEM,
        right_stem_length=pacbio.SMRTBELL_STEM,
    )


PRIMER = Segment("Sequencing primer 3′ contact", pacbio.SEQUENCING_PRIMER_FOOTPRINT, "r1", inferred=True)


def local_primer_scene():
    """The inferred primer contact inside one standard SMRTbell hairpin loop."""
    before, after = pacbio.SMRTBELL_HAIRPIN.split(SMRTBELL_LOOP_WINDOW.top)
    region = Scene()
    region.strand("hairpin", [
        Segment("hairpin stem and loop before the contact", before, inferred=True),
        SMRTBELL_LOOP_WINDOW,
        Segment("loop end and stem after the contact", after, inferred=True),
    ], label="INFERRED — one standard SMRTbell hairpin of the closed template", mod5="…", mod3="…")
    region.anneal("primer", [PRIMER], to="hairpin",
                  pair=(PRIMER.name, SMRTBELL_LOOP_WINDOW.name), label="INFERRED sequencing primer")
    region.arrow("primer", "Polymerase extends into the insert")
    return region


def reference_primer_interval():
    view = Scene()
    view.strand("hairpin", [
        Segment("Unknown upstream flank", "X" * 6, placeholder=True), SMRTBELL_LOOP_WINDOW,
        Segment("Unknown downstream flank", "X" * 6, placeholder=True),
    ], label="Compatible SMRTbell target interval", mod5="…", mod3="…")
    return view


def protocol_graph():
 g=ProtocolGraph(TITLE,authority=SOURCE)
 nuclei=g.input('nuclei','Source K562 nuclei; human Sequel II System 2.0 route',M.BIOLOGICAL,state=fiber(),primary=True)
 hia5=g.input('hia5','In-house Hia5',M.CATALYST)
 sam=g.input('sam','SAM in Buffer A',M.CONDITION)
 marked=g.product('marked','Original Hia5-marked chromatin DNA',M.MOLECULAR,state=fiber(True, previous=nuclei.state))
 g.react('mark','Deposit m6dA at accessible native adenines; positions unassigned',K.CHEMICAL_CONVERSION,((nuclei,I.TEMPLATE),(hia5,I.CATALYST),(sam,I.CONDITION)),(marked,))
 sds=g.input('sds','SDS in Buffer A',M.CONDITION)
 x=op(g,'stop',marked,'Quench Hia5 marking with SDS',K.QUENCHING,marked.state,sds,I.CONDITION)
 enzymes=g.input('extract_enzymes','RNase A and Proteinase K',M.CATALYST)
 x=op(g,'deproteinize',x,'Digest chromatin proteins and RNA while retaining DNA',K.DEPROTEINIZATION,fiber(True, previous=x.state),enzymes)
 x=recover(g,'phenol1',x,'Transfer the first DNA-containing aqueous phase')
 x=recover(g,'precip1',x,'Recover the DNA through the first ethanol precipitation')
 rnase=g.input('rnase2','RNase A for residual RNA',M.CATALYST)
 x=op(g,'rna_digest2',x,'Digest residual RNA with RNase A',K.DIGESTION,fiber(True, previous=x.state),rnase)
 x=recover(g,'phenol2',x,'Transfer the DNA-containing aqueous phase after the second extraction')
 x=recover(g,'chloroform',x,'Recover the aqueous DNA fraction after removing residual phenol')
 x=recover(g,'precip2',x,'Recover the DNA through the second ethanol precipitation')
 x=recover(g,'ampure',x,'Repurify the DNA with AMPure beads')
 qc_source = "Stergachis et al., published supplement, library preparation, lines 212–214"
 qc=g.product('fragment_analyzer_sample','Analytical DNA sample for the Fragment Analyzer',
              M.MOLECULAR,state=x.state)
 production=g.product('dna_for_shearing','Recovered DNA retained for shearing',M.MOLECULAR,state=x.state)
 g.react('allocate_fragment_analyzer','Sample the purified DNA for Fragment Analyzer quantification',
         K.SPLIT,((x,I.TEMPLATE),),(qc,production),changes_molecule=False,source=qc_source)
 instrument=g.input('fragment_analyzer','Agilent Fragment Analyzer',
                    M.CONDITION,source=qc_source)
 measured=g.product('fragment_analyzer_result','Pre-shearing DNA quantity measured on the Fragment Analyzer',M.QC)
 g.react('measure_fragment_analyzer','Quantify the separate purified DNA sample',
         K.GENERIC,((qc,I.TEMPLATE),(instrument,I.CONDITION)),(measured,),
         changes_molecule=False,source=qc_source)
 g.mark_terminal(Terminal(measured.id,Disposition.QC,'Analytical result from before mechanical shearing.'))
 x=production
 g.declare_reviewed_scope(('allocate_fragment_analyzer',instrument.id,'measure_fragment_analyzer'),qc_source)
 shear=g.input('shear_conditions','Megaruptor, 10–15 kb target',M.CONDITION)
 x=op(g,'shear',x,'Mechanically shear the marked DNA to a 10–15 kb target',K.FRAGMENTATION,fiber(True, previous=x.state),shear,I.CONDITION)
 template = smrtbell_from_native(x.state)
 prepared=g.product('prepared_library','Closed PCR-free native SMRTbell',M.LIBRARY,
                    state=template, chemical_state=template, inferred=True)
 g.react('native_library_boundary','Close the marked native duplex with two hairpin caps',K.MAGIC,
         ((x,I.TEMPLATE),),(prepared,),reason='Circular consensus traces the original duplex through '
         'both caps. The study leaves the hairpin stock, exact joints and ligation workup open.')
 primer=g.input('sequencing_primer','INFERRED standard PacBio sequencing primer (primer v4 contact)',
                M.OLIGO, state=Construct([PRIMER], name="sequencing primer contact"),
                inferred=True, source=PRIMER_SOURCE)
 annealed=g.product('primed_library','Primer-annealed native SMRTbell',M.LIBRARY,
                    state=(*template.rows(), *local_primer_scene().rows()),
                    chemical_state=template,inferred=True)
 g.react('anneal_sequencing_primer','INFERRED — the sequencing primer anneals in a hairpin loop',K.HYBRIDIZATION,
         ((prepared,I.TEMPLATE),(primer,I.STRUCTURAL)),(annealed,),source=PLATFORM_SOURCE)
 polymerase=g.input('sequencing_polymerase','Sequel II sequencing polymerase (binding kit not named by the study)',
                    M.MOLECULAR, source=PLATFORM_SOURCE)
 bound=g.product('bound_library','Polymerase-bound native K562 SMRTbell',M.LIBRARY,
                 state=template,chemical_state=template,inferred=True)
 g.react('bind_sequencing_polymerase','INFERRED — bind polymerase to the primed library',K.BINDING,
         ((annealed,I.TEMPLATE),(polymerase,I.STRUCTURAL)),(bound,),source=PLATFORM_SOURCE)
 g.declare_reviewed_scope((primer.id, 'anneal_sequencing_primer', polymerase.id,
                           'bind_sequencing_polymerase'), PLATFORM_SOURCE)
 acquisition_source = "Stergachis et al., published Supplementary Materials, Fiber-seq, p. 6."
 cell = g.input("sequel_ii_cell", "Sequel II SMRT Cell, System 2.0",
                M.CONDITION, source=acquisition_source)
 lib = g.product("library", "Closed K562 template presented for sequencing",
                 M.LIBRARY, state=bound.state, chemical_state=template,
                 inferred=True, source=acquisition_source)
 g.react("load_sequel_ii_cell", "The polymerase-bound library goes to a Sequel II SMRT Cell",
         K.GENERIC, ((bound, I.TEMPLATE), (cell, I.CONDITION)), (lib,),
         changes_molecule=False, source=acquisition_source)
 g.declare_reviewed_scope((cell.id, "load_sequel_ii_cell", lib.id), acquisition_source)
 g.sequence(lib,smrtbell_sequencing_plan(template, smrtbell_circuit(template), limitation=LIMIT))
 g.annotate(SourceDiscrepancy(
     "mark", "Supplement and K562 archive report different Hia5 amounts",
     (SourceClaim("Science Supplementary Materials, Fiber-seq", "200 U"),
      SourceClaim("GEO GSM4411222–GSM4411224 sample characteristics", "500 U")),
     "The schematic follows the written method for the selected preparation.",
     "The sample metadata give a different value. Neither source identifies an exact reconciliation.",
     "A raw sequence read would not identify the amount added.",
 ))
 g.declare_reviewed_scope(REVIEWED,SOURCE)
 return g.require_publishable()
REVIEWED=('nuclei','hia5','sam','mark','sds','stop','extract_enzymes','deproteinize','phenol1_selection','phenol1','precip1_selection','precip1','rnase2','rna_digest2','phenol2_selection','phenol2','chloroform_selection','chloroform','precip2_selection','precip2','ampure_selection','ampure','shear_conditions','shear','native_library_boundary')
