"""Protocol-owned native molecules and source-bounded graph."""
from chemdraw import Scene, Segment, complement_segments, revcomp
from protocol_model import role
from protocol_graph import ProtocolGraph,MaterialKind as M,InputRole as I,StepKind as K,SequencingPlan,Terminal,Disposition,SourceClaim,SourceDiscrepancy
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
TITLE='Fiber-seq — original2020 native chromatin marking'
NOTES='01_fiber-seq.html'
SOURCE='Stergachis et al. Science2020 doi:10.1126/science.aaz1646; published coauthor-hosted article and ScienceSupplementaryMaterials with printedDOI/title, AdMTase-seq/Fiber-seq methods.'
SUMMARY='Original Hia5 modifies accessible adenines in native chromatin. Two source extraction/precipitation rounds and AMPure cleanup precede mechanical shearing; marked original genomic strands remain distinct from any sequencing daughter.'
CAVEAT='The selected 2020 DNA workflow uses Sequel II System 2.0. The inferred local SMRTbell primer-binding interval is shared across PacBio-documented adapter designs. The preparation kit, full hairpin, junctions and exact closure geometry remain open.'
LIMIT='PacBio reads original modified genomic DNA. The exact stock primer and length of the complete 2020 adapter remain open. No fixed acquired read length is assigned.'
SEQUENCING_ENDING=LIMIT
READ_SPECS=(sp.read_spec('Sequencing output',None,'Original nativeDNA and kinetic methylation information; SequelII System2.0 selected. SourceSystem1.0/Sequel/control alternatives are separate experiments.','include'),)
def fiber(marked=False):
    interval = Segment("Native genomic interval", "X" * 24, placeholder=True)
    label = ("Original native DNA duplex; individual adenine states unassigned" if marked
             else "Original native DNA duplex")
    view = Scene()
    view.strand("strandA", [interval], label=label)
    opposite, = complement_segments([interval])
    view.anneal("strandB", [opposite], to="strandA", pair=(opposite.name, interval.name),
                label="Opposite genomic strand; independent modification pattern")
    view.strand("other", [role("Possible chromatin proteins, RNA or processing products")],
                label="Separate possible co-carried constituents")
    return view

# Shared portion of PacBio's documented hairpin primer target, in template orientation.
SMRTBELL_LOOP_WINDOW = Segment(
    "SMRTbell primer-binding interval", revcomp("AACGGAGGAGGAGGA"), inferred=True,
)


def library_region(sheared):
    original = sheared.strands["strandA"]
    partner = sheared.strands["strandB"]
    view = Scene()
    view.strand("strandA", original.segs, label="Retained interval of native DNA")
    view.anneal("strandB", partner.segs, to="strandA",
                pair=(partner.segs[0].name, original.segs[0].name),
                label="Retained complementary native strand")
    view.strand("hairpin", [
        Segment("Unknown 5′ flank", "X" * 6, placeholder=True), SMRTBELL_LOOP_WINDOW,
        Segment("Unknown 3′ flank", "X" * 6, placeholder=True),
    ], label="INFERRED — compatible SMRTbell primer-target interval", mod5="…", mod3="…")
    view.note("hairpin", "Regional kit-family reference. Its connection to each native end remains open.")
    return view


def protocol_graph():
 g=ProtocolGraph(TITLE,authority=SOURCE)
 nuclei=g.input('nuclei','Source K562 nuclei; human Sequel II System 2.0 route',M.BIOLOGICAL,state=fiber(),primary=True)
 hia5=g.input('hia5','original in-houseHia5,200U;37C10min',M.CATALYST)
 sam=g.input('sam','source0.8mMSAM/BufferA',M.CONDITION)
 marked=g.product('marked','original Hia5-marked chromatinDNA',M.MOLECULAR,state=fiber(True))
 g.react('mark','Deposit m6dA at accessible native adenines; positions unassigned',K.CHEMICAL_CONVERSION,((nuclei,I.TEMPLATE),(hia5,I.CATALYST),(sam,I.CONDITION)),(marked,))
 sds=g.input('sds','sourceSDSstop1% thenadditionalSDS/BufferA',M.CONDITION)
 x=op(g,'stop',marked,'SDS quench original marking reaction',K.QUENCHING,marked.state,sds,I.CONDITION)
 enzymes=g.input('extract_enzymes','RNaseA+ProteinaseK;50C1h',M.CATALYST)
 x=op(g,'deproteinize',x,'Digest proteins/RNA; hydrolysis is not physical removal',K.DEPROTEINIZATION,fiber(True),enzymes)
 x=recover(g,'phenol1',x,'First1:1phenol/chloroform/isoamyl extraction; physically transferupper aqueousphase')
 x=recover(g,'precip1',x,'FirstNaOAc/2.5volEtOH overnight−20C;pellet/70%EtOHwash;resuspend200µlBufferA')
 rnase=g.input('rnase2','secondRNaseA37C1h',M.CATALYST)
 x=op(g,'rna_digest2',x,'Second RNaseA digestion; hydrolysates remain until separation',K.DIGESTION,fiber(True),rnase)
 x=recover(g,'phenol2',x,'Second1:1phenol/chloroform/isoamyl extraction;upperaqueous transfer')
 x=recover(g,'chloroform',x,'Separatechloroform/isoamyl extraction;upperaqueous transfer removesresidualphenol')
 x=recover(g,'precip2',x,'SecondNaOAc/2.5volEtOH−20C1h;pellet/70%EtOHwash;resuspend100µlwater')
 x=recover(g,'ampure',x,'SourceAMPure repurification; exact ratio/species partition unassigned')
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
 x=op(g,'shear',x,'Mechanically shear original markedDNA to source10–15kb target',K.FRAGMENTATION,fiber(True),shear,I.CONDITION)
 prepared=g.product('prepared_library','Native marked-DNA PacBio library; exact topology and ends unassigned',M.MOLECULAR,state=library_region(x.state),inferred=True)
 g.react('native_library_boundary','INFERRED hairpin interval — prepare the native PacBio library',K.MAGIC,((x,I.TEMPLATE),),(prepared,),reason='For the selected human K562 route, the supplement names Sequel II System 2.0 and supplies the sheared input, but does not name the preparation kit. The marked strands come from this same preparation. The conditional SMRTbell primer-target interval leaves native end processing, hairpin ligation, closure and cleanup unresolved.' )
 instrument=g.input('sequel_context','PacBio Sequel II sequencing context for the selected marked-DNA route',M.CONDITION)
 lib=g.product('library','Native marked-DNA library submitted for Sequel II sequencing',M.LIBRARY,
               state=prepared.state,inferred=True)
 g.react('load_sequel','Submit the prepared marked-DNA library for Sequel II sequencing',
         K.GENERIC,((prepared,I.TEMPLATE),(instrument,I.CONDITION)),(lib,),changes_molecule=False)
 g.declare_reviewed_scope((instrument.id,'load_sequel'),SOURCE+'; published supplement, library preparation and sequencing')
 g.sequence(lib,SequencingPlan(limitation=LIMIT))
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
REVIEWED=('nuclei','hia5','sam','mark','sds','stop','extract_enzymes','deproteinize','phenol1_selection','phenol1','precip1_selection','precip1','rnase2','rna_digest2','phenol2_selection','phenol2','chloroform_selection','chloroform','precip2_selection','precip2','ampure_selection','ampure','shear_conditions','shear','native_library_boundary','library')
