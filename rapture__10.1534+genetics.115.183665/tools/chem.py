"""Protocol-owned, source-qualified incomplete preparation graph."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import Construct, Scene,Segment,revcomp,feature
from endprep import EndPreparedDuplex, dA_tailed_scene
from protocol_model import role
from protocol_graph import ProtocolGraph,MaterialKind as K,InputRole as R,StepKind as S,Terminal,Disposition,SequencingPlan,SourceItem
from pcr import PCRGeometry
from adapter_ligation import reported_adapter_end

def unknown(label):
 s=Scene();s.strand('preparation',[Segment('unassembled','['+label+']',placeholder=True)]);return s

def op(g,key,x,label,kind=S.MAGIC,reagent='Source reagents; complete formulation/geometry not assembled'):
 role=R.CATALYST if kind in {S.DIGESTION,S.EXTENSION,S.END_REPAIR,S.TAILING,S.NICK_SEALING} else R.STRUCTURAL if kind==S.HYBRIDIZATION else R.CONDITION
 st=g.input(key+'_stock',reagent,K.CATALYST if role==R.CATALYST else K.OLIGO if role==R.STRUCTURAL else K.CONDITION);y=g.product(key+'_product',label+'; all substrates/products/companion species and reaction remnants retained until stated workup',K.MOLECULAR)
 kw={'reason':'Known source operation; exact molecular states, ends and geometry not yet assembled.'} if kind in {S.MAGIC,S.GENERIC} else {}
 g.react(key,label,kind,((x,R.TEMPLATE),(st,role)),(y,),**kw);return y

def cleanup(g,key,x,label,*,state=None):
 st=g.input(key+'_condition',label,K.CONDITION);y=g.product(key+'_kept','Source recovered preparation; recovery/carryover not presumed perfect',K.MOLECULAR,state=x.state if state is None else state);w=g.product(key+'_waste','Actual separated physical workup fractions',K.WASTE);g.react(key,label,S.CLEANUP,((x,R.TEMPLATE),(st,R.CONDITION)),(y,w));g.discard(w,'Source physical separation, not computational filtering.');return y

def split(g,key,x,labels):
 ys=[g.product(key+'_'+str(i),lab,K.MOLECULAR) for i,lab in enumerate(labels)];g.react(key,key,S.SPLIT,((x,R.TEMPLATE),),ys);return ys

def assay(g, key, x, label, *, source):
 retained = g.product(key + '_0', 'Retained preparation after analytical sampling',
                      K.MOLECULAR, state=x.state, chemical_state=x.chemical_state)
 analytical = g.product(key + '_1', label, K.QC, state=x.state, chemical_state=x.chemical_state)
 g.react(key, label, S.SPLIT, ((x, R.TEMPLATE),), (retained, analytical),
         changes_molecule=False, source=source)
 g.mark_terminal(Terminal(analytical.id, Disposition.QC, 'Separate analytical material.'))
 g.declare_reviewed_scope((key,), source)
 return retained

def pcr(g,key,x,label,primers,*,state=None):
 ps=[g.input(key+'_p'+str(i),lab,K.OLIGO,state=state) for i,(lab,state) in enumerate(primers)];e=g.input(key+'_enzyme',label+' source catalyst',K.CATALYST);y=g.product(key+'_product','New DNA copies plus original DNA/free primers/reagents',K.MOLECULAR,state=state);geom=PCRGeometry.unavailable(x.state,reason='The recovered capture eluate enters PCR. The source primer identities do not establish native inward sites or product geometry.',symmetric_species=len(ps)==1);g.react(key,label,S.PCR,((x,R.TEMPLATE),*((p,R.STRUCTURAL) for p in ps),(e,R.CATALYST)),(y,),geometry=geom);return y

def oligo_scene(name,seq,mod5='',mod3=''):
 s=Scene();s.strand(name,[Segment(name,seq)],mod5=mod5,mod3=mod3);return s

def finish(g,x,limitation):
 acquisition_source = 'Ali et al. 2016, Fall River results p. 392 and Sequencing, alignments, and coverage analysis pp. 398–399'
 platform = g.input('hiseq_2500', 'Illumina HiSeq 2500 for paired-end 100-base sequencing',
                    K.CONDITION, source=acquisition_source)
 lib = g.product('library', 'Recovered rainbow trout capture-library preparation at sequencing',
                 K.LIBRARY, state=x.state)
 g.react('library_identity', 'Submit the recovered capture library to HiSeq 2500', S.GENERIC,
         ((x, R.TEMPLATE), (platform, R.CONDITION)), (lib,), changes_molecule=False,
         source=acquisition_source)
 g.declare_reviewed_scope((platform.id, 'library_identity', lib.id), acquisition_source)
 g.sequence(lib, SequencingPlan(acquired_roles=('Read 1', 'Read 2'),
                               read_lengths={'Read 1': 100, 'Read 2': 100},
                               read_uses={
                                   read_role: 'Search for the well barcode and partial restriction site; align accepted pairs.'
                                   for read_role in ('Read 1', 'Read 2')
                               },
                               limitation=limitation))
 g.add_source_item(SourceItem('pending', 'Full source-specific substrate/adapter/end/read geometry and historical kit originals',
                             'The institutional copy links File S1 (adapter orders) and File S3 (sample barcodes). '
                             'Their historical downloads and the relevant original NEB and MYbaits kit records remain to be verified.'))
 return g

from illumina import P5,P7,TRUSEQ_READ1
SOURCE = ('Ali et al., Genetics 202(2), pp. 389–400, published PDF, Fig. 1 and '
          'New RAD Protocol, Rapture, and sequencing Methods. File S1 remains inaccessible.')
POSTCAP_F=P5+TRUSEQ_READ1[4:21]
POSTCAP_R=P7[:21]
POSTCAP_F_WRITTEN=POSTCAP_F[:-1]+'*'+POSTCAP_F[-1]
POSTCAP_R_WRITTEN=POSTCAP_R[:-1]+'*'+POSTCAP_R[-1]
def ps_oligo(name,written):
 seq=written.replace('*','');s=Scene();s.strand(name,[Segment(name,seq,note='Source terminal phosphorothioate bond marked * in '+written)]);return s

SBFI_SITE = "CCTGCAGG"
SBFI_CUTS = (6, 2)  # Positions on the displayed top and bottom strands (NEB R3642).
SBFI_OVERHANG = SBFI_SITE[SBFI_CUTS[1]:SBFI_CUTS[0]]


def sbfi_boundary(*, sealed=False):
    """Show one cut fragment, or the recuttable junction selected in newRAD."""
    insert = Segment("genomic flank", "X" * 24, placeholder=True)
    genomic_top = Segment("site on genomic top", SBFI_SITE[SBFI_CUTS[0]:])
    genomic_bottom = Segment("site on genomic bottom", revcomp(genomic_top.top))
    tail = Segment("genomic 3′ overhang", revcomp(SBFI_OVERHANG))
    top = [genomic_top, insert]
    bottom = [insert, genomic_bottom, tail]
    if sealed:
        top = [
            Segment("inferred adaptor site flank", SBFI_SITE[:SBFI_CUTS[1]], inferred=True),
            Segment("inferred adaptor 3′ overhang", SBFI_OVERHANG, inferred=True),
            *top,
        ]
        bottom.append(Segment("inferred opposite adaptor flank",
                              revcomp(SBFI_SITE[:SBFI_CUTS[1]]), inferred=True))
    sc = Scene()
    sc.strand("top", top, label="recuttable tagged DNA" if sealed else "SbfI-cut DNA")
    sc.anneal("bottom", bottom, to="top", pair=(genomic_bottom.name, genomic_top.name))
    if sealed:
        sc.junction("top", "inferred adaptor 3′ overhang", genomic_top.name, "inferred seal")
        sc.junction("bottom", tail.name, "inferred opposite adaptor flank", "inferred seal")
        sc.note("top", "The source recuts this site for release. Other ligation species "
                       "remain in the mixture. Complete barcode and biotin adaptor arms are open.")
    else:
        sc.ligation_end("bottom", tail.name, kind="cohesive", polarity="3-prime", owner="substrate")
    return sc


def protocol_graph():
 g=ProtocolGraph('Rapture — source newRAD plus capture route',authority=SOURCE,representation='published_instance')
 x=g.input('gdna','Source50ng gDNA of one indexed well; tissue extraction and actual DNA coordinates unassembled',K.MOLECULAR,primary=True)
 sbfi = g.input('sbfi', '2.4 U SbfI-HF in 12 µL 1× NEBuffer 4',
                K.CATALYST, source='NEB R3642: https://www.neb.com/en/products/r3642-sbfi-hf')
 digested = g.product('sbfi_digest_product', 'cut and uncut genomic DNA',
                      K.MOLECULAR, state=sbfi_boundary())
 g.react('sbfi_digest', 'Digest with SbfI-HF (37 °C 1 h; 80 °C 20 min)',
         S.DIGESTION, ((x,R.TEMPLATE),(sbfi,R.CATALYST)),(digested,))
 adapter = g.input('biotin_well_adapter', '2 µL of 50 nM biotinylated SbfI/PstI RAD adaptor with fixed 8-base well barcode',
                   K.ADAPTER)
 ligase = g.input('t4_ligase', '2 µL mix: 1.28 µL water, 0.4 µL NEBuffer 4, 0.16 µL 100 mM rATP, 0.16 µL T4 DNA Ligase', K.CATALYST)
 y = g.product('ligation_mixture', 'Tagged and untagged genomic fragments plus free adaptor and reagents',
               K.MOLECULAR, state=sbfi_boundary(sealed=True), inferred=True)
 geometry = reported_adapter_end(
     'newRAD biotinylated adaptor', kind='cohesive', polarity='3-prime',
     terminal_sequence=revcomp(SBFI_OVERHANG), inferred=True,
     substrate_scenes=(digested.state,),
     statement=('NEB R3642 shows the SbfI-HF cut. Ali et al. New RAD Protocol '
                'reports direct ligation to the SbfI-cut DNA and later SbfI release. '
                'The compatible adaptor end and recuttable site are derived; '
                'the full adapter oligos await File S1.'))
 g.react('ligation', 'INFERRED — Ligate the newRAD cohesive end (20 °C 1 h; 65 °C 15 min)',
         S.LIGATION, ((digested,R.TEMPLATE),(adapter,R.STRUCTURAL),(ligase,R.CATALYST)),
         (y,), geometry=geometry)
 used,rest=split(g,'well_aliquot',y,('Source5ul selected well ligation to plate pool','Untransferred indexed well stock reserved for additional library preparation'));g.mark_terminal(Terminal(rest.id,Disposition.UNRESOLVED,'Explicit source reserved well aliquot; not discarded by read filtering.'))
 other=g.input('other_wells','Other95 source indexed well ligation aliquots5ul each; actual sample/barcode assignments unreviewed',K.MOLECULAR,primary=True);pool=g.product('plate_pool','Source96-well physical pool; independent sample DNA/index classes retained',K.MOLECULAR);g.react('plate_pooling','Source equal well aliquots pooled platewise',S.POOL,((used,R.TEMPLATE),(other,R.TEMPLATE)),(pool,))
 x=cleanup(g,'ampure_pool',pool,'Source1xAMPureXP purification;resuspend210ul lowTE')
 x=op(g,'shear',x,'Source BioruptorNGS9cycles30s on/90s off; additional source-dependent cycles conditional',S.FRAGMENTATION)
 x=assay(g, 'fragment_analyzer', x,
         'Sample the sheared pool for Fragment Analyzer QC before RAD-tag recovery',
         source='Ali et al., published Genetics, Rapture library preparation, lines 748–754.')
 x=cleanup(g,'rad_streptavidin',x,'Source30ul M280streptavidin beads washed2x100ul2xBW thenmixed equal2xBW/samplevol;RT20min;2x150ul1xBW,2x56CBW,2xNEBuffer4 washes; retain bound RAD-tag fraction')
 enz = g.input('release_sbfi', 'SbfI-HF in NEBuffer 4', K.CATALYST)
 release_mix = g.product('release_mix', 'Liberated RAD fragments and bead-associated material',
                         K.MOLECULAR)
 g.react('release', 'Digest the bead-bound preparation with SbfI-HF', S.DIGESTION,
         ((x, R.TEMPLATE), (enz, R.CATALYST)), (release_mix,))
 released = g.product('released_rad', 'Liberated RAD DNA in the recovered supernatant',
                      K.MOLECULAR)
 beads = g.product('release_beads', 'Retained beads and associated material', K.WASTE)
 recovery = g.input('supernatant_recovery', 'Separate the supernatant from the beads', K.CONDITION)
 g.react('recover_release', 'Recover the supernatant after digestion', S.EXTRACTION,
         ((release_mix, R.TEMPLATE), (recovery, R.CONDITION)), (released, beads), changes_molecule=False)
 g.discard(beads, 'The bead fraction is left behind when the supernatant is collected.')
 x=cleanup(g,'ampure_release',released,'Source1xAMPureXP purification;elute55.5ul lowTE')
 g.declare_reviewed_scope(
     ('gdna', sbfi.id, 'sbfi_digest', adapter.id, ligase.id, 'ligation', 'well_aliquot',
      other.id, 'plate_pooling', 'ampure_pool_condition', 'ampure_pool', 'shear_stock',
      'shear', 'rad_streptavidin_condition', 'rad_streptavidin', enz.id, 'release',
      recovery.id, 'recover_release', 'ampure_release_condition', 'ampure_release'),
     'Ali et al., published Genetics, New RAD Protocol pp. 396–397. The operations and reported '
     'stock roles are scoped here; the adapter sequence and historical ordered primer members remain open.')
 kit_reference = "NEBNext Ultra DNA E7370L manual v9.1_1/23, Figure 1 and §§1–4"
 native_rad = Construct((role("RAD-derived insert and retained well barcode"),),
                        name="Conditional released RAD DNA duplex")
 end_prepared = dA_tailed_scene(
     EndPreparedDuplex(native_rad, five_prime_phosphate=False, overhang_inferred=True),
     label="INFERRED — NEBNext kit-reference end-prepared RAD fragment")
 repair = g.input("neb_end_prep_mix", "Conditional E7370 End Prep Enzyme Mix",
                  K.CATALYST, source=kit_reference, inferred=True)
 prepared = g.product("neb_end_prepared", "Conditional opposed dA tails after kit end preparation",
                      K.MOLECULAR, state=end_prepared, inferred=True)
 g.react("neb_end_prep", "INFERRED — end-prepare recovered RAD DNA", S.END_REPAIR,
         ((x, R.TEMPLATE), (repair, R.CATALYST)), (prepared,), source=kit_reference)
 donor = g.input("neb_adapter", "Conditional loop adapter from E7370 Figure 1",
                 K.ADAPTER, inferred=True, source=kit_reference)
 ligase = g.input("neb_ligase", "Conditional Blunt/TA Ligation Master Mix",
                  K.CATALYST, inferred=True, source=kit_reference)
 adapted = g.product("neb_adapted", "Conditional adapter-bearing RAD fragments",
                     K.MOLECULAR, inferred=True)
 vendor_end = reported_adapter_end(
     "E7370 kit-reference adapter end", kind="cohesive", terminal_sequence="T",
     polarity="3-prime", substrate_scenes=(end_prepared,), inferred=True,
     statement="The vendor figure shows the optional NEBNext adapter pairing its 3′ dT "
               "with a 3′ dA tail. The historical Rapture stock and sealed junction remain open.")
 g.react("neb_ligation", "INFERRED — ligate the kit-reference adapter", S.LIGATION,
         ((prepared, R.TEMPLATE), (donor, R.STRUCTURAL), (ligase, R.CATALYST)),
         (adapted,), geometry=vendor_end, source=kit_reference)
 x=op(g,'historical_neb_library',adapted,
      'Source unmodified NEBNext Ultra finish from released RAD DNA; the custom adapter, USER omission and primer replacement pertain to the separate Original RAD procedure')
 other=g.input('other_plates','Independent source plate-indexed libraries; actual selected pool and pre-capture aliquots unassigned',K.MOLECULAR,primary=True);pool=g.product('plate_library_pool','Source physically combined plate libraries for capture',K.MOLECULAR);g.react('pool_libraries','Source pooled indexed plate libraries before one capture',S.POOL,((x,R.TEMPLATE),(other,R.TEMPLATE)),(pool,))
 pre,capture=split(g,'pre_post_capture',pool,('Independent source pre-capture comparison aliquot','Source library aliquot entering MYbaits capture'));g.mark_terminal(Terminal(pre.id,Disposition.UNRESOLVED,'Actual separate pre-capture sequencing arm; not returned to captured library.'))
 x=op(g,'mybaits_hybridization',capture,'Source MYcroarray500RAD-locus bait pool, supplied MYbaits protocol; selected recommended bait concentration case,one-fifth comparator separate',S.HYBRIDIZATION,'Source biotinylated RNA bait collection complementary to trout RAD tags; File S2 orders unreviewed')
 x=cleanup(g,'mybaits_capture',x,
           'Recover the enriched DNA library from MYbaits capture; historical wash and bait removal details remain open',
           state=unknown('Captured trout RAD-tag library DNA; native ends and strand occupancy open'))
 copied_parts = (
     Segment('Forward primer-written end', POSTCAP_F, inferred=True),
     Segment('Copied well barcode window', 'N' * 8, placeholder=True,
             feature=feature('rapture_well', 'sample_index', 'whitelist',
                             whitelist='Ali et al. File S3', note='Eight-base well barcode')),
     role('Partial restriction site and linked RAD interval; orientation unassigned'),
     role('Plate index region; occupied strand and width unassigned',
          molecular_feature=feature('rapture_plate', 'sample_index', 'unknown')),
     Segment('Opposite primer-written end, top-strand complement', revcomp(POSTCAP_R), inferred=True),
 )
 copied = Scene.duplex(copied_parts, label='INFERRED — fixed primer-written ends of a successful post-capture copy',
                       unpaired=tuple(part.name + "'" for part in copied_parts if part.is_role_token()))
 copied.note('top', 'The published universal primers bound a successful doubly primed copy. '
                    'The picture leaves exact primer landing and interior/index geometry open.')
 x=pcr(g,'postcapture_pcr',x,'INFERRED — final capture-library amplification with both published universal primers',(('Source universal forward PS primer',ps_oligo('postcapF',POSTCAP_F_WRITTEN)),('Source universal reverse PS primer',ps_oligo('postcapR',POSTCAP_R_WRITTEN))), state=copied)
 g.declare_reviewed_scope(
     ('mybaits_hybridization_stock', 'mybaits_hybridization', 'mybaits_capture',
      'postcapture_pcr_p0', 'postcapture_pcr_p1', 'postcapture_pcr'),
     'Ali et al., Fig. 1, p. 391 and Rapture Methods pp. 398–399')
 return finish(g, x,
               'The published New RAD demultiplexer checks both mates for an exact well barcode '
               'and partial restriction site and discards pairs with a match on both mates. '
               'For the Fall River SNP analysis, the first 16 bases were removed only from '
               'the cut-site mate, leaving 84 positions on that mate after trimming. '
               'The Plate 1 RAD Capture deposit SRR2650312 is paired-end on HiSeq 2500 '
               'with an average of 200 bases per spot. The archive identifies the capture '
               'library separately from New RAD without capture and the diluted capture comparison. '
               'The separate plate index acquisition, full adapter and occupied primer sites '
               'remain unassigned. Random shearing endpoints provide positional duplicate detection.')

PAGE_FILE = "rapture.html"


def render_page():
 from chemdraw import workflow_from_protocol_graph, workflow_panel
 from page import head, info

 title = "Rapture — private newRAD preparation preview"
 graph = protocol_graph()
 return "\n".join((
     head(title), '<main class="wrap">', f"<h1>{title}</h1>",
     '<p><a href="01_chem.html">Research notes</a></p>',
     '<h2>Sequencing readout</h2>',
     info(graph.sequencing['library'].limitation),
     '<h2>From the recovered RAD-tag capture to the sequenced library</h2>',
     info('The primer-written termini of a successful doubly primed final copy are inferred '
          'from the published orders. Exact occupied precursor sites remain open.'),
     workflow_panel(workflow_from_protocol_graph(
         graph, "library", stop_steps=frozenset({'mybaits_capture'}))),
     '<details><summary>Full newRAD preparation and capture</summary>',
     info("The representative SbfI junction shows how the compatible adapter "
          "can restore the site used for DNA release. The complete adapter order "
          "and historical downstream library geometry remain unresolved."),
     workflow_panel(workflow_from_protocol_graph(graph, "library")),
     '</details>',
     "</main>",
 ))


def selftest():
 from checks import Check,Source,have
 from storage import sources_root
 c=Check();g=protocol_graph();c('Source reserved well stock remains physical','well_aliquot_1' in g.terminals,True);c('Separate pre-capture sequencing arm retained','pre_post_capture_0' in g.terminals,True);c('Release is recovered from source bound fraction',g.steps['release'].inputs[0].material,'rad_streptavidin_kept');c('Historical library kit remains explicit gap',g.steps['historical_neb_library'].kind,S.MAGIC);c('Full read/end geometry not invented',bool(g.publication_problems()),True)
 src = Source(sources_root() / 'rapture__10.1534+genetics.115.183665' / 'source_pdf_bcd20f0e5deac0bb8a97.pdf.txt',
              'Published Genetics article pp. 398–399, final Rapture amplification')
 if have(c, src, label='Locally cached published article'):
  _, _, section = src.path.read_text().partition('The universal primers')
  section, _, _ = section.partition('Sequencing, alignments, and coverage analysis')
  # Remove the printed page number and author footer inside the reverse order.
  section = section.replace('398\n\nO. A. Ali et al.', '')
  orders = ''.join(section.split())
  c('Whole final capture primers and phosphorothioate marks match publication',
    all(order in orders for order in (POSTCAP_F_WRITTEN, POSTCAP_R_WRITTEN)), True)
 c.report()
if __name__=='__main__':selftest()
