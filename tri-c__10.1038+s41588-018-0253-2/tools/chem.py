"""Oudelaar2018 Tri-C: native contact and capture declarations, no shared endpoint recipe."""
from types import SimpleNamespace
from chemdraw import Construct, Scene, Segment, feature, complement_segments, revcomp
from protocol_model import role
from protocol_graph import ProtocolGraph,MaterialKind,InputRole,StepKind,SequencingPlan,Terminal,Disposition,SourceClaim,SourceDiscrepancy
from adapter_ligation import reported_adapter_end
from pcr import PCRGeometry, PCRPrimer
from dumbbell import Dumbbell, OpenedDumbbell
import illumina as il
from endprep import EndPreparedDuplex,blunt_duplex_scene,dA_tailed_scene
import seqprimers as sp
TITLE='Tri-C — targeted multiway chromatin contacts'
NOTES='01_tri_c.html'
SOURCE='Oudelaar et al., Nature Genetics2018, <a href="https://doi.org/10.1038/s41588-018-0253-2">doi:10.1038/s41588-018-0253-2</a>; defining Methods, Supplementary Table 5 and cited2018 detailed protocol. The digestion step shows an internal reference window of the R2 viewpoint from <a href="https://genome.ucsc.edu/cgi-bin/hgTracks?db=mm9&amp;position=chr11%3A32150965-32151084">UCSC mouse mm9</a>.'
SUMMARY='Native NlaIII concatemers are gently sheared, adapted and indexed before two viewpoint-capture rounds. Captured DNA is amplified from streptavidin beads; capture probes remain separate molecules.'
CAVEAT="""Published source boundaries: article Methods uses2.9nM total capture-probe pool; cited2018 ProtocolExchange v1 Capture enrichment p.7 says2.9nM per oligonucleotide. The2018 materials list p.2 names E6040, while its library-prep heading p.5 says E7370. The2019 v2 revision names E6040 and presents E7645 UltraII as a later low-input option; it does not identify the historical kit lot. Both detailed versions state10nmol in3.46µl gives2.9µM; arithmetic gives about2.9mM. The graph uses the source-listed end-repair/dA/ligation operations with actual kit identity and probe concentration unassigned. The article0.7:1 post-sonication cleanup differs from the2018 protocol1.8× instruction; the graph follows the article for that step. Superseded preprint values are not current authority. The 3′ dT donor end is inferred from the ProtEx dA-tailed substrate and NEB E6040 ligation instructions. The E6040 vendor reference lists the oligo kit separately from the DNA preparation mix and applies USER to the NEBNext adapter route. The period E7335 oligo manual and common E7500 family support the inferred hairpin, USER-opened branches and single-index pre-capture duplex. A same-kit published comparison supports both terminal primer contacts. The exact Tri-C stock and individual indexes remain open."""
SHEARING_ID=feature('sonication_endpoint','umi','random',note='Physical genomic shearing coordinate used computationally for deduplication; no synthesized nucleotide barcode.')
SAMPLE_ID = feature('tri_c_sample', 'sample_index', 'unknown',
                    note='Differential library index; individual index and acquisition unassigned.')
ENDPOINT=role('physical sonication endpoint; coordinate identifier, no added barcode bases',molecular_feature=SHEARING_ID)
R2_REFERENCE = "GGTCAAAGTAGCATACACCCATCT"  # mm9 chr11:32150965–32150988, 1-based inclusive
def contact_parts():
 return [role('left R2 viewpoint flank'),
         Segment('R2 viewpoint reference window', R2_REFERENCE, inferred=True),
         role('right R2 viewpoint flank'), Segment('first NlaIII ligation junction','CATG'),
         role('reporter fragment1'), Segment('second NlaIII ligation junction','CATG'),
         role('reporter fragment2')]
SEQ_PRIMERS = tuple(sp.TRUSEQ[key] for key in ("R1", "R2", "I1"))
FINAL_CAPTION = "Inferred Tri-C library with compatible NEBNext arms and terminal SeqCap EZ primer contacts."
SEQUENCING_INTRO = (
    "The first erythroid experiment used MiSeq v2 PE250. The second multiplexed "
    "erythroid/ES experiment used NextSeq v2 PE150. The individual i7 member and "
    "index acquisition cycles remain open."
)
DEFINITION=SimpleNamespace(title=TITLE,doi='10.1038/s41588-018-0253-2',citation='Oudelaar et al., Nature Genetics2018')

def duplex(parts,label):
 return Scene.duplex(parts,label=label,unpaired=tuple(p.name+"'" for p in parts if p.is_role_token()))
def fixed_state():
 sc=Scene();sc.strand('chromatin',[role('chromosomal DNA; unresolved locus topology before digestion')],label='fixed chromatin population');return sc
def fragment_state():
 sc=Scene()
 for i,label in enumerate(('viewpoint fragment','reporter fragment1','reporter fragment2')):
  if i == 0:
   body = [role('remaining left R2 flank'),
           Segment('R2 viewpoint reference window', R2_REFERENCE),
           role('remaining right R2 flank')]
   anchor = body[1]
  else:
   anchor = role(label+' body; locus sequence/length unassigned')
   body = [anchor]
  opposite = complement_segments(body)
  tail=Segment(label+' top3′CATG','CATG');bottom_tail=Segment(label+' bottom3′CATG','CATG')
  sc.strand('top'+str(i),[*body,tail],label='NlaIII fragment; cleavage-derived5′P',mod5='p')
  sc.anneal('bottom'+str(i),[*opposite,bottom_tail],to='top'+str(i),pair=(anchor.name+"'",anchor.name),unpaired=tuple(part.name for part in opposite if part.is_role_token()),label='NlaIII fragment; cleavage-derived5′P',mod5='p')
  sc.overhang('top'+str(i),tail.name,polarity='3-prime',owner='substrate',text='NlaIII3′CATG')
  sc.overhang('bottom'+str(i),bottom_tail.name,polarity='3-prime',owner='substrate',text='NlaIII3′CATG')
 return sc

def molecule(label,parts,**kw):
 sc=Scene();sc.strand('DNA',[p if isinstance(p,Segment) else role(p) for p in parts],label=label);return sc

def multiway_contact(enzyme,viewpoint,reporters):
 if enzyme!='NlaIII' or len(reporters)<2:raise ValueError('Local Tri-C example requires source NlaIII and at least two reporters')
 return SimpleNamespace(scene=lambda label:duplex(contact_parts(),label))
def end_prep_insert():
 parts = [Segment(part.name, "XXX...XXX", placeholder=True, feature=part.feature)
          if part.is_role_token() else part for part in contact_parts()]
 return Construct(parts, name="Viewpoint-contact fragment with unknown genomic flanks")

def da_tailed(label):
 return dA_tailed_scene(EndPreparedDuplex(end_prep_insert(), five_prime_phosphate=None),
                        label=label+"; 5′ phosphorylation unassigned. Sheared endpoint is a coordinate.")
def ligated_hairpins():
    hairpin = il.NEBNEXT_HAIRPIN_MODEL
    insert = Construct([ENDPOINT, *end_prep_insert().segments])
    return Dumbbell(insert, hairpin.sequence, hairpin.sequence,
                    name='Inferred doubly ligated NEBNext hairpin intermediate',
                    left_stem_length=hairpin.stem_len, right_stem_length=hairpin.stem_len,
                    overhang_inferred=True)


def native_adapter_geometry(substrate):
    return reported_adapter_end(
        'NEBNext adaptor', kind='cohesive', polarity='3-prime', terminal_sequence='T',
        substrate_scenes=(substrate,), inferred=True,
        statement='INFERRED — ProtEx v1 pp. 5–6 and the NEB E6040 multiplex-oligo '
                  'procedure ligate NEBNext adaptor to dA-tailed DNA before USER. '
                  'The named oligo family supplies a compatible 3′ dT hairpin. The '
                  'experimental oligo lot remains open.',
    )


def indexed_precapture():
    # The selected E7335 and E7500 alternatives share this register.
    return (
        Segment('NEB Universal primer-derived P5', il.NEBNEXT_UNIVERSAL_PRIMER[:25],
                tag='p5', inferred=True),
        Segment('Read 1 arm including junction dT', il.NEBNEXT_UNIVERSAL_PRIMER[25:],
                tag='r1', inferred=True),
        ENDPOINT, *contact_parts(),
        Segment('Read 2 arm including junction dA', revcomp(il.TRUSEQ_READ2),
                tag='r2', inferred=True),
        Segment('Six-base sample index', 'NNNNNN', tag='cbc', inferred=True,
                feature=SAMPLE_ID),
        Segment('Indexed NEB primer-derived P7 reverse complement', il.P7_RC,
                tag='p7', inferred=True),
    )


def post_pcr_state(parts, *, capture_round=0):
 sc=duplex(parts,'expected amplified multiway library population')
 sc.strand('native templates',[role('possible co-carried native adapted/captured templates; abundance, integrity and partition unassigned')],label='independent residual template lineage; no physical separation asserted')
 if capture_round:
  sc.strand('capture probes',[role('possible co-carried biotinylated capture oligos through round'+str(capture_round)+'; integrity/partition unassigned')],label='separate capture-probe molecules')
 return sc

def capture_state(n, parts):
 sc=post_pcr_state(parts, capture_round=n)
 sc.strand('hybridizing probes',[role('round'+str(n)+' biotinylated120nt viewpoint probes; exact sequence/site mapping unassigned')],label='separate hybridized capture oligos; no covalent library join')
 return sc

ARTICLE = ("Oudelaar et al., Nature Genetics 50:1744 (2018), doi:10.1038/s41588-018-0253-2, "
           "Online Methods 'Tri-C - Experimental procedure'")
NEB_OLIGO_MANUAL = (
    "NEB E7335S/L Index Primers Set 1 v2.0 (February 2013), Fig. 1 and pp. 5–9; "
    "NEB E7500 Index Primers Set 2, components table"
)
PROTEX = ("Oudelaar et al. 2018 Tri-C Protocol Exchange v1, doi:10.1038/protex.2018.113, "
          "'Sonication and addition of Illumina sequencing adaptors' and 'Capture enrichment' "
          "pp. 5–9, Tables 3 and 5 pp. 10–11 (cited as defining-article reference 49)")


POST_LM_SOURCE = (
    "Tri-C Protocol Exchange v1 materials, pp. 8–9 and Table 5; Roche SeqCap EZ SR "
    "v5.4 Chapter 7; Schreiber et al., Plant Methods 15:99 (2019), printed p. 9, "
    "doi:10.1186/s13007-019-0486-9, Sample library preparation and Washing"
)
POST_LM_FORWARD = "AATGATACGGCGACCACCGAGA"
POST_LM_REVERSE = "CAAGCAGAAGACGGCATACGAG"


def _tri_c_graph(definition) -> ProtocolGraph:
    """Tri-C graph from the defining Methods and the directly cited detailed method.

    The defining article says 3C libraries were "prepared as previously described"
    (its ref. 41, NG Capture-C) and capture used NimbleGen SeqCap EZ reagents "as
    previously described". Steps whose detail comes only from the cited 2018
    Protocol Exchange method carry that source explicitly; nothing is taken from
    the predecessor's own text.
    """
    source = f"{definition.citation}; doi:{definition.doi}"
    graph = ProtocolGraph(definition.title, authority=source)
    fixed = graph.input("fixed_chromatin", "cells fixed in 2% formaldehyde for 10 min, "
                        "lysed, Dounce-homogenized, SDS/Triton X-100 treated",
                        MaterialKind.BIOLOGICAL,
                        state=fixed_state(),
                        primary=True, source=ARTICLE)
    restriction = graph.input("primary_restriction_enzyme",
                              "NlaIII, 3 x 600 U over 16-24 h at 37 °C", MaterialKind.CATALYST,
                              source=ARTICLE)
    digested = graph.product(
        "restriction_fragments", "NlaIII-digested fixed chromatin", MaterialKind.MOLECULAR,
        state=fragment_state(),
        source=ARTICLE)
    graph.react("primary_digest", "Digest fixed chromatin with NlaIII", StepKind.DIGESTION,
                ((fixed, InputRole.TEMPLATE), (restriction, InputRole.CATALYST)),
                (digested,), source=ARTICLE)
    heat = graph.input("digest_heat_inactivation", "65 °C for 20 min, then ice",
                       MaterialKind.CONDITION, source=ARTICLE)
    inactivated = graph.product("inactivated_digest", "heat-inactivated NlaIII digest",
                                MaterialKind.MOLECULAR, state=digested.state, source=ARTICLE)
    graph.react("inactivate_digest", "Heat-inactivate the digestion", StepKind.THERMAL_TREATMENT,
                ((digested, InputRole.TEMPLATE), (heat, InputRole.CONDITION)),
                (inactivated,), source=ARTICLE, changes_molecule=False)
    ligase = graph.input("proximity_ligase", "T4 DNA ligase, 720 U, overnight at 16 °C",
                         MaterialKind.CATALYST, source=ARTICLE)
    contact_model = multiway_contact(
        "NlaIII", "viewpoint fragment", ("reporter fragment 1", "reporter fragment 2"))
    contact_state = contact_model.scene("multiway 3C concatemer")
    contact = graph.product("contact_product", "multiway proximity-ligation concatemer",
                            MaterialKind.MOLECULAR, state=contact_state, source=ARTICLE)
    graph.react("proximity_ligation", "Proximity-ligate NlaIII fragments in nuclei",
                StepKind.PROXIMITY_LIGATION,
                ((inactivated, InputRole.TEMPLATE), (ligase, InputRole.CATALYST)),
                (contact,), source=ARTICLE)
    proteinase = graph.input("crosslink_reversal",
                             "de-crosslinking with Proteinase K (3 U) overnight at 65 °C",
                             MaterialKind.CONDITION, source=ARTICLE)
    deproteinized = graph.product("deproteinized_3c_dna", "de-crosslinked 3C DNA",
                                  MaterialKind.MOLECULAR, state=contact_state, source=ARTICLE)
    graph.react("reverse_crosslinks", "Reverse cross-links and digest protein",
                StepKind.DEPROTEINIZATION,
                ((contact, InputRole.TEMPLATE), (proteinase, InputRole.CONDITION)),
                (deproteinized,), source=ARTICLE)
    rnase = graph.input("extraction_rnase", "RNase (7.5 mU)", MaterialKind.CATALYST, source=ARTICLE)
    rnase_treated = graph.product("rnase_treated_3c", "3C DNA and RNA digestion products",
                                  MaterialKind.MOLECULAR, state=contact_state)
    graph.react("digest_rna", "Treat de-crosslinked 3C preparation with RNase", StepKind.DIGESTION,
                ((deproteinized, InputRole.TEMPLATE), (rnase, InputRole.CATALYST)),
                (rnase_treated,), source=ARTICLE)
    extraction = graph.input("dna_extraction", "Phenol-chloroform", MaterialKind.CONDITION, source=ARTICLE)
    aqueous = graph.product("aqueous_3c_dna", "DNA-containing aqueous fraction",
                            MaterialKind.MOLECULAR, state=contact_state)
    extraction_waste = graph.product("extraction_waste", "Excluded extraction fractions", MaterialKind.WASTE)
    graph.react("extract_3c_dna", "Extract 3C DNA with phenol-chloroform", StepKind.EXTRACTION,
                ((rnase_treated, InputRole.TEMPLATE), (extraction, InputRole.CONDITION)),
                (aqueous, extraction_waste), source=ARTICLE, changes_molecule=False)
    graph.discard(extraction_waste, "Excluded by solvent extraction.")
    precipitation = graph.input("dna_precipitation", "Sodium acetate and ethanol; 70% ethanol wash",
                                MaterialKind.SELECTION, source=ARTICLE)
    library_3c = graph.product("purified_3c_library", "purified 3C library DNA",
                               MaterialKind.MOLECULAR, state=contact_state, source=ARTICLE)
    wash_waste = graph.product("precipitation_waste", "Precipitation supernatant and wash", MaterialKind.WASTE)
    graph.react("precipitate_3c_dna", "Precipitate, wash and resuspend extracted 3C DNA", StepKind.CLEANUP,
                ((aqueous, InputRole.TEMPLATE), (precipitation, InputRole.SELECTION)),
                (library_3c, wash_waste), source=ARTICLE, changes_molecule=False)
    graph.discard(wash_waste, "Excluded during precipitation and washing.")

    sonication = graph.input("sonication",
                             "Covaris S220, one 55-s cycle, 10% duty, intensity 4, "
                             "200 cycles/burst, target ~450 bp", MaterialKind.CONDITION,
                             source=ARTICLE)
    sonicated_state=duplex([ENDPOINT,*contact_parts()],'sonicated multiway DNA fragment; endpoint coordinate identifier')
    sonicated = graph.product("sonicated_3c_dna", "~450-bp sonicated 3C DNA",
                              MaterialKind.MOLECULAR, state=sonicated_state, source=ARTICLE)
    graph.react("sonicate", "Sonicate gently to retain multiple junctions",
                StepKind.FRAGMENTATION,
                ((library_3c, InputRole.TEMPLATE), (sonication, InputRole.CONDITION)),
                (sonicated,), source=ARTICLE)
    beads_sonication = graph.input("sonication_ampure", "AMPure XP, 0.7:1 bead-to-sample",
                                   MaterialKind.SELECTION, source=ARTICLE)
    sized = graph.product("size_selected_3c_dna", "bead-recovered sonicated 3C DNA",
                          MaterialKind.MOLECULAR, state=sonicated_state, source=ARTICLE)
    sized_waste = graph.product("sonication_cleanup_supernatant",
                                "bead supernatant (fragments and solutes not bound at this ratio)",
                                MaterialKind.WASTE, source=ARTICLE)
    graph.react("sonication_cleanup", "Clean up and size-select after sonication",
                StepKind.CLEANUP,
                ((sonicated, InputRole.TEMPLATE), (beads_sonication, InputRole.SELECTION)),
                (sized, sized_waste), source=ARTICLE, changes_molecule=False)
    graph.discard(sized_waste, "supernatant removed from the magnetically held AMPure beads")
    graph.annotate(SourceDiscrepancy(
        "sonication_cleanup", "Post-sonication bead ratio",
        (SourceClaim("Defining article Online Methods, Tri-C experimental procedure",
                     "Clean-up and size selection after sonication used AMPure XP at 0.7:1."),
         SourceClaim("2018 Protocol Exchange method, Sonication step I.3 and note E (p. 5)",
                     "220 µl beads are added to the 120-µl sonicate (about 1.8x); "
                     "all clean-ups use 1.8 volumes and size selection is called unnecessary.")),
        "The graph uses the article's 0.7:1 size-selecting clean-up for the published experiment.",
        "The defining article describes the libraries actually sequenced; the detailed method "
        "is a general protocol.",
        "Which ratio each sequenced library received is not stated beyond the article's sentence."))

    repair = graph.input("end_repair_enzymes",
                         "NEBNext End Repair buffer and enzyme mix, 20 °C 30 min",
                         MaterialKind.CATALYST, source=PROTEX)
    repaired = graph.product("end_repaired_dna", "end-repaired sonicated 3C DNA",
                             MaterialKind.MOLECULAR, state=blunt_duplex_scene(end_prep_insert(),
                                 label="Blunt end-repaired 3C duplex"), source=PROTEX)
    graph.react("end_repair", "End-repair sonicated 3C DNA", StepKind.END_REPAIR,
                ((sized, InputRole.TEMPLATE), (repair, InputRole.CATALYST)),
                (repaired,), source=PROTEX)
    def recover_prep_eluate(key, substrate, label):
        beads = graph.input(key + "_beads", "AMPure XP for the delegated end-prep cleanup",
                            MaterialKind.SELECTION, source=PROTEX)
        eluate = graph.product(key + "_eluate", label, MaterialKind.MOLECULAR,
                               state=substrate.state)
        removed = graph.product(key + "_removed", "Supernatant, washes and residual beads",
                                 MaterialKind.WASTE)
        graph.react(key, label, StepKind.CLEANUP,
                    ((substrate,InputRole.TEMPLATE),(beads,InputRole.SELECTION)),
                    (eluate,removed), changes_molecule=False, source=PROTEX)
        graph.discard(removed, "Outside the transferred eluate. End-specific recovery is unassigned.")
        graph.declare_reviewed_scope((beads.id,key),PROTEX)
        return eluate

    repaired = recover_prep_eluate("recover_repaired_dna", repaired, "Recover repaired duplex DNA after AMPure")
    tailing = graph.input("a_tailing_enzyme", "NEBNext dA-tailing buffer and Klenow, 37 °C 30 min",
                          MaterialKind.CATALYST, source=PROTEX)
    tailed = graph.product("da_tailed_dna", "dA-tailed 3C DNA", MaterialKind.MOLECULAR,
                           state=da_tailed("dA-tailed 3C fragment"),
                           source=PROTEX)
    graph.react("da_tail", "Add one 3-prime dA to each end", StepKind.TAILING,
                ((repaired, InputRole.TEMPLATE), (tailing, InputRole.CATALYST)),
                (tailed,), source=PROTEX)
    tailed = recover_prep_eluate("recover_tailed_dna", tailed, "Recover dA-tailed duplex DNA before adapter ligation")
    adapters = graph.input("illumina_adapters",
                           "Illumina TruSeq-compatible adaptor from the separately supplied oligo stock",
                           MaterialKind.ADAPTER, inferred=True, source=PROTEX)
    adapter_ligase = graph.input("adapter_ligase",
                                 "Quick Ligation buffer and T4 DNA ligase, 20 °C 15 min",
                                 MaterialKind.CATALYST, source=PROTEX)
    hairpins = ligated_hairpins()
    ligated = graph.product("adapter_ligated_dna", "adapter-ligated 3C DNA",
                            MaterialKind.MOLECULAR, state=hairpins, inferred=True, source=PROTEX)
    graph.react("adapter_ligation", "INFERRED — ligate compatible Illumina adaptors", StepKind.LIGATION,
                ((tailed, InputRole.TEMPLATE), (adapters, InputRole.STRUCTURAL),
                 (adapter_ligase, InputRole.CATALYST)), (ligated,),
                geometry=native_adapter_geometry(tailed.state),
                source=PROTEX)
    user = graph.input("user_enzyme", "USER Enzyme Mix (3 µl), 37 °C 15 min",
                       MaterialKind.CATALYST, source=PROTEX)
    user_treated = graph.product("user_treated_dna", "USER-treated adapter-ligated 3C DNA",
                                 MaterialKind.MOLECULAR, state=OpenedDumbbell(hairpins, il.NEBNEXT_USER_OPENED,
                                                      il.NEBNEXT_USER_OPENED), inferred=True,
                                 source=PROTEX)
    user_products=graph.product('user_products','USER cleavage products; physical partition unassigned',MaterialKind.MOLECULAR)
    graph.react("user_treatment", "Treat the ligation with USER enzyme", StepKind.DIGESTION,
                ((ligated, InputRole.TEMPLATE), (user, InputRole.CATALYST)),
                (user_treated,user_products), source=PROTEX,
                reason="The detailed method adds USER directly to the ligation. Its molecular "
                       "target is the loop deoxyuridine in the period vendor oligo manual.")
    graph.mark_terminal(Terminal(user_products.id,Disposition.UNRESOLVED,reason='Chemical USER cleavage does not determine physical recovery of its fragments.'))
    beads_ligation = graph.input("ligation_ampure", "AMPure XP, 1.8:1 bead-to-sample",
                                 MaterialKind.SELECTION, source=ARTICLE)
    cleaned = graph.product("cleaned_adapter_ligated_dna", "bead-recovered adapter-ligated DNA",
                            MaterialKind.MOLECULAR, state=user_treated.state, source=ARTICLE)
    cleaned_waste = graph.product("ligation_cleanup_supernatant",
                                  "bead supernatant after ligation/USER",
                                  MaterialKind.WASTE, source=ARTICLE)
    graph.react("ligation_cleanup", "Bead clean-up after ligation and USER treatment",
                StepKind.CLEANUP,
                ((user_treated, InputRole.TEMPLATE), (beads_ligation, InputRole.SELECTION)),
                (cleaned, cleaned_waste), source=ARTICLE, changes_molecule=False)
    graph.discard(cleaned_waste, "supernatant removed from the magnetically held AMPure beads")

    polymerase = graph.input("pcr_polymerase", "Agilent Herculase II Fusion DNA polymerase",
                             MaterialKind.CATALYST, source=ARTICLE)
    forward = graph.input("index_forward_primer", "NEB Universal primer E7336A", MaterialKind.OLIGO,
                          state=Construct([Segment("E7336A order; terminal C*T",
                                                   il.NEBNEXT_UNIVERSAL_PRIMER)]),
                          inferred=True, source=f"{PROTEX}; {NEB_OLIGO_MANUAL}")
    reverse = graph.input("index_reverse_primer", "NEB Index primer (Set 1 or Set 2 representative)",
                          MaterialKind.OLIGO, state=Construct([
                              Segment("P7", il.P7), Segment("Six-base index in oligo", "NNNNNN"),
                              Segment("Read 2 arm; terminal C*T", il.TRUSEQ_READ2),
                          ]), inferred=True, source=f"{PROTEX}; {NEB_OLIGO_MANUAL}")
    selected_indexed = indexed_precapture()
    post_lm_forward = PCRPrimer("Post-LM-PCR Oligo 1", POST_LM_FORWARD, len(POST_LM_FORWARD), inferred=True)
    post_lm_reverse = PCRPrimer("Post-LM-PCR Oligo 2", POST_LM_REVERSE, len(POST_LM_REVERSE), inferred=True)
    indexed = graph.product("indexed_library", "indexed adapter-ligated 3C library",
                            MaterialKind.MOLECULAR, state=post_pcr_state(selected_indexed), source=ARTICLE)
    graph.react("index_pcr", "Seven-cycle indexing PCR", StepKind.PCR,
                ((cleaned, InputRole.TEMPLATE), (forward, InputRole.STRUCTURAL),
                 (reverse, InputRole.STRUCTURAL), (polymerase, InputRole.CATALYST)),
                (indexed,),
                geometry=PCRGeometry.unavailable(
                    cleaned.state, reason="The Kit E7336A and indexed primer orders are established "
                                  "at family level. The selected index is open and the two "
                                  "contacts on the initial opened hairpins and their copies "
                                  "are not localized in this model."),
                source=ARTICLE)
    others = graph.input("other_indexed_libraries",
                         "other differentially indexed Tri-C libraries",
                         MaterialKind.MOLECULAR, source=ARTICLE)
    pooled = graph.product("multiplexed_library", "multiplexed indexed libraries, "
                           "1.5 µg per library", MaterialKind.MOLECULAR, state=indexed.state,
                           source=ARTICLE)
    graph.react("pool_libraries", "Pool libraries for one multiplexed capture", StepKind.POOL,
                ((indexed, InputRole.TEMPLATE), (others, InputRole.TEMPLATE)),
                (pooled,), source=ARTICLE, changes_molecule=False)

    blockers = graph.input("capture_blockers",
                           "COT DNA plus NimbleGen TS-HE Universal and TS-HE Index blocking oligos",
                           MaterialKind.CONDITION, source=PROTEX)
    beads = graph.input("streptavidin_beads", "M-270 streptavidin beads and SeqCap washes",
                        MaterialKind.SELECTION, source=PROTEX)
    capture_program = graph.input("post_capture_pcr_program", "Table 5 post-capture PCR, 14 cycles",
                                  MaterialKind.CONDITION, source=PROTEX)
    pcr_cleanup = graph.input("post_capture_ampure", "AMPure XP for post-capture PCR cleanup",
                              MaterialKind.SELECTION, source=PROTEX)
    primer_mix = graph.input("post_lm_primer_mix", "Reconstituted NimbleGen Post-LM-PCR oligos 1 and 2",
                             MaterialKind.MOLECULAR, source=PROTEX)
    replicate_scope = ["post_capture_ampure", capture_program.id, primer_mix.id]
    current = pooled
    for n, hours in ((1, "64-72 h"), (2, "24 h")):
        probes = graph.input(f"capture_oligo_round{n}",
                             "biotinylated 120-nt viewpoint capture oligos "
                             "(Supplementary Table 5 coordinates)",
                             MaterialKind.OLIGO, source=ARTICLE)
        hybrid = graph.product(f"capture_hybrids_round{n}",
                               f"round-{n} library/probe hybridization mix",
                               MaterialKind.MOLECULAR, state=capture_state(n, current.state.strands["top"].segs), source=PROTEX)
        graph.react(f"hybridize_round{n}",
                    f"Denature at 95 °C and hybridize with probes at 47 °C for {hours}",
                    StepKind.HYBRIDIZATION,
                    ((current, InputRole.TEMPLATE), (probes, InputRole.STRUCTURAL),
                     (blockers, InputRole.CONDITION)), (hybrid,), source=PROTEX,
                    changes_molecule=False)
        bound = graph.product(f"captured_round{n}", f"Round-{n} capture beads and binding liquid",
                              MaterialKind.MOLECULAR, state=hybrid.state, source=PROTEX)
        graph.react(f"capture_round{n}_step", f"Bind the round-{n} hybrids to streptavidin beads",
                    StepKind.GENERIC,
                    ((hybrid, InputRole.TEMPLATE),(beads, InputRole.SELECTION)),
                    (bound,), source=PROTEX, changes_molecule=False)
        for number, buffer in enumerate(
            ("warmed Wash Buffer I", "warm Stringent Wash Buffer", "warm Stringent Wash Buffer",
             "Wash Buffer I", "Wash Buffer II", "Wash Buffer III"), start=1,
        ):
            step = f"capture_round{n}_wash_{number}"
            stock = graph.input(step + "_buffer", buffer, MaterialKind.SELECTION, source=PROTEX)
            retained = graph.product(step + "_retained", "Captured library still on beads",
                                     MaterialKind.MOLECULAR, state=bound.state)
            waste = graph.product(step + "_waste", "Physically separated wash supernatant",
                                  MaterialKind.WASTE)
            graph.react(step, f"Wash the round-{n} capture with {buffer} (wash {number})",
                        StepKind.AFFINITY_CAPTURE if number == 1 else StepKind.CLEANUP,
                        ((bound, InputRole.TEMPLATE), (stock, InputRole.SELECTION)), (retained, waste),
                        changes_molecule=False, source=PROTEX)
            graph.discard(waste, "Physical wash supernatant.")
            replicate_scope.extend((step, stock.id))
            bound = retained
        water = graph.input(f"capture_round{n}_water", "PCR-grade water for bead resuspension",
                            MaterialKind.CONDITION, source=PROTEX)
        suspension = graph.product(f"capture_round{n}_resuspended", "Washed capture beads in water",
                                   MaterialKind.MOLECULAR, state=bound.state)
        resuspend = f"resuspend_capture_round{n}"
        graph.react(resuspend, f"Resuspend the round-{n} capture beads before PCR allocation",
                    StepKind.GENERIC, ((bound, InputRole.TEMPLATE), (water, InputRole.CONDITION)),
                    (suspension,), source=PROTEX, changes_molecule=False)
        replicate_scope.extend((water.id, resuspend))
        bound = suspension
        aliquots = [
            graph.product(f"capture_round{n}_pcr_aliquot_{replicate}",
                          f"Round {n} captured DNA on beads, 20 µl aliquot {replicate}",
                          MaterialKind.MOLECULAR, state=bound.state, source=PROTEX)
            for replicate in (1, 2)
        ]
        split_id = f"split_capture_round{n}"
        graph.react(split_id, f"Split round-{n} bead suspension into two PCR aliquots",
                    StepKind.SPLIT, ((bound, InputRole.TEMPLATE),), aliquots,
                    changes_molecule=False, source=PROTEX)
        replicate_scope.append(split_id)
        recovered_replicates = []
        for replicate, aliquot in enumerate(aliquots, start=1):
            pcr_id = f"post_capture_pcr_round{n}_replicate{replicate}"
            cleanup_id = f"post_capture_cleanup_round{n}_replicate{replicate}"
            mix = graph.input(pcr_id + "_mix", "25 µl KAPA HiFi HotStart ReadyMix",
                              MaterialKind.MOLECULAR, source=PROTEX)
            enzyme = graph.product(pcr_id + "_enzyme", "Polymerase in this ReadyMix aliquot",
                                   MaterialKind.CATALYST)
            mix_components = graph.product(pcr_id + "_mix_components",
                                           "Other components of this ReadyMix aliquot",
                                           MaterialKind.MOLECULAR)
            oligo_1 = graph.product(
                pcr_id + "_oligo_1", "Compatible Post-LM-PCR Oligo 1", MaterialKind.OLIGO,
                state=Construct([Segment("Post-LM-PCR Oligo 1", POST_LM_FORWARD, inferred=True)]),
                source=POST_LM_SOURCE, inferred=True)
            oligo_2 = graph.product(
                pcr_id + "_oligo_2", "Compatible Post-LM-PCR Oligo 2", MaterialKind.OLIGO,
                state=Construct([Segment("Post-LM-PCR Oligo 2", POST_LM_REVERSE, inferred=True)]),
                source=POST_LM_SOURCE, inferred=True)
            mix_inventory = pcr_id + "_mix_inventory"
            primer_inventory = pcr_id + "_primer_inventory"
            graph.react(mix_inventory, "Identify co-present ReadyMix contributions",
                        StepKind.GENERIC, ((mix, InputRole.TEMPLATE),), (enzyme, mix_components),
                        changes_molecule=False, source=PROTEX)
            graph.react(primer_inventory, "Identify the two oligo contributions in the 5 µl reaction allocation",
                        StepKind.GENERIC, ((primer_mix, InputRole.TEMPLATE),), (oligo_1, oligo_2),
                        changes_molecule=False, source=PROTEX)
            replicate_scope.extend((mix.id, mix_inventory, primer_inventory))
            template = Construct(aliquot.state.strands["top"].segs,
                                 name=f"Round {n} retained captured library")
            geometry = PCRGeometry.exact(
                template, post_lm_forward, post_lm_reverse,
                statement="Both inferred Accessory Kit v2 primers start flush with their "
                          "matching NEBNext arms. Amplification retains the Read 1 and Read 2 "
                          "arms, the index register and the internal ligation junctions.",
            )
            state = post_pcr_state(template.segments, capture_round=n)
            product = graph.product(f"{pcr_id}_product", f"Round {n} PCR product {replicate}",
                                    MaterialKind.MOLECULAR, state=state, source=POST_LM_SOURCE,
                                    inferred=True)
            graph.react(pcr_id, f"Amplify round-{n} capture aliquot {replicate} on beads",
                        StepKind.PCR,
                        ((aliquot, InputRole.TEMPLATE), (oligo_1, InputRole.STRUCTURAL),
                         (oligo_2, InputRole.STRUCTURAL), (enzyme, InputRole.CATALYST),
                         (mix_components, InputRole.STRUCTURAL), (capture_program, InputRole.CONDITION)),
                        (product,), geometry=geometry, source=POST_LM_SOURCE)
            recovered = graph.product(f"{cleanup_id}_kept", f"Purified PCR replicate {replicate}",
                                      MaterialKind.MOLECULAR, state=state, source=PROTEX)
            waste = graph.product(f"{cleanup_id}_waste", "Discarded AMPure supernatant and washes",
                                  MaterialKind.WASTE, source=PROTEX)
            graph.react(cleanup_id, f"Clean up PCR replicate {replicate} with AMPure",
                        StepKind.CLEANUP,
                        ((product, InputRole.TEMPLATE), (pcr_cleanup, InputRole.SELECTION)),
                        (recovered, waste), changes_molecule=False, source=PROTEX)
            graph.discard(waste, "Removed during AMPure cleanup of the PCR replicate")
            replicate_scope.extend((pcr_id, cleanup_id))
            if replicate == 1:
                qc_id = f"allocate_tapestation_round{n}"
                analysis = graph.product(f"{qc_id}_sample", "TapeStation sizing aliquot",
                                         MaterialKind.QC, state=recovered.state, source=PROTEX)
                retained = graph.product(f"{qc_id}_retained", "Purified PCR stock retained for pooling",
                                         MaterialKind.MOLECULAR, state=recovered.state, source=PROTEX)
                graph.react(qc_id, "Reserve a TapeStation aliquot from the first purified PCR",
                            StepKind.SPLIT, ((recovered, InputRole.TEMPLATE),),
                            (retained, analysis), changes_molecule=False, source=PROTEX)
                graph.mark_terminal(Terminal(analysis.id, Disposition.QC, "Library size profile."))
                replicate_scope.append(qc_id)
                recovered = retained
            recovered_replicates.append(recovered)
        last = n == 2
        current = graph.product(
            "sequencing_library" if last else f"amplified_capture_round{n}",
            definition.title + " captured library" if last else f"Round-{n} pooled PCR products",
            MaterialKind.LIBRARY if last else MaterialKind.MOLECULAR,
            state=recovered_replicates[0].state, source=PROTEX)
        pool_id = f"pool_capture_pcr_round{n}"
        graph.react(pool_id, f"Pool the purified round-{n} PCR replicates", StepKind.POOL,
                    tuple((replicate, InputRole.TEMPLATE) for replicate in recovered_replicates),
                    (current,), changes_molecule=False, source=PROTEX)
        replicate_scope.append(pool_id)
    final = Construct(current.state.strands["top"].segs,
                      name="Inferred Tri-C post-capture library")
    graph.sequence(current, SequencingPlan(
        library=final, primers=SEQ_PRIMERS, acquired_roles=("Read 1", "Read 2"),
        unassigned_roles=("Index 1 (i7)",),
        limitation="Both physical termini and read-entry contacts are inferred from the "
                   "compatible oligo families. The representative library is not assigned to a "
                   "specific run, oligo lot or index member.",
    ))
    graph.declare_reviewed_scope([
        "fixed_chromatin", "primary_restriction_enzyme", "primary_digest",
        "digest_heat_inactivation", "inactivate_digest", "proximity_ligase",
        "proximity_ligation", "crosslink_reversal", "reverse_crosslinks", "dna_extraction",
        "extract_3c_dna", "extraction_rnase", "digest_rna", "dna_precipitation",
        "precipitate_3c_dna", "sonication", "sonicate", "sonication_ampure", "sonication_cleanup",
        "end_repair_enzymes", "end_repair", "a_tailing_enzyme", "da_tail",
        "illumina_adapters", "adapter_ligase", "adapter_ligation", "user_enzyme",
        "user_treatment", "ligation_ampure", "ligation_cleanup", "pcr_polymerase",
        "index_forward_primer", "index_reverse_primer", "index_pcr",
        "other_indexed_libraries", "pool_libraries", "capture_blockers",
        "streptavidin_beads", "capture_oligo_round1", "hybridize_round1", "capture_round1_step",
        "capture_oligo_round2", "hybridize_round2", "capture_round2_step", "sequencing_library",
        *replicate_scope,
    ], f"{ARTICLE}; {PROTEX}")
    return graph.require_publishable()


def protocol_graph():
    return _tri_c_graph(DEFINITION)
