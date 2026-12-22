"""Source-qualified partial model of the published human Damage-seq library."""
from dataclasses import dataclass
from pathlib import Path
import sys
HERE=Path(__file__).resolve().parent
sys.path[:0]=[str(HERE),str(HERE.parents[1]/'lib')]
from chemdraw import Construct, MolecularState, Scene, Segment, Workflow, complement_segments, feature, revcomp, workflow_from_protocol_graph, workflow_panel
from protocol_graph import AnnotationSlot, DepositedReadLayout, DetailView, ProtocolGraph,InputRole as R,MaterialKind as K,StepKind as S,SequencingPlan,SourceCoverage,SourceItem,Terminal,Disposition
from protocol_model import molecule,role
from adapter_ligation import AdapterLigationGeometry
from endprep import EndPreparedDuplex, blunt_duplex_scene, dA_tailed_scene
from pcr import PCRGeometry, PCRStrandContact, PrimerExtension, StrandPCRGeometry
import illumina as il
import seqprimers as sp
from page import head, info, caveat, table
from protocol_views import SequencingReadout, assemble_page, deposited_read_layouts
PAGE_FILE='damage-seq.html';TITLE='Damage-seq — copy the boundary before a bulky adduct';NOTES='01_damage-seq.html'
SOURCE='<a href="https://doi.org/10.1073/pnas.1614430113">Hu et al. (2016)</a>, published main PMC5068337, Results, Figure 1 and Methods. The published SI Appendix is available through Europe PMC BioStudies.'
SUMMARY='Fragment genomic DNA, ligate an adapter and select Pt-adduct-bearing strands, then extend a biotinylated primer with Q5. Stalled and unblocked products both proceed to library preparation; full-length background reads are filtered after sequencing.'
CAVEAT = ('The defining SI establishes the adapter and diagnostic orders. Native indexed '
          'primer contacts and the run mask remain open. The Pt adduct remains on the original '
          'template. Both stalled and unblocked classes enter sequencing. The analysis filters '
          'background reads afterward.')


SI_APPENDIX = "https://www.ebi.ac.uk/biostudies/files/S-EPMC5068337/pnas.1614430113.sapp.pdf"
SI_ORDERS = "Published SI Appendix p. 1, Oligonucleotides, and pp. 3–4, Damage-seq preparation"
GEO_METHOD = "GSM2186611, GM12878 cisplatin Damage-seq replicate 1, depositor Extraction protocol"
AD1_DONOR = "GATCGGAAGAGCACACGTCTGAACTCCAGTCA"
BIO3 = "TGACTGGAGTTCAGACGTGTGCTCTTCCGATCT"
PU = "GACTGGTTCCAATTGAAAGTGCTCTTCCGATCT"
AD2_DONOR = Segment("Ad2 donor body", "AGATCGGAAGAGCGTCGTGTAGGGAAAGAGTGT", inferred=True)
AD2_SPLINT = Segment("Ad2 paired splint body", "ACACTCTTTCCCTACACGACGCTCTTCCGATCT", inferred=True)


def ad1_stock():
    donor = AD1_DONOR
    partner = PU
    opposite = revcomp(partner[:-1])
    paired = next(i for i, (a, b) in enumerate(zip(donor, opposite)) if a != b)
    core = Segment("Ad1 phosphorylated stem", donor[:paired], inferred=True)
    other_core = Segment("Ad1 opposite stem", partner[-paired-1:-1], inferred=True)
    tip = Segment("Ad1 3′ dT", partner[-1], inferred=True)
    donor_arm = Segment("Ad1 blocked arm", donor[paired:], inferred=True)
    partner_arm = Segment("Ad1 variable-side arm", partner[:-paired-1], inferred=True)
    random = Segment("Ad1 variable window", "NNNNN", placeholder=True)
    view = Scene()
    view.strand("Ad1 phosphorylated strand", (core, donor_arm), mod5="P", mod3="SpC3")
    view.anneal("Ad1 dT strand", (random, partner_arm, other_core, tip),
                to="Ad1 phosphorylated strand", pair=(other_core.name, core.name),
                unpaired=(random.name, partner_arm.name, tip.name))
    view.ligation_end("Ad1 dT strand", tip.name, kind="cohesive", polarity="3-prime",
                      text="3′ dT extends beyond the paired core; preceding bond is phosphorothioate")
    return view



def bio3_contact():
    # The donor's phosphorylated 5′ end adjoins the added genomic dA.
    # Retain this supported local model without selecting either deposited primer route.
    tail = Segment("Genomic dA", "A", inferred=True)
    donor = Segment("Ad1 donor", AD1_DONOR, inferred=True)
    primer = Segment("Bio3 donor-binding body", BIO3[:-1], inferred=True)
    tip = Segment("Bio3 3′ dT", BIO3[-1], inferred=True)
    if revcomp(BIO3) != tail.top + donor.top:
        raise ValueError("The Bio3 primer must complement the sealed genomic dA–Ad1 interval")
    view = Scene()
    view.strand("ligated template", (tail, donor), mod3="SpC3")
    view.anneal("Bio3 reference primer", (primer, tip), to="ligated template",
                pair=(primer.name, donor.name), mod5="biotin")
    view.junction("ligated template", tail.name, donor.name, "Inferred genomic dA–Ad1 seal")
    return view

def ad2_stock():
    view = Scene()
    view.strand("Ad2 donor", (AD2_DONOR,), mod5="P", mod3="SpC3",
                label="Ad2 order in the published SI Appendix")
    random = Segment("Ad2 random splint end", "NNNNN", placeholder=True)
    view.anneal("Ad2 splint", (AD2_SPLINT, random), to="Ad2 donor",
                pair=(AD2_SPLINT.name, AD2_DONOR.name), mod3="SpC3")
    view.ligation_end("Ad2 donor", AD2_DONOR.name, kind="splinted",
                      polarity="5-prime", text="Ad2 5′ phosphate adjacent to the random splint arm")
    return view


def stalled_contact():
    """Selected lesion-side interval abstracted from the reported A–GG context."""
    adduct = Segment("Selected A–GG context", "AGG", inferred=True)
    window = Segment("Genomic interval reached by extension", "X" * 12, placeholder=True)
    copied, = complement_segments([window])
    scene = Scene()
    scene.strand("original template", [
        role("upstream genomic interval"), adduct, window, role("first adapter"),
    ], label="Representative original template with Pt-d(GpG)")
    scene.anneal("stalled strand", [Segment("Published Bio3 primer", BIO3), copied],
                 to="original template", pair=(copied.name, window.name), mod5="biotin",
                 unpaired=("Published Bio3 primer",), mod3="OH",
                 label="New strand ending beside the template adduct")
    scene.mark("original template", adduct.name, "Pt linked to the two G residues in this example")
    scene.note("stalled strand", "The genomic insert is symbolic. The paired Bio3 template "
               "arm is outside this view and the sample’s genomic coordinate remains open.")
    return scene


@dataclass(frozen=True)
class DamageState:
 stage:str
 def __post_init__(self):
  if self.stage not in {'template','stalled','unblocked','extension_mix','associated','released','tagged','library'}:raise ValueError('unknownDamage-seqstate')
 def scene(self):
  if self.stage == 'stalled':
   return stalled_contact()
  sc=Scene()
  if self.stage in {'template','extension_mix'}:
   sc.strand('template',[role('Original Pt-adduct-bearing DNA; lesion position unassigned')],label='Original template; Pt adduct is not copied')
  if self.stage in {'associated', 'released', 'tagged'}:
   sc.strand('carryover', [role('Possible original template and other DNA; recovery unassigned')],
             label='Independent DNA classes with unresolved carryover')
  if self.stage in {'unblocked', 'extension_mix', 'associated', 'released', 'tagged'}:
   extensions = (
       ('stalled', 'DNA extended up to the lesion boundary'),
       ('unblocked', 'Full-length extension product'),
   )
   for strand, description in extensions:
    if self.stage == 'unblocked' and strand == 'stalled':
     continue
    primer = Segment('Published Bio3 primer', BIO3)
    extension = role(description)
    attached = AD2_DONOR
    parts = (primer, extension, attached) if self.stage == 'tagged' else (primer, extension)
    sc.strand(strand, parts, label=description, mod5='biotin',
              mod3='SpC3' if self.stage == 'tagged' else 'OH')
    if self.stage == 'released':
     sc.ligation_end(strand, extension.name, kind='single-strand', polarity='3-prime',
                     owner='substrate', text='Nascent 3′ OH from polymerase extension')
     sc.note(strand, 'The terminal hydroxyl is shown for the polymerase product. '
                     'GSM2186611 assigns the Ad2 ligation to this end class. Occupied genomic bases remain unassigned.')
    elif self.stage == 'tagged':
     sc.junction(strand, extension.name, attached.name, text='INFERRED — extension 3′ OH to Ad2 5′ phosphate')
  if self.stage=='library':
   sc.strand('stalled_library',[role('Adapter-2/index-PCR library from stalled extension')],label='Source-sequenced stalled class')
   sc.strand('unblocked_library',[role('Adapter-2/index-PCR library from unblocked extension')],label='Source-sequenced background class; filter reads after sequencing')
   sc.footer('Indexed PCR introduces a sample identifier. Its member, width and position remain open.',
             'stalled_library')
  return sc
 def rows(self):
  return self.scene().rows()
INDEX=feature('damage_sample_index','sample_index','unknown')
NEB_INDEX_PRIMER = il.P7 + "NNNNNN" + il.TRUSEQ_READ2  # 6-nt i7 window shown as N
FINAL_LIBRARY = Construct((
    Segment('P5 and Read 1 site from the NEBNext Universal PCR Primer', il.NEBNEXT_UNIVERSAL_PRIMER,
            inferred=True),
    Segment('Genomic interval, template-strand sense; lesion just 5′ of the Read 1 start',
            'X' * 16, placeholder=True),
    Segment('Read 2 site copied from Bio3 and the index primer', revcomp(il.TRUSEQ_READ2),
            inferred=True),
    Segment('i7 sample index', 'N' * 6, 'cbc', placeholder=True, inferred=True, feature=INDEX),
    Segment('P7 from the NEBNext index primer', il.P7_RC, inferred=True),
), name='INFERRED — NEBNext-indexed Damage-seq library')
FINAL_CAPTION='Role-only overview;not an exact adapter order or index-position assignment. Both stalled/background molecular classes are retained in graph library state.'
SEQ_PRIMERS=(sp.TRUSEQ['R1'], sp.TRUSEQ['R2'], sp.TRUSEQ['I1']);SEQUENCING_UNAVAILABLE = (
    'The GSM2186611/SRR3623538 archive identifies paired HiSeq 2500 data with '
    'two fixed 48-base reads. The SI reports paired 50-base acquisition and up to four '
    'multiplexed samples per lane; the i7 index cycles are not reported. Read 1 starts '
    'at the Ad2-derived end, so its first aligned base lies immediately downstream of the '
    'lesion; Read 1 from unblocked products begins with Ad1 sequence and is filtered.'
)
SEQUENCING_ENDING='The analysis removes adapter-1-starting background reads after sequencing. The lesion call uses the two reference bases immediately upstream of the aligned Read 1 start.'
READ_SPECS=(sp.read_spec('Read 1','unassigned','damage-boundaryreportingpath;exactacquiredroleassignmentunresolved','undetermined'),)


def protocol_graph():
 g=ProtocolGraph(TITLE, authority='Published Hu et al. Results, Fig. 1 and SI Appendix, with sample-specific GEO evidence', representation='published_instance')
 dna=g.input('dna','Genomic DNA from Pt-treated GM12878 cells; precise experiment assignment unreviewed',K.MOLECULAR,state=DamageState('template'),primary=True)
 sonication=g.input('sonication','sourcesonication; source preparation',K.CONDITION)
 fragments=g.product('fragments','Sonicated DNA fragments',K.MOLECULAR,state=dna.state)
 g.react('fragment','Sonicate isolated genomic DNA',S.FRAGMENTATION,((dna,R.TEMPLATE),(sonication,R.CONDITION)),(fragments,))
 enzyme=g.input('endrepair','NEBNext DNA preparation kit; exact historical stock is unassigned',K.CATALYST)
 core = Construct([Segment('Unassigned genomic duplex interval', 'XXXX', placeholder=True)],
                  name='Representative source DNA')
 repaired=g.product('endrepaired','End-repaired DNA',K.MOLECULAR,
                    state=blunt_duplex_scene(core, label='Representative blunt end class; 5′ groups unassigned'),
                    inferred=True,source=SOURCE)
 g.react('repair_ends','Repair fragment ends',S.END_REPAIR,((fragments,R.TEMPLATE),(enzyme,R.CATALYST)),(repaired,))
 tailing=g.input('da_tailing','NEBNext dA-tailing activity',K.CATALYST,source=GEO_METHOD)
 tailed=g.product('da_tailed','End-repaired dA-tailed DNA',K.MOLECULAR,
                  state=dA_tailed_scene(EndPreparedDuplex(
                      core, five_prime_phosphate=None, five_prime_phosphates=(None, None),
                      overhang_inferred=True)), inferred=True, source=GEO_METHOD)
 g.react('tail_ends','Add 3′ dA to repaired DNA',S.TAILING,
         ((repaired,R.TEMPLATE),(tailing,R.CATALYST)),(tailed,),source=GEO_METHOD)
 a1=g.input('adapter1','Ad1 oligo pair',K.ADAPTER,state=ad1_stock(),source=GEO_METHOD)
 ligase=g.input('first_ligase','NEBNext Quick Ligase',K.CATALYST,source=GEO_METHOD)
 ligated=g.product('adapter1_ligated','First-adapter-ligated DNA',K.MOLECULAR,
                   state=molecule('Ad1-bearing DNA',(role('Ad1 region'),*tailed.state.strands['top'].segs,
                                                    role('Ad1 region at opposite end'))))
 g.react('ligate_first','INFERRED contact — ligate Ad1 to the dA-tailed DNA',S.LIGATION,
         ((tailed,R.TEMPLATE),(a1,R.STRUCTURAL),(ligase,R.CATALYST)),(ligated,),
         geometry=AdapterLigationGeometry.known(
             'cohesive', tailed.state, a1.state,
             statement='The deposited Ad1 orders support a paired core with an exposed 3′ dT. '
                       'The complete occupied junction and opposing seal remain unresolved.'),
         source=GEO_METHOD)
 beads_cleanup = g.input('ad1_cleanup_beads', 'HighPrep PCR cleanup beads', K.SELECTION,
                         source=GEO_METHOD)
 purified_ad1 = g.product('purified_ad1', 'Ad1-bearing DNA eluted in dilute TE',
                           K.MOLECULAR, state=ligated.state)
 ligation_waste = g.product('ad1_cleanup_waste', 'Removed ligation cleanup fractions', K.WASTE)
 g.react('clean_ad1', 'Recover the first-adapter ligation product with HighPrep beads',
         S.CLEANUP, ((ligated, R.TEMPLATE), (beads_cleanup, R.SELECTION)),
         (purified_ad1, ligation_waste), source=GEO_METHOD)
 g.discard(ligation_waste, 'The eluate is the retained input for denaturation.')
 heat=g.input('denaturation','Urea, boiling and immediate chilling before anti-Pt capture',
              K.CONDITION,source=GEO_METHOD)
 denatured=g.product('denatured','Denatured first-adapter-bearing DNA',K.MOLECULAR,state=DamageState('template'))
 g.react('denature','Denature before anti-Pt selection',S.THERMAL_TREATMENT,
         ((purified_ad1,R.TEMPLATE),(heat,R.CONDITION)),(denatured,),source=GEO_METHOD)
 antibody=g.input('anti_pt','Anti-cisplatin-modified DNA antibody on anti-rat Dynabeads',
                  K.SELECTION,source=GEO_METHOD)
 carrier=g.input('ip_carrier_dna','Denatured, sonicated salmon sperm DNA carrier',
                 K.MOLECULAR,source=GEO_METHOD)
 ip_buffer=g.input('pt_ip_buffer','PEXB capture buffer for cisplatin-adduct DNA',
                   K.CONDITION,source=GEO_METHOD)
 bound=g.product('ip_bound','Antibody-bead fraction with Pt-enriched DNA',
                 K.MOLECULAR,state=DamageState('template'))
 flow=g.product('ip_flowthrough','Nonselected IP material',K.MOLECULAR,state=molecule('nonselectedmaterial',(role('DNA and other material not retained in IP'),)))
 g.react('immunoprecipitate','Select Pt-adduct-bearing DNA strands',S.AFFINITY_CAPTURE,
         ((denatured,R.TEMPLATE),(antibody,R.SELECTION),
          (carrier,R.STRUCTURAL),(ip_buffer,R.CONDITION)),(bound,flow),source=GEO_METHOD)
 g.mark_terminal(Terminal(flow.id,Disposition.UNRESOLVED,
                          'The nonretained fraction stays outside the selected library.'))
 wash = g.input('ip_wash_buffers', 'Sequential PEXU, PEX, IP buffer and TE washes', K.CONDITION)
 washed = g.product('ip_washed', 'Washed bead-associated Pt-enriched DNA',
                    K.MOLECULAR,state=bound.state)
 wash_waste = g.product('ip_wash_waste', 'Removed immunoprecipitation washes', K.WASTE)
 g.react('wash_ip', 'Wash the antibody-bead preparation', S.CLEANUP,
         ((bound,R.TEMPLATE),(wash,R.CONDITION)), (washed,wash_waste),source=GEO_METHOD)
 g.discard(wash_waste,'Removed washes stay outside the retained bead preparation.')
 elution = g.input('ip_elution_buffer', 'Sodium bicarbonate/SDS elution buffer with heat', K.CONDITION)
 eluate = g.product('ip_eluate', 'Released Pt-enriched DNA in the elution mixture',
                    K.MOLECULAR,state=washed.state)
 used_beads = g.product('ip_used_beads', 'Antibody beads after elution', K.WASTE)
 g.react('elute_ip', 'Elute the selected DNA from the antibody beads', S.CLEANUP,
         ((washed,R.TEMPLATE),(elution,R.CONDITION)), (eluate,used_beads),source=GEO_METHOD)
 g.discard(used_beads,'The bead fraction is excluded from DNA extraction.')
 extraction = g.input('ip_extraction_reagents', 'Phenol/chloroform and ethanol', K.CONDITION)
 selected=g.product('selected','Recovered Pt-enriched DNA for Q5 extension; purity unassigned',
                    K.MOLECULAR,state=eluate.state)
 extraction_waste = g.product('ip_extraction_waste', 'Removed extraction and precipitation fractions',
                              K.WASTE)
 g.react('recover_ip', 'Extract and precipitate the eluted DNA', S.CLEANUP,
         ((eluate,R.TEMPLATE),(extraction,R.CONDITION)), (selected,extraction_waste),source=GEO_METHOD)
 g.discard(extraction_waste,'Recovered DNA proceeds to primer extension.')
 primer_state = Scene()
 primer_state.strand('Bio3', [Segment('Published Bio3', BIO3)], mod5='biotin')
 primer = g.input('biotin_primer', 'Published 5′-biotinylated Bio3 primer', K.OLIGO,
                  state=primer_state, source=SI_ORDERS)
 q5=g.input('q5','NEBNext Q5 DNA polymerase; identity reported in main Results',K.CATALYST)
 # Molecular contribution is required by extension, but its source formulation is not assigned.
 extension_supply=g.input('extension_supply','Unassigned nucleotide-bearing molecular supply for source primer extension; identity follows the named source master mix',K.MOLECULAR)
 stalled=g.product('stalled','Biotinylated stalled-extension class',K.MOLECULAR,state=DamageState('stalled'))
 unblocked=g.product('unblocked','Biotinylated unblocked-extension class',K.MOLECULAR,state=DamageState('unblocked'))
 templates=g.product('remaining_templates','Original templates and possible free primer remain in preparation',K.MOLECULAR,state=DamageState('template'))
 g.react('extend','INFERRED — representative Q5 stall beside a Pt-linked GG site',S.EXTENSION,((selected,R.TEMPLATE),(primer,R.STRUCTURAL),(q5,R.CATALYST),(extension_supply,R.STRUCTURAL)),(stalled,unblocked,templates),
         source='Published Hu et al., Results and Figure 1A. Figure 2A–D assigns the enriched upstream GG and preferred A immediately before it.')
 g.annotate(DetailView(
     'extend', 'INFERRED — Bio3 contact on the sealed genomic dA–Ad1 end',
     'The published SI gives this Bio3 order and assigns it to the extension reaction. '
     'Its 3′ base pairs to the added genomic dA immediately before the Ad1 donor. '
     'The sample depositor also lists Bio3U as an alternative, leaving its replicate-specific use open.',
     bio3_contact(),
 ))
 exo = g.input('extension_exoi', 'Exonuclease I from New England Biolabs',
               K.CATALYST, source=GEO_METHOD)
 digested = g.product('extension_after_exoi', 'Extension material after excess-primer digestion',
                      K.MOLECULAR, state=DamageState('extension_mix'))
 g.react('digest_extension_primers', 'Digest excess extension primer with exonuclease I',
         S.DIGESTION, ((stalled, R.TEMPLATE), (unblocked, R.TEMPLATE),
                       (templates, R.TEMPLATE), (exo, R.CATALYST)),
         (digested,), source=GEO_METHOD)
 cleanup = g.input('extension_cleanup_beads', 'HighPrep PCR cleanup beads',
                   K.SELECTION, source=GEO_METHOD)
 purified = g.product('extension_after_cleanup', 'Recovered extension DNA',
                      K.MOLECULAR, state=digested.state)
 cleanup_waste = g.product('extension_cleanup_waste', 'Removed cleanup fractions', K.WASTE)
 g.react('clean_extension', 'Recover extension DNA with HighPrep beads',
         S.CLEANUP, ((digested, R.TEMPLATE), (cleanup, R.SELECTION)),
         (purified, cleanup_waste), source=GEO_METHOD)
 g.discard(cleanup_waste, 'The recovered DNA proceeds to heat denaturation.')
 heat = g.input('extension_denaturation', 'Boiling followed by immediate ice-water chilling',
                K.CONDITION, source=GEO_METHOD)
 denatured_extension = g.product('denatured_extension', 'Strand-separated extension preparation',
                                 K.MOLECULAR, state=purified.state)
 g.react('denature_extension', 'Denature extension DNA before streptavidin capture',
         S.THERMAL_TREATMENT, ((purified, R.TEMPLATE), (heat, R.CONDITION)),
         (denatured_extension,), source=GEO_METHOD)
 beads = g.input('streptavidin', 'Dynabeads MyOne Streptavidin C1', K.SELECTION, source=GEO_METHOD)
 recovered = g.product('extension_products', 'Bead-bound biotin-extension product pool; original-template carryover unassigned',
                       K.MOLECULAR, state=DamageState('associated'))
 nonselected = g.product('extension_flowthrough', 'Nonretained capture fraction', K.MOLECULAR,
                          state=molecule('unretainedfraction',(role('Nonretained material; exact template allocation unresolved'),)))
 g.react('purify_extension', 'Capture biotin-bearing extension products', S.AFFINITY_CAPTURE,
         ((denatured_extension, R.TEMPLATE), (beads, R.SELECTION)),
         (recovered, nonselected), source=GEO_METHOD)
 g.mark_terminal(Terminal(nonselected.id, Disposition.UNRESOLVED,
                          'The exact template allocation and replicate-specific release route are unresolved.'))
 release = g.input('extension_release_route',
                   'The published Bio3 route uses heated water and ethanol recovery. The GEO entry also lists an alternative Bio3U workup.',
                   K.CONDITION, source=SI_ORDERS)
 free_extension = g.product('released_extension_products',
                            'Recovered extension DNA in solution; published Bio3 route shown',
                            K.MOLECULAR, state=DamageState('released'))
 release_waste = g.product('extension_release_waste', 'Beads and excluded fractions from the release workup', K.WASTE)
 g.react('release_extension', 'Release and recover extension DNA before adding Ad2', S.CLEANUP,
         ((recovered, R.TEMPLATE), (release, R.CONDITION)), (free_extension, release_waste), source=GEO_METHOD)
 g.discard(release_waste, 'The recovered solution supplies the second adapter junction.')
 a2 = g.input('adapter2', 'Ad2 duplex from original cisplatin sample metadata',
              K.ADAPTER, state=ad2_stock(), source=GEO_METHOD)
 a2_ligase = g.input('adapter2_ligase', 'T4 DNA ligase for Ad2',
                    K.CATALYST, source=GEO_METHOD)
 hybridization = g.input('adapter2_hybridization', 'Reported hybridization buffer and two-temperature annealing',
                         K.CONDITION, source=GEO_METHOD)
 primed = g.product('adapter2_hybridized', 'Extension products mixed with Ad2 before covalent sealing',
                    K.MOLECULAR, state=free_extension.state.scene(), chemical_state=free_extension.state)
 annealed_ad2 = g.product('adapter2_annealed_component', 'Ad2 donor and splint in the same hybridization mixture',
                           K.ADAPTER, state=a2.state)
 g.react('hybridize_adapter2', 'Hybridize the splinted Ad2 stock with recovered extension products',
         S.BINDING, ((free_extension, R.TEMPLATE), (a2, R.STRUCTURAL),
                       (hybridization, R.CONDITION)), (primed, annealed_ad2), source=GEO_METHOD)
 ligation_buffer = g.input('adapter2_ligation_buffer', 'Reported buffer, PEG and water added for ligation',
                           K.CONDITION, source=GEO_METHOD)
 tagged = g.product('adapter2_ligated', 'Second-adapter-ligated stalled and background classes',
                    K.MOLECULAR, state=DamageState('tagged').scene(), inferred=True, source=GEO_METHOD)
 g.react('ligate_second', 'INFERRED — ligate Ad2 to the extension products',
         S.LIGATION, ((primed, R.TEMPLATE), (annealed_ad2, R.STRUCTURAL),
                      (a2_ligase, R.CATALYST), (ligation_buffer, R.CONDITION)),
         (tagged,), geometry=AdapterLigationGeometry.known(
             'splinted', primed.state, annealed_ad2.state,
             statement='The original sample recipe names Ad2 and its 3′ attachment to the recovered '
                       'strand. Ad2’s 5′ phosphate is adjacent to a random splint arm. The occupied '
                       'genomic bases and particular splint member remain unassigned.'),
         source=GEO_METHOD)
 qc_condition = g.input('qc_condition', 'Reserve a separate ligation-product sample for diagnostic PCR',
                        K.CONDITION)
 unblocked_qc = g.product('qc_unblocked_input', 'QC portion for the unblocked-product assay',
                          K.MOLECULAR, state=tagged.state)
 all_qc = g.product('qc_all_input', 'QC portion for the total-product assay',
                    K.MOLECULAR, state=tagged.state)
 retained = g.product('retained', 'Remaining library preparation material',
                       K.MOLECULAR, state=tagged.state)
 g.react('qc_split', 'Allocate the QC sample to two diagnostic PCRs',
         S.SPLIT, ((tagged, R.TEMPLATE), (qc_condition, R.CONDITION)),
         (unblocked_qc, all_qc, retained), changes_molecule=False)
 qc_targets = []
 qc_products = []
 for key, label, template in (
         ('unblocked', 'unblocked extension products', unblocked_qc),
         ('all', 'both extension product classes', all_qc)):
     prefix = 'qc_' + key
     if key == 'unblocked':
         pu = Scene()
         pu.strand('Pu', [Segment('Published Pu', PU, note='Final phosphodiester position is phosphorothioate')])
         pi = Scene()
         pi.strand('Pi', [Segment('Published Pi', BIO3, note='Final phosphodiester position is phosphorothioate')])
         primer_a = g.input(prefix + '_forward', 'Published Pu diagnostic primer', K.OLIGO, state=pu, source=SI_ORDERS)
         primer_b = g.input(prefix + '_reverse', 'Published Pi diagnostic primer', K.OLIGO, state=pi, source=SI_ORDERS)
     else:
         qc_universal = Construct([Segment('NEBNext Universal PCR Primer', il.NEBNEXT_UNIVERSAL_PRIMER, inferred=True)])
         qc_index = Construct([Segment('P7 arm', il.P7, inferred=True),
                               Segment('Index 1 window', 'N' * 6, 'cbc', placeholder=True, inferred=True),
                               Segment('Read 2 arm matching Bio3', il.TRUSEQ_READ2, inferred=True)])
         primer_a = g.input(prefix + '_forward', 'E7350S Universal diagnostic primer', K.OLIGO,
                            state=molecule('NEBNext Universal PCR Primer', tuple(qc_universal.segments)),
                            chemical_state=qc_universal, inferred=True, source=SI_ORDERS)
         primer_b = g.input(prefix + '_reverse', 'E7350S Index 1 diagnostic primer', K.OLIGO,
                            state=molecule('NEBNext Index Primer 1', tuple(qc_index.segments)),
                            chemical_state=qc_index, inferred=True, source=SI_ORDERS)
     enzyme = g.input(prefix + '_mix', 'Diagnostic PCR polymerase contribution', K.CATALYST)
     products = g.product(prefix + '_products', 'Diagnostic amplicons for ' + label, K.MOLECULAR)
     g.react(prefix + '_pcr', 'Amplify the diagnostic class for ' + label, S.PCR,
             ((template, R.TEMPLATE), (primer_a, R.STRUCTURAL), (primer_b, R.STRUCTURAL),
              (enzyme, R.CATALYST)), (products,),
             geometry=PCRGeometry.unavailable(
                 template.state, reason='Figure 1B and the SI identify the diagnostic primer pair. '
                                        'Native occupied contacts remain open.'))
     qc_products.append(products)
     qc_targets.extend((primer_a.id, primer_b.id, enzyme.id, prefix + '_pcr'))
 gel = g.input('qc_gel', 'Analytical agarose gel for comparing the diagnostic PCRs', K.CONDITION)
 assay = g.product('qc', 'Separate gel lanes comparing the two diagnostic amplifications', K.QC)
 g.react('qc_compare', 'Analyze the diagnostic products on an agarose gel',
         S.GENERIC, (*( (product, R.TEMPLATE) for product in qc_products),
                     (gel, R.CONDITION)), (assay,), changes_molecule=False)
 g.mark_terminal(Terminal(assay.id, Disposition.QC, 'Separate analytical comparison described in Figure 1B.'))
 g.declare_reviewed_scope((*qc_targets, 'qc_gel', 'qc_compare'), g.authority)
 universal = Construct([Segment('NEBNext Universal PCR Primer', il.NEBNEXT_UNIVERSAL_PRIMER, inferred=True)],
                       name='NEBNext Universal PCR Primer')
 index_primer = Construct([Segment('P7 arm', il.P7, inferred=True),
                           Segment('i7 index window', 'N' * 6, 'cbc', placeholder=True, inferred=True, feature=INDEX),
                           Segment('Read 2 arm matching Bio3', il.TRUSEQ_READ2, inferred=True)],
                          name='NEBNext Index Primer')
 forward=g.input('forward_index_primer','NEBNext Universal PCR Primer (NEBNext Multiplex Oligos for Illumina)',K.OLIGO,
                 state=molecule('NEBNext Universal PCR Primer', tuple(universal.segments)), chemical_state=universal,
                 inferred=True, source=SI_ORDERS)
 reverse=g.input('reverse_index_primer','NEBNext Index Primer with a 6-nt i7 window (same kit)',K.OLIGO,
                 state=molecule('NEBNext Index Primer', tuple(index_primer.segments)), chemical_state=index_primer,
                 inferred=True, source=SI_ORDERS)
 beads=g.input('library_cleanup_beads','HighPrep PCR beads used for two distinct library cleanups',K.SELECTION)
 cleaned=g.product('cleaned_pcr_input','Recovered Ad2-ligated DNA for indexed PCR',K.MOLECULAR,state=retained.state)
 before_waste=g.product('before_pcr_waste','Unretained cleanup material; composition unassigned',K.WASTE)
 g.react('clean_before_pcr','Recover Ad2-ligated DNA with HighPrep PCR beads',S.CLEANUP,
         ((retained,R.TEMPLATE),(beads,R.SELECTION)),(cleaned,before_waste),
         source=GEO_METHOD)
 g.discard(before_waste, 'The recovered bead-cleaned DNA is carried forward.')
 mix=g.input('pcr_mix','NEBNext Q5 Hot Start HiFi PCR Master Mix',K.MOLECULAR)
 polymerase=g.product('pcr_enzyme','Unassigned catalytic portion of that same source PCR supply',K.CATALYST)
 nts=g.product('pcr_nucleotides','Unassigned nucleotide-bearing portion of that same source PCR supply',K.MOLECULAR)
 conditions=g.product('pcr_conditions','Unassigned nonincorporated portion of that same source PCR supply',K.CONDITION)
 g.react('pcr_supply_components', 'View functional components of the same PCR supply; formulation unresolved', S.GENERIC,
         ((mix,R.TEMPLATE),), (polymerase,nts,conditions), changes_molecule=False)
 library_state = Scene.duplex(list(FINAL_LIBRARY), label=FINAL_LIBRARY.name)
 index_metadata = FINAL_LIBRARY
 recovered = g.product('recovered_indexed_dna', 'Indexed DNA after final bead cleanup',
                       K.MOLECULAR, state=library_state, chemical_state=index_metadata)
 amplicons=g.product('library_amplicons','Indexed DNA before the final bead cleanup',K.MOLECULAR,state=library_state, chemical_state=index_metadata)
 program=g.input('indexed_pcr_program','11–13 cycles for the indexed library PCR',K.CONDITION,source=GEO_METHOD)
 g.react('pcr','Amplify both adapter-2-ligated classes for sequencing',S.PCR,((cleaned,R.TEMPLATE),(forward,R.STRUCTURAL),(reverse,R.STRUCTURAL),(polymerase,R.CATALYST),(nts,R.STRUCTURAL),(conditions,R.CONDITION),(program,R.CONDITION)),(amplicons,),geometry=StrandPCRGeometry(cleaned.state, tuple(
     PCRStrandContact(strand, forward.id, universal, len(il.TRUSEQ_READ1))
     for strand in ('stalled', 'unblocked')),
     'INFERRED — the NEBNext Universal PCR Primer anneals to the Ad2 donor on either retained '
     'class. The NEBNext Index Primer matches Bio3 and therefore primes on the first copy.',
     template_id=cleaned.id),source=GEO_METHOD)
 for strand, label in (('stalled', 'lesion-stalled'), ('unblocked', 'full-length')):
     retained_strand = cleaned.state.strands[strand]
     reference = PrimerExtension(
         Construct(retained_strand.segs, name=f'Retained {label} strand with Ad2'),
         Construct([AD2_SPLINT], name='Ad2-complementary reference'),
         len(AD2_SPLINT),
         'The fixed Ad2 splint body is a sequence reference. Its matching active '
         'primer provides a conditional local contact. The blocked splint is a ligation '
         'reagent and supplies no PCR activity.',
         template_mod3=retained_strand.mod3,
     )
     copied = tuple(reference.product(f'Conditional copy of the {label} class'))
     candidate_duplex = Scene.duplex(
         list(copied),
         unpaired=tuple(part.name + "'" for part in copied if part.is_role_token()),
         label=f'INFERRED — candidate Ad2-derived {label} daughter',
     )
     g.annotate(DetailView(
         'pcr', f'INFERRED — retained interval copied from the {label} class',
         'The Ad2-complementary primer derives the first DNA copy from the retained '
         'Ad2-bearing template. The NEBNext Index Primer then anneals to the copied Bio3 end.',
         state=candidate_duplex,
     ))
     g.annotate(DetailView(
         'pcr', f'INFERRED — Ad2-side reference contact on the {label} class',
         reference.statement,
         state=reference,
     ))
 g.declare_reviewed_scope((program.id,),GEO_METHOD)
 after_waste=g.product('after_pcr_waste','Unretained cleanup material; composition unassigned',K.WASTE)
 g.react('clean_after_pcr','Recover indexed DNA with HighPrep PCR beads',S.CLEANUP,
         ((amplicons,R.TEMPLATE),(beads,R.SELECTION)),(recovered,after_waste),
         source=GEO_METHOD)
 g.discard(after_waste, 'The recovered bead-cleaned DNA is carried forward.')
 aliquot = g.product('picogreen_aliquot', 'Library portion for PicoGreen quantification', K.QC,
                     state=recovered.state, chemical_state=recovered.chemical_state)
 library = g.product('library', 'Indexed library retained for paired-end sequencing',
                     K.LIBRARY, state=recovered.state, chemical_state=recovered.chemical_state)
 g.react('allocate_picogreen', 'Allocate purified library for PicoGreen quantification',
         S.SPLIT, ((recovered,R.TEMPLATE),), (library, aliquot),
         changes_molecule=False, source=GEO_METHOD)
 assay = g.input('picogreen_assay', 'PicoGreen dsDNA quantification reagent',
                 K.CONDITION, source=GEO_METHOD)
 result = g.product('picogreen_result', 'Library concentration determined on the analytical aliquot',
                    K.QC)
 g.react('measure_picogreen', 'Measure DNA concentration in the separate PicoGreen assay',
         S.GENERIC, ((aliquot, R.TEMPLATE), (assay, R.CONDITION)), (result,),
         changes_molecule=False, source=GEO_METHOD)
 g.mark_terminal(Terminal(result.id, Disposition.QC, 'The depositor reports PicoGreen; assay volume remains open.'))
 g.declare_reviewed_scope(('allocate_picogreen', assay.id, 'measure_picogreen'), GEO_METHOD)
 run_source = 'Author-deposited native human Damage-seq GSM2186611, SRR3623538 archive metadata'
 sequencer = g.input('hiseq_2500', 'Illumina HiSeq 2500', K.CONDITION, source=run_source)
 loaded = g.product('sequencing_input', 'Retained Damage-seq library submitted for acquisition',
                    K.LIBRARY, state=library.state, chemical_state=library.chemical_state, source=run_source)
 g.react('submit_library', 'Submit both surviving library classes for paired sequencing', S.GENERIC,
         ((library,R.TEMPLATE),(sequencer,R.CONDITION)), (loaded,),
         changes_molecule=False, source=run_source)
 g.declare_reviewed_scope((sequencer.id,'submit_library',loaded.id),run_source)
 g.sequence(loaded,SequencingPlan(library=FINAL_LIBRARY,
                                 primers=SEQ_PRIMERS,
                                 acquired_roles=('Read 1', 'Read 2'),
                                 unassigned_roles=('Index 1 (i7)',),
                                 read_lengths={'Read 1': 50, 'Read 2': 50},
                                 read_uses={'Read 1': 'include', 'Read 2': 'include'},
                                 deposited_reads=(DepositedReadLayout(
                                     'SRR3623538', (('Read 1', 48), ('Read 2', 48)),
                                     'https://www.ncbi.nlm.nih.gov/sra/SRR3623538',
                                 ),),
                                 limitation=SEQUENCING_UNAVAILABLE))
 g.declare_reviewed_scope(('dna','sonication','fragments','fragment','endrepair','endrepaired','repair_ends','adapter1','adapter1_ligated','ligate_first','denaturation','denatured','denature','anti_pt','selected','ip_flowthrough','biotin_primer','q5','extension_supply','stalled','unblocked','remaining_templates','extend','extension_products','extension_flowthrough','qc_condition','qc','retained','qc_split','forward_index_primer','reverse_index_primer','pcr_mix','pcr_supply_components','pcr_enzyme','pcr_nucleotides','pcr_conditions','library','pcr'),g.authority)
 g.declare_reviewed_scope(('da_tailing', 'tail_ends', 'first_ligase', 'adapter2',
                           'adapter2_ligase', 'adapter2_ligated', 'ligate_second',
                           'ad1_cleanup_beads', 'clean_ad1', carrier.id, ip_buffer.id, 'immunoprecipitate', 'ip_wash_buffers', 'wash_ip',
                           'ip_elution_buffer', 'elute_ip', 'ip_extraction_reagents',
                           'recover_ip', 'extension_exoi', 'digest_extension_primers',
                           'extension_after_exoi', 'extension_cleanup_beads',
                           'clean_extension', 'extension_after_cleanup',
                           'extension_denaturation', 'denature_extension',
                           'denatured_extension', 'streptavidin', 'purify_extension'), GEO_METHOD)
 g.declare_reviewed_scope(('extension_release_route', 'release_extension',
                           'adapter2_hybridization', 'adapter2_hybridized',
                           'adapter2_annealed_component', 'hybridize_adapter2',
                           'adapter2_ligation_buffer'), GEO_METHOD)
 g.declare_reviewed_scope(('library_cleanup_beads', 'cleaned_pcr_input', 'clean_before_pcr',
                           'library_amplicons', 'clean_after_pcr'), GEO_METHOD)
 g.add_source_item(SourceItem('si_appendix', 'Defining SI Appendix, SI Materials and Methods', SI_APPENDIX))
 g.cover_source_item(SourceCoverage(
     'si_appendix', 'modelled', 'extend',
     'The defining original is available and supplies the ordered Bio3 and diagnostic primers, '
     'the paired 50-base analysis and the Read 1 assignment.'))
 g.add_source_item(SourceItem(
     'native_indexed_library', 'Native production index primers and occupied read sites',
     'The SI names NEBNext Multiplex Oligos for Illumina for production and E7350S Universal/Index 1 '
     'for the separate QC: standard vendor index primers. Sample-index cycles are not reported.'))
 g.cover_source_item(SourceCoverage('native_indexed_library', 'modelled', 'pcr'))
 return g
def render_page():
 g=protocol_graph().require_publishable()
 plan=g.sequencing['sequencing_input']
 route = Workflow(MolecularState('Recovered Pt-enriched genomic DNA',
                                tuple(g.materials['selected'].state.rows())), track_graph=False)
 for material, title, caption in (
     ('stalled', 'A Bio3 extension stops beside the lesion',
      'The original strand retains the Pt adduct. The new strand records its boundary.'),
     ('released_extension_products', 'Recovered biotinylated copies retain the boundary',
      'The published Bio3 route recovers the stalled and unblocked products from streptavidin beads.'),
     ('adapter2_ligated', 'Ad2 supplies the opposite library end',
      'The Adapter 2 donor attaches at the 3′ end of either recovered extension class.'),
     ('library_amplicons', 'Indexed PCR copies both classes',
      'Both populations enter the library. Filtering after sequencing removes a subset of background reads.'),
 ):
     route.react(title, tuple(g.materials[material].state.rows()), name=title, note=caption)
 return assemble_page(g,(
  head(TITLE),'<div class="wrap" data-protocol-complete="true"><h1>'+TITLE+'</h1>',
  info(SUMMARY + ' <a href="#sequencing-readout">Sequencing readout</a>.'),
  '<h2>From the recovered DNA to the sequencing library</h2>',
  '<p>The selected genomic DNA already carries Ad1. Bio3 extension stops beside the lesion, '
  'and the new DNA records that boundary.</p>',
  workflow_panel(route),
  caveat('INFERRED — the stall panel uses a representative A–GG context supported by Figure 2. '
         'The published SI gives the adapter orders, Bio3 and the diagnostic Pu/Pi pair. '
         'The depositor also lists Bio3U as an alternative. The indexed PCR uses the standard '
         'NEBNext Universal and Index primers named in the SI, drawn as inferred.'),
  '<details><summary>Background products and analytical controls</summary>',
  table(('Material or output','Interpretation'),(
   ('Stalled extension','Primer-derived DNA ends near a blocking template lesion; exact molecular geometry remains unresolved.'),
   ('Unblocked extension','Background products remain in the preparation and sequencing library; no perfect antibody selection or stalling efficiency is assumed.'),
   ('One-percent QC aliquot','The source compares Pu/Pi with E7350S Universal/Index 1 on a reserved ligation-product aliquot.'),
   ('Read filtering','Adapter-1-starting background reads are discarded after sequencing. This is a computational filter, not a physical discard of every background molecule.'),
   ('Lesion coordinate','The source places the lesion immediately upstream of the aligned boundary read. This readout interpretation does not locate a Pt group in the new DNA strand.'))),
  '<h2>Separate diagnostic PCRs</h2>',
  workflow_panel(workflow_from_protocol_graph(g, 'qc'), reference=True),
  '<h2>Library quantification</h2>',
  '<p>PicoGreen measures an aliquot. The reserved library proceeds to sequencing.</p>',
  workflow_panel(workflow_from_protocol_graph(g, 'picogreen_result', stop_steps={'allocate_picogreen'}),
                 reference=True),
  '</details>',
  '<details><summary>Full preparation and material outcomes</summary>',
  workflow_panel(workflow_from_protocol_graph(g, 'sequencing_input')),
  '</details>',
  AnnotationSlot.AFTER_WORKFLOW,
  SequencingReadout('sequencing_input', note=SEQUENCING_ENDING,
                    caption='INFERRED — NEBNext-indexed library and read directions'),
  info(SOURCE),
  '<p>The distinct Pt-XR-seq branch in the same paper uses different chemistry and is outside this graph.</p>',
  '<p class="research-notes"><a href="'+NOTES+'">Research notes and source checklist</a></p></div>'))


def selftest():
 from checks import Check, Source, have
 from storage import sources_root
 c=Check()
 source=Source(sources_root()/HERE.parent.name/'pnas.1614430113_PMC5068337.html.txt','https://pmc.ncbi.nlm.nih.gov/articles/PMC5068337/')
 if have(c,source,label='published Damage-seq main'):
  text=' '.join(source.path.read_text().split())
  c('named extension catalyst retains published identity','extended by NEBNext Q5 DNA polymerase' in text)
  c('QC fraction comes from ligation products','1% of the ligation products' in text)
  c('background discard is post-sequencing','After sequencing, reads from undamaged DNA' in text and 'discarded before alignment and data analysis' in text)
  c('reported lesion boundary is upstream of reads','immediately 5′ (upstream) of our reads' in text)
 graph = protocol_graph()
 c("Inferred NEBNext-indexed library satisfies the graph publication checks", graph.publication_problems(), [])
 c("Read 1 starts at the Ad2-derived end, beside the lesion boundary",
   sp.locate(FINAL_LIBRARY, sp.TRUSEQ['R1']).reads[:2], 'XX')
 c("The page carries the completion marker", 'data-protocol-complete="true"' in render_page(), True)
 c.report()
