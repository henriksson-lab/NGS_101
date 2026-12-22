"""FragSeq owns its three RNA-end branches and historical SOLiD boundary."""
import seqprimers as sp

from adapter_ligation import AdapterLigationGeometry
from chemdraw import Construct, Scene, Segment, complement_segments, feature, revcomp
from pcr import PCRGeometry, PCRStrandContact, StrandPCRGeometry
from protocol_graph import InputRole, SourceClaim, SourceDiscrepancy, MaterialKind, ProtocolGraph, SequencingPlan, StepKind, Disposition, Terminal
from protocol_model import molecule, role
TITLE='FragSeq — nuclease accessibility profiling of RNA'
NOTES='01_fragseq.html'
KIT_MANUAL = "https://documents.thermofisher.com/TFS-Assets/LSG/manuals/cms_054973.pdf"
SOURCE = (
    '<a href="https://doi.org/10.1038/nmeth.1529">Underwood et al., Nature Methods (2010)</a>, '
    'Supplementary Methods and Data File 4. '
    f'<a href="{KIT_MANUAL}">ABI SOLiD Small RNA Expression Kit 4399434 Rev. C</a>, '
    'pp. 4–5, 9–12 and Appendix A p. 21.'
)
SUMMARY = (
    "The 50-base SOLiD3 read identifies a sampled RNA 5′ end. Reads that reach the "
    "3′ adapter identify both fragment ends. Untreated and PNK-treated controls "
    "distinguish P1 cuts from endogenous breaks."
)
CAVEAT = (
    "The model uses the cited ABI kit manual for the physical PCR primers. "
    "FragSeq Supplementary Table 1 assigns kit barcode numbers to the six samples "
    "(P1 nuclease 2 and 5, untreated 7 and 8, PNK 1 and 4); the diagrams show the "
    "undifferentiated-ES-cell member of each branch. The study's computational P1 "
    "filter lacks one C relative to the kit primer. Its P2 filters are the kit "
    "primers written 3′→5′, and the barcode 5 filter differs from the kit at one base. "
    "ABI does not print the hybridizing adapter-mix strand sequences, so the "
    "ligation view follows the kit's schematic five-base degenerate splints with "
    "symbolic stem boundaries. SOLiD color-space cycle recipes are not reported."
)
SAMPLE = feature("fragseq_sample_index", "sample_index", "fixed")
P1_KIT = "CCACTACGCCTCCGCTTTCCTCTCTATGGGCAGTCGGTGAT"
P1_FILTER = "CCACTACGCCTCCGTTTCCTCTCTATGGGCAGTCGGTGAT"
P2_KIT_OUTER = "CTGCCCCGGGTTCCTCATTCTCT"
P2_KIT_ANNEAL = "CTGCTGTACGGCCAAGGCG"
# ABI 4399434 Rev. C Appendix A p. 21: complete 3′ PCR primers of the sets the
# study used (FragSeq Supplementary Table 1 barcode numbers).
P2_KIT_PRIMERS = {
    1: "CTGCCCCGGGTTCCTCATTCTCTAAGCCCCTGCTGTACGGCCAAGGCG",
    2: "CTGCCCCGGGTTCCTCATTCTCTCACACCCTGCTGTACGGCCAAGGCG",
    4: "CTGCCCCGGGTTCCTCATTCTCTCATCGGCTGCTGTACGGCCAAGGCG",
    5: "CTGCCCCGGGTTCCTCATTCTCTTCGTTGCTGCTGTACGGCCAAGGCG",
    7: "CTGCCCCGGGTTCCTCATTCTCTCCAGACCTGCTGTACGGCCAAGGCG",
    8: "CTGCCCCGGGTTCCTCATTCTCTCTCCGTCTGCTGTACGGCCAAGGCG",
}
# FragSeq Supplementary Table 1: barcode number per sample type and cell type.
STUDY_BARCODES = {
    "treated": {"UNDIFF": 2, "D5NP": 5},
    "control": {"UNDIFF": 7, "D5NP": 8},
    "pnk": {"UNDIFF": 1, "D5NP": 4},
}
# Data File 4 adaptor_bc5_P2 read 3′→5′ gives this barcode; the kit prints TCGTTG.
FILTER_BC5 = "ACGTTG"
P1_STOCK = Construct([Segment("Kit P1 forward primer", P1_KIT)])


def p2_barcode(number):
    primer = P2_KIT_PRIMERS[number]
    if not (primer.startswith(P2_KIT_OUTER) and primer.endswith(P2_KIT_ANNEAL)):
        raise ValueError(f"kit P2 primer {number} lacks the common fixed regions")
    return primer[len(P2_KIT_OUTER):-len(P2_KIT_ANNEAL)]


def p2_stock(number):
    return Construct([
        Segment("Kit P2 outer sequence", P2_KIT_OUTER),
        Segment(f"Kit barcode {number}", p2_barcode(number), feature=SAMPLE),
        Segment("Kit reverse primer annealing region", P2_KIT_ANNEAL),
    ], name=f"SOLiD PCR Primers {number}, 3′ primer")


def library_p2_end(number):
    """Library top-strand segments contributed by the reverse complement of the P2 primer."""
    return (
        Segment("Kit internal adapter region", revcomp(P2_KIT_ANNEAL), inferred=True),
        Segment(f"Kit barcode {number} copy", revcomp(p2_barcode(number)), feature=SAMPLE),
        Segment("Kit P2-derived end", revcomp(P2_KIT_OUTER), inferred=True),
    )


FINAL_LIBRARY = Construct([
    Segment("Kit P1-derived end", P1_KIT, inferred=True),
    Segment("RNA-fragment-derived cDNA", "N" * 25, placeholder=True,
            note="Representative lower end of the reported 25–100 nt insert window."),
    *library_p2_end(STUDY_BARCODES["treated"]["UNDIFF"]),
], name="FragSeq representative ABI-kit PCR product")
SEQ_PRIMERS=()
READ_SPECS = (sp.read_spec("Read 1", 50, "Captured RNA fragment; adapter-traversing reads "
                           "can identify both fragment ends", "include"),)
READ_SPECS_NOTE = ("The study reports 50-base SOLiD3 reads and individually PCR-barcoded "
                   "libraries (Supplementary Table 1 barcodes 1, 2, 4, 5, 7 and 8). The study "
                   "does not report how the barcode was read or the color-space cycle boundaries.")
FINAL_CAPTION='Mapped RNA fragment termini define cutting scores; size selection and end-compatible ligation select which termini are represented.'
SEQUENCING_INTRO='Published study uses ABI SOLiD3 and individually PCR-barcoded libraries.'
SEQUENCING_ENDING='Only reads reaching the3′adapter establish both fragment ends; other reads establish the sampled5′end.'
SEQUENCING_UNAVAILABLE = ('The study does not report the SOLiD sequencing-primer species, color-space '
                          'ligation-cycle recipe or barcode read. The biological read length is 50 bp.')
def oligos(): return ()

def rna_ends(label, *, ready, selected=True):
    sc=Scene();sc.strand('RNA',[role('20–100nt RNA fragment; exact sequence variable' if selected else 'RNA cleavage fragment; size not yet selected')],label=label,
        mod5='P' if ready else '',mod3='OH' if ready else '')
    if not ready: sc.note('RNA','End classes remain mixed; ligation requires5′P/3′OH and does not repair incompatible ends.')
    return sc


def splinted_adapter_views(sample_class):
    """Derive the two local nick arrangements from the ABI p. 6 workflow."""
    left = Segment("5′ adapter stem window", "XXXXX", placeholder=True)
    right = Segment("3′ adapter stem window", "XXXXX", placeholder=True)
    start = Segment("RNA 5′ terminal window", "NNNNN", placeholder=True)
    end = Segment("RNA 3′ terminal window", "NNNNN", placeholder=True)
    _, representative_insert, *_ = FINAL_LIBRARY
    body = Segment("RNA interior", "X" * (len(representative_insert.top) - len(start.top) - len(end.top)),
                   placeholder=True)
    left_pair, right_pair = complement_segments((left, right))
    left_five = Segment("left splint degenerate footprint", "NNNNN", placeholder=True)
    right_five = Segment("right splint degenerate footprint", "NNNNN", placeholder=True)

    ready = Scene()
    ready.strand("RNA", (start, body, end), mod5="P", mod3="OH",
                 label=f"{sample_class}: selected 5′P/3′OH end-compatible RNA")
    ready.anneal("5′ splint", (left_five, left_pair), to="RNA",
                 pair=(left_five.name, start.name))
    ready.anneal("3′ splint and primer", (right_pair, right_five), to="RNA",
                 pair=(right_five.name, end.name))
    ready.anneal("5′ adapter", (left,), to="5′ splint", pair=(left.name, left_pair.name), above=True)
    ready.anneal("3′ adapter", (right,), to="3′ splint and primer",
                 pair=(right.name, right_pair.name), above=True)
    ready.ligation_end("RNA", start.name, kind="splinted", polarity="5-prime", owner="substrate")
    ready.ligation_end("RNA", end.name, kind="splinted", polarity="3-prime", owner="substrate")
    ready.ligation_end("5′ adapter", left.name, kind="splinted", polarity="3-prime")
    ready.ligation_end("3′ adapter", right.name, kind="splinted", polarity="5-prime")

    sealed = Scene()
    sealed.strand("adapter-ligated RNA", (left, start, body, end, right))
    sealed.anneal("5′ splint", (left_five, left_pair), to="adapter-ligated RNA",
                  pair=(left_five.name, start.name))
    sealed.anneal("3′ splint and primer", (right_pair, right_five), to="adapter-ligated RNA",
                  pair=(right_five.name, end.name))
    sealed.junction("adapter-ligated RNA", left.name, start.name, "sealed 5′ ligation")
    sealed.junction("adapter-ligated RNA", end.name, right.name, "sealed 3′ ligation")
    return ready, sealed


def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE)
    rna=g.input('input','purified refolded mouse nuclear RNA',MaterialKind.BIOLOGICAL,state=molecule('nuclear RNA',(role('folded nuclear RNA; heterogeneous ends'),)),primary=True)
    treated=g.product('treated_branch','P1 digestion aliquot',MaterialKind.MOLECULAR,state=rna.state)
    control=g.product('control_branch','undigested aliquot',MaterialKind.MOLECULAR,state=rna.state)
    pnk=g.product('pnk_branch','PNK control aliquot',MaterialKind.MOLECULAR,state=rna.state)
    g.react('split','Prepare separate P1,undigested and PNK control samples',StepKind.SPLIT,((rna,InputRole.TEMPLATE),),(treated,control,pnk),changes_molecule=False)
    enzyme=g.input('p1_enzyme','nuclease P1: limited cleavage of accessible RNA',MaterialKind.CATALYST)
    cut=g.product('p1_fragments','P1 fragments with5′monophosphate/3′OH ends',MaterialKind.MOLECULAR,state=rna_ends('representative P1-generated compatible end class',ready=True,selected=False))
    g.react('p1_digest','Partially digest accessible RNA with P1',StepKind.DIGESTION,((treated,InputRole.TEMPLATE),(enzyme,InputRole.CATALYST)),(cut,))
    fraction_source = "FragSeq Supplementary Methods, pp. 20–22, digestion and library generation"
    edta = g.input('p1_edta', 'EDTA for the P1 reaction stop', MaterialKind.CONDITION)
    stopped = g.product('p1_stopped', 'Quenched P1 digest', MaterialKind.MOLECULAR, state=cut.state)
    g.react('stop_p1', 'Stop the limited P1 digestion with EDTA', StepKind.QUENCHING,
            ((cut, InputRole.TEMPLATE), (edta, InputRole.CONDITION)), (stopped,),
            source=fraction_source)
    organic = g.input('p1_extraction_mix', 'Acid phenol–chloroform', MaterialKind.CONDITION)
    recovered = g.product('p1_extracted', 'Recovered P1-treated RNA', MaterialKind.MOLECULAR,
                          state=cut.state)
    extraction_waste = g.product('p1_extraction_waste', 'Fraction outside the recovered RNA phase',
                                 MaterialKind.WASTE)
    g.react('extract_p1_rna', 'Recover P1-treated RNA by acid phenol–chloroform extraction',
            StepKind.CLEANUP, ((stopped, InputRole.TEMPLATE), (organic, InputRole.CONDITION)),
            (recovered, extraction_waste), source=fraction_source)
    g.discard(extraction_waste, 'Outside the recovered P1-treated sample.')
    reviewed=['input','split','p1_enzyme','p1_digest','p1_edta','stop_p1',
              'p1_extraction_mix','extract_p1_rna']
    library_species=[]
    for prefix,template,label in (('treated',recovered,'P1-treated'),('control',control,'undigested'),('pnk',pnk,'PNK control')):
        if prefix=='pnk':
            kinase=g.input('pnk_enzyme','polynucleotide kinase and ATP',MaterialKind.CATALYST)
            repaired=g.product('pnk_repaired','PNK-processed endogenous-break control RNA',MaterialKind.MOLECULAR,state=rna_ends('PNK-compatible end class',ready=True,selected=False))
            g.react('pnk_control','Phosphorylate5′ends and remove3′cyclic phosphate in control',StepKind.END_REPAIR,((template,InputRole.TEMPLATE),(kinase,InputRole.CATALYST)),(repaired,))
            template=repaired;reviewed.extend(('pnk_enzyme','pnk_control'))
        gel = g.input(prefix + '_gel', 'FlashPAGE urea-PAGE selection',
                      MaterialKind.SELECTION)
        after_small = g.product(prefix + '_after_small_rna_run', label + ' RNA remaining after first run',
                                MaterialKind.MOLECULAR, state=template.state)
        small = g.product(prefix + '_short_rna_fraction', 'Excluded sub-20 nt RNA fraction',
                          MaterialKind.WASTE)
        g.react(prefix + '_remove_short_rna', 'Run FlashPAGE first to remove RNA shorter than 20 nt',
                StepKind.SELECTION, ((template, InputRole.TEMPLATE), (gel, InputRole.SELECTION)),
                (after_small, small), changes_molecule=False, source=fraction_source)
        g.discard(small, 'Outside the selected RNA fraction.')
        selected_state = rna_ends(label + ' size-selected RNA', ready=prefix in ('treated', 'pnk'))
        cup = g.product(prefix + '_anode_collection', label + ' 20–100 nt RNA in the anode cup',
                        MaterialKind.MOLECULAR, state=selected_state)
        offsize = g.product(prefix + '_offsize', 'RNA outside the collected anode cup fraction',
                            MaterialKind.WASTE)
        g.react(prefix + '_size_select', 'Collect 20–100 nt RNA in the anode cup after the longer run',
                StepKind.SELECTION, ((after_small, InputRole.TEMPLATE), (gel, InputRole.SELECTION)),
                (cup, offsize), changes_molecule=False, source=fraction_source)
        g.discard(offsize, 'Outside the selected RNA collection.')
        ethanol = g.input(prefix + '_cup_ethanol', 'Ethanol precipitation of the collected RNA',
                          MaterialKind.CONDITION)
        selected = g.product(prefix + '_selected', label + ' recovered 20–100 nt RNA',
                             MaterialKind.MOLECULAR, state=selected_state)
        cup_waste = g.product(prefix + '_precipitation_waste', 'Removed precipitation supernatant',
                              MaterialKind.WASTE)
        g.react(prefix + '_recover_selected_rna', 'Recover the collected RNA by ethanol precipitation',
                StepKind.CLEANUP, ((cup, InputRole.TEMPLATE), (ethanol, InputRole.CONDITION)),
                (selected, cup_waste), changes_molecule=False, source=fraction_source)
        g.discard(cup_waste, 'Separated from the retained RNA pellet.')
        reviewed.extend(prefix + '_' + key for key in (
            'gel', 'remove_short_rna', 'size_select', 'cup_ethanol', 'recover_selected_rna',
        ))
        adapter_stock = Scene()
        for end in ("5′", "3′"):
            adapter_stock.strand(end + " adapter component", [role(end + " adapter; strands not printed by ABI")],
                                 label="ABI hybridizing adapter mix")
        adapter = g.input(prefix + "_adapters", "Historical SOLiD small-RNA hybridizing adapter mix",
                          MaterialKind.ADAPTER, state=adapter_stock)
        hybridization = g.input(prefix + "_hybridization_solution", "ABI adapter Hybridization Solution",
                                MaterialKind.CONDITION, source=KIT_MANUAL)
        ready, assembly = splinted_adapter_views(label)
        annealed = g.product(prefix + "_annealed_adapters", label + " RNA bearing hybridized adapters; selected compatible class shown",
                             MaterialKind.MOLECULAR, state=ready, source=KIT_MANUAL)
        g.react(prefix + "_hybridize_adapters", "Hybridize the SOLiD adapter mix before adding ligase",
                StepKind.HYBRIDIZATION, ((selected, InputRole.TEMPLATE), (adapter, InputRole.STRUCTURAL),
                                         (hybridization, InputRole.CONDITION)), (annealed,), source=KIT_MANUAL)
        ligase=g.input(prefix+'_ligase','ABI kit ligation enzyme mix (composition not printed)',MaterialKind.CATALYST,source=KIT_MANUAL)
        ligated = g.product(prefix + "_ligated", label + " adapter-ligated RNA assembly",
                            MaterialKind.MOLECULAR, state=assembly)
        not_ligated = g.product(prefix + "_unligated", label + " molecules not entering adapter-positive library",
                                MaterialKind.MOLECULAR)
        g.react(prefix + "_ligate", "Ligate adapters to end-compatible " + label + " RNA",
                StepKind.LIGATION, ((annealed, InputRole.TEMPLATE), (annealed, InputRole.STRUCTURAL),
                                    (ligase, InputRole.CATALYST)), (ligated, not_ligated),
                geometry=AdapterLigationGeometry.known("splinted", annealed.state, statement=
                    "The ABI p. 6 workflow shows two splinted junctions and five degenerate "
                    "bases at each paired RNA footprint. The adapter allocation is carried from "
                    "hybridization in the same tube. The selected end-compatible class is shown; "
                    "the original sample also includes unresolved nonproductive species. Actual "
                    "strand orders and occupied bases remain open."))
        g.mark_terminal(Terminal(not_ligated.id, Disposition.UNRESOLVED,
                                 "End incompatibility or failed ligation precludes library entry. "
                                 "Physical recovery is open."))
        rt = g.input(prefix + "_rt_enzyme", "ABI kit ArrayScript reverse transcriptase", MaterialKind.CATALYST)
        rna_parts = ligated.state.strands["adapter-ligated RNA"].segs
        primer_parts = ligated.state.strands["3′ splint and primer"].segs
        cdna_parts = (
            *primer_parts,
            *complement_segments(rna_parts[:3], suffix=" first-strand copy"),
        )
        hybrid_state = Scene()
        hybrid_state.strand("cDNA", cdna_parts, label="First-strand cDNA extended from the 3′ splint")
        hybrid_state.strand("RNA template", rna_parts, label="Covalently adapter-ligated RNA template")
        hybrid_state.strand("5′ splint companion", ligated.state.strands["5′ splint"].segs,
                            label="Independent 5′ splint; fate after RT not described by ABI")
        hybrid = g.product(prefix + "_rt_product", label + " RNA/cDNA after RT", MaterialKind.MOLECULAR,
                           state=hybrid_state)
        g.react(prefix + "_rt", "Reverse-transcribe the adapter-primed " + label + " RNA",
                StepKind.REVERSE_TRANSCRIPTION, ((ligated, InputRole.TEMPLATE), (ligated, InputRole.SELF_PRIMER),
                                                (rt, InputRole.CATALYST)), (hybrid,))
        rt_processing_source = "Applied Biosystems Small RNA Expression Kit guide, RNase H digestion, p. 11"
        rt_aliquot = g.product(prefix + "_rt_aliquot", label + " RT aliquot for RNase H treatment",
                               MaterialKind.MOLECULAR, state=hybrid.state, inferred=True)
        rt_remainder = g.product(prefix + "_rt_remainder", label + " RT mixture outside the aliquot",
                                  MaterialKind.MOLECULAR, state=hybrid.state)
        transfer = prefix + "_allocate_rt"
        g.react(transfer, "INFERRED — transfer the kit-reference RT aliquot", StepKind.SPLIT,
                ((hybrid, InputRole.TEMPLATE),), (rt_aliquot, rt_remainder),
                changes_molecule=False, source=rt_processing_source)
        g.mark_terminal(Terminal(rt_remainder.id, Disposition.UNRESOLVED,
                                 "The detailed handling of any RT remainder is unassigned."))
        g.declare_reviewed_scope((transfer,), rt_processing_source)
        rnase = g.input(prefix + "_rnase_h", "RNase H from the cited ABI protocol", MaterialKind.CATALYST)
        cdna = g.product(prefix + "_cdna", label + " cDNA after kit RNase H treatment",
                         MaterialKind.MOLECULAR,
                         state=molecule("First-strand cDNA", rt_aliquot.state.strands["cDNA"].segs))
        residual_rna = g.product(prefix + "_rt_template_rna", label + " RNA and hydrolysis products",
                                 MaterialKind.MOLECULAR)
        g.react(prefix + "_digest_rt_rna", "Digest template RNA after reverse transcription", StepKind.DIGESTION,
                ((rt_aliquot, InputRole.TEMPLATE), (rnase, InputRole.CATALYST)), (cdna, residual_rna))
        g.mark_terminal(Terminal(residual_rna.id, Disposition.UNRESOLVED,
                                 "RNase H digests RNA in the RNA/cDNA hybrid. Recovery of RNA or "
                                 "hydrolysis products is unassigned."))
        f = g.input(prefix + "_forward", "Common P1 primer printed in the ABI kit manual",
                    MaterialKind.OLIGO, state=P1_STOCK, source=KIT_MANUAL)
        barcode = STUDY_BARCODES[prefix]["UNDIFF"]
        r = g.input(prefix + "_reverse", f"Kit SOLiD PCR Primers {barcode} 3′ primer (barcode {barcode})",
                    MaterialKind.OLIGO, state=p2_stock(barcode), source=KIT_MANUAL)
        pol=g.input(prefix+'_polymerase','ABI kit PCR master mix and polymerase',MaterialKind.CATALYST,source=KIT_MANUAL)
        copied = cdna.state.strands["molecule"].segs
        # The interior is inherited from the kit-reference first strand; the outer
        # PCR-arm placement remains an inferred end model.
        interior = complement_segments(copied[-4:-1], suffix=" sense copy")
        p1_arm, *_ = FINAL_LIBRARY
        library_view = Construct(
            (p1_arm, *interior, *library_p2_end(barcode)),
            name="INFERRED — barcoded library with termini from the retained first strand",
        )
        library=g.product(prefix+'_pcr_product',label+' barcoded PCR product',MaterialKind.MOLECULAR,state=library_view)
        g.react(prefix+'_pcr','INFERRED — PCR-barcoded '+label+' product with kit primer ends',StepKind.PCR,((cdna,InputRole.TEMPLATE),(f,InputRole.STRUCTURAL),(r,InputRole.STRUCTURAL),(pol,InputRole.CATALYST)),(library,),geometry=PCRGeometry.unavailable(cdna.state,reason='Tracked first-strand cDNA is the PCR target; remaining RNA material is separately unresolved. The inherited fragment intervals and the kit primers of the study barcode are shown. ABI does not print the adapter-mix strands, so the first-copy contacts of both kit primers cannot be placed on the cDNA.'))
        gel_after=g.input(prefix+'_pcr_gel','6%nativeTBEgel;25–100nt insert window',MaterialKind.SELECTION)
        gel_library=g.product(prefix+'_library',label+' barcoded gel-selected library',MaterialKind.MOLECULAR,state=library.state)
        gel_waste=g.product(prefix+'_pcr_gel_waste','material outside the excised nativegel window',MaterialKind.WASTE)
        g.react(prefix+'_pcr_gel_select','Select barcoded products on6%nativeTBEgel',StepKind.SELECTION,((library,InputRole.TEMPLATE),(gel_after,InputRole.SELECTION)),(gel_library,gel_waste),changes_molecule=False)
        g.discard(gel_waste,'published SupplementaryMethods selects25–100nt inserts afterPCR; excluded gel material is not sequenced')
        library_species.append((prefix,gel_library))
        reviewed.extend((prefix+'_pcr_gel',prefix+'_pcr_gel_select'))
        reviewed.extend((prefix+'_adapters',prefix+'_hybridization_solution',prefix+'_hybridize_adapters',prefix+'_ligase',prefix+'_ligate',prefix+'_rt_enzyme',prefix+'_rt',prefix+'_rnase_h',prefix+'_digest_rt_rna',prefix+'_forward',prefix+'_reverse',prefix+'_polymerase',prefix+'_pcr',prefix+'_library'))
    pooling=g.input('equimolar_pooling','equimolar pooling of separately barcoded libraries',MaterialKind.CONDITION)
    pooled_scene=Scene()
    for prefix, library in library_species:
        parts = list(library.state)
        opposite = complement_segments(parts)
        pooled_scene.strand(prefix, parts, label=prefix + " duplex in one physical pool")
        pooled_scene.anneal(prefix + "_complement", opposite, to=prefix,
                            pair=(opposite[-1].name, parts[0].name))
    pool=g.product('pooled_libraries','equimolar pool of independent barcoded libraries',MaterialKind.MOLECULAR,state=pooled_scene)
    g.react('pool_libraries','Pool individually barcoded gel-selected libraries equimolarly',StepKind.POOL,tuple((library,InputRole.TEMPLATE) for _,library in library_species)+((pooling,InputRole.CONDITION),),(pool,),changes_molecule=False)
    bead_source = 'Applied Biosystems SOLiD 3 Templated Bead Preparation Guide PN 4407421B, chapter 2 and reagent inventory'
    emulsion=g.input('solid_emulsion_pcr','SOLiD emulsion setup',MaterialKind.CONDITION)
    # ABI 4399434 Appendix A p. 21: "The P1 adapter is the 5' PCR primer"; the same
    # P1 sequence is drawn for the emulsion P1 primer (inferred, standard SOLiD part).
    p1_reference = Construct([Segment('ABI P1 sequence', P1_KIT, inferred=True)])
    primer_p1 = g.input('solid_epcr_p1', 'Kit-reference ePCR primer 1 (P1 sequence)',
                        MaterialKind.OLIGO, state=p1_reference, inferred=True,
                        source=bead_source + '; ' + KIT_MANUAL + ' (Appendix A p. 21)')
    p2_reference = Construct([Segment('ABI P2 outer sequence', P2_KIT_OUTER, inferred=True)])
    primer_p2 = g.input('solid_epcr_p2', 'Kit-reference ePCR primer 2',
                        MaterialKind.OLIGO, state=p2_reference, inferred=True,
                        source=KIT_MANUAL + ' (Figure 1 and cDNA Amplification)')
    dna_beads = g.input('solid_p1_beads', 'Guide-reference SOLiD P1 DNA beads',
                        MaterialKind.MOLECULAR, inferred=True, source=bead_source)
    polymerase = g.input('solid_epcr_polymerase', 'Guide-reference AmpliTaq Gold DNA polymerase',
                         MaterialKind.CATALYST, inferred=True, source=bead_source)
    amplified_beads = g.product('solid_amplified_emulsion', 'Templated beads in the amplified emulsion',
                                MaterialKind.MOLECULAR, state=pool.state, inferred=True)
    g.react('solid_emulsion','Amplify the source pool in SOLiD emulsion PCR',StepKind.PCR,
            ((pool,InputRole.TEMPLATE),(emulsion,InputRole.CONDITION),
             (primer_p1,InputRole.STRUCTURAL),(primer_p2,InputRole.STRUCTURAL),
             (dna_beads,InputRole.STRUCTURAL),(polymerase,InputRole.CATALYST)),(amplified_beads,),
            geometry=StrandPCRGeometry(
                pool.state,
                tuple(PCRStrandContact(prefix, primer_p2.id, p2_reference, len(P2_KIT_OUTER))
                      for prefix, _ in library_species),
                'ABI kit Figure 1 and cDNA Amplification identify the P2 sequence outside '
                'the barcode. It pairs to the represented kit-derived strand in each '
                'independent library in the pool. Actual molecular occupancy, P1 '
                'sequence assignment and exact bead products remain open.'))
    g.declare_reviewed_scope((primer_p1.id, primer_p2.id, dna_beads.id, polymerase.id), bead_source)
    separator = g.input('solid_emulsion_break_reagent', 'Guide-reference emulsion break and bead wash supplies',
                        MaterialKind.SELECTION, source=bead_source, inferred=True)
    sequenced = g.product('solid_library', 'Recovered templated bead library', MaterialKind.LIBRARY,
                          state=pool.state, inferred=True)
    phases = g.product('solid_emulsion_waste', 'Separated oil and aqueous reaction fractions',
                       MaterialKind.WASTE, inferred=True)
    g.react('break_solid_emulsion', 'INFERRED — break the emulsion and recover templated beads',
            StepKind.CLEANUP, ((amplified_beads,InputRole.TEMPLATE),(separator,InputRole.SELECTION)),
            (sequenced,phases), changes_molecule=False, source=bead_source)
    g.discard(phases, 'Separated in the same-platform guide reference.')
    g.declare_reviewed_scope((separator.id, 'break_solid_emulsion'), bead_source)
    g.sequence(sequenced,SequencingPlan(acquired_roles=('Read 1',),read_lengths={'Read 1': 50},
                                       read_uses={'Read 1': 'include'}, limitation='Published SupplementaryMethods reports ABI SOLiD3 50bp reads. This states biological read length, not a reconstructed color-space ligation-cycle recipe or index acquisition. '+SEQUENCING_ENDING))
    reviewed.extend(('equimolar_pooling','pool_libraries','solid_emulsion_pcr','solid_emulsion','solid_library'))
    g.annotate(SourceDiscrepancy(
        "treated_pcr", "Kit P1 primer and study P1 filter differ by one C",
        (SourceClaim("ABI 4399434 Rev. C, Appendix A p. 21, 5′ SOLiD PCR primer", P1_KIT),
         SourceClaim("FragSeq Supplementary Data File 4, record P1 (context Ns removed)", P1_FILTER)),
        "The diagram uses the kit's physical P1 primer.",
        "The study filter lacks the C at kit position 15; the rest is identical.",
        "Whether the study's primer or only its computational mask lacks the C is not reported."))
    g.annotate(SourceDiscrepancy(
        "treated_pcr", "Barcode 5 differs between the kit and the study filter",
        (SourceClaim("ABI 4399434 Rev. C, Appendix A p. 21, SOLiD PCR Primers 5",
                     f"barcode {p2_barcode(5)} in {P2_KIT_PRIMERS[5]}"),
         SourceClaim("FragSeq Supplementary Data File 4, record adaptor_bc5_P2 read 3′→5′",
                     f"barcode {FILTER_BC5}; the other P2 records match the kit primers read 3′→5′")),
        "The diagrams show the barcode 2, 7 and 1 libraries, whose filters match the kit. "
        "Barcode 5 (P1-treated D5NP sample) is not drawn.",
        "Supplementary Table 1 assigns barcode 5 to the P1-treated D5NP sample.",
        "Which first base the barcode 5 primer carried is not reported."))
    g.declare_reviewed_scope(reviewed,SOURCE)
    return g.require_publishable()
