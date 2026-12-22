"""Original CRAC in vivo yeast Solexa route, with the Table S5 linkers and primers."""
from pathlib import Path
import sys
sys.path.insert(0,str(Path(__file__).resolve().parents[2]/'lib'))
from chemdraw import (Construct, Scene, Segment, revcomp,
                      workflow_from_protocol_graph, workflow_panel)
from protocol_graph import (AnnotationSlot, DetailView, ProtocolGraph, MaterialKind as K, InputRole as R,
                            StepKind as S, SourceClaim, SourceCoverage, SourceDiscrepancy, SourceItem,
                            SequencingPlan, Terminal, Disposition)
from protocol_views import SequencingReadout, render_annotations
import seqprimers as sp
from adapter_ligation import AdapterLigationGeometry
from pcr import PCRPrimer, PCRStrandContact, PrimerExtension, StrandPCRGeometry
PAGE_FILE = 'crac.html'
TITLE = 'CRAC — in vivo yeast Solexa route'
from protocol_model import role
SOURCE = 'Granneman et al. 2009, published PMC2688437 Figure 1, Methods and Solexa Results.'
SI = ('Granneman et al. 2009, published SI (0901997106si.pdf): SI Text "Cloning of Cross-Linked RNA '
      'Fragments" and "Sequencing", Table S5.')
SUPPLEMENT = 'https://www.pnas.org/doi/suppl/10.1073/pnas.0901997106/suppl_file/0901997106si.pdf'
PCR_PRIMER_EXCEPTIONS = {}

# Table S5, verbatim. RNA is italicized in the original: the Solexa 5′ linker is
# /InvddT/GTT (DNA) followed by CAGAGUUCUACAGUCCGACGAUC (RNA).
SOLEXA3 = 'TCGTATGCCGTCTTCTGCTTGT'                                   # 5′ rApp, 3′ ddC
SOLEXA5_DNA_PART = 'GTT'
SOLEXA5_RNA_PART = 'CAGAGUUCUACAGUCCGACGAUC'                       # 5′ InvddT on the DNA part
SOLEXA_RT = 'CAAGCAGAAGACGGCATAC'
SOLEXA_PCR_FORW = 'AATGATACTGCGACCACCGACAGGTTCAGAGTTCTACAGTCCGA'
SOLEXA_PCR_REV = 'CAAGCAGAAGACGGCATACGA'
SOLEXA5_AS_DNA = SOLEXA5_DNA_PART + SOLEXA5_RNA_PART.replace('U', 'T')
# Illumina Small RNA Sequencing Primer (Illumina Adapter Sequences, obsolete small RNA
# oligos). The SI says only that sequencing followed the manufacturer's procedure.
SMALL_RNA_SEQ_PRIMER = 'CGACAGGTTCAGAGTTCTACAGTCCGACGATC'
ILLUMINA_P5_PREFIX = 'AATGATACGGCGACCACCGA'

L5_DNA = Segment('Solexa 5′ linker DNA', SOLEXA5_DNA_PART, 'r1')
L5_RNA = Segment('Solexa 5′ linker RNA', SOLEXA5_RNA_PART, 'r1')
L3_LEAD = Segment('Solexa 3′ linker 5′ bases', SOLEXA3[:2], 'p7')
L3_CONTACT = Segment('Solexa 3′ linker RT site', SOLEXA3[2:21], 'p7')
L3_TAIL = Segment('Solexa 3′ linker 3′ base', SOLEXA3[21:], 'p7')
if L3_CONTACT.top != revcomp(SOLEXA_RT) or SOLEXA_PCR_FORW[-21:] != SOLEXA5_AS_DNA[:21] \
        or revcomp(SOLEXA_PCR_REV) != SOLEXA3[:21]:
    raise ValueError('Table S5 primers no longer pair with the Table S5 linkers')
RT_PRIMER = Segment('Solexa RT primer', SOLEXA_RT, 'p7')
RT_LEAD_COPY = Segment('Copy of 3′ linker 5′ bases', revcomp(L3_LEAD.top), 'p7')
RNA_INSERT = Segment('Crosslinked RNA fragment', '[RNA insert]', placeholder=True)
FORW_TAIL = Segment('Solexa PCR Forw 5′ tail', SOLEXA_PCR_FORW[:23], 'p5')


def library():
    """Solexa library, RNA-sense strand: Forw tail, 5′ linker copy, insert, 3′ linker copy."""
    return Construct([
        FORW_TAIL,
        Segment('Solexa 5′ linker copy', SOLEXA5_AS_DNA, 'r1'),
        Segment('Crosslinked RNA insert', 'X' * 24, placeholder=True),
        Segment('Solexa 3′ linker copy', SOLEXA3[:21], 'p7'),
    ], name='CRAC Solexa library')


def linker_state(*, five_prime=False):
    view = Scene()
    if five_prime:
        view.strand('Solexa 5′ linker', [L5_DNA, L5_RNA], mod5='invddT', mod3='OH',
                    label='Solexa 5′ linker (DNA–RNA)')
        view.ligation_end('Solexa 5′ linker', L5_RNA.name, kind='single-strand',
                          polarity='3-prime', owner='adapter', text='Acceptor 3′ hydroxyl')
    else:
        view.strand('Solexa 3′ linker', [L3_LEAD, L3_CONTACT, L3_TAIL], mod5='rApp', mod3='ddC',
                    label='Solexa 3′ linker (preadenylated DNA)')
        view.ligation_end('Solexa 3′ linker', L3_LEAD.name, kind='single-strand',
                          polarity='5-prime', owner='adapter', text='Preadenylated 5′ donor')
    return view


def repaired_rna():
    view = Scene()
    view.strand('Crosslinked RNA', [RNA_INSERT], mod3='OH', label='Protein-crosslinked RNA fragment')
    view.ligation_end('Crosslinked RNA', RNA_INSERT.name, kind='single-strand',
                      polarity='3-prime', owner='substrate', text='Dephosphorylated RNA 3′ hydroxyl')
    return view


def first_strand_segments():
    return [RT_PRIMER, RT_LEAD_COPY, role('Copied RNA fragment'),
            Segment('Copy of Solexa 5′ linker', revcomp(SOLEXA5_AS_DNA), 'r1')]


def selected_rna(*, five_prime=False, phosphorylated=False, primed=False, copied=False):
    view = Scene()
    segments = [RNA_INSERT, L3_LEAD, L3_CONTACT, L3_TAIL]
    if five_prime:
        segments[:0] = [L5_DNA, L5_RNA]
    view.strand('Linker-bearing RNA', segments,
                mod5='invddT' if five_prime else 'p' if phosphorylated else '', mod3='ddC',
                label='Crosslinked RNA with its linkers')
    view.junction('Linker-bearing RNA', RNA_INSERT.name, L3_LEAD.name, '3′ ligation')
    if phosphorylated and not five_prime:
        view.ligation_end('Linker-bearing RNA', RNA_INSERT.name, kind='single-strand',
                          polarity='5-prime', owner='substrate', text='5′ phosphate installed by PNK')
    if five_prime:
        view.junction('Linker-bearing RNA', L5_RNA.name, RNA_INSERT.name, '5′ ligation')
    if primed or copied:
        view.note('Linker-bearing RNA', 'A peptide remnant can remain at the crosslinked '
                  'nucleotide after proteinase K.')
        product = [RT_PRIMER, RT_LEAD_COPY] if copied else [RT_PRIMER]
        view.anneal('RT primer', product, to='Linker-bearing RNA',
                    pair=(RT_PRIMER.name, L3_CONTACT.name),
                    label='Solexa RT primer' + (' and first copied bases' if copied else ''))
        if copied:
            view.strand('First-strand cDNA', first_strand_segments(),
                        label='Complete first strand when copying reaches the 5′ linker')
    return view


def protocol_graph():
    g=ProtocolGraph(TITLE,authority=SOURCE,representation='published_instance')
    cells = g.input('yeast', 'HTP-tagged budding yeast (BY4741 background, Table S4)',
                    K.BIOLOGICAL, primary=True, source=SI)
    uv = g.input('uv_conditions', 'Cells in PBS, UV 1.6 J/cm² in a Stratalinker 1800', K.CONDITION,
                 source=SI)
    crosslinked = g.product('crosslinked_cells', 'Yeast cells with covalent RNA–protein complexes',
                            K.MOLECULAR)
    g.react('crosslink', 'Crosslink RNA–protein complexes in intact yeast', S.CROSS_LINKING,
            ((cells, R.TEMPLATE), (uv, R.CONDITION)), (crosslinked,))
    lysis = g.input('lysis_conditions', 'Lysis buffer (Tris pH 7.8, MgCl₂, NaCl, NP-40, β-ME); '
                    'zirconia-bead vortexing; clarified at 4,500 and 20,000 g', K.CONDITION, source=SI)
    extract = g.product('extract', 'Clarified cell extract for IgG capture', K.MOLECULAR)
    debris = g.product('lysis_debris', 'Cell debris and beads removed by centrifugation', K.WASTE)
    g.react('extract_cells', 'Lyse the cells and clarify the extract',
            S.EXTRACTION, ((crosslinked, R.TEMPLATE), (lysis, R.CONDITION)), (extract, debris),
            source=SI)
    g.discard(debris, 'Pellets from the two clarifying spins.')
    igg = g.input('igg_beads', 'IgG Sepharose; 2 h at 4 °C, three lysis-buffer washes', K.SELECTION,
                  source=SI)
    retained = g.product('igg_retained', 'Bead-bound complexes after IgG capture', K.MOLECULAR)
    capture_other = g.product('igg_other', 'Unbound extract and washes', K.WASTE)
    g.react('capture_igg', 'Capture tagged RNPs on IgG beads', S.AFFINITY_CAPTURE,
            ((extract, R.TEMPLATE), (igg, R.SELECTION)), (retained, capture_other))
    g.discard(capture_other, 'Unbound extract and lysis-buffer washes.')
    tev = g.input('tev_protease', 'GST-TEV protease, 2 h at 18 °C, eluate collected on spin columns',
                  K.CATALYST, source=SI)
    prior = g.product('tev_eluate', 'Released in vivo crosslinked RNPs in the TEV eluate',
                      K.MOLECULAR)
    g.react('release_tev', 'Release affinity-captured complexes by TEV cleavage',
            S.DEPROTEINIZATION, ((retained, R.TEMPLATE), (tev, R.CATALYST)), (prior,))

    qc_source = 'Published CRAC Figure 2B, Northern analysis of Rrp9 preparations'
    northern = g.product('tev_northern_aliquot', '2% TEV eluate for RNA extraction and Northern analysis',
                         K.QC)
    production = g.product('tev_production', 'TEV eluate retained for CRAC workup', K.MOLECULAR)
    g.react('allocate_tev_northern', 'Separate the reported 2% analytical TEV-eluate aliquot',
            S.SPLIT, ((prior, R.TEMPLATE),), (production, northern),
            changes_molecule=False, source=qc_source)
    extraction = g.input('tev_northern_extraction', 'Proteinase K with SDS/EDTA, phenol–chloroform, '
                         'ethanol precipitation', K.SELECTION, source=SI + ' Northern Blot Analysis.')
    extracted = g.product('tev_northern_rna', 'RNA extracted from the TEV aliquot', K.MOLECULAR)
    rejects = g.product('tev_northern_rejects', 'Other extraction fractions', K.WASTE)
    g.react('extract_tev_assay_rna', 'Recover RNA from the analytical TEV eluate', S.CLEANUP,
            ((northern, R.TEMPLATE), (extraction, R.SELECTION)), (extracted, rejects), source=qc_source)
    g.discard(rejects, 'Material outside the recovered assay RNA.')
    assay = g.input('tev_northern_assay', 'Northern analysis of U3 RNA', K.CONDITION,
                    source=qc_source)
    signal = g.product('tev_northern_signal', 'U3 Northern observation for the TEV eluate', K.QC)
    assayed = g.product('tev_northern_assayed', 'Assayed RNA from the TEV eluate', K.QC)
    g.react('read_tev_northern', 'Analyze the recovered RNA by Northern blot', S.GENERIC,
            ((extracted, R.TEMPLATE), (assay, R.CONDITION)), (signal, assayed),
            changes_molecule=False, source=qc_source)
    g.mark_terminal(Terminal(signal.id, Disposition.QC, 'Figure 2B Northern signal.'))
    g.mark_terminal(Terminal(assayed.id, Disposition.QC, 'Separate analytical RNA.'))

    rnase = g.input('rnases', 'RNase A/T1 mix (RNase-IT), 1 unit, 5–20 min at 37 °C', K.CATALYST,
                    source=SI)
    dig = g.product('partial_digest', 'RNP-protected RNA fragments with other cleaved RNA and protein',
                    K.MOLECULAR)
    g.react('trim_rna', 'Partially digest the RNA before denaturing nickel capture', S.DIGESTION,
            ((production, R.TEMPLATE), (rnase, R.CATALYST)), (dig,))
    denaturant = g.input('guanidine', 'Guanidine-HCl to 6 M, with 300 mM NaCl and 10 mM imidazole',
                         K.MOLECULAR, source=SI)
    denatured = g.product('denatured', 'Denatured mixture retaining covalent protein–RNA complexes',
                          K.MOLECULAR)
    g.react('denature', 'Denature the RNPs; covalent crosslinks remain', S.GENERIC,
            ((dig, R.TEMPLATE), (denaturant, R.STRUCTURAL)), (denatured,), changes_molecule=False,
            reason='Guanidine inactivates the RNases and disrupts noncovalent particles.')

    def select(key, x, label, procedure, kind=K.MOLECULAR, *, state=None, source=SI):
        reagent = g.input(key + '_reagent', procedure,
                          K.MOLECULAR if key == 'tca_recovery' else K.SELECTION, source=source)
        keep = g.product(key + '_kept', label, kind, state=state)
        waste = g.product(key + '_waste', 'Material removed by ' + key.replace('_', ' '), K.WASTE)
        g.react(key, label, S.CLEANUP if key == 'tca_recovery' else S.SELECTION,
                ((x, R.TEMPLATE), (reagent, R.STRUCTURAL if key == 'tca_recovery' else R.SELECTION)),
                (keep, waste), source=source)
        g.discard(waste, 'Physical selection rejects.')
        return keep

    bound = select('nickel_capture', denatured, 'His-tagged complexes bound to nickel resin',
                   'Nickel agarose (Qiagen), 50 µl, overnight')
    wash = g.input('nickel_wash_solution', 'Wash buffer I (6 M guanidine) twice, then 1× PNK buffer '
                   'three times', K.CONDITION, source=SI)
    captured = g.product('nickel_washed', 'Washed nickel resin retaining covalently linked RNA–protein complexes',
                         K.MOLECULAR)
    wash_effluent = g.product('nickel_wash_effluent', 'Removed wash fractions containing guanidine',
                              K.WASTE)
    g.react('nickel_wash', 'Wash bound complexes to remove guanidine before on-bead end repair',
            S.CLEANUP, ((bound, R.TEMPLATE), (wash, R.CONDITION)), (captured, wash_effluent),
            source=SI)
    g.discard(wash_effluent, 'Removed guanidine and PNK-buffer washes.')
    ap = g.input('phosphatase', 'TSAP alkaline phosphatase (8 U) with RNasin, 30 min at 37 °C; '
                 'wash buffer I and PNK-buffer washes after', K.CATALYST, source=SI)
    repaired = g.product('repaired', 'Bead-bound RNA fragments with 3′ hydroxyl ends',
                         K.MOLECULAR, state=repaired_rna())
    g.react('repair3', 'Remove the 2′/3′ phosphates left by RNase cleavage', S.DEPHOSPHORYLATION,
            ((captured, R.TEMPLATE), (ap, R.CATALYST)), (repaired,))
    ligase = g.input('ligation_enzyme', 'T4 RNA ligase (NEB)', K.CATALYST, source=SI)
    a3 = g.input('solexa_adapter3', 'Solexa 3′ linker (Table S5)', K.ADAPTER,
                 state=linker_state(), source=SI)
    l3_conditions = g.input('ligate3_conditions', '80 pmol linker, 40 U ligase, RNasin in 1× PNK '
                            'buffer without ATP; 6 h at 25 °C', K.CONDITION, source=SI)
    linked3 = g.product('linked3', 'Crosslinked RNA carrying the Solexa 3′ linker', K.MOLECULAR,
                        state=selected_rna())
    g.react('ligate3', 'Join the preadenylated 3′ linker to the RNA 3′ end', S.LIGATION,
            ((repaired, R.TEMPLATE), (a3, R.STRUCTURAL), (ligase, R.CATALYST),
             (l3_conditions, R.CONDITION)), (linked3,),
            geometry=AdapterLigationGeometry.known(
                'single-strand', repaired.state, a3.state,
                statement='The RNA 3′ hydroxyl receives the 5′-adenylated Solexa 3′ linker; its '
                          '3′ ddC blocks further joining.'))
    pnk = g.input('pnk', 'T4 polynucleotide kinase', K.CATALYST, source=SI)
    atp = g.input('gamma_atp', '[γ-32P]ATP, then 1 mM cold ATP', K.MOLECULAR, source=SI)
    pnk_conditions = g.input('label5_conditions', '40 min at 37 °C with [γ-32P]ATP, then 20 min after '
                             'cold ATP; washes in wash buffer I and PNK buffer', K.CONDITION, source=SI)
    labelled = g.product('labelled', 'Radiolabelled RNA with a 5′ phosphate and its 3′ linker',
                         K.MOLECULAR, state=selected_rna(phosphorylated=True))
    g.react('label5', 'Phosphorylate and radiolabel the RNA 5′ end', S.PHOSPHORYLATION,
            ((linked3, R.TEMPLATE), (pnk, R.CATALYST), (atp, R.STRUCTURAL),
             (pnk_conditions, R.CONDITION)), (labelled,))
    a5 = g.input('solexa_adapter5', 'Solexa 5′ linker (Table S5)', K.ADAPTER,
                 state=linker_state(five_prime=True), source=SI)
    l5_conditions = g.input('ligate5_conditions', '100 pmol linker, 40 U ligase, 1 mM ATP, RNasin; '
                            'overnight at 16 °C', K.CONDITION, source=SI)
    linked5 = g.product('linked5', 'Crosslinked RNA flanked by both Solexa linkers',
                        K.MOLECULAR, state=selected_rna(five_prime=True))
    g.react('ligate5', 'Join the 5′ linker to the phosphorylated RNA 5′ end', S.LIGATION,
            ((labelled, R.TEMPLATE), (a5, R.STRUCTURAL), (ligase, R.CATALYST),
             (l5_conditions, R.CONDITION)), (linked5,),
            geometry=AdapterLigationGeometry.known(
                'single-strand', labelled.state, a5.state,
                statement='The PNK-installed RNA 5′ phosphate joins the 3′ hydroxyl of the DNA–RNA '
                          'Solexa 5′ linker, whose 5′ inverted ddT blocks concatemers.'))
    imidazole = g.input('imidazole', 'Elution buffer with 150 mM imidazole', K.MOLECULAR, source=SI)
    eluate = g.product('eluate', 'Eluted radiolabelled RNPs', K.MOLECULAR, state=linked5.state)
    g.react('elute', 'Elute the RNPs from the nickel beads', S.GENERIC,
            ((linked5, R.TEMPLATE), (imidazole, R.STRUCTURAL)), (eluate,), changes_molecule=False,
            reason='Affinity elution; recovery is not calculated.')
    precip = select('tca_recovery', eluate, 'TCA-precipitated protein–RNA complexes',
                    'Trichloroacetic acid precipitation', state=eluate.state)
    gel_conditions = g.input('rnp_electrophoresis_conditions', '4–12% Bis-Tris NuPAGE gel',
                             K.CONDITION, source=SI)
    bands = g.product('rnp_gel_bands', 'RNPs resolved in gel bands', K.MOLECULAR, state=precip.state)
    g.react('rnp_electrophoresis', 'Resolve the radiolabelled RNPs by electrophoresis',
            S.GENERIC, ((precip, R.TEMPLATE), (gel_conditions, R.CONDITION)), (bands,),
            changes_molecule=False)
    membrane = g.input('nitrocellulose', 'Nitrocellulose transfer and autoradiography', K.CONDITION,
                       source=SI)
    transferred = g.product('rnp_membrane', 'Transferred RNP bands on nitrocellulose',
                            K.MOLECULAR, state=bands.state)
    g.react('rnp_transfer', 'Transfer resolved RNPs to nitrocellulose', S.GENERIC,
            ((bands, R.TEMPLATE), (membrane, R.CONDITION)), (transferred,), changes_molecule=False)
    selected = select('gel_membrane', transferred, 'Membrane slice at and about 0.5 cm above the protein band',
                      'Excise the band of the tagged protein and the region above it',
                      state=transferred.state)
    pk = g.input('proteinase', 'Proteinase K, 100 µg, in wash buffer II with 1% SDS and 5 mM EDTA',
                 K.CATALYST, source=SI)
    release = g.product('released', 'Linker-bearing RNA released from the membrane by proteolysis',
                        K.MOLECULAR, state=selected.state)
    g.react('proteolyze', 'Digest the crosslinked protein on the membrane slice', S.DEPROTEINIZATION,
            ((selected, R.TEMPLATE), (pk, R.CATALYST)), (release,))
    recovery = g.input('rna_fraction_recovery', 'Phenol–chloroform extraction and ethanol precipitation',
                       K.CONDITION, source=SI)
    ready = g.product('recovered_rna', 'Recovered linker-bearing RNA for reverse transcription',
                      K.MOLECULAR, state=release.state)
    remaining_matrix = g.product('remaining_membrane_matrix', 'Membrane, protein fragments and phenol phase',
                                 K.WASTE)
    g.react('rna_recovery', 'Recover the released RNA for reverse transcription',
            S.EXTRACTION, ((release, R.TEMPLATE), (recovery, R.CONDITION)), (ready, remaining_matrix),
            changes_molecule=False, source=SI)
    g.discard(remaining_matrix, 'Material outside the recovered RNA.')

    primer_state = Scene()
    primer_state.strand('Solexa RT primer', [RT_PRIMER])
    primer = g.input('rt_primer', 'Solexa RT primer (Table S5)', K.OLIGO, state=primer_state, source=SI)
    primed = g.product('primed_rna', 'RT primer annealed to the Solexa 3′ linker',
                       K.MOLECULAR, state=selected_rna(five_prime=True, primed=True))
    carried_primer = g.product('primed_rt_oligo', 'Annealed RT primer carried into the reaction',
                               K.OLIGO, state=primer.state)
    g.react('anneal_rt_primer', 'Anneal the RT primer to the 3′ linker', S.HYBRIDIZATION,
            ((ready, R.TEMPLATE), (primer, R.STRUCTURAL)), (primed, carried_primer), source=SI)
    rt = g.input('rt_enzyme', 'SuperScript III reverse transcriptase', K.CATALYST, source=SI)
    rt_conditions = g.input('rt_conditions', 'SuperScript III manufacturer’s procedure', K.CONDITION,
                            source=SI)
    rt_nt = g.input('rt_nts', 'dNTPs for reverse transcription', K.MOLECULAR, source=SI)
    hybrid = g.product('hybrid', 'First-strand cDNA with its RNA template',
                       K.MOLECULAR, state=selected_rna(five_prime=True, copied=True),
                       chemical_state={'RNA_retained': True,
                                       'cDNA_effect': 'crosslink-associated copying errors; RNA unchanged'})
    g.react('rt', 'Copy the RNA from the 3′ linker through the 5′ linker', S.REVERSE_TRANSCRIPTION,
            ((primed, R.TEMPLATE), (carried_primer, R.STRUCTURAL), (rt, R.CATALYST),
             (rt_nt, R.NUCLEOTIDES), (rt_conditions, R.CONDITION)), (hybrid,), source=SI)

    forw = PCRPrimer('Solexa PCR Forw', SOLEXA_PCR_FORW, 21)
    rev = PCRPrimer('Solexa PCR Rev', SOLEXA_PCR_REV, 21)
    f = g.input('pcr_forward', 'Solexa PCR Forw (Table S5)', K.OLIGO,
                state=Construct([FORW_TAIL, Segment('Forw 5′-linker match', SOLEXA_PCR_FORW[23:], 'r1')],
                                name='Solexa PCR Forw'), source=SI)
    r = g.input('pcr_reverse', 'Solexa PCR Rev (Table S5)', K.OLIGO,
                state=Construct([Segment('Solexa PCR Rev', SOLEXA_PCR_REV, 'p7')], name='Solexa PCR Rev'),
                source=SI)
    poly = g.input('polymerase', 'LA Taq polymerase (Takara), 2.5 U', K.CATALYST, source=SI)
    pcr_nt = g.input('pcr_nts', 'dNTPs, 0.25 mM', K.MOLECULAR, source=SI)
    pcr_conditions = g.input('pcr_conditions', '1 µl cDNA in 50 µl, 0.2 µM each primer; 95 °C 2 min, '
                             '20–30 cycles of 98 °C 20 s, 52 °C 20 s, 68 °C 20 s; 72 °C 5 min',
                             K.CONDITION, source=SI)
    contact = StrandPCRGeometry(
        hybrid.state, (PCRStrandContact('First-strand cDNA', 'pcr_forward',
                                        Construct([Segment('Solexa PCR Forw', SOLEXA_PCR_FORW)],
                                                  name='Solexa PCR Forw'), 21),),
        'Solexa PCR Forw pairs over its 3′ 21 bases with the copied 5′ linker at the 3′ end of the '
        'first strand. Solexa PCR Rev then pairs with the copy of the RT primer and the two 3′-linker '
        'bases beyond it.', template_id=hybrid.id)
    first, = contact.bindings()
    first_copy = first.product('Forw-primed copy')
    second = PrimerExtension(first_copy, Construct([Segment('Solexa PCR Rev', SOLEXA_PCR_REV)],
                                                   name='Solexa PCR Rev'), 21,
                             'Solexa PCR Rev completes the P7-side end.')
    amplified = g.product('amplified', 'Amplified Solexa library',
                          K.MOLECULAR, state=Scene.duplex(list(library()), label='Amplified CRAC cDNA'))
    g.react('pcr', 'Amplify the cDNA and add the flow-cell ends', S.PCR,
            ((hybrid, R.TEMPLATE), (f, R.STRUCTURAL), (r, R.STRUCTURAL), (poly, R.CATALYST),
             (pcr_nt, R.NUCLEOTIDES), (pcr_conditions, R.CONDITION)), (amplified,),
            geometry=contact, source=SI)
    g.annotate(DetailView('pcr', 'Solexa PCR Rev on the Forw-primed copy', second.statement,
                          state=second.rows()))
    final = select('pcr_gel', amplified, 'Gel-purified Solexa library',
                   '3% MetaPhor agarose; products above 60 bp, inserts about 10–50 bp',
                   K.LIBRARY, state=Scene.duplex(list(library()), label='CRAC Solexa library'))
    solexa = g.input('solexa_sequencing_platform', 'Illumina Solexa, single-end 50-base reads; '
                     '4–6 pmol of PCR product per sample', K.CONDITION, source=SI)
    loaded = g.product('solexa_library', 'Gel-purified CRAC library at Solexa sequencing', K.LIBRARY,
                       state=final.state)
    g.react('submit_solexa_library', 'Sequence the library on the Solexa platform',
            S.GENERIC, ((final, R.TEMPLATE), (solexa, R.CONDITION)), (loaded,),
            changes_molecule=False, source=SI)
    read1 = sp.custom('Read 1', 'Small RNA sequencing primer', SMALL_RNA_SEQ_PRIMER,
                      'Illumina Small RNA Sequencing Primer, inferred: the SI states only that '
                      'sequencing followed the manufacturer’s procedure')
    g.sequence(loaded, SequencingPlan(
        library=library(), primers=(read1,), acquired_roles=('Read 1',),
        read_lengths={'Read 1': 50},
        read_uses={'Read 1': 'include'},
        limitation='SI Text reports single-end 50-base Solexa reads. The read primer is the Illumina '
                   'Small RNA Sequencing Primer, inferred from the vendor procedure; it ends on the copied '
                   '5′ linker, so Read 1 starts at the RNA fragment. Mapped inserts averaged 22–34 nt '
                   '(Table S1).'))
    g.annotate(SourceDiscrepancy(
        'pcr_forward', 'Solexa PCR Forw differs from the Illumina P5 sequence',
        (SourceClaim('Table S5, Solexa PCR Forw', 'AATGATACTGCGACCACCGA… (T at position 9)'),
         SourceClaim('Illumina Adapter Sequences, P5 / Small RNA PCR Primer 1',
                     ILLUMINA_P5_PREFIX + '… (G at position 9)')),
        'The model uses the Table S5 sequence as printed.',
        'Table S5 is the only order printed for this study. The rest of the primer matches the '
        'Illumina small RNA PCR primer, and position 9 lies in the flow-cell grafting region.',
        'It is not known whether the ordered primer carried T or whether Table S5 contains a typing '
        'error. The difference does not affect the read primer site or the RNA insert.',
        slot=AnnotationSlot.INTRO))
    g.declare_reviewed_scope(tuple(g.steps) + tuple(g.materials), SI)
    g.add_source_item(SourceItem(
        'unreviewed_original_si', 'Original SI Text and Table S5 Solexa orders',
        'Read 2026-12-22 from the user-supplied PNAS SI (' + SUPPLEMENT + '): SI Text extract, '
        'nickel purification, cloning of cross-linked RNA fragments, Sequencing, Table S5.'))
    g.cover_source_item(SourceCoverage('unreviewed_original_si', 'modelled', 'pcr'))
    return g


def render_page():
    from page import head, info

    g = protocol_graph()
    complete = ' data-protocol-complete="true"' if g.publishable else ''
    readout = SequencingReadout(
        'solexa_library', caption='CRAC Solexa library and Read 1 primer (read primer inferred)',
        note='Read 1 starts at the 5′ end of the crosslinked RNA fragment and continues into the 3′ linker. '
             'The linker is trimmed before Novoalign mapping. Substitutions and deletions at a position '
             'mark the crosslinked nucleotide.')
    return '\n'.join((
        head(TITLE), f'<div class="wrap"{complete}><h1>{TITLE}</h1>',
        '<p><a href="01_crac.html">Research notes</a> · '
        '<a href="#sequencing-readout">Jump to the sequencing readout</a></p>',
        info('CRAC UV-crosslinks HTP-tagged yeast proteins to RNA in living cells, purifies the '
             'complexes under denaturing conditions, and ligates the Solexa linkers to the RNA fragments '
             'on the nickel beads. The linkers, RT primer and PCR primers are printed in Table S5 of the '
             'published supplement. The Read 1 primer is the inferred Illumina small RNA primer.'),
        render_annotations(g, AnnotationSlot.INTRO),
        '<h2>From bead-bound RNA fragments to the Solexa library</h2>',
        workflow_panel(workflow_from_protocol_graph(
            g, 'solexa_library', stop_steps={'repair3'},
            omit_unchanged={'elute', 'tca_recovery', 'rnp_electrophoresis', 'rnp_transfer',
                            'rna_recovery', 'submit_solexa_library'})),
        '<details><summary>Yeast crosslinking and denaturing purification</summary>',
        workflow_panel(workflow_from_protocol_graph(g, 'repaired')),
        '</details>',
        '<details><summary>Separate TEV eluate Northern analysis</summary>',
        workflow_panel(workflow_from_protocol_graph(
            g, 'tev_northern_signal', stop_steps={'allocate_tev_northern'}), reference=True),
        '</details>',
        '<details><summary>Second PCR primer contact</summary>',
        render_annotations(g, AnnotationSlot.AFTER_WORKFLOW),
        '</details>',
        readout.render(g),
        '</div>',
    ))


def selftest():
    from checks import Check, Source, have
    from storage import sources_root
    c = Check()
    g = protocol_graph()
    c('Graph is publishable', g.publication_problems(), [])
    c('Page carries the finished marker', 'data-protocol-complete="true"' in render_page(), True)
    c('RNA remains present after copying', g.materials['hybrid'].chemical_state['RNA_retained'], True)
    plan = g.sequencing['solexa_library']
    hit = sp.locate(plan.library, plan.primers[0])
    c('Read 1 primer ends at the RNA insert', plan.library.segments[2].name == 'Crosslinked RNA insert'
      and hit is not None, True)
    si = Source(sources_root() / 'crac__10.1073+pnas.0901997106' / 'user_crac_0901997106si.pdf.txt',
                'published SI Table S5; MANIFEST moredocs6')
    if have(c, si, label='published SI'):
        text = ' '.join(si.path.read_text().split())
        for name, seq in (('Solexa 3′ linker', 'rApp' + SOLEXA3 + '/ddC/'),
                          ('Solexa 5′ linker', '/InvddT/' + SOLEXA5_DNA_PART + SOLEXA5_RNA_PART),
                          ('Solexa RT', SOLEXA_RT), ('Solexa PCR Forw', SOLEXA_PCR_FORW),
                          ('Solexa PCR Rev', SOLEXA_PCR_REV)):
            c(f'Table S5 transcription: {name}', seq in text, True)
        c('SI reports single-end 50-bp Solexa reads', 'single end 50-bp reads' in text, True)
    c.report(exit_on_fail=True)


if __name__ == '__main__':
    selftest()
