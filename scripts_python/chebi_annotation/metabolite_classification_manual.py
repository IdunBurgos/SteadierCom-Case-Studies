"""Manual ChEBI compound annotations and class overrides, separate from traversal.

model_name is copied verbatim from the SBML model, including its spacing.
chebi_name is the ChEBI ASCII name. Reasons explain chemical interpretations.
Review candidates retain their evidence but only their broad classes are used.
Set human_verified to True only after a person checks that specific assignment.
reviewed_by records the reviewer of an existing mapping, not its author.
"""

# Historical mappings reviewed against the model and ChEBI.
ANNOTATION_ADDITIONS = {
    "M_but_e": {
        "model_name": "Butyrate (n-C4:0)",
        "chebi_ids": ["CHEBI:17968"],
        "chebi_name": "butyrate",
        "reason": (
            "Straight-chain C4:0 anion, C4H7O2."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:17968",
        ],
        "reviewed_by": "Codex",
    },
    "M_ppa_e": {
        "model_name": "Propionate (n-C3:0)",
        "chebi_ids": ["CHEBI:17272"],
        "chebi_name": "propionate",
        "reason": (
            "Straight-chain C3:0 anion, C3H5O2."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:17272",
        ],
        "reviewed_by": "Codex",
    },
    "M_2h3mp_e": {
        "model_name": "2 hydroxy 3 methyl pentanoate",
        "chebi_ids": ["CHEBI:133085"],
        "chebi_name": "2-hydroxy-3-methylpentanoate",
        "reason": (
            "The hydroxyl and methyl positions and C6H11O3 match. No configuration is "
            "assigned."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:133085",
        ],
        "reviewed_by": "Codex",
    },
    "M_4hpro_DC_e": {
        "model_name": "Cis 4 Hydroxy D proline",
        "chebi_ids": ["CHEBI:16231"],
        "chebi_name": "cis-4-hydroxy-D-proline",
        "reason": (
            "The model specifies cis and D stereochemistry and C5H9NO3."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:16231",
        ],
        "reviewed_by": "Codex",
    },
}

# Compound identities checked against the model and live ChEBI records.
ANNOTATION_ADDITIONS.update({
    "M_12dgr160_e": {
        "model_name": "1,2-Diacyl-sn-glycerol (dihexadecanoyl, n-C16:0)",
        "chebi_ids": ["CHEBI:82929"],
        "chebi_name": "1,2-dipalmitoyl-sn-glycerol",
        "reason": (
            "The model name specifies the sn-1,2 dipalmitoyl structure; formula C35H68O5 "
            "and charge 0 agree. Its MNXM3132 cross-reference independently supports this "
            "identity."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:82929",
            "https://www.metanetx.org/chem_info/MNXM3132",
        ],
        "added_by": "Codex",
        "human_verified": True,
        "reviewed_on": "2026-12-15",
    },
    "M_12dgr180_e": {
        "model_name": "1,2-Diacyl-sn-glycerol (dioctadecanoyl, n-C18:0)",
        "chebi_ids": ["CHEBI:41847"],
        "chebi_name": "1,2-dioctadecanoyl-sn-glycerol",
        "reason": (
            "The model explicitly specifies sn-1,2-dioctadecanoylglycerol, C39H76O5. Use "
            "the stereospecific entry rather than the unspecified glycerol stereoisomer "
            "in the current MetaNetX reference."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:41847",
        ],
        "added_by": "Codex",
        "human_verified": True,
        "reviewed_on": "2026-12-15",
    },
    "M_13dampp_e": {
        "model_name": "1 3 Diaminopropane C3H12N2",
        "chebi_ids": ["CHEBI:57484"],
        "chebi_name": "trimethylenediaminium",
        "reason": (
            "The model formula C3H12N2 and charge +2 require the diaminium ion rather "
            "than neutral propane-1,3-diamine. MNXM146468 supports this protonation "
            "state."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:57484",
            "https://www.metanetx.org/chem_info/MNXM146468",
        ],
        "added_by": "Codex",
        "human_verified": True,
        "reviewed_on": "2026-12-15",
    },
    "M_1ag160_e": {
        "model_name": "1 Acyl sn glycerol  hexadecanoate",
        "chebi_ids": ["CHEBI:75542"],
        "chebi_name": "1-hexadecanoyl-sn-glycerol",
        "reason": (
            "The model specifies 1-acyl-sn-glycerol with a saturated C16 chain, C19H38O4; "
            "select the sn stereoisomer rather than rac-1-monopalmitoylglycerol."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:75542",
        ],
        "added_by": "Codex",
        "human_verified": True,
        "reviewed_on": "2026-12-15",
    },
    "M_1ag180_e": {
        "model_name": "1 Acyl sn glycerol  octadecanoate",
        "chebi_ids": ["CHEBI:75550"],
        "chebi_name": "1-stearoyl-sn-glycerol",
        "reason": (
            "The model specifies 1-acyl-sn-glycerol with a saturated C18 chain, C21H42O4, "
            "matching 1-stearoyl-sn-glycerol."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:75550",
        ],
        "added_by": "Codex",
        "human_verified": True,
        "reviewed_on": "2026-12-15",
    },
    "M_34dhphe_e": {
        "model_name": "3,4-Dihydroxy-L-phenylalanine",
        "chebi_ids": ["CHEBI:57504"],
        "chebi_name": "L-dopa zwitterion",
        "reason": (
            "The model specifies 3,4-dihydroxy-L-phenylalanine, C9H11NO4, charge 0. Its "
            "MetaNetX cross-reference supports the L-dopa zwitterion."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:57504",
            "https://www.metanetx.org/chem_info/MNXM162631",
        ],
        "added_by": "Codex",
        "human_verified": False,
        "reviewed_on": "2026-12-15",
    },
    "M_4hptn_e": {
        "model_name": "4 Hydroxypentanoate",
        "chebi_ids": ["CHEBI:231928"],
        "chebi_name": "4-hydroxypentanoate",
        "reason": (
            "The model name and C5H9O3 formula match the anion. No R/S stereochemistry is "
            "specified, so use the stereochemically unspecified entry."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:231928",
        ],
        "added_by": "Codex",
        "human_verified": False,
        "reviewed_on": "2026-12-15",
    },
    "M_4oxptn_e": {
        "model_name": "4 Oxopentanoate",
        "chebi_ids": ["CHEBI:39150"],
        "chebi_name": "4-oxopentanoate",
        "reason": (
            "The 4-oxopentanoate name and C5H7O3 formula identify the levulinate anion."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:39150",
        ],
        "added_by": "Codex",
        "human_verified": False,
        "reviewed_on": "2026-12-15",
    },
    "M_ala_gln_e": {
        "model_name": "Ala-Gln",
        "chebi_ids": ["CHEBI:73788"],
        "chebi_name": "Ala-Gln",
        "reason": (
            "The Ala-Gln name and C8H15N3O4 formula match. Model reaction R_AMPEP12 "
            "hydrolyses it to L-alanine and L-glutamine, supporting L stereochemistry."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:73788",
        ],
        "added_by": "Codex",
        "human_verified": True,
        "reviewed_on": "2026-12-15",
    },
    "M_ala_his_e": {
        "model_name": "Ala-His",
        "chebi_ids": ["CHEBI:73771"],
        "chebi_name": "Ala-His",
        "reason": (
            "The Ala-His name and C9H14N4O3 formula match. Model reaction R_AMPEP7 yields "
            "L-alanine and L-histidine; this is not beta-alanyl histidine (carnosine)."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:73771",
        ],
        "added_by": "Codex",
        "human_verified": True,
        "reviewed_on": "2026-12-15",
    },
    "M_ala_L_thr__L_e": {
        "model_name": "Ala-L-Thr-L",
        "chebi_ids": ["CHEBI:73762"],
        "chebi_name": "Ala-Thr",
        "reason": (
            "The model explicitly specifies L-alanine and L-threonine in that order; "
            "C7H14N2O4 matches."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:73762",
        ],
        "added_by": "Codex",
        "human_verified": True,
        "reviewed_on": "2026-12-15",
    },
    "M_ala_leu_e": {
        "model_name": "Ala-Leu",
        "chebi_ids": ["CHEBI:73770"],
        "chebi_name": "Ala-Leu",
        "reason": (
            "The Ala-Leu name and C9H18N2O3 formula match. Model reaction R_AMPEP6 yields "
            "L-alanine and L-leucine."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:73770",
        ],
        "added_by": "Codex",
        "human_verified": True,
        "reviewed_on": "2026-12-15",
    },
    "M_alagly_e": {
        "model_name": "L-alanylglycine",
        "chebi_ids": ["CHEBI:73757"],
        "chebi_name": "Ala-Gly",
        "reason": (
            "The model explicitly names L-alanylglycine, C5H10N2O3; ChEBI defines the "
            "same ordered dipeptide."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:73757",
        ],
        "added_by": "Codex",
        "human_verified": True,
        "reviewed_on": "2026-12-15",
    },
    "M_alahis_e": {
        "model_name": "L alaninylhistidine",
        "chebi_ids": ["CHEBI:73771"],
        "chebi_name": "Ala-His",
        "reason": (
            "The model names L-alaninylhistidine, C9H14N4O3; interpreted as the standard "
            "L-Ala-L-His dipeptide, not carnosine. Model reaction R_AMPTASEAH confirms "
            "the L amino-acid constituents."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:73771",
        ],
        "added_by": "Codex",
        "human_verified": True,
        "reviewed_on": "2026-12-15",
    },
    "M_alaleu_e": {
        "model_name": "L alaninylleucine",
        "chebi_ids": ["CHEBI:73770"],
        "chebi_name": "Ala-Leu",
        "reason": (
            "The model names L-alaninylleucine, C9H18N2O3; interpreted as the standard "
            "L-Ala-L-Leu dipeptide, not the reverse sequence. Model reaction R_AMPTASEAL "
            "confirms the L amino-acid constituents."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:73770",
        ],
        "added_by": "Codex",
        "human_verified": True,
        "reviewed_on": "2026-12-15",
    },
    "M_alathr_e": {
        "model_name": "L alaninylthreonine",
        "chebi_ids": ["CHEBI:73762"],
        "chebi_name": "Ala-Thr",
        "reason": (
            "The model names L-alaninylthreonine, C7H14N2O4; interpreted as the standard "
            "L-Ala-L-Thr dipeptide. Model reaction R_AMPTASEAT confirms the L amino-acid "
            "constituents."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:73762",
        ],
        "added_by": "Codex",
        "human_verified": True,
        "reviewed_on": "2026-12-15",
    },
    "M_alatrp_e": {
        "model_name": "L alaninyltryptophan",
        "chebi_ids": ["CHEBI:73808"],
        "chebi_name": "Ala-Trp",
        "reason": (
            "The model names L-alaninyltryptophan, C14H17N3O3; interpreted as the "
            "standard L-Ala-L-Trp dipeptide. Model reaction R_AMPTASEATRP confirms the L "
            "amino-acid constituents."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:73808",
        ],
        "added_by": "Codex",
        "human_verified": True,
        "reviewed_on": "2026-12-15",
    },
    "M_apc_e": {
        "model_name": "Ampicillin",
        "chebi_ids": ["CHEBI:28971"],
        "chebi_name": "ampicillin",
        "reason": (
            "The model name ampicillin, C16H19N3O4S and net charge 0 match this compound."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:28971",
        ],
        "added_by": "Codex",
        "human_verified": True,
        "reviewed_on": "2026-12-15",
    },
    "M_asn__D_e": {
        "model_name": "D Asparagine",
        "chebi_ids": ["CHEBI:28159"],
        "chebi_name": "D-asparagine",
        "reason": (
            "The explicit D-asparagine name and C4H8N2O3 formula match. Use the D "
            "stereoisomer; do not substitute L-asparagine."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:28159",
        ],
        "added_by": "Codex",
        "human_verified": True,
        "reviewed_on": "2026-12-15",
    },
    "M_balaala_e": {
        "model_name": "Beta alanylL alanine",
        "chebi_ids": ["CHEBI:73833"],
        "chebi_name": "beta-Ala-Ala",
        "reason": (
            "The model names beta-alanyl-L-alanine and gives C6H12N2O3, matching the "
            "ordered beta-Ala-L-Ala dipeptide."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:73833",
        ],
        "added_by": "Codex",
        "human_verified": True,
        "reviewed_on": "2026-12-15",
    },
    "M_balagly_e": {
        "model_name": "Beta alanylL glycine",
        "chebi_ids": ["CHEBI:73834"],
        "chebi_name": "beta-Ala-Gly",
        "reason": (
            "The model names beta-alanylglycine and gives C5H10N2O3. This differs from "
            "alpha-alanylglycine (M_alagly_e)."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:73834",
        ],
        "added_by": "Codex",
        "human_verified": True,
        "reviewed_on": "2026-12-15",
    },
    "M_btd_RR_e": {
        "model_name": " R R  2 3 Butanediol C4H10O2",
        "chebi_ids": ["CHEBI:16982"],
        "chebi_name": "(R,R)-butane-2,3-diol",
        "reason": (
            "The model explicitly specifies the R,R stereoisomer, C4H10O2, charge 0; not "
            "meso-butanediol."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:16982",
        ],
        "added_by": "Codex",
        "human_verified": True,
        "reviewed_on": "2026-12-15",
    },
    "M_buts_e": {
        "model_name": "Butanesulfonate C4H9O3S",
        "chebi_ids": ["CHEBI:61911"],
        "chebi_name": "butane-1-sulfonate",
        "reason": (
            "The model formula C4H9O3S and MNXM7138 cross-reference identify the "
            "sulfonate anion, not the neutral acid."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:61911",
            "https://www.metanetx.org/chem_info/MNXM7138",
        ],
        "added_by": "Codex",
        "human_verified": True,
        "reviewed_on": "2026-12-15",
    },
    "M_butso3_e": {
        "model_name": "Butanesulfonate",
        "chebi_ids": ["CHEBI:61911"],
        "chebi_name": "butane-1-sulfonate",
        "reason": (
            "The model formula C4H9O3S, charge -1 and MNXM7138 cross-reference identify "
            "butane-1-sulfonate."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:61911",
            "https://www.metanetx.org/chem_info/MNXM7138",
        ],
        "added_by": "Codex",
        "human_verified": True,
        "reviewed_on": "2026-12-15",
    },
    "M_carn_e": {
        "model_name": "L-Carnosine",
        "chebi_ids": ["CHEBI:57485"],
        "chebi_name": "carnosine zwitterion",
        "reason": (
            "The model specifies L-carnosine, C9H14N4O3, charge 0; the MetaNetX record "
            "supports the zwitterion. This is beta-alanyl-L-histidine, not Ala-His."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:57485",
            "https://www.metanetx.org/chem_info/MNXM114412",
        ],
        "added_by": "Codex",
        "human_verified": False,
        "reviewed_on": "2026-12-15",
    },
    "M_cell4_e": {
        "model_name": "Cellulose (n=4 repeating units)",
        "chebi_ids": ["CHEBI:62974"],
        "chebi_name": "cellotetraose",
        "reason": (
            "The model describes four cellulose glucose units with C24H42O21, matching "
            "cellotetraose; no reducing-end anomer is imposed."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:62974",
        ],
        "added_by": "Codex",
        "human_verified": True,
        "reviewed_on": "2026-12-15",
    },
    "M_cell6_e": {
        "model_name": "Cellulose (n=6 repeating units)",
        "chebi_ids": ["CHEBI:143194"],
        "chebi_name": "D-cellohexaose",
        "reason": (
            "The model describes six cellulose glucose units with C36H62O31, matching "
            "D-cellohexaose; avoid the specifically beta reducing-end entry."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:143194",
        ],
        "added_by": "Codex",
        "human_verified": True,
        "reviewed_on": "2026-12-15",
    },
    "M_chtbs_e": {
        "model_name": "N,N'-diacetylchitobiose",
        "chebi_ids": ["CHEBI:28681"],
        "chebi_name": "N,N'-diacetylchitobiose",
        "reason": (
            "The explicit N,N'-diacetylchitobiose name and C16H28N2O11 formula match."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:28681",
        ],
        "added_by": "Codex",
        "human_verified": True,
        "reviewed_on": "2026-12-15",
    },
    "M_crtn_e": {
        "model_name": "Creatinine",
        "chebi_ids": ["CHEBI:16737"],
        "chebi_name": "creatinine",
        "reason": (
            "The model name, formula C4H7N3O and charge 0 match creatinine; its MetaNetX "
            "cross-reference supports this identity."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:16737",
            "https://www.metanetx.org/chem_info/MNXM163786",
        ],
        "added_by": "Codex",
        "human_verified": True,
        "reviewed_on": "2026-12-15",
    },
    "M_dachi_e": {
        "model_name": "Diacetylchitobiose",
        "chebi_ids": ["CHEBI:28681"],
        "chebi_name": "N,N'-diacetylchitobiose",
        "reason": (
            "The diacetylchitobiose name and C16H28N2O11 formula match the same compound "
            "as M_chtbs_e."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:28681",
        ],
        "added_by": "Codex",
        "human_verified": True,
        "reviewed_on": "2026-12-15",
    },
    "M_dca_e": {
        "model_name": "Decanoate (n-C10:0)",
        "chebi_ids": ["CHEBI:27689"],
        "chebi_name": "decanoate",
        "reason": (
            "The model specifies saturated C10 fatty-acid anion, C10H19O2, charge -1; "
            "matches decanoate rather than decanoic acid."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:27689",
            "https://www.metanetx.org/chem_info/MNXM162295",
        ],
        "added_by": "Codex",
        "human_verified": True,
        "reviewed_on": "2026-12-15",
    },
    "M_ddca_e": {
        "model_name": "Dodecanoate (n-C12:0)",
        "chebi_ids": ["CHEBI:18262"],
        "chebi_name": "dodecanoate",
        "reason": (
            "The model specifies saturated C12 fatty-acid anion, C12H23O2, charge -1; "
            "matches dodecanoate rather than dodecanoic acid."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:18262",
        ],
        "added_by": "Codex",
        "human_verified": True,
        "reviewed_on": "2026-12-15",
    },
    "M_dxylnt_e": {
        "model_name": "D-Xylonate",
        "chebi_ids": ["CHEBI:17746"],
        "chebi_name": "D-xylonate",
        "reason": (
            "The explicit D-xylonate name and C5H9O6 formula match the anion, not "
            "D-xylonic acid."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:17746",
        ],
        "added_by": "Codex",
        "human_verified": True,
        "reviewed_on": "2026-12-15",
    },
    "M_ecto__L_e": {
        "model_name": "L Ectoine",
        "chebi_ids": ["CHEBI:27592"],
        "chebi_name": "ectoine",
        "reason": (
            "The model explicitly names L-ectoine and has C6H10N2O2 with net charge 0, "
            "matching ectoine."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:27592",
        ],
        "added_by": "Codex",
        "human_verified": True,
        "reviewed_on": "2026-12-15",
    },
    "M_gly_asn__L_e": {
        "model_name": "Gly asn L C6H11N3O4",
        "chebi_ids": ["CHEBI:73888"],
        "chebi_name": "Gly-Asn",
        "reason": (
            "The model explicitly names glycine followed by L-asparagine; C6H11N3O4 "
            "matches."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:73888",
        ],
        "added_by": "Codex",
        "human_verified": True,
        "reviewed_on": "2026-12-15",
    },
    "M_gly_gln_e": {
        "model_name": "Gly-Gln",
        "chebi_ids": ["CHEBI:73898"],
        "chebi_name": "Gly-Gln",
        "reason": (
            "The Gly-Gln name and C7H13N3O4 formula match. Model reaction R_AMPEP3 yields "
            "glycine and L-glutamine."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:73898",
        ],
        "added_by": "Codex",
        "human_verified": True,
        "reviewed_on": "2026-12-15",
    },
    "M_gly_met_e": {
        "model_name": "Gly-Met",
        "chebi_ids": ["CHEBI:74120"],
        "chebi_name": "Gly-Met",
        "reason": (
            "The Gly-Met name and C7H14N2O3S formula match. Model reaction R_AMPEP9 "
            "yields glycine and L-methionine."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:74120",
        ],
        "added_by": "Codex",
        "human_verified": True,
        "reviewed_on": "2026-12-15",
    },
    "M_glygln_e": {
        "model_name": "L glycinylglutamine",
        "chebi_ids": ["CHEBI:73898"],
        "chebi_name": "Gly-Gln",
        "reason": (
            "The model names L-glycinylglutamine, C7H13N3O4; matches glycine followed by "
            "L-glutamine, not glutamate."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:73898",
        ],
        "added_by": "Codex",
        "human_verified": True,
        "reviewed_on": "2026-12-15",
    },
    "M_glymet_e": {
        "model_name": "L Glycinylmethionine",
        "chebi_ids": ["CHEBI:74120"],
        "chebi_name": "Gly-Met",
        "reason": (
            "The model names L-glycinylmethionine, C7H14N2O3S; matches glycine followed "
            "by L-methionine."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:74120",
        ],
        "added_by": "Codex",
        "human_verified": True,
        "reviewed_on": "2026-12-15",
    },
    "M_glyser_e": {
        "model_name": "L glycinylserine",
        "chebi_ids": ["CHEBI:73516"],
        "chebi_name": "Gly-Ser",
        "reason": (
            "The model names L-glycinylserine, C5H10N2O4; matches glycine followed by "
            "L-serine."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:73516",
        ],
        "added_by": "Codex",
        "human_verified": True,
        "reviewed_on": "2026-12-15",
    },
    "M_gudac_e": {
        "model_name": "Guanidinoacetate",
        "chebi_ids": ["CHEBI:16344"],
        "chebi_name": "guanidinoacetic acid",
        "reason": (
            "The model name guanidinoacetate, formula C3H7N3O2 and charge 0 support the "
            "neutral guanidinoacetic-acid entry."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:16344",
        ],
        "added_by": "Codex",
        "human_verified": False,
        "reviewed_on": "2026-12-15",
    },
    "M_h2co3_e": {
        "model_name": "Carbonic acid",
        "chebi_ids": ["CHEBI:28976"],
        "chebi_name": "carbonic acid",
        "reason": (
            "The explicit carbonic-acid name, CH2O3 formula and charge 0 match; this is "
            "not bicarbonate."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:28976",
        ],
        "added_by": "Codex",
        "human_verified": True,
        "reviewed_on": "2026-12-15",
    },
    "M_hisgly_e": {
        "model_name": "L histidinylglycine",
        "chebi_ids": ["CHEBI:73930"],
        "chebi_name": "His-Gly",
        "reason": (
            "The model names L-histidinylglycine, C8H12N4O3; matches L-histidine followed "
            "by glycine."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:73930",
        ],
        "added_by": "Codex",
        "human_verified": True,
        "reviewed_on": "2026-12-15",
    },
    "M_hishis_e": {
        "model_name": "L histidinylhistidine",
        "chebi_ids": ["CHEBI:74051"],
        "chebi_name": "His-His",
        "reason": (
            "The model names L-histidinylhistidine, C12H16N6O3; interpreted as the "
            "L-His-L-His dipeptide. Model reaction R_AMPTASEHH confirms the L amino-acid "
            "constituents."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:74051",
        ],
        "added_by": "Codex",
        "human_verified": True,
        "reviewed_on": "2026-12-15",
    },
    "M_isobuta_e": {
        "model_name": "Isobutyric acid",
        "chebi_ids": ["CHEBI:16135"],
        "chebi_name": "isobutyric acid",
        "reason": (
            "The explicit isobutyric-acid name and C4H8O2 formula support the neutral "
            "acid rather than isobutyrate."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:16135",
        ],
        "added_by": "Codex",
        "human_verified": True,
        "reviewed_on": "2026-12-15",
    },
    "M_mantr_e": {
        "model_name": "Mannotriose (beta-1,4)",
        "chebi_ids": ["CHEBI:62785"],
        "chebi_name": "beta-D-Manp-(1->4)-beta-D-Manp-(1->4)-D-Manp",
        "reason": (
            "The model specifies three mannose units joined beta-1,4, C18H32O16; matches "
            "the defined trisaccharide rather than generic mannan."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:62785",
        ],
        "added_by": "Codex",
        "human_verified": True,
        "reviewed_on": "2026-12-15",
    },
    "M_manur_e": {
        "model_name": "D Mannuronate",
        "chebi_ids": ["CHEBI:30624"],
        "chebi_name": "D-mannuronate",
        "reason": (
            "The explicit D-mannuronate name and C6H9O7 formula match the monomeric "
            "anion, not an alginate oligomer."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:30624",
        ],
        "added_by": "Codex",
        "human_verified": True,
        "reviewed_on": "2026-12-15",
    },
    "M_metglcur_e": {
        "model_name": "1-O-methyl-Beta-D-glucuronate",
        "chebi_ids": ["CHEBI:183134"],
        "chebi_name": "1-O-methyl-beta-D-glucuronate",
        "reason": (
            "The model specifies the beta-D methyl glycoside of glucuronate, C7H11O7; "
            "this is not the carboxyl methyl ester."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:183134",
        ],
        "added_by": "Codex",
        "human_verified": False,
        "reviewed_on": "2026-12-15",
    },
    "M_metox__R_e": {
        "model_name": "L methionine R oxide C5H11NO3S",
        "chebi_ids": ["CHEBI:49032"],
        "chebi_name": "L-methionine (R)-S-oxide",
        "reason": (
            "The model explicitly specifies the R sulfoxide of L-methionine and "
            "C5H11NO3S; do not use the S sulfoxide."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:49032",
        ],
        "added_by": "Codex",
        "human_verified": True,
        "reviewed_on": "2026-12-15",
    },
    "M_mevR_e": {
        "model_name": "(R)-mevalonate",
        "chebi_ids": ["CHEBI:36464"],
        "chebi_name": "(R)-mevalonate",
        "reason": (
            "The explicit R stereochemistry, C6H11O4 formula and charge -1 match "
            "(R)-mevalonate."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:36464",
        ],
        "added_by": "Codex",
        "human_verified": True,
        "reviewed_on": "2026-12-15",
    },
    "M_pro__D_e": {
        "model_name": "D-Proline",
        "chebi_ids": ["CHEBI:32867"],
        "chebi_name": "D-prolinate",
        "reason": (
            "The model specifies D-proline but gives C5H8NO2; select the D-prolinate "
            "anion consistent with that formula, rather than neutral D-proline."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:32867",
        ],
        "added_by": "Codex",
        "human_verified": True,
        "reviewed_on": "2026-12-15",
    },
    "M_psuri_e": {
        "model_name": "Pseudouridine",
        "chebi_ids": ["CHEBI:17802"],
        "chebi_name": "pseudouridine",
        "reason": (
            "The model name and C9H12N2O6 formula match pseudouridine; it is the "
            "C-glycoside, not uridine."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:17802",
        ],
        "added_by": "Codex",
        "human_verified": True,
        "reviewed_on": "2026-12-15",
    },
    "M_R_3httdca_e": {
        "model_name": " 3 Hydroxytetradecanoic acid",
        "chebi_ids": ["CHEBI:85635"],
        "chebi_name": "(R)-3-hydroxytetradecanoate",
        "reason": (
            "The identifier specifies R stereochemistry and the model formula C14H27O3 "
            "identifies the anion of 3-hydroxytetradecanoic acid."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:85635",
        ],
        "added_by": "Codex",
        "human_verified": True,
        "reviewed_on": "2026-12-15",
    },
    "M_tag160_e": {
        "model_name": "Triacylglycerol  hexadecanoate",
        "chebi_ids": ["CHEBI:77393"],
        "chebi_name": "tripalmitin",
        "reason": (
            "The model describes a triacylglycerol with three C16:0 chains; C51H98O6 "
            "matches tripalmitoylglycerol."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:77393",
        ],
        "added_by": "Codex",
        "human_verified": True,
        "reviewed_on": "2026-12-15",
    },
    "M_tag180_e": {
        "model_name": "Triacylglycerol  octadecanoate",
        "chebi_ids": ["CHEBI:45956"],
        "chebi_name": "tristearoylglycerol",
        "reason": (
            "The model describes a triacylglycerol with three C18:0 chains; C57H110O6 "
            "matches tristearoylglycerol."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:45956",
        ],
        "added_by": "Codex",
        "human_verified": True,
        "reviewed_on": "2026-12-15",
    },
    "M_tmam_e": {
        "model_name": "Trimethylamine",
        "chebi_ids": ["CHEBI:58389"],
        "chebi_name": "trimethylammonium",
        "reason": (
            "Although named trimethylamine, the model has C3H10N and charge +1, "
            "identifying its protonated trimethylammonium form."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:58389",
        ],
        "added_by": "Codex",
        "human_verified": True,
        "reviewed_on": "2026-12-15",
    },
    "M_ttdca_e": {
        "model_name": "Tetradecanoate (n-C14:0)",
        "chebi_ids": ["CHEBI:30807"],
        "chebi_name": "tetradecanoate",
        "reason": (
            "The model specifies saturated C14 fatty-acid anion, C14H27O2, charge -1; "
            "matches tetradecanoate rather than myristic acid."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:30807",
        ],
        "added_by": "Codex",
        "human_verified": True,
        "reviewed_on": "2026-12-15",
    },
    "M_m4po_e": {
        "model_name": "4-methylphenol",
        "chebi_ids": ["CHEBI:17847"],
        "chebi_name": "p-cresol",
        "reason": (
            "The model explicitly names 4-methylphenol and has C7H8O, matching p-cresol. "
            "This does not resolve M_cresol_e, whose formula differs."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:17847",
        ],
        "added_by": "Codex",
        "human_verified": True,
        "reviewed_on": "2026-12-15",
    },
    "M_ala_L_glu__L_e": {
        "model_name": "Ala L glu L C8H13N2O5",
        "chebi_ids": ["CHEBI:61396"],
        "chebi_name": "L-alanyl-L-glutamate(1-)",
        "reason": (
            "The model specifies L-alanine followed by L-glutamate, with C8H13N2O5. "
            "Select the monoanion, not neutral Ala-Glu or gamma-Glu-Ala."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:61396",
        ],
        "added_by": "Codex",
        "human_verified": True,
        "reviewed_on": "2026-12-15",
    },
    "M_gly_glu__L_e": {
        "model_name": "Gly glu L C7H11N2O5",
        "chebi_ids": ["CHEBI:73784"],
        "chebi_name": "Gly-Glu(1-)",
        "reason": (
            "The model specifies glycine followed by L-glutamate, C7H11N2O5, matching the "
            "monoanion rather than neutral Gly-Glu."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:73784",
        ],
        "added_by": "Codex",
        "human_verified": True,
        "reviewed_on": "2026-12-15",
    },
    "M_glyglu_e": {
        "model_name": "L glycinylglutamate",
        "chebi_ids": ["CHEBI:73784"],
        "chebi_name": "Gly-Glu(1-)",
        "reason": (
            "The model names L-glycinylglutamate and has C7H11N2O5, matching the same "
            "monoanion as M_gly_glu__L_e."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:73784",
        ],
        "added_by": "Codex",
        "human_verified": True,
        "reviewed_on": "2026-12-15",
    },
    "M_hdcea_e": {
        "model_name": "Hexadecenoate (n-C16:1)",
        "chebi_ids": ["CHEBI:32372"],
        "chebi_name": "palmitoleate",
        "reason": (
            "The name specifies only C16:1. MetaNetX lists BiGG hdcea with the same "
            "InChIKey as palmitoleate (9Z), supporting this choice despite alternative "
            "mappings for the deprecated MNXM950."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:32372",
            "https://www.metanetx.org/chem_info/MNXM950",
        ],
        "added_by": "Codex",
        "human_verified": False,
        "reviewed_on": "2026-12-15",
    },
    "M_1ag181d9_e": {
        "model_name": "1 Acyl sn glycerol  nC181d9",
        "chebi_ids": ["CHEBI:75757"],
        "chebi_name": "1-oleoyl-sn-glycerol",
        "reason": (
            "The model specifies 1-acyl-sn-glycerol, C21H40O4. R_MAGLIPA181d9ex releases "
            "M_ocdcea_e, whose OLEATE-CPD annotation and InChIKey support the cis-9 "
            "oleoyl chain."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:75757",
        ],
        "added_by": "Codex",
        "human_verified": True,
        "reviewed_on": "2026-12-15",
    },
    "M_1ag182d9d12_e": {
        "model_name": "1 Acyl sn glycerol  nC182d9d12",
        "chebi_ids": ["CHEBI:75561"],
        "chebi_name": "1-linoleoyl-sn-glycerol",
        "reason": (
            "The model gives sn-1 and C18:2 with double bonds at 9 and 12. Geometry is "
            "inferred from R_MAGLIPA182d9d12ex releasing M_lnlc_e, labelled \"Linoleic "
            "acid (all cis C18:2) n-6\". Its C18H31O2 charge -1 represents linoleate. The "
            "esterified chain is linoleoyl (9Z,12Z). C21H38O4 agrees."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:75561",
        ],
        "added_by": "Codex",
        "human_verified": True,
        "reviewed_on": "2026-12-15",
    },
    "M_dag181d9_e": {
        "model_name": "1 2 Diacyl sn glycerol  nC181d9",
        "chebi_ids": ["CHEBI:52333"],
        "chebi_name": "1,2-dioleoyl-sn-glycerol",
        "reason": (
            "The model specifies 1,2-diacyl-sn-glycerol, C39H72O5. R_DAGLIPA181d9ex "
            "releases oleate and 1-oleoyl-sn-glycerol, supporting two cis-9 oleoyl "
            "chains."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:52333",
        ],
        "added_by": "Codex",
        "human_verified": False,
        "reviewed_on": "2026-12-15",
    },
    "M_dag182d9d12_e": {
        "model_name": "1 2 Diacyl sn glycerol  nC182d9d12",
        "chebi_ids": ["CHEBI:77127"],
        "chebi_name": "1,2-dilinoleoyl-sn-glycerol",
        "reason": (
            "The model specifies 1,2-diacyl-sn-glycerol, C39H68O5. R_DAGLIPA182d9d12ex "
            "releases all-cis linoleate and 1-linoleoyl-sn-glycerol, supporting two "
            "9Z,12Z chains."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:77127",
        ],
        "added_by": "Codex",
        "human_verified": False,
        "reviewed_on": "2026-12-15",
    },
    "M_tag181d9_e": {
        "model_name": "Triacylglycerol  nC181d9",
        "chebi_ids": ["CHEBI:53753"],
        "chebi_name": "triolein",
        "reason": (
            "The model formula C57H104O6 and R_TAGLIPA181d9ex (dioleoylglycerol plus "
            "oleate) support triolein with three cis-9 C18:1 chains."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:53753",
        ],
        "added_by": "Codex",
        "human_verified": False,
        "reviewed_on": "2026-12-15",
    },
    "M_tag182d9d12_e": {
        "model_name": "Triacylglycerol  nC182d9d12",
        "chebi_ids": ["CHEBI:75844"],
        "chebi_name": "1,2,3-trilinoleoylglycerol",
        "reason": (
            "The model formula C57H98O6 and R_TAGLIPA182d9d12 (dilinoleoylglycerol plus "
            "all-cis linoleate) support trilinolein with three 9Z,12Z C18:2 chains."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:75844",
        ],
        "added_by": "Codex",
        "human_verified": False,
        "reviewed_on": "2026-12-15",
    },
    "M_cpgn_un_e": {
        "model_name": "Coprogen unloaded (no Fe(III))",
        "chebi_ids": ["CHEBI:83125"],
        "chebi_name": "desferricoprogen",
        "reason": (
            "The model explicitly describes unloaded coprogen (no Fe(III)), C35H56N6O13, "
            "charge 0; use desferricoprogen rather than the iron complex."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:83125",
        ],
        "added_by": "Codex",
        "human_verified": False,
        "reviewed_on": "2026-12-15",
    },
    "M_dgudbutn_e": {
        "model_name": "1 4 Diguanidinobutane",
        "chebi_ids": ["CHEBI:57848"],
        "chebi_name": "1,4-diguanidiniumylbutane",
        "reason": (
            "The model names 1,4-diguanidinobutane but gives C6H18N6. This matches the "
            "doubly protonated diguanidinium form rather than neutral C6H16N6."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:57848",
        ],
        "added_by": "Codex",
        "human_verified": False,
        "reviewed_on": "2026-12-15",
    },
})

# Uncertain identities. Candidate IDs are evidence only, never traversal roots.
ANNOTATION_REVIEW_NOTES = {
    "M_mcbtt_e": {
        "model_name": "Mycobactin T",
        "candidate_chebi_id": "CHEBI:221772",
        "class_id": "CHEBI:24650",
        "chebi_class": "hydroxamic acid",
        "superclass": "siderophores",
        "class_reason": (
            "Mycobactins contain hydroxamic acid groups regardless of chain length. "
            "R_MCBTFUexs binds iron to mycobactin T to form M_fe3mcbtt_e."
        ),
        "reason": (
            "The name Mycobactin T matches, but ChEBI gives C46H75N5O10 whereas the model "
            "gives C47H77N5O10. Its MetaNetX record is a generic mycobactin with a "
            "variable chain. Resolve the chain identity before activating an annotation."
        ),
        "sources": [
            "models/universe_bacteria.xml.gz#R_MCBTFUexs",
            "https://www.ebi.ac.uk/chebi/CHEBI:221772",
            "https://www.metanetx.org/chem_info/MNXM62700",
            "https://portlandpress.com/biochemj/article-pdf/94/1/160/703721/bj0940160.pdf",
        ],
        "added_by": "Codex",
        "human_verified": False,
    },
    "M_gly_pro__L_e": {
        "model_name": "Gly pro L C7H12N2O3",
        "candidate_chebi_id": "CHEBI:70744",
        "class_id": "CHEBI:46761",
        "chebi_class": "dipeptide",
        "superclass": "oligopeptides",
        "class_reason": "Gly-Pro is a dipeptide regardless of protonation.",
        "reason": (
            "Name and reaction R_AMPEP11 support Gly-Pro, but the model has C7H13N2O3 "
            "whereas this neutral ChEBI entry is C7H12N2O3. Resolve the "
            "protonation/formula discrepancy first."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:70744",
        ],
        "added_by": "Codex",
        "human_verified": True,
    },
    "M_manb_e": {
        "model_name": "Mannobiose (beta-1,4)",
        "candidate_chebi_id": "CHEBI:28085",
        "class_id": "CHEBI:36233",
        "chebi_class": "disaccharide",
        "superclass": "simple sugars",
        "class_reason": "Two linked mannose units establish the disaccharide class.",
        "reason": (
            "This entry fixes the reducing-end beta anomer. The model specifies a "
            "beta-1,4 linkage but does not specify that reducing-end anomer."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:28085",
        ],
        "added_by": "Codex",
        "human_verified": True,
    },
    "M_mbdg_e": {
        "model_name": "Beta Methylglucoside C7H14O6",
        "candidate_chebi_id": "CHEBI:320055",
        "class_id": "CHEBI:25299",
        "chebi_class": "methyl glucoside",
        "superclass": "carbohydrate derivatives",
        "class_reason": "The methyl glucoside class leaves the ring form open.",
        "reason": (
            "R_BG_MBDG releases D-glucose, supporting D stereochemistry. The model name "
            "beta-methylglucoside does not specify ring form; the MetaNetX "
            "cross-reference could not be verified. Keep this pyranose-specific candidate "
            "inactive pending that check."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:320055",
        ],
        "added_by": "Codex",
        "human_verified": False,
    },
    "M_LalaDgluMdap_e": {
        "model_name": "L-alanine-D-glutamate-meso-2,6-diaminoheptanedioate",
        "candidate_chebi_id": "CHEBI:61401",
        "class_id": "CHEBI:16670",
        "chebi_class": "peptide",
        "superclass": "oligopeptides",
        "class_reason": "The three named amino acid residues support a peptide.",
        "reason": (
            "The model name, C15H25N4O8 formula, charge -1 and MNXM90242 cross-reference "
            "support an L-Ala-D-Glu-meso-diaminopimelate peptide. The model supplies no "
            "InChIKey. The current MetaNetX replacement and CHEBI:61401 share connectivity "
            "but differ in stereochemical specification; retain the candidate as inactive "
            "until the diaminopimelate attachment stereochemistry is resolved."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:61401",
            "https://www.metanetx.org/chem_info/MNXM90242",
        ],
        "added_by": "Codex",
        "human_verified": False,
    },
    "M_val__D_e": {
        "model_name": "D Valine",
        "candidate_chebi_id": "CHEBI:27477",
        "class_id": "CHEBI:33709",
        "chebi_class": "amino acid",
        "superclass": "amino acids & deriv.",
        "class_reason": "The name identifies an amino acid.",
        "reason": (
            "The model formula has two fewer hydrogens than the named neutral D-amino "
            "acid. The exact form is unresolved."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:27477",
        ],
        "reviewed_by": "Codex",
    },
    "M_tyr__D_e": {
        "model_name": "D Tyrosine",
        "candidate_chebi_id": "CHEBI:28479",
        "class_id": "CHEBI:33709",
        "chebi_class": "amino acid",
        "superclass": "amino acids & deriv.",
        "class_reason": "The name identifies an amino acid.",
        "reason": (
            "The model formula has two fewer hydrogens than the named neutral D-amino "
            "acid. The exact form is unresolved."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:28479",
        ],
        "reviewed_by": "Codex",
    },
    "M_leu__D_e": {
        "model_name": "D Leucine",
        "candidate_chebi_id": "CHEBI:28225",
        "class_id": "CHEBI:33709",
        "chebi_class": "amino acid",
        "superclass": "amino acids & deriv.",
        "class_reason": "The name identifies an amino acid.",
        "reason": (
            "The model formula has two fewer hydrogens than the named neutral D-amino "
            "acid. The exact form is unresolved."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:28225",
        ],
        "reviewed_by": "Codex",
    },
    "M_2mba_e": {
        "model_name": "2 methyl butanoic acid",
        "candidate_chebi_id": "CHEBI:37070",
        "class_id": "CHEBI:35366",
        "chebi_class": "fatty acid",
        "superclass": "fatty acids",
        "class_reason": (
            "The carbon chain supports the fatty acid family irrespective of protonation."
        ),
        "reason": (
            "The name describes the acid but the formula fits the anion. No model charge "
            "resolves the conflict."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:37070",
        ],
        "added_by": "Codex",
        "human_verified": True,
        "reviewed_by": "Codex",
    },
    "M_2mpa_e": {
        "model_name": "2 methylpropanoic acid",
        "candidate_chebi_id": "CHEBI:16135",
        "class_id": "CHEBI:35366",
        "chebi_class": "fatty acid",
        "superclass": "fatty acids",
        "class_reason": (
            "The carbon chain supports the fatty acid family irrespective of protonation."
        ),
        "reason": (
            "The name describes the acid but the formula fits the anion. No model charge "
            "resolves the conflict."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:16135",
        ],
        "added_by": "Codex",
        "human_verified": True,
        "reviewed_by": "Codex",
    },
    "M_3mba_e": {
        "model_name": "3 methylbutanoic acid",
        "candidate_chebi_id": "CHEBI:28484",
        "class_id": "CHEBI:35366",
        "chebi_class": "fatty acid",
        "superclass": "fatty acids",
        "class_reason": (
            "The carbon chain supports the fatty acid family irrespective of protonation."
        ),
        "reason": (
            "The name describes the acid but the formula fits the anion. No model charge "
            "resolves the conflict."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:28484",
        ],
        "added_by": "Codex",
        "human_verified": True,
        "reviewed_by": "Codex",
    },
    "M_isocap_e": {
        "model_name": "Isocaproate",
        "candidate_chebi_id": "CHEBI:74903",
        "class_id": "CHEBI:35366",
        "chebi_class": "fatty acid",
        "superclass": "fatty acids",
        "class_reason": (
            "The carbon chain supports the fatty acid family irrespective of protonation."
        ),
        "reason": (
            "The name describes the anion but C6H12O2 fits the neutral acid. The charge "
            "is missing."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:74903",
        ],
        "added_by": "Codex",
        "human_verified": True,
        "reviewed_by": "Codex",
    },
    "M_4abzglu_e": {
        "model_name": "4-aminobenzoyl-glutamate",
        "candidate_chebi_id": "CHEBI:60903",
        "class_id": "CHEBI:22702",
        "chebi_class": "benzamides",
        "superclass": "aromatic compounds",
        "class_reason": (
            "R_4ABZGLUH releases 4-aminobenzoate and L-glutamate, supporting a "
            "benzamide linkage. The benzene ring places this folate breakdown "
            "product among aromatic compounds."
        ),
        "reason": (
            "The reaction supports the L form and C12H12N2O5 matches CHEBI:60903. "
            "The model omits the charge, so the dianion remains a candidate."
        ),
        "sources": [
            "models/universe_bacteria.xml.gz#M_4abzglu_e",
            "models/universe_bacteria.xml.gz#R_4ABZGLUH",
            "https://www.ebi.ac.uk/chebi/CHEBI:60903",
            "https://pmc.ncbi.nlm.nih.gov/articles/PMC2863484/",
        ],
        "added_by": "Codex",
        "human_verified": False,
        "reviewed_by": "Codex",
    },
    "M_14glucan_e": {
        "model_name": "1,4-alpha-D-glucan",
        "candidate_chebi_id": "CHEBI:15444",
        "class_id": "CHEBI:15444",
        "chebi_class": "(1->4)-alpha-D-glucan",
        "superclass": "oligosaccharides",
        "class_reason": "The linkage is explicit. Use the polymer family only.",
        "reason": (
            "The historical ID represents variable chain length. C36H62O31 specifies six "
            "units."
        ),
        "sources": [
            "https://www.ebi.ac.uk/chebi/CHEBI:15444",
        ],
        "added_by": "Codex",
        "human_verified": True,
        "reviewed_by": "Codex",
    },
}

# These assignments supply only a class. They leave any existing compound
# annotations intact, including those with no automatic class match.
CLASS_ONLY_NOTES = {
    "M_34dhphe_e": {
        "model_name": "3,4-Dihydroxy-L-phenylalanine",
        "class_id": "CHEBI:33709",
        "chebi_class": "amino acid",
        "superclass": "amino acids & deriv.",
        "class_reason": (
            "The phenylalanine backbone and C9H11NO4 support the amino acid family "
            "regardless of zwitterionic form."
        ),
        "sources": ["models/universe_bacteria.xml.gz#M_34dhphe_e"],
        "added_by": "Codex",
        "human_verified": False,
    },
    "M_phe__D_e": {
        "model_name": "D-phenylalanine",
        "class_id": "CHEBI:33709",
        "chebi_class": "amino acid",
        "superclass": "amino acids & deriv.",
        "class_reason": (
            "The name identifies an amino acid. The formula C9H9NO2 has two fewer hydrogens "
            "than neutral phenylalanine."
        ),
        "sources": ["models/universe_bacteria.xml.gz#M_phe__D_e"],
        "added_by": "Codex",
        "human_verified": True,
    },
    "M_4hphac_e": {
        "model_name": "4-Hydroxyphenylacetate",
        "class_id": "CHEBI:33853",
        "chebi_class": "phenols",
        "superclass": "aromatic compounds",
        "class_reason": (
            "Both structures have a phenolic hydroxyl. The model name and C8H7O3 "
            "with charge -1 suggest a carboxylate, but the supplied CHEBI:31128 "
            "is an acetate ester. The exact compound ID needs review."
        ),
        "sources": [
            "models/universe_bacteria.xml.gz#M_4hphac_e",
            "https://www.ebi.ac.uk/chebi/CHEBI:31128",
            "https://www.ebi.ac.uk/chebi/CHEBI:140310",
        ],
        "added_by": "Codex",
        "human_verified": False,
    },
    "M_cresol_e": {
        "model_name": "4-Cresol",
        "class_id": "CHEBI:33853",
        "chebi_class": "phenols",
        "superclass": "aromatic compounds",
        "class_reason": (
            "The named aromatic ring bears a phenolic hydroxyl group. The precise "
            "protonation state is left open."
        ),
        "sources": ["models/universe_bacteria.xml.gz#M_cresol_e"],
        "added_by": "Codex",
        "human_verified": True,
    },
    "M_d23hb_e": {
        "model_name": "2,3-dihydroxybenzoate",
        "class_id": "CHEBI:33853",
        "chebi_class": "phenols",
        "superclass": "aromatic compounds",
        "class_reason": (
            "The named aromatic ring bears a phenolic hydroxyl group. The precise "
            "protonation state is left open."
        ),
        "sources": ["models/universe_bacteria.xml.gz#M_d23hb_e"],
        "added_by": "Codex",
        "human_verified": False,
    },
    "M_abg4_e": {
        "model_name": "4-aminobenzoate-glutamate",
        "class_id": "CHEBI:22702",
        "chebi_class": "benzamides",
        "superclass": "aromatic compounds",
        "class_reason": (
            "R_ABG4t2 connects this metabolite to M_abg4_c. R_DACL hydrolyses it "
            "to 4-aminobenzoate and D-glutamate, supporting a benzamide linkage. "
            "The benzene ring supports the aromatic classification. The role of "
            "this D form in folate salvage is uncertain."
        ),
        "sources": [
            "models/universe_bacteria.xml.gz#M_abg4_e",
            "models/universe_bacteria.xml.gz#R_ABG4t2",
            "models/universe_bacteria.xml.gz#R_DACL",
            "https://pmc.ncbi.nlm.nih.gov/articles/PMC2863484/",
        ],
        "added_by": "Codex",
        "human_verified": False,
    },
    "M_hia_e": {
        "model_name": "3-[(3aS,4S,5R,7aS)-5-hydroxy-7a-methyl-1-oxo-octahydro-1H-indene-4-carboxylate",
        "class_id": "CHEBI:29067",
        "chebi_class": "carboxylic acid anion",
        "superclass": "carboxylic acids",
        "class_reason": (
            "The model explicitly names a carboxylate group. The precise ring structure is "
            "left unresolved."
        ),
        "sources": ["models/universe_bacteria.xml.gz#M_hia_e"],
        "added_by": "Codex",
        "human_verified": False,
    },
    "M_fe3dcit_e": {
        "model_name": "Fe(III)dicitrate",
        "class_id": "CHEBI:33892",
        "chebi_class": "iron coordination entity",
        "superclass": "other",
        "class_reason": (
            "Ferric dicitrate is an iron complex. The study keeps citrate complexes in "
            "other because iron binding alone does not establish a cofactor or "
            "siderophore role."
        ),
        "sources": [
            "models/universe_bacteria.xml.gz#M_fe3dcit_e",
            "https://www.ebi.ac.uk/chebi/CHEBI:4991",
        ],
        "added_by": "Codex",
        "human_verified": False,
    },
    "M_fe3dhbzs_e": {
        "model_name": "Ferric 2,3-dihydroxybenzoylserine",
        "class_id": "CHEBI:33892",
        "chebi_class": "iron coordination entity",
        "superclass": "siderophores",
        "class_reason": (
            "The model transports ferric dihydroxybenzoylserine. Iron uptake studies "
            "support siderophore activity for the monomer itself."
        ),
        "sources": [
            "models/universe_bacteria.xml.gz#M_fe3dhbzs_e",
            "models/universe_bacteria.xml.gz#R_FE3DHBZStonex",
            "https://pubmed.ncbi.nlm.nih.gov/2139424/",
        ],
        "added_by": "Codex",
        "human_verified": False,
    },
    "M_cmcbtt_e": {
        "model_name": "Carboxymycobactin T (R=8 carbon, final carbon is carboxyl group)",
        "class_id": "CHEBI:24650",
        "chebi_class": "hydroxamic acid",
        "superclass": "siderophores",
        "class_reason": (
            "R_CMCBTFexs binds iron to carboxymycobactin T to form M_fcmcbtt_e. Group the "
            "free ligand and its iron complex together for iron acquisition."
        ),
        "sources": [
            "models/universe_bacteria.xml.gz#M_cmcbtt_e",
            "models/universe_bacteria.xml.gz#R_CMCBTFexs",
            "https://pmc.ncbi.nlm.nih.gov/articles/PMC7614707/",
        ],
        "added_by": "Codex",
        "human_verified": False,
    },
    "M_fcmcbtt_e": {
        "model_name": "Iron(III) chelated carboxymycobactin T (R=8 carbon, final carbon is carboxyl group)",
        "class_id": "CHEBI:33892",
        "chebi_class": "iron coordination entity",
        "superclass": "siderophores",
        "class_reason": (
            "R_CMCBTFexs forms this iron complex from carboxymycobactin T (M_cmcbtt_e). "
            "The ligand identifies the siderophore family."
        ),
        "sources": [
            "models/universe_bacteria.xml.gz#M_fcmcbtt_e",
            "models/universe_bacteria.xml.gz#R_CMCBTFexs",
            "https://pmc.ncbi.nlm.nih.gov/articles/PMC7614707/",
        ],
        "added_by": "Codex",
        "human_verified": False,
    },
    "M_23dhbzs3_e": {
        "model_name": "2-3-dihydroxybenzoylserine trimer",
        "class_id": "CHEBI:33566",
        "chebi_class": "catechols",
        "superclass": "siderophores",
        "class_reason": (
            "R_DHBSZ3FEexs binds iron to the 2,3-dihydroxybenzoylserine trimer to form "
            "M_fe3dhbzs3_e. Group the free ligand and its iron complex together for iron "
            "acquisition."
        ),
        "sources": [
            "models/universe_bacteria.xml.gz#M_23dhbzs3_e",
            "models/universe_bacteria.xml.gz#R_DHBSZ3FEexs",
            "https://pubmed.ncbi.nlm.nih.gov/2139424/",
        ],
        "added_by": "Codex",
        "human_verified": False,
    },
    "M_fe3dhbzs3_e": {
        "model_name": "2-3-dihydroxybenzoylserine trimer-Fe-III",
        "class_id": "CHEBI:33892",
        "chebi_class": "iron coordination entity",
        "superclass": "siderophores",
        "class_reason": (
            "R_DHBSZ3FEexs forms this iron complex from the 2,3-dihydroxybenzoylserine "
            "trimer (M_23dhbzs3_e). The ligand identifies the siderophore family."
        ),
        "sources": [
            "models/universe_bacteria.xml.gz#M_fe3dhbzs3_e",
            "models/universe_bacteria.xml.gz#R_DHBSZ3FEexs",
            "https://pubmed.ncbi.nlm.nih.gov/2139424/",
        ],
        "added_by": "Codex",
        "human_verified": False,
    },
    "M_fe3mcbtt_e": {
        "model_name": "Iron III  chelated mycobactin T",
        "class_id": "CHEBI:33892",
        "chebi_class": "iron coordination entity",
        "superclass": "siderophores",
        "class_reason": (
            "R_MCBTFUexs forms this iron complex from mycobactin T (M_mcbtt_e). The "
            "ligand identifies the siderophore family."
        ),
        "sources": [
            "models/universe_bacteria.xml.gz#M_fe3mcbtt_e",
            "models/universe_bacteria.xml.gz#R_MCBTFUexs",
            "https://pmc.ncbi.nlm.nih.gov/articles/PMC7614707/",
        ],
        "added_by": "Codex",
        "human_verified": False,
    },
    "M_pyovd_kt_e": {
        "model_name": "Pyoverdine  P putida specific",
        "class_id": "CHEBI:16670",
        "chebi_class": "peptide",
        "superclass": "siderophores",
        "class_reason": (
            "R_FE3PYOVDL2 binds iron to pyoverdine to form M_fe3pyovd_kt_e. Group the "
            "free ligand and its iron complex together for iron acquisition."
        ),
        "sources": [
            "models/universe_bacteria.xml.gz#M_pyovd_kt_e",
            "models/universe_bacteria.xml.gz#R_FE3PYOVDL2",
            "https://pubmed.ncbi.nlm.nih.gov/37800935/",
        ],
        "added_by": "Codex",
        "human_verified": False,
    },
    "M_fe3pyovd_kt_e": {
        "model_name": "Ferrypyoverdine  P putida KT2440 specific",
        "class_id": "CHEBI:33892",
        "chebi_class": "iron coordination entity",
        "superclass": "siderophores",
        "class_reason": (
            "R_FE3PYOVDL2 forms this iron complex from pyoverdine (M_pyovd_kt_e). The "
            "ligand identifies the siderophore family."
        ),
        "sources": [
            "models/universe_bacteria.xml.gz#M_fe3pyovd_kt_e",
            "models/universe_bacteria.xml.gz#R_FE3PYOVDL2",
            "https://pubmed.ncbi.nlm.nih.gov/37800935/",
        ],
        "added_by": "Codex",
        "human_verified": False,
    },
    "M_stfrnA_e": {
        "model_name": "Staphyloferrin A",
        "class_id": "CHEBI:50665",
        "chebi_class": "tricarboxylic acid amide",
        "superclass": "siderophores",
        "class_reason": (
            "R_SMIA1 binds iron to staphyloferrin A to form M_istfrnA_e. Group the free "
            "ligand and its iron complex together for iron acquisition."
        ),
        "sources": [
            "models/universe_bacteria.xml.gz#M_stfrnA_e",
            "models/universe_bacteria.xml.gz#R_SMIA1",
            "https://www.ebi.ac.uk/chebi/CHEBI:84711",
        ],
        "added_by": "Codex",
        "human_verified": False,
    },
    "M_istfrnA_e": {
        "model_name": "Iron bound extracellular staphyloferrin A",
        "class_id": "CHEBI:33892",
        "chebi_class": "iron coordination entity",
        "superclass": "siderophores",
        "class_reason": (
            "R_SMIA1 forms this iron complex from staphyloferrin A (M_stfrnA_e). The "
            "ligand identifies the siderophore family."
        ),
        "sources": [
            "models/universe_bacteria.xml.gz#M_istfrnA_e",
            "models/universe_bacteria.xml.gz#R_SMIA1",
            "https://www.ebi.ac.uk/chebi/CHEBI:84711",
        ],
        "added_by": "Codex",
        "human_verified": False,
    },
    "M_stfrnB_e": {
        "model_name": "Staphyloferrin B",
        "class_id": "CHEBI:50665",
        "chebi_class": "tricarboxylic acid amide",
        "superclass": "siderophores",
        "class_reason": (
            "R_SMIB1 binds iron to staphyloferrin B to form M_istfrnB_e. The named "
            "ligand supports the class, but the model formula C19H22N2O18 differs "
            "from C16H24N4O11 in CHEBI:134612. The exact identity needs review."
        ),
        "sources": [
            "models/universe_bacteria.xml.gz#M_stfrnB_e",
            "models/universe_bacteria.xml.gz#R_SMIB1",
            "https://www.ebi.ac.uk/chebi/CHEBI:134612",
        ],
        "added_by": "Codex",
        "human_verified": False,
    },
    "M_istfrnB_e": {
        "model_name": "Iron bound extracellular staphyloferrin B",
        "class_id": "CHEBI:33892",
        "chebi_class": "iron coordination entity",
        "superclass": "siderophores",
        "class_reason": (
            "R_SMIB1 forms this iron complex from staphyloferrin B (M_stfrnB_e). The "
            "ligand identifies the siderophore family."
        ),
        "sources": [
            "models/universe_bacteria.xml.gz#M_istfrnB_e",
            "models/universe_bacteria.xml.gz#R_SMIB1",
            "https://www.ebi.ac.uk/chebi/CHEBI:134612",
        ],
        "added_by": "Codex",
        "human_verified": False,
    },
    "M_salchs2_e": {
        "model_name": "Salmochelin-S2",
        "class_id": "CHEBI:33566",
        "chebi_class": "catechols",
        "superclass": "siderophores",
        "class_reason": (
            "R_SALCHS2FEexs binds iron to salmochelin S2 to form M_salchs2fe_e. Group the "
            "free ligand and its iron complex together for iron acquisition."
        ),
        "sources": [
            "models/universe_bacteria.xml.gz#M_salchs2_e",
            "models/universe_bacteria.xml.gz#R_SALCHS2FEexs",
            "https://pubmed.ncbi.nlm.nih.gov/16000726/",
        ],
        "added_by": "Codex",
        "human_verified": False,
    },
    "M_salchs2fe_e": {
        "model_name": "Salmochelin-S2-Fe-III",
        "class_id": "CHEBI:33892",
        "chebi_class": "iron coordination entity",
        "superclass": "siderophores",
        "class_reason": (
            "R_SALCHS2FEexs forms this iron complex from salmochelin S2 (M_salchs2_e). "
            "The ligand identifies the siderophore family."
        ),
        "sources": [
            "models/universe_bacteria.xml.gz#M_salchs2fe_e",
            "models/universe_bacteria.xml.gz#R_SALCHS2FEexs",
            "https://pubmed.ncbi.nlm.nih.gov/16000726/",
        ],
        "added_by": "Codex",
        "human_verified": False,
    },
    "M_salchs4_e": {
        "model_name": "Salmochelin-S4",
        "class_id": "CHEBI:33566",
        "chebi_class": "catechols",
        "superclass": "siderophores",
        "class_reason": (
            "R_SALCHS4FEexs binds iron to salmochelin S4 to form M_salchs4fe_e. Group the "
            "free ligand and its iron complex together for iron acquisition."
        ),
        "sources": [
            "models/universe_bacteria.xml.gz#M_salchs4_e",
            "models/universe_bacteria.xml.gz#R_SALCHS4FEexs",
            "https://pubmed.ncbi.nlm.nih.gov/16000726/",
        ],
        "added_by": "Codex",
        "human_verified": False,
    },
    "M_salchs4fe_e": {
        "model_name": "Salmochelin-S4-Fe-III",
        "class_id": "CHEBI:33892",
        "chebi_class": "iron coordination entity",
        "superclass": "siderophores",
        "class_reason": (
            "R_SALCHS4FEexs forms this iron complex from salmochelin S4 (M_salchs4_e). "
            "The ligand identifies the siderophore family."
        ),
        "sources": [
            "models/universe_bacteria.xml.gz#M_salchs4fe_e",
            "models/universe_bacteria.xml.gz#R_SALCHS4FEexs",
            "https://pubmed.ncbi.nlm.nih.gov/16000726/",
        ],
        "added_by": "Codex",
        "human_verified": False,
    },
    "M_fe3hox_un_e": {
        "model_name": "Fe(III)hydoxamate, unloaded",
        "class_id": "CHEBI:24650",
        "chebi_class": "hydroxamic acid",
        "superclass": "siderophores",
        "class_reason": (
            "R_FE3HOXexs binds iron to the unloaded hydroxamate ligand to form "
            "M_fe3hox_e. Group the free ligand and its iron complex together for iron "
            "acquisition."
        ),
        "sources": [
            "models/universe_bacteria.xml.gz#M_fe3hox_un_e",
            "models/universe_bacteria.xml.gz#R_FE3HOXexs",
            "https://www.ebi.ac.uk/chebi/CHEBI:28163",
        ],
        "added_by": "Codex",
        "human_verified": False,
    },
    "M_feoxam_un_e": {
        "model_name": "Ferroxamine minus Fe(3)",
        "class_id": "CHEBI:24650",
        "chebi_class": "hydroxamic acid",
        "superclass": "siderophores",
        "class_reason": (
            "R_FEOXAMexs binds iron to the iron-free ferrioxamine ligand to form "
            "M_feoxam_e. Group the free ligand and its iron complex together for iron "
            "acquisition."
        ),
        "sources": [
            "models/universe_bacteria.xml.gz#M_feoxam_un_e",
            "models/universe_bacteria.xml.gz#R_FEOXAMexs",
            "https://pubchem.ncbi.nlm.nih.gov/compound/deferoxamine",
        ],
        "added_by": "Codex",
        "human_verified": False,
    },
    "M_2h3mb_e": {
        "model_name": "2 hydroxy 3 methyl butanoate",
        "class_id": "CHEBI:28868",
        "chebi_class": "fatty acid anion",
        "superclass": "fatty acids",
        "class_reason": (
            "The named hydroxy fatty acid and C5H9O3 support the deprotonated carboxyl "
            "group."
        ),
        "sources": ["models/universe_bacteria.xml.gz#M_2h3mb_e"],
        "added_by": "Codex",
        "human_verified": True,
    },
    "M_R3hdec4e_e": {
        "model_name": " 3 Hydroxy 4Z decenic acid",
        "class_id": "CHEBI:28868",
        "chebi_class": "fatty acid anion",
        "superclass": "fatty acids",
        "class_reason": (
            "The named hydroxy fatty acid and C10H17O3 support the deprotonated carboxyl "
            "group."
        ),
        "sources": ["models/universe_bacteria.xml.gz#M_R3hdec4e_e"],
        "added_by": "Codex",
        "human_verified": True,
    },
    "M_R_3hdcaa_e": {
        "model_name": " 3 hydroxydecanoic acid",
        "class_id": "CHEBI:28868",
        "chebi_class": "fatty acid anion",
        "superclass": "fatty acids",
        "class_reason": (
            "The named hydroxy fatty acid and C10H19O3 support the deprotonated carboxyl "
            "group."
        ),
        "sources": ["models/universe_bacteria.xml.gz#M_R_3hdcaa_e"],
        "added_by": "Codex",
        "human_verified": True,
    },
    "M_R_3hdd5ea_e": {
        "model_name": " 3 Hydroxydodecanoic 5 en acid",
        "class_id": "CHEBI:35366",
        "chebi_class": "fatty acid",
        "superclass": "fatty acids",
        "class_reason": (
            "The model names a C12 3-hydroxy acid with a double bond at position 5. "
            "C12H22O3 is consistent with the neutral monounsaturated acid. The double-bond "
            "geometry is unspecified, so retain the broad fatty acid class."
        ),
        "sources": ["models/universe_bacteria.xml.gz#M_R_3hdd5ea_e"],
        "added_by": "Codex",
        "human_verified": True,
    },
    "M_R_3hdd6e_e": {
        "model_name": " 3 Hydroxydodecanoic 6 en acid",
        "class_id": "CHEBI:28868",
        "chebi_class": "fatty acid anion",
        "superclass": "fatty acids",
        "class_reason": (
            "The named hydroxy fatty acid and C12H19O3 support the deprotonated carboxyl "
            "group."
        ),
        "sources": ["models/universe_bacteria.xml.gz#M_R_3hdd6e_e"],
        "added_by": "Codex",
        "human_verified": True,
    },
    "M_R_3hdda_e": {
        "model_name": " 3 Hydroxydodecanoic acid",
        "class_id": "CHEBI:28868",
        "chebi_class": "fatty acid anion",
        "superclass": "fatty acids",
        "class_reason": (
            "The named hydroxy fatty acid and C12H23O3 support the deprotonated carboxyl "
            "group."
        ),
        "sources": ["models/universe_bacteria.xml.gz#M_R_3hdda_e"],
        "added_by": "Codex",
        "human_verified": True,
    },
    "M_R_3hhdca_e": {
        "model_name": " 3 Hydroxyhexadecanoic acid",
        "class_id": "CHEBI:28868",
        "chebi_class": "fatty acid anion",
        "superclass": "fatty acids",
        "class_reason": (
            "The named hydroxy fatty acid and C16H31O3 support the deprotonated carboxyl "
            "group."
        ),
        "sources": ["models/universe_bacteria.xml.gz#M_R_3hhdca_e"],
        "added_by": "Codex",
        "human_verified": True,
    },
    "M_R_3hhpa_e": {
        "model_name": " 3 hydroxyheptanoic acid",
        "class_id": "CHEBI:28868",
        "chebi_class": "fatty acid anion",
        "superclass": "fatty acids",
        "class_reason": (
            "The named hydroxy fatty acid and C7H13O3 support the deprotonated carboxyl "
            "group."
        ),
        "sources": ["models/universe_bacteria.xml.gz#M_R_3hhpa_e"],
        "added_by": "Codex",
        "human_verified": True,
    },
    "M_R_3hhxa_e": {
        "model_name": " 3 hydroxyhexanoic acid",
        "class_id": "CHEBI:28868",
        "chebi_class": "fatty acid anion",
        "superclass": "fatty acids",
        "class_reason": (
            "The named hydroxy fatty acid and C6H11O3 support the deprotonated carboxyl "
            "group."
        ),
        "sources": ["models/universe_bacteria.xml.gz#M_R_3hhxa_e"],
        "added_by": "Codex",
        "human_verified": True,
    },
    "M_R_3hnonaa_e": {
        "model_name": " 3 hydroxynonanoic acid",
        "class_id": "CHEBI:35366",
        "chebi_class": "fatty acid",
        "superclass": "fatty acids",
        "class_reason": (
            "The name identifies a C9 hydroxy fatty acid. C9H15O3 is inconsistent with "
            "the named saturated acid (C9H18O3) or its carboxylate (C9H17O3), so only the "
            "fatty acid family is assigned."
        ),
        "sources": ["models/universe_bacteria.xml.gz#M_R_3hnonaa_e"],
        "added_by": "Codex",
        "human_verified": True,
    },
    "M_R_3hocta_e": {
        "model_name": " 3 hydroxyoctanoic acid",
        "class_id": "CHEBI:28868",
        "chebi_class": "fatty acid anion",
        "superclass": "fatty acids",
        "class_reason": (
            "The named hydroxy fatty acid and C8H15O3 support the deprotonated carboxyl "
            "group."
        ),
        "sources": ["models/universe_bacteria.xml.gz#M_R_3hocta_e"],
        "added_by": "Codex",
        "human_verified": True,
    },
    "M_R_3hpt_e": {
        "model_name": " 3 Hydroxypentanoic acid",
        "class_id": "CHEBI:28868",
        "chebi_class": "fatty acid anion",
        "superclass": "fatty acids",
        "class_reason": (
            "The named hydroxy fatty acid and C5H9O3 support the deprotonated carboxyl "
            "group."
        ),
        "sources": ["models/universe_bacteria.xml.gz#M_R_3hpt_e"],
        "added_by": "Codex",
        "human_verified": True,
    },
    "M_R_3htd58e_e": {
        "model_name": " 3 hydroxy  5Z 8Z  tetradecedienic acid",
        "class_id": "CHEBI:35366",
        "chebi_class": "fatty acid",
        "superclass": "fatty acids",
        "class_reason": (
            "The name identifies a long-chain hydroxy acid. The hydrogen count in C14H21O3 "
            "conflicts with the stated saturation, so only the family is assigned."
        ),
        "sources": ["models/universe_bacteria.xml.gz#M_R_3htd58e_e"],
        "added_by": "Codex",
        "human_verified": True,
    },
    "M_R_3htd5e_e": {
        "model_name": " 3 hydroxy  5Z  tetradecenic acid",
        "class_id": "CHEBI:28868",
        "chebi_class": "fatty acid anion",
        "superclass": "fatty acids",
        "class_reason": (
            "The named hydroxy fatty acid and C14H25O3 support the deprotonated carboxyl "
            "group."
        ),
        "sources": ["models/universe_bacteria.xml.gz#M_R_3htd5e_e"],
        "added_by": "Codex",
        "human_verified": True,
    },
    "M_hpta_e": {
        "model_name": "Heptanoate",
        "class_id": "CHEBI:28868",
        "chebi_class": "fatty acid anion",
        "superclass": "fatty acids",
        "class_reason": (
            "Heptanoate denotes a fatty acid anion. The formula C7H11O2 disagrees on "
            "saturation, so no exact structure is assigned."
        ),
        "sources": ["models/universe_bacteria.xml.gz#M_hpta_e"],
        "added_by": "Codex",
        "human_verified": True,
    },
    "M_m2but_e": {
        "model_name": "2-Methylbutyric acid",
        "class_id": "CHEBI:35366",
        "chebi_class": "fatty acid",
        "superclass": "fatty acids",
        "class_reason": (
            "The name and five carbons support a branched fatty acid. The hydrogen count in "
            "C5H8O2 is inconsistent with the named saturated acid."
        ),
        "sources": ["models/universe_bacteria.xml.gz#M_m2but_e"],
        "added_by": "Codex",
        "human_verified": True,
    },
    "M_ptsla_e": {
        "model_name": "Petroselaidic acid",
        "class_id": "CHEBI:35366",
        "chebi_class": "fatty acid",
        "superclass": "fatty acids",
        "class_reason": (
            "The named C18 unsaturated acid supports the fatty acid family, although "
            "C18H30O2 conflicts with the expected hydrogen count."
        ),
        "sources": ["models/universe_bacteria.xml.gz#M_ptsla_e"],
        "added_by": "Codex",
        "human_verified": True,
    },
    "M_ttdcea_e": {
        "model_name": "Tetradecenoate (n-C14:1)",
        "class_id": "CHEBI:28868",
        "chebi_class": "fatty acid anion",
        "superclass": "fatty acids",
        "class_reason": (
            "The C14:1 carboxylate and C14H25O2 support a fatty acid anion without "
            "specifying double-bond position."
        ),
        "sources": ["models/universe_bacteria.xml.gz#M_ttdcea_e"],
        "added_by": "Codex",
        "human_verified": True,
    },
    "M_vacc_e": {
        "model_name": "Vaccenic acid",
        "class_id": "CHEBI:28868",
        "chebi_class": "fatty acid anion",
        "superclass": "fatty acids",
        "class_reason": (
            "The named C18 unsaturated fatty acid has the anion formula C18H33O2. "
            "Double-bond geometry is left open."
        ),
        "sources": ["models/universe_bacteria.xml.gz#M_vacc_e"],
        "added_by": "Codex",
        "human_verified": True,
    },
    "M_aso4_e": {
        "model_name": "Arsenate",
        "class_id": "CHEBI:24835",
        "chebi_class": "inorganic molecular entity",
        "superclass": "inorganic ions & atoms",
        "class_reason": "The named oxyanion has no carbon in its model formula HAsO4.",
        "sources": ["models/universe_bacteria.xml.gz#M_aso4_e"],
        "added_by": "Codex",
        "human_verified": True,
    },
    "M_slnt_e": {
        "model_name": "Selenite",
        "class_id": "CHEBI:24835",
        "chebi_class": "inorganic molecular entity",
        "superclass": "inorganic ions & atoms",
        "class_reason": "The named oxyanion has no carbon in its model formula O3Se.",
        "sources": ["models/universe_bacteria.xml.gz#M_slnt_e"],
        "added_by": "Codex",
        "human_verified": True,
    },
    "M_LalaDgluMdapDala_e": {
        "model_name": "L-alanine-D-glutamate-meso-2,6-diaminoheptanedioate-D-alanine",
        "class_id": "CHEBI:25676",
        "chebi_class": "oligopeptide",
        "superclass": "oligopeptides",
        "class_reason": (
            "The four named amino acid residues support a short peptide without assuming "
            "the exact linkage sites."
        ),
        "sources": ["models/universe_bacteria.xml.gz#M_LalaDgluMdapDala_e"],
        "added_by": "Codex",
        "human_verified": True,
    },
    "M_ala_L_glu__L_e": {
        "model_name": "Ala L glu L C8H13N2O5",
        "class_id": "CHEBI:46761",
        "chebi_class": "dipeptide",
        "superclass": "oligopeptides",
        "class_reason": (
            "Two residues linked to form a dipeptide explain the named sequence and the "
            "anionic formula C8H13N2O5."
        ),
        "sources": ["models/universe_bacteria.xml.gz#M_ala_L_glu__L_e"],
        "added_by": "Codex",
        "human_verified": True,
    },
    "M_balabala_e": {
        "model_name": "Beta alanyl beta alanine",
        "class_id": "CHEBI:46761",
        "chebi_class": "dipeptide",
        "superclass": "oligopeptides",
        "class_reason": (
            "The two named residues and C6H12N2O3 support a dipeptide without assigning "
            "stereochemistry."
        ),
        "sources": ["models/universe_bacteria.xml.gz#M_balabala_e"],
        "added_by": "Codex",
        "human_verified": True,
    },
    "M_balaleu_e": {
        "model_name": "Beta alanylL leucine",
        "class_id": "CHEBI:46761",
        "chebi_class": "dipeptide",
        "superclass": "oligopeptides",
        "class_reason": (
            "The two named residues and C9H18N2O3 support a dipeptide without assigning "
            "stereochemistry."
        ),
        "sources": ["models/universe_bacteria.xml.gz#M_balaleu_e"],
        "added_by": "Codex",
        "human_verified": True,
    },
    "M_carn_e": {
        "model_name": "L-Carnosine",
        "class_id": "CHEBI:46761",
        "chebi_class": "dipeptide",
        "superclass": "oligopeptides",
        "class_reason": (
            "Carnosine is beta-alanyl-L-histidine. The two linked residues and C9H14N4O3 "
            "support a dipeptide."
        ),
        "sources": ["models/universe_bacteria.xml.gz#M_carn_e", "https://www.ebi.ac.uk/chebi/CHEBI:15727"],
        "added_by": "Codex",
        "human_verified": True,
    },
    "M_gly_cys_e": {
        "model_name": "Gly-Cys",
        "class_id": "CHEBI:46761",
        "chebi_class": "dipeptide",
        "superclass": "oligopeptides",
        "class_reason": (
            "The two named residues and C5H10N2O3S support a dipeptide without assigning "
            "stereochemistry."
        ),
        "sources": ["models/universe_bacteria.xml.gz#M_gly_cys_e"],
        "added_by": "Codex",
        "human_verified": True,
    },
    "M_gly_glu__L_e": {
        "model_name": "Gly glu L C7H11N2O5",
        "class_id": "CHEBI:46761",
        "chebi_class": "dipeptide",
        "superclass": "oligopeptides",
        "class_reason": (
            "Two residues linked to form a dipeptide explain the named sequence and the "
            "anionic formula C7H11N2O5."
        ),
        "sources": ["models/universe_bacteria.xml.gz#M_gly_glu__L_e"],
        "added_by": "Codex",
        "human_verified": True,
    },
    "M_gly_leu_e": {
        "model_name": "Gly-Leu",
        "class_id": "CHEBI:46761",
        "chebi_class": "dipeptide",
        "superclass": "oligopeptides",
        "class_reason": (
            "The two named residues and C8H16N2O3 support a dipeptide without assigning "
            "stereochemistry."
        ),
        "sources": ["models/universe_bacteria.xml.gz#M_gly_leu_e"],
        "added_by": "Codex",
        "human_verified": True,
    },
    "M_gly_phe_e": {
        "model_name": "Gly-Phe",
        "class_id": "CHEBI:46761",
        "chebi_class": "dipeptide",
        "superclass": "oligopeptides",
        "class_reason": (
            "The two named residues and C11H14N2O3 support a dipeptide without assigning "
            "stereochemistry."
        ),
        "sources": ["models/universe_bacteria.xml.gz#M_gly_phe_e"],
        "added_by": "Codex",
        "human_verified": True,
    },
    "M_gly_tyr_e": {
        "model_name": "Gly-Tyr",
        "class_id": "CHEBI:46761",
        "chebi_class": "dipeptide",
        "superclass": "oligopeptides",
        "class_reason": (
            "The two named residues and C11H14N2O4 support a dipeptide without assigning "
            "stereochemistry."
        ),
        "sources": ["models/universe_bacteria.xml.gz#M_gly_tyr_e"],
        "added_by": "Codex",
        "human_verified": True,
    },
    "M_glyglu_e": {
        "model_name": "L glycinylglutamate",
        "class_id": "CHEBI:46761",
        "chebi_class": "dipeptide",
        "superclass": "oligopeptides",
        "class_reason": (
            "Two residues linked to form a dipeptide explain the named sequence and the "
            "anionic formula C7H11N2O5."
        ),
        "sources": ["models/universe_bacteria.xml.gz#M_glyglu_e"],
        "added_by": "Codex",
        "human_verified": True,
    },
    "M_glyglygln_e": {
        "model_name": "Glycine-glycine-glutamine tripeptide",
        "class_id": "CHEBI:47923",
        "chebi_class": "tripeptide",
        "superclass": "oligopeptides",
        "class_reason": (
            "The model explicitly describes a tripeptide. The formula C9H18N4O6 does not "
            "resolve the exact sequence or chemical form."
        ),
        "sources": ["models/universe_bacteria.xml.gz#M_glyglygln_e"],
        "added_by": "Codex",
        "human_verified": True,
    },
    "M_lysglugly_e": {
        "model_name": "Lysine-glutamine-glycine tripeptide",
        "class_id": "CHEBI:47923",
        "chebi_class": "tripeptide",
        "superclass": "oligopeptides",
        "class_reason": (
            "The model explicitly describes a tripeptide. The formula C13H26N4O7 does not "
            "resolve the exact sequence or chemical form."
        ),
        "sources": ["models/universe_bacteria.xml.gz#M_lysglugly_e"],
        "added_by": "Codex",
        "human_verified": True,
    },
    "M_met_L_ala__L_e": {
        "model_name": "Met L ala L C8H16N2O3S",
        "class_id": "CHEBI:46761",
        "chebi_class": "dipeptide",
        "superclass": "oligopeptides",
        "class_reason": (
            "Met-Ala identifies two linked residues. The formula C8H15N2O3S differs by one "
            "hydrogen from the name."
        ),
        "sources": ["models/universe_bacteria.xml.gz#M_met_L_ala__L_e"],
        "added_by": "Codex",
        "human_verified": True,
    },
    "M_prohisglu_e": {
        "model_name": "Proline-histidine-glutamine tripeptide",
        "class_id": "CHEBI:47923",
        "chebi_class": "tripeptide",
        "superclass": "oligopeptides",
        "class_reason": (
            "The model explicitly describes a tripeptide. The formula C16H24N5O7 does not "
            "resolve the exact sequence or chemical form."
        ),
        "sources": ["models/universe_bacteria.xml.gz#M_prohisglu_e"],
        "added_by": "Codex",
        "human_verified": True,
    },
    "M_serglugly_e": {
        "model_name": "Serine-glutamine-glycine tripeptide",
        "class_id": "CHEBI:47923",
        "chebi_class": "tripeptide",
        "superclass": "oligopeptides",
        "class_reason": (
            "The model explicitly describes a tripeptide. The formula C10H18N3O8 does not "
            "resolve the exact sequence or chemical form."
        ),
        "sources": ["models/universe_bacteria.xml.gz#M_serglugly_e"],
        "added_by": "Codex",
        "human_verified": True,
    },
    "M_algac_MG_14_e": {
        "model_name": "Alginate  1 units of acetylated D mannuronate and 4 units ofL guluronate",
        "class_id": "CHEBI:50699",
        "chebi_class": "oligosaccharide",
        "superclass": "oligosaccharides",
        "class_reason": (
            "The model specifies five uronate residues. Acetylation modifies this short "
            "glycan without changing the residue count."
        ),
        "sources": ["models/universe_bacteria.xml.gz#M_algac_MG_14_e"],
        "added_by": "Codex",
        "human_verified": True,
    },
    "M_algac_MG_23_e": {
        "model_name": "Alginate  2 units of acetylated D mannuronate and 3 units ofL guluronate",
        "class_id": "CHEBI:50699",
        "chebi_class": "oligosaccharide",
        "superclass": "oligosaccharides",
        "class_reason": (
            "The model specifies five uronate residues. Acetylation modifies this short "
            "glycan without changing the residue count."
        ),
        "sources": ["models/universe_bacteria.xml.gz#M_algac_MG_23_e"],
        "added_by": "Codex",
        "human_verified": True,
    },
    "M_algac_MG_32_e": {
        "model_name": "Alginate  3 units of acetylated D mannuronate and 2 units ofL guluronate",
        "class_id": "CHEBI:50699",
        "chebi_class": "oligosaccharide",
        "superclass": "oligosaccharides",
        "class_reason": (
            "The model specifies five uronate residues. Acetylation modifies this short "
            "glycan without changing the residue count."
        ),
        "sources": ["models/universe_bacteria.xml.gz#M_algac_MG_32_e"],
        "added_by": "Codex",
        "human_verified": True,
    },
    "M_algac_MG_41_e": {
        "model_name": "Alginate  4 units of acetylated D mannuronate and one unit ofL guluronate",
        "class_id": "CHEBI:50699",
        "chebi_class": "oligosaccharide",
        "superclass": "oligosaccharides",
        "class_reason": (
            "The model specifies five uronate residues. Acetylation modifies this short "
            "glycan without changing the residue count."
        ),
        "sources": ["models/universe_bacteria.xml.gz#M_algac_MG_41_e"],
        "added_by": "Codex",
        "human_verified": True,
    },
    "M_algac__M_e": {
        "model_name": "Alginate  5 units of  D mannuronate completelly acetylated",
        "class_id": "CHEBI:50699",
        "chebi_class": "oligosaccharide",
        "superclass": "oligosaccharides",
        "class_reason": (
            "The model specifies five uronate residues. Acetylation modifies this short "
            "glycan without changing the residue count."
        ),
        "sources": ["models/universe_bacteria.xml.gz#M_algac__M_e"],
        "added_by": "Codex",
        "human_verified": True,
    },
    "M_araban__L_e": {
        "model_name": "Alpha-L-Arabinan (3 subunits)",
        "class_id": "CHEBI:50699",
        "chebi_class": "oligosaccharide",
        "superclass": "oligosaccharides",
        "class_reason": (
            "Three arabinan residues form a short glycan. The formula C15H26O13 supports a "
            "pentose trimer."
        ),
        "sources": ["models/universe_bacteria.xml.gz#M_araban__L_e"],
        "added_by": "Codex",
        "human_verified": True,
    },
    "M_galman4_e": {
        "model_name": "Galactomannan(n=4 repeat units mannose, alpha-1,4 man)",
        "class_id": "CHEBI:50699",
        "chebi_class": "oligosaccharide",
        "superclass": "oligosaccharides",
        "class_reason": (
            "The stated chain length and C24H42O21 support a short hexose oligomer. No "
            "exact linkage sequence is assumed."
        ),
        "sources": ["models/universe_bacteria.xml.gz#M_galman4_e"],
        "added_by": "Codex",
        "human_verified": True,
    },
    "M_galman6_e": {
        "model_name": "Galactomannan(n=6 repeat units mannose, alpha-1,4 man)",
        "class_id": "CHEBI:50699",
        "chebi_class": "oligosaccharide",
        "superclass": "oligosaccharides",
        "class_reason": (
            "The stated chain length and C36H62O31 support a short hexose oligomer. No "
            "exact linkage sequence is assumed."
        ),
        "sources": ["models/universe_bacteria.xml.gz#M_galman6_e"],
        "added_by": "Codex",
        "human_verified": True,
    },
    "M_glcman4_e": {
        "model_name": "Glucomannan (n=4 repeat units, glc beta-1,4 man)",
        "class_id": "CHEBI:50699",
        "chebi_class": "oligosaccharide",
        "superclass": "oligosaccharides",
        "class_reason": (
            "The stated chain length and C24H42O21 support a short hexose oligomer. No "
            "exact linkage sequence is assumed."
        ),
        "sources": ["models/universe_bacteria.xml.gz#M_glcman4_e"],
        "added_by": "Codex",
        "human_verified": True,
    },
    "M_glcman6_e": {
        "model_name": "Glucomannan (n=6 repeat units, glc beta-1,4 man)",
        "class_id": "CHEBI:50699",
        "chebi_class": "oligosaccharide",
        "superclass": "oligosaccharides",
        "class_reason": (
            "The stated chain length and C36H62O31 support a short hexose oligomer. No "
            "exact linkage sequence is assumed."
        ),
        "sources": ["models/universe_bacteria.xml.gz#M_glcman6_e"],
        "added_by": "Codex",
        "human_verified": True,
    },
    "M_glucan4_e": {
        "model_name": "Beta-1,3/1,4-glucan (Barley, n=4, Glc beta1->3,4 Glc)",
        "class_id": "CHEBI:50699",
        "chebi_class": "oligosaccharide",
        "superclass": "oligosaccharides",
        "class_reason": (
            "The stated chain length and C24H42O21 support a short hexose oligomer. No "
            "exact linkage sequence is assumed."
        ),
        "sources": ["models/universe_bacteria.xml.gz#M_glucan4_e"],
        "added_by": "Codex",
        "human_verified": True,
    },
    "M_glucan6_e": {
        "model_name": "Beta-1,3/1,4-glucan (Barley, n=6, Glc beta1->3,4 Glc)",
        "class_id": "CHEBI:50699",
        "chebi_class": "oligosaccharide",
        "superclass": "oligosaccharides",
        "class_reason": (
            "The stated chain length and C36H62O31 support a short hexose oligomer. No "
            "exact linkage sequence is assumed."
        ),
        "sources": ["models/universe_bacteria.xml.gz#M_glucan6_e"],
        "added_by": "Codex",
        "human_verified": True,
    },
    "M_prealg_MG_14_e": {
        "model_name": "Beta 1 4 glycosidic  1  beta D mannuronic  4L guluronic acid",
        "class_id": "CHEBI:50699",
        "chebi_class": "oligosaccharide",
        "superclass": "oligosaccharides",
        "class_reason": (
            "The five linked uronate residues and C30H37O31 support an alginate pentamer."
        ),
        "sources": ["models/universe_bacteria.xml.gz#M_prealg_MG_14_e"],
        "added_by": "Codex",
        "human_verified": True,
    },
    "M_prealg_MG_23_e": {
        "model_name": "Beta 1 4 glycosidic  2  beta D mannuronic  3L guluronic acid",
        "class_id": "CHEBI:50699",
        "chebi_class": "oligosaccharide",
        "superclass": "oligosaccharides",
        "class_reason": (
            "The five linked uronate residues and C30H37O31 support an alginate pentamer."
        ),
        "sources": ["models/universe_bacteria.xml.gz#M_prealg_MG_23_e"],
        "added_by": "Codex",
        "human_verified": True,
    },
    "M_prealg_MG_32_e": {
        "model_name": "Beta 1 4 glycosidic  3  beta D mannuronic  2L guluronic acid",
        "class_id": "CHEBI:50699",
        "chebi_class": "oligosaccharide",
        "superclass": "oligosaccharides",
        "class_reason": (
            "The five linked uronate residues and C30H37O31 support an alginate pentamer."
        ),
        "sources": ["models/universe_bacteria.xml.gz#M_prealg_MG_32_e"],
        "added_by": "Codex",
        "human_verified": True,
    },
    "M_prealg_MG_41_e": {
        "model_name": "Beta 1 4 glycosidic  4  beta D mannuronic  1L guluronic acid",
        "class_id": "CHEBI:50699",
        "chebi_class": "oligosaccharide",
        "superclass": "oligosaccharides",
        "class_reason": (
            "The five linked uronate residues and C30H37O31 support an alginate pentamer."
        ),
        "sources": ["models/universe_bacteria.xml.gz#M_prealg_MG_41_e"],
        "added_by": "Codex",
        "human_verified": True,
    },
    "M_prealginate_G_e": {
        "model_name": "Prealginate KT2440   beta 1 4  linked copolymers of  bL guluronic acid 5 units",
        "class_id": "CHEBI:50699",
        "chebi_class": "oligosaccharide",
        "superclass": "oligosaccharides",
        "class_reason": (
            "The five linked uronate residues and C30H37O31 support an alginate pentamer."
        ),
        "sources": ["models/universe_bacteria.xml.gz#M_prealginate_G_e"],
        "added_by": "Codex",
        "human_verified": True,
    },
    "M_xylan4_e": {
        "model_name": "Xylan (4 backbone units, 1 glcur side chain)",
        "class_id": "CHEBI:50699",
        "chebi_class": "oligosaccharide",
        "superclass": "oligosaccharides",
        "class_reason": "Four backbone sugars and one side-chain sugar form an oligosaccharide.",
        "reason": "The model name does not specify the position of the side chain.",
        "sources": ["models/universe_bacteria.xml.gz#M_xylan4_e"],
        "added_by": "Codex",
        "human_verified": True,
    },
    "M_xylan8_e": {
        "model_name": "Xylan (8 backbone units, 2 glcur side chain)",
        "class_id": "CHEBI:50699",
        "chebi_class": "oligosaccharide",
        "superclass": "oligosaccharides",
        "class_reason": (
            "The model specifies eight backbone sugars and two side-chain sugars, with no "
            "branch positions."
        ),
        "sources": ["models/universe_bacteria.xml.gz#M_xylan8_e"],
        "added_by": "Codex",
        "human_verified": True,
    },
    "M_chol_e": {
        "model_name": "Choline C5H14NO",
        "class_id": "CHEBI:35352",
        "chebi_class": "organonitrogen compound",
        "superclass": "organonitrogen compounds",
        "class_reason": (
            "Methyl groups attached to nitrogen establish a carbon-nitrogen bond regardless "
            "of charge."
        ),
        "sources": ["models/universe_bacteria.xml.gz#M_chol_e"],
        "added_by": "Codex",
        "human_verified": False,
    },
    "M_dgudbutn_e": {
        "model_name": "1 4 Diguanidinobutane",
        "class_id": "CHEBI:35352",
        "chebi_class": "organonitrogen compound",
        "superclass": "organonitrogen compounds",
        "class_reason": (
            "Both guanidino groups contain carbon-nitrogen bonds. The model formula is "
            "C6H18N6."
        ),
        "sources": ["models/universe_bacteria.xml.gz#M_dgudbutn_e"],
        "added_by": "Codex",
        "human_verified": False,
    },
    "M_tmam_e": {
        "model_name": "Trimethylamine",
        "class_id": "CHEBI:35352",
        "chebi_class": "organonitrogen compound",
        "superclass": "organonitrogen compounds",
        "class_reason": (
            "Methyl groups attached to nitrogen establish a carbon-nitrogen bond regardless "
            "of charge."
        ),
        "sources": ["models/universe_bacteria.xml.gz#M_tmam_e"],
        "added_by": "Codex",
        "human_verified": False,
    },
    "M_tmao_e": {
        "model_name": "Trimethylamine N-oxide",
        "class_id": "CHEBI:35352",
        "chebi_class": "organonitrogen compound",
        "superclass": "organonitrogen compounds",
        "class_reason": (
            "Methyl groups attached to nitrogen establish a carbon-nitrogen bond regardless "
            "of charge."
        ),
        "sources": ["models/universe_bacteria.xml.gz#M_tmao_e"],
        "added_by": "Codex",
        "human_verified": False,
    },
    "M_buts_e": {
        "model_name": "Butanesulfonate C4H9O3S",
        "class_id": "CHEBI:33261",
        "chebi_class": "organosulfur compound",
        "superclass": "organosulfur compounds",
        "class_reason": (
            "The named butanesulfonate has a carbon-sulfur bond and the formula C4H9O3S."
        ),
        "sources": ["models/universe_bacteria.xml.gz#M_buts_e"],
        "added_by": "Codex",
        "human_verified": False,
    },
    "M_butso3_e": {
        "model_name": "Butanesulfonate",
        "class_id": "CHEBI:33261",
        "chebi_class": "organosulfur compound",
        "superclass": "organosulfur compounds",
        "class_reason": (
            "The named butanesulfonate has a carbon-sulfur bond and the formula C4H9O3S."
        ),
        "sources": ["models/universe_bacteria.xml.gz#M_butso3_e"],
        "added_by": "Codex",
        "human_verified": False,
    },
    "M_hexs_e": {
        "model_name": "Hexanesulfonate C6H13O3S",
        "class_id": "CHEBI:33261",
        "chebi_class": "organosulfur compound",
        "superclass": "organosulfur compounds",
        "class_reason": (
            "The named alkylsulfonate has a direct carbon-sulfur bond and the formula "
            "C6H13O3S."
        ),
        "sources": ["models/universe_bacteria.xml.gz#M_hexs_e"],
        "added_by": "Codex",
        "human_verified": False,
    },
    "M_pentso3_e": {
        "model_name": "Pentanesulfonate",
        "class_id": "CHEBI:33261",
        "chebi_class": "organosulfur compound",
        "superclass": "organosulfur compounds",
        "class_reason": (
            "The named alkylsulfonate has a direct carbon-sulfur bond and the formula "
            "C5H11O3S."
        ),
        "sources": ["models/universe_bacteria.xml.gz#M_pentso3_e"],
        "added_by": "Codex",
        "human_verified": False,
    },
    "M_13dampp_e": {
        "model_name": "1 3 Diaminopropane C3H12N2",
        "class_id": "CHEBI:88061",
        "chebi_class": "polyamine",
        "superclass": "polyamines",
        "class_reason": (
            "The two amino groups of diaminopropane support the polyamine family. The model "
            "represents its diprotonated form."
        ),
        "sources": ["models/universe_bacteria.xml.gz#M_13dampp_e"],
        "added_by": "Codex",
        "human_verified": False,
    },
    "M_fuc_e": {
        "model_name": "L-fuculose",
        "class_id": "CHEBI:35381",
        "chebi_class": "monosaccharide",
        "superclass": "simple sugars",
        "class_reason": (
            "The name identifies a single keto sugar and C6H12O5 supports the carbon count. "
            "No specific ring form is assumed."
        ),
        "sources": ["models/universe_bacteria.xml.gz#M_fuc_e"],
        "added_by": "Codex",
        "human_verified": True,
    },
    "M_tgt_e": {
        "model_name": "Tagatose",
        "class_id": "CHEBI:35381",
        "chebi_class": "monosaccharide",
        "superclass": "simple sugars",
        "class_reason": (
            "The name identifies a single keto sugar and C6H12O6 supports the carbon count. "
            "No specific ring form is assumed."
        ),
        "sources": ["models/universe_bacteria.xml.gz#M_tgt_e"],
        "added_by": "Codex",
        "human_verified": True,
    },
}

# Historical gas overrides.
CLASS_OVERRIDES = {
    "M_h2s_e": {
        "model_name": "Hydrogen sulfide",
        "chebi_id": "CHEBI:138675",
        "chebi_class": "gas molecular entity",
        "superclass": "gases",
        "reason": (
            "Historical gas classification override."
        ),
    },
    "M_h2_e": {
        "model_name": "Hydrogen",
        "chebi_id": "CHEBI:138675",
        "chebi_class": "gas molecular entity",
        "superclass": "gases",
        "reason": (
            "Historical gas classification override."
        ),
    },
    "M_no_e": {
        "model_name": "Nitric oxide",
        "chebi_id": "CHEBI:138675",
        "chebi_class": "gas molecular entity",
        "superclass": "gases",
        "reason": (
            "Historical gas classification override."
        ),
    },
    "M_o2_e": {
        "model_name": "O2 O2",
        "chebi_id": "CHEBI:138675",
        "chebi_class": "gas molecular entity",
        "superclass": "gases",
        "reason": (
            "Historical gas classification override."
        ),
    },
    "M_n2_e": {
        "model_name": "Nitrogen",
        "chebi_id": "CHEBI:138675",
        "chebi_class": "gas molecular entity",
        "superclass": "gases",
        "reason": (
            "Historical gas classification override."
        ),
    },
}

# Keep candidate IDs as evidence only. They are never used for traversal.
def reviewed_class(note):
    override = {
        "chebi_id": note["class_id"],
        "chebi_class": note["chebi_class"],
        "superclass": note["superclass"],
        "model_name": note["model_name"],
        "reason": (note["class_reason"] + " " + note.get("reason", "")).strip(),
        "sources": note["sources"] + ["https://www.ebi.ac.uk/chebi/" + note["class_id"]],
    }
    for field in ("added_by", "reviewed_by", "human_verified", "candidate_chebi_id"):
        if field in note:
            override[field] = note[field]
    return override


for notes in (ANNOTATION_REVIEW_NOTES, CLASS_ONLY_NOTES):
    CLASS_OVERRIDES.update({
        identifier: reviewed_class(note)
        for identifier, note in notes.items()
    })
