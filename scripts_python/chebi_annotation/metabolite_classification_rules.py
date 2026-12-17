"""ChEBI plotting groups, each declared once with an explicit priority.

Lower priority numbers win. Among matches with the same priority, choose the
shortest ChEBI is-a path; remaining ties use the order of entries below.
These numbers are study choices, not measures of chemical specificity.

Targets originate from the historical GEMs_from_MAGs classification script,
with broader fatty-acid, glycerolipid, polyol and ketone coverage added later.
Superclass labels use the shortened names from prepare_files_for_case_studies.
Unmatched compounds fall back to `other`.
"""

CLASS_RULES = {
    'vitamins': {
        "priority": 0,
        "reason": 'Keep the nutritional group ahead of broader structural categories.',
        "chebi_classes": {
            'CHEBI:75769': 'vitamin B',
            'CHEBI:12777': 'vitamin A',
            'CHEBI:33234': 'vitamin E',
            'CHEBI:27300': 'vitamin D',
            'CHEBI:176783': 'vitamin C',
            'CHEBI:28384': 'vitamin K',
        },
    },
    'cofactors': {
        "priority": 0,
        "reason": 'Prefer hemes, coenzyme A(4−) and lipoate over broader structural classes.',
        "chebi_classes": {
            'CHEBI:30413': 'heme',
            'CHEBI:57287': 'coenzyme A(4−)',
            'CHEBI:30313': 'lipoate',
        },
    },
    'siderophores': {
        "priority": 0,
        "reason": 'Group iron-transport complexes with their identified iron-free ligands.',
        "chebi_classes": {
            'CHEBI:84734': 'Fe(III)-complexed siderophore',
            'CHEBI:28163': 'iron(III) hydroxamate',
            'CHEBI:28855': 'enterobactin',
            'CHEBI:83125': 'desferricoprogen',
        },
    },
    'amino acids & deriv.': {
        "priority": 0,
        "reason": 'Keep amino acids ahead of their aromatic rings or carboxyl groups.',
        "chebi_classes": {
            'CHEBI:37022': 'amino-acid anion',
            'CHEBI:33709': 'amino acid',
            'CHEBI:83821': 'amino acid derivative',
        },
    },
    'nucleotides & deriv.': {
        "priority": 0,
        "reason": 'Keep nucleotide-related compounds ahead of broad chemical groups.',
        "chebi_classes": {
            'CHEBI:18282': 'nucleobase',
            'CHEBI:33838': 'nucleoside',
            'CHEBI:26401': 'purines',
            'CHEBI:39447': 'pyrimidines',
            'CHEBI:25608': 'nucleoside phosphate',
        },
    },
    'oligopeptides': {
        "priority": 0,
        "reason": 'Keep peptides distinct from broader nitrogen-containing compounds.',
        "chebi_classes": {
            'CHEBI:25676': 'oligopeptide',
        },
    },
    'simple sugars': {
        "priority": 10,
        "reason": 'Prefer sugar identity over broad hydroxy/carbohydrate categories.',
        "chebi_classes": {
            'CHEBI:35381': 'monosaccharide',
            'CHEBI:36233': 'disaccharide',
        },
    },
    'oligosaccharides': {
        "priority": 10,
        "reason": 'Keep all oligosaccharide targets together, ahead of carbohydrate derivatives.',
        "chebi_classes": {
            'CHEBI:22590': 'arabinan',
            'CHEBI:37163': 'glucan (undefined)',
            'CHEBI:50699': 'oligosaccharide (undefined)',
        },
    },
    'fatty acids': {
        "priority": 10,
        "reason": 'Keep neutral and anionic fatty acids, including unsaturated forms, ahead of general acids.',
        "chebi_classes": {
            'CHEBI:58954': 'straight-chain saturated fatty acid anion',
            'CHEBI:58956': 'branched-chain saturated fatty acid anion',
            'CHEBI:35366': 'fatty acid',
            'CHEBI:28868': 'fatty acid anion',
        },
    },
    'urea & deriv.': {
        "priority": 10,
        "reason": 'Keep this named family ahead of broader nitrogen-containing groups.',
        "chebi_classes": {
            'CHEBI:47857': 'ureas',
            'CHEBI:16199': 'urea',
        },
    },
    'steroids': {
        "priority": 20,
        "reason": 'Keep this named structural family ahead of broad functional groups.',
        "chebi_classes": {
            'CHEBI:35341': 'steroid',
        },
    },
    'lipids': {
        "priority": 20,
        "reason": 'Include glycerolipids as well as phospholipids, ahead of broad functional groups.',
        "chebi_classes": {
            'CHEBI:16247': 'phospholipid',
            'CHEBI:35741': 'glycerolipid',
        },
    },
    'alkaloids': {
        "priority": 20,
        "reason": 'Prefer the named family over generic aromatic or nitrogen-containing groups.',
        "chebi_classes": {
            'CHEBI:22315': 'alkaloid',
        },
    },
    'polyamines': {
        "priority": 20,
        "reason": 'Prefer polyamines over broad nitrogen-containing compounds.',
        "chebi_classes": {
            'CHEBI:88061': 'polyamine',
        },
    },
    'aromatic compounds': {
        "priority": 30,
        "reason": 'Keep aromatic identity ahead of general carboxylic acid and alcohol groups.',
        "chebi_classes": {
            'CHEBI:33853': 'phenols',
            'CHEBI:27338': 'xylene',
            'CHEBI:27024': 'toluenes',
            'CHEBI:26195': 'polyphenol',
            'CHEBI:24828': 'indoles',
        },
    },
    'carbohydrate derivatives': {
        "priority": 40,
        "reason": 'Fallback after sugars and other named metabolite families.',
        "chebi_classes": {
            'CHEBI:23639': 'deoxy sugar',
            'CHEBI:33720': 'carbohydrate acid',
            'CHEBI:63299': 'carbohydrate derivative',
        },
    },
    'carboxylic acids': {
        "priority": 40,
        "reason": 'Combine all acid targets; named families and aromatics take precedence.',
        "chebi_classes": {
            'CHEBI:33576': 'sulfur-containing carboxylic acid',
            'CHEBI:29067': 'carboxylic acid anion',
            'CHEBI:33575': 'carboxylic acid',
        },
    },
    'alcohols & aldehydes': {
        "priority": 40,
        "reason": 'Fallback for compounds not assigned to a higher-priority named family.',
        "chebi_classes": {
            'CHEBI:15734': 'primary alcohol',
            'CHEBI:35681': 'secondary alcohol',
            'CHEBI:17478': 'aldehyde',
            # Broad polyols stay below sugars, vitamins and other named families.
            'CHEBI:26191': 'polyol',
        },
    },
    'ketones': {
        "priority": 40,
        "reason": 'A functional-group fallback below sugars, vitamins and other named families.',
        "chebi_classes": {
            'CHEBI:17087': 'ketone',
        },
    },
    'organonitrogen compounds': {
        "priority": 50,
        "reason": 'Broad elemental-composition fallback.',
        "chebi_classes": {
            'CHEBI:35352': 'organonitrogen compound',
        },
    },
    'organosulfur compounds': {
        "priority": 50,
        "reason": 'Broad elemental-composition fallback.',
        "chebi_classes": {
            'CHEBI:33261': 'organosulfur compound',
        },
    },
    'organophosphorus compounds': {
        "priority": 50,
        "reason": 'Broad elemental-composition fallback.',
        "chebi_classes": {
            'CHEBI:25710': 'organophosphorus compound',
        },
    },
    'inorganic ions & atoms': {
        "priority": 0,
        "reason": 'Retain the previous high priority for inorganic species.',
        "chebi_classes": {
            'CHEBI:24835': 'inorganic molecular entity',
            'CHEBI:25585': 'nonmetal atom',
        },
    },
    'gases': {
        "priority": 20,
        "reason": 'Retain a secondary priority; historical manual gas overrides are separate.',
        "chebi_classes": {
            'CHEBI:138675': 'gas molecular entity',
        },
    },
}
