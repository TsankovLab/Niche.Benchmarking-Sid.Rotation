"""
For consistent color palettes and constants
Taken from here https://github.com/TsankovLab/sc_Aging_clock/blob/main/Figure%205/__config__.py
"""

AGE_PALETTE = {
    '<40': '#0091CA',
    '≥50': '#D8423D'
}

AGE_DIST_PALETTE = {
    #'<40'
    '15-29': '#0091CA',
    '30-39': '#0091CA',
    #'40-49'
    '40-49': '#D3D3D3',
    #'>=50'
    '50-59': '#D8423D',
    '60-69': '#D8423D',
    '70-85': '#D8423D',
}

SEX_PALETTE = {
    'M': 'tab:green',
    'F': 'tab:purple'
}

SMOKING_PALETTE = {
    'N/A': 'silver',
    'Yes': '#B2182B',
    'No': '#2166AC',
}

ETHNICITY_PALETTE = {
    'N/A': '#2c353b',
    'Other': '#98F5FF',
    'African American': '#9bb796',
    'White': '#f3827b'
}

CELLTYPE_PALETTE = {
    'AT1':             '#555eaa',
    'AT2':             '#cf3b30',
    'B':               '#769a56',
    'Basal':           '#f0e582',
    'CD4T':            '#bb6235',
    'CD8T':            '#60afda',
    'Multiciliated':   '#ae1f63',
    'DC':              '#78c268',
    'Fibroblast':      '#d593a5',
    'Lymphatic EC':    '#7c65a4',
    'Macrophage':      '#e3ae67',
    'Neutrophil':      '#e3af45', # added
    'Mast':            '#3c1b52',
    'Monocyte':        '#622a79',
    'NK':              '#e8c56c',
    'Pericyte':        '#ca982b',
    'Plasma':          '#99c93c',
    'Secretory':       '#ca982b',
    'Smooth muscle':    '#99c93c',
    'Endothelial':     '#486982',
}

CELLTYPE_ORIGINAL_PALETTE = {
    'AT1':             '#555eaa',
    'AT2':             '#cf3b30',
    'B':               '#769a56',
    'Basal':           '#f0e582',
    'CD4T':            '#bb6235',
    'CD8T':            '#60afda',
    'Multiciliated':   '#ae1f63',
    'DC':              '#78c268',
    'Fibroblasts':      '#d593a5',
    'LymphaticEC':    '#7c65a4',
    'Macrophages':      '#e3ae67',
    'Neutrophil':      '#e3af45', # added
    'Mast':            '#3c1b52',
    'Monocytes':        '#622a79',
    'NK':              '#e8c56c',
    'Pericytes':        '#ca982b',
    'Plasma':          '#99c93c',
    'Secretory':       '#ca982b',
    'SmoothMuscle':    '#99c93c',
    'Endothelial':     '#486982',
}

PALLETTES = {
    'log1p_total_counts': None,
    'tissue_annotation': None,
    'pmi': None,
    'DonorID': None,
    'CoreID': None,
    'ethnicity': ETHNICITY_PALETTE,
    'sex': SEX_PALETTE,
    'age': AGE_DIST_PALETTE,
    'CellType': CELLTYPE_PALETTE,
    'CellType_Original': CELLTYPE_ORIGINAL_PALETTE
}
