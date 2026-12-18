"""Display names for frozen models, independent of their archived identifiers."""

# These IDs are part of the checksum-pinned models and benchmark files.
# Keep them unchanged; only translate names for the interface and reports.
MODEL_NAMES = {
    'ANY_SCORE': 'Flexible-Score Model',
    'ALL12': 'Complete-Score Model',
    'ANY_PARTIAL': 'Flexible-Score Model (partial scores)',
    'LEGACY': 'Original Reference Model',
}
CLI_MODES = {'flexible': 'ANY_SCORE', 'complete': 'ALL12'}


def cli_mode(value):
    """Accept the new CLI choices and preserve older scripts as aliases."""
    key = value.strip().casefold()
    for option, model_id in CLI_MODES.items():
        if key in (option, model_id.casefold(), MODEL_NAMES[model_id].casefold()):
            return option
    raise ValueError('Choose flexible or complete')


def model_id(value):
    """Resolve a public name to the original, pinned model identifier."""
    return CLI_MODES[cli_mode(value)]


def model_name(value):
    return MODEL_NAMES.get(value, value)


EVIDENCE_NAMES = {
    'BENIGN_STRONG': 'Strong benign',
    'BENIGN_MODERATE': 'Moderate benign',
    'BENIGN_SUPPORTING': 'Supporting benign',
    'BELOW_SUPPORTING_THRESHOLD': 'Insufficient evidence',
    'PATHOGENIC_SUPPORTING': 'Supporting pathogenic',
    'PATHOGENIC_MODERATE': 'Moderate pathogenic',
    'PATHOGENIC_STRONG': 'Strong pathogenic',
    'NOT_EVALUATED': 'Not evaluated',
}


def evidence_name(value):
    if value is None:
        return None
    return EVIDENCE_NAMES.get(value, value.replace('_', ' ').capitalize())
