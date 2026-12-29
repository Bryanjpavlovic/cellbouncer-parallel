"""Read historical ATAC input layouts using assay data and scoring settings."""


def phase_matches(recorded, current, count_model, evidence_model):
    """Read either historical count/extraction input layout without rewriting a receipt."""
    if recorded == current:
        return True
    if not isinstance(recorded, dict) or not isinstance(current, dict) or 'input_layout' in recorded:
        return False
    # Old producers appended the native tools, followed by the optional split
    # receipt. The demux phase had three tool slots and extraction had two.
    # Compare the actual data rows exactly, including repeated input paths.
    slots = {count_model: 3, evidence_model: 2}.get(current.get('model'))
    layout = current.get('input_layout')
    old = recorded.get('inputs')
    if slots is None or layout not in ('data', 'data_then_partition') or not isinstance(old, list):
        return False
    end = len(old) - (layout == 'data_then_partition')
    if end < slots:
        return False
    migrated = dict(recorded, inputs=old[:end - slots] + old[end:], input_layout=layout)
    return migrated == current
