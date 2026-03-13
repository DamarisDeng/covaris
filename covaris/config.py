"""Configuration utilities for pipeline scripts."""


def get_cell_type(config: dict, sanitize: bool = True) -> str:
    """
    Extract and normalize cell_type from pipeline config.

    Args:
        config: Parsed pipeline.yaml dictionary
        sanitize: If True, replace spaces/hyphens with underscores for filenames

    Returns:
        The cell_type string, empty string if not specified, or 'all_cells' if null.
    """
    cell_type = config.get('analysis', {}).get('cell_type', '')
    if not cell_type:
        return ''  # Empty string triggers interactive mode
    if sanitize:
        return cell_type.replace(' ', '_').replace('-', '_')
    return cell_type
