"""Configuration utilities for pipeline scripts."""


def get_cell_type(config: dict) -> str:
    """
    Extract and normalize cell_type from pipeline config.

    Args:
        config: Parsed pipeline.yaml dictionary

    Returns:
        The cell_type string, or 'all_cells' if not specified/null.
    """
    cell_type = config.get('analysis', {}).get('cell_type', 'all_cells')
    return cell_type if cell_type else 'all_cells'
